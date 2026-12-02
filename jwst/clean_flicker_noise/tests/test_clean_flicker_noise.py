import gwcs
import numpy as np
import pytest
from numpy.testing import assert_allclose
from stdatamodels.jwst import datamodels
from stdatamodels.jwst.datamodels.dqflags import group as group_flags

from jwst.assign_wcs.util import MSAFileError, NoDataOnDetectorError
from jwst.clean_flicker_noise import clean_flicker_noise as cfn
from jwst.clean_flicker_noise.tests import helpers


class MockUpdate:
    def __init__(self):
        self.seen = False

    def __call__(self, input_model, mask):
        self.seen = True
        return mask


def test_make_rate(log_watcher):
    shape = (3, 5, 10, 10)
    ramp_model = helpers.make_small_ramp_model(shape)

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Creating draft rate file"
    )
    result = cfn.make_rate(ramp_model, return_cube=True)
    assert isinstance(result, datamodels.CubeModel)
    assert result.data.shape == (shape[0], shape[2], shape[3])
    assert np.all(result.data == 1.0)

    result = cfn.make_rate(ramp_model, return_cube=False)
    assert isinstance(result, datamodels.ImageModel)
    assert result.data.shape == shape[2:]
    assert np.all(result.data == 1.0)

    ramp_model.close()
    result.close()

    # Check for expected log message
    watcher.assert_seen()


def test_postprocess_rate_nirspec(log_watcher):
    rate_model = helpers.make_nirspec_mos_model()

    watcher = log_watcher("jwst.clean_flicker_noise.clean_flicker_noise", message="Assigning a WCS")
    result = cfn.post_process_rate(rate_model, assign_wcs=True)
    assert isinstance(result.meta.wcs, gwcs.WCS)
    assert np.sum(result.dq & datamodels.dqflags.pixel["MSA_FAILED_OPEN"]) == 0
    watcher.assert_seen()

    watcher.message = "Flagging failed-open"
    result = cfn.post_process_rate(result, msaflagopen=True)
    assert np.sum(result.dq & datamodels.dqflags.pixel["MSA_FAILED_OPEN"]) > 0
    watcher.assert_seen()

    rate_model.close()
    result.close()


def test_postprocess_rate_miri(log_watcher):
    rate_model = helpers.make_small_rate_model()
    # Since flat_dq is True, flatfield step will run, so the variance arrays are needed
    rate_model.var_rnoise = rate_model.get_default("var_rnoise")
    rate_model.var_poisson = rate_model.get_default("var_poisson")
    rate_model.var_flat = rate_model.get_default("var_flat")
    assert np.sum(rate_model.dq & datamodels.dqflags.pixel["DO_NOT_USE"]) == 0

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Retrieving flat DQ"
    )
    result = cfn.post_process_rate(rate_model, flat_dq=True)
    watcher.assert_seen()
    assert np.sum(result.dq & datamodels.dqflags.pixel["DO_NOT_USE"]) > 0
    assert np.all(result.data == rate_model.data)

    rate_model.close()
    result.close()


def test_mask_ifu_slices():
    rate_model = helpers.make_nirspec_ifu_model()

    rate_model = cfn.post_process_rate(rate_model, assign_wcs=True)
    mask = np.full_like(rate_model.data, True)

    # Mark IFU science regions as False: about 10% of the array
    cfn.mask_ifu_slices(rate_model, mask)
    assert np.allclose(np.sum(mask), 0.9 * mask.size, atol=0.01 * mask.size)

    rate_model.close()


@pytest.mark.parametrize("exptype,blocked", [("mos", 0.012), ("mos_fs", 0.025), ("fs", 0.05)])
def test_mask_slits(exptype, blocked):
    if exptype == "mos":
        rate_model = helpers.make_nirspec_mos_model()
    elif exptype == "mos_fs":
        rate_model = helpers.make_nirspec_mos_fs_model()
    else:
        rate_model = helpers.make_nirspec_fs_model()

    # Assign a WCS
    rate_model = cfn.post_process_rate(rate_model, assign_wcs=True)

    # Mark slits as False
    mask = np.full_like(rate_model.data, True)
    cfn.mask_slits(rate_model, mask)

    # Check that the fraction of the array blocked is as expected
    assert_allclose(np.sum(mask) / mask.size, 1 - blocked, atol=0.001)

    rate_model.close()


@pytest.mark.parametrize("exptype", ["mos", "mos_fs", "ifu"])
def test_create_mask_nirspec(monkeypatch, exptype):
    # monkeypatch local functions for speed and check that they are called
    # (actual behavior tested in separate unit tests)
    mock = MockUpdate()
    if exptype == "mos":
        # NIRSpec MOS data
        monkeypatch.setattr(cfn, "mask_slits", mock)
        rate_model = helpers.make_nirspec_mos_model()
    elif exptype == "mos_fs":
        monkeypatch.setattr(cfn, "mask_slits", mock)
        rate_model = helpers.make_nirspec_mos_fs_model()

        # also assign a WCS so the FS can be detected
        rate_model = cfn.post_process_rate(rate_model, assign_wcs=True)
    else:
        # NIRSpec IFU data
        monkeypatch.setattr(cfn, "mask_ifu_slices", mock)
        rate_model = helpers.make_nirspec_ifu_model((2048, 2038))

    rate_model.data[:] = 1.0
    mask = cfn.create_mask(rate_model)
    assert mask.shape == rate_model.data.shape

    # Nothing to mask in uniform data
    assert np.all(mask)

    # Slit function not called if mask_science_regions not set
    assert not mock.seen

    # Fixed slit region not blocked
    assert np.all(mask[cfn.NRS_FS_REGION[0] : cfn.NRS_FS_REGION[1]])

    # Call again but block science regions
    mask = cfn.create_mask(rate_model, mask_science_regions=True)
    assert mock.seen
    if exptype == "mos_fs":
        # FS region still not blocked - may need correction
        assert np.all(mask[cfn.NRS_FS_REGION[0] : cfn.NRS_FS_REGION[1]])
    else:
        assert not np.any(mask[cfn.NRS_FS_REGION[0] : cfn.NRS_FS_REGION[1]])


def test_create_mask_soss():
    rate_model = helpers.make_niriss_soss_rateints()

    # Mark SOSS traces as False: more than half of the array
    mask = cfn.create_mask(rate_model, mask_science_regions=True)
    masked_fraction = np.sum(mask) / mask.size
    assert 0.5 < masked_fraction < 0.9

    rate_model.close()


def test_create_mask_miri():
    # small MIRI imaging data
    rate_model = helpers.make_small_rate_model()
    rate_model.dq[5, 5] = datamodels.dqflags.pixel["DO_NOT_USE"]

    mask = cfn.create_mask(rate_model)
    assert mask.shape == rate_model.data.shape

    # Nothing to mask in uniform data
    assert np.all(mask)

    # Call again but block non-science regions
    mask = cfn.create_mask(rate_model, mask_science_regions=True)
    assert not mask[5, 5]
    assert np.sum(mask) == mask.size - 1

    rate_model.close()


def test_create_mask_from_rateints():
    # small rateints data
    rate_model = helpers.make_small_rateints_model()

    # Add an outlier in each integration
    for i in range(rate_model.data.shape[0]):
        rate_model.data[i, i, i] += 100

    mask = cfn.create_mask(rate_model)
    assert mask.shape == rate_model.data.shape
    assert mask.ndim == 3

    # Outlier is masked in each integration
    assert not mask[0, 0, 0]
    assert not mask[1, 1, 1]
    assert not mask[2, 2, 2]
    assert np.sum(mask) == mask.size - 3

    # Call again but make a single mask:
    # bad data mask is or-ed across integrations
    mask = cfn.create_mask(rate_model, single_mask=True)
    assert mask.shape == rate_model.data.shape[1:]
    assert mask.ndim == 2

    assert not mask[0, 0]
    assert not mask[1, 1]
    assert not mask[2, 2]
    assert np.sum(mask) == mask.size - 3

    rate_model.close()


@pytest.mark.parametrize("array_type,fraction_good", [("full", 0.65), ("subarray", 0.37)])
@pytest.mark.parametrize("detector", ["NRS1", "NRS2"])
def test_fft_clean(array_type, fraction_good, detector):
    if array_type == "full":
        clean_function = cfn.fft_clean_full_frame
    else:
        clean_function = cfn.fft_clean_subarray

    shape = (80, 80)
    mask = np.full(shape, True)

    # zero image should still come out zero
    image = np.full(shape, 0.0)
    cleaned_image = clean_function(image.copy(), mask, detector)
    assert np.allclose(cleaned_image, 0.0)

    # image with regular vertical pattern, centered on 0
    high = np.full((80, 16), 0.1)
    low = np.full((80, 16), -0.1)
    image = np.hstack([high, low, high, low, high])
    cleaned_image = clean_function(image.copy(), mask, detector)

    # results should be mostly close to zero,
    # some artifacts at pattern and edge boundaries,
    # edge boundaries are currently worse for subarray correction
    good_correction = np.abs(cleaned_image) < 0.01
    assert np.allclose(np.sum(good_correction) / cleaned_image.size, fraction_good, atol=0.1)


def test_fft_clean_error(monkeypatch, log_watcher):
    def raise_error(*args, **kwargs):
        raise np.linalg.LinAlgError("Linear algebra error")

    monkeypatch.setattr(cfn.NSClean, "clean", raise_error)

    shape = (10, 10)
    mask = np.full(shape, True)
    image = np.full(shape, 1.0)

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Error cleaning image"
    )
    cleaned_image = cfn.fft_clean_full_frame(image.copy(), mask, "NRS1")
    assert cleaned_image is None
    watcher.assert_seen()


def test_fft_subarray_clean_error(monkeypatch, log_watcher):
    watcher = log_watcher("jwst.clean_flicker_noise.clean_flicker_noise")

    shape = (10, 10)
    image = np.full(shape, 1.0)

    # Mask is all bad: error message, returns None
    mask = np.full(shape, False)
    watcher.message = "No good pixels"
    # RuntimeWarning: Mean of empty slice
    # RuntimeWarning: invalid value encountered in scalar divide
    with pytest.warns(RuntimeWarning):
        cleaned_image = cfn.fft_clean_subarray(image.copy(), mask, "NRS1")
    assert cleaned_image is None
    watcher.assert_seen()

    # Mask is mostly bad: warns but continues
    mask[5, 5] = True
    watcher.message = "Insufficient reference pixels"
    cleaned_image = cfn.fft_clean_subarray(image.copy(), mask, "NRS1", minfrac=0.5)
    assert np.allclose(cleaned_image, image)
    watcher.assert_seen()

    # Trigger a linear algebra error
    # This may occur when the mask is not completely bad,
    # but there is insufficient data in some region.
    def raise_error(*args, **kwargs):
        raise np.linalg.LinAlgError("Linear algebra error")

    monkeypatch.setattr(cfn.NSCleanSubarray, "clean", raise_error)

    watcher.message = "Error cleaning image"
    cleaned_image = cfn.fft_clean_subarray(image.copy(), mask, "NRS1")
    assert cleaned_image is None
    watcher.assert_seen()


def test_median_clean():
    shape = (20, 20)
    mask = np.full(shape, True)

    # zero image should still come out zero
    image = np.full(shape, 0.0)
    cleaned_image = cfn.median_clean(image, mask, 1)
    assert np.allclose(cleaned_image, 0.0)

    # image with regular vertical pattern, centered on 0
    high = np.full((20, 4), 0.1)
    low = np.full((20, 4), -0.1)
    image = np.hstack([high, low, high, low, high])

    # clean along vertical axis -
    # image should be all zero
    cleaned_image = cfn.median_clean(image, mask, 1)
    assert np.allclose(cleaned_image, 0.0)

    # clean along horizontal axis -
    # cleaning removes median value, from high stripes
    cleaned_image = cfn.median_clean(image, mask, 2)
    assert np.allclose(cleaned_image, image - 0.1)


def test_median_clean_by_channel():
    shape = (2048, 2048)
    mask = np.full(shape, True)

    # zero image should still come out zero
    image = np.full(shape, 0.0)
    cleaned_image = cfn.median_clean(image, mask, 1, fit_by_channel=True)
    assert np.allclose(cleaned_image, 0.0)

    # image with regular vertical pattern, centered on 0
    high = np.full((2048, 16), 0.1)
    low = np.full((2048, 16), -0.1)
    image = np.hstack([high, low] * 64)

    # add offset by vertical channel
    offset = np.zeros_like(image)
    offset[:512] += 0.2
    offset[512:1024] += 0.3
    offset[1024:1536] += 0.4
    offset[1536:] += 0.5
    image += offset

    # clean along vertical axis by channel -
    # image should be all zero
    cleaned_image = cfn.median_clean(image, mask, 1, fit_by_channel=True)
    assert np.allclose(cleaned_image, 0.0)

    # clean along vertical axis for the whole image -
    # vertical pattern is removed, offset by channel stays,
    # but median value is subtracted
    cleaned_image = cfn.median_clean(image, mask, 1, fit_by_channel=False)
    assert np.allclose(cleaned_image, offset - 0.35)

    # clean along horizontal axis -
    # cleaning removes offset value, leaves vertical pattern
    cleaned_image = cfn.median_clean(image, mask, 2, fit_by_channel=True)
    assert np.allclose(cleaned_image, image - offset)


@pytest.mark.parametrize(
    "flag",
    [
        group_flags["GOOD"],
        group_flags["CHARGELOSS"],
        group_flags["DO_NOT_USE"],
        group_flags["JUMP_DET"],
        group_flags["SATURATED"],
        group_flags["CHARGELOSS"] | group_flags["SATURATED"],
        group_flags["JUMP_DET"] | group_flags["DO_NOT_USE"],
        group_flags["JUMP_DET"] | group_flags["SATURATED"],
        group_flags["DO_NOT_USE"] | group_flags["SATURATED"],
    ],
)
def test_mask_unusable(flag):
    shape = (10, 10)
    pix = (4, 4)
    mask = np.ones(shape, dtype=bool)
    dq = np.zeros(shape, dtype=np.uint32)

    # Mark 1 pixel
    dq[pix] = flag

    # Mask unusable pixels
    cfn._mask_unusable(mask, dq)

    # Mask is True if good
    bad = group_flags["SATURATED"] | group_flags["JUMP_DET"] | group_flags["DO_NOT_USE"]
    if (flag & bad) == 0:
        # all pixels good
        assert np.all(mask)
    else:
        # one pixel marked bad
        assert np.sum(~mask) == 1
        assert not mask[pix]


@pytest.mark.parametrize("mask_science", [True, False])
def test_do_correction_miri_imaging_ramp(mask_science):
    ramp_model = helpers.make_small_ramp_model()
    cleaned, mask, bg, noise, status = cfn.do_correction(
        ramp_model, mask_science_regions=mask_science
    )

    # uniform data, correction has no effect
    assert cleaned.data.shape == ramp_model.shape
    assert np.allclose(cleaned.data, ramp_model.data)
    assert status == "COMPLETE"

    # extra models are not created
    assert mask is None
    assert bg is None
    assert noise is None

    ramp_model.close()
    cleaned.close()


@pytest.mark.parametrize("mask_science", [True, False])
def test_do_correction_nirspec_rate(mask_science):
    rate_model = helpers.make_nirspec_fs_model()
    cleaned, mask, bg, noise, status = cfn.do_correction(
        rate_model, mask_science_regions=mask_science
    )

    # uniform data, correction has no effect
    assert cleaned.data.shape == rate_model.data.shape
    assert np.allclose(cleaned.data, rate_model.data)
    assert status == "COMPLETE"

    # extra models are not created
    assert mask is None
    assert bg is None
    assert noise is None

    rate_model.close()
    cleaned.close()


@pytest.mark.parametrize("single_mask", [True, False])
def test_do_correction_rateints(single_mask):
    rate_model = helpers.make_small_rateints_model()
    cleaned, mask, bg, noise, status = cfn.do_correction(
        rate_model, single_mask=single_mask, save_mask=True
    )

    # uniform data, correction has no effect
    assert cleaned.data.shape == rate_model.shape
    assert np.allclose(cleaned.data, rate_model.data)
    assert status == "COMPLETE"

    if single_mask:
        assert mask.shape == cleaned.data.shape[-2:]
    else:
        assert mask.shape == cleaned.data.shape

    rate_model.close()
    cleaned.close()
    mask.close()


def test_do_correction_unsupported(log_watcher):
    ramp_model = helpers.make_small_ramp_model()
    ramp_model.meta.exposure.type = "MIR_MRS"

    watcher = log_watcher("jwst.clean_flicker_noise.clean_flicker_noise", message="not supported")
    cleaned, _, _, _, status = cfn.do_correction(ramp_model)
    assert cleaned is ramp_model
    assert status == "FAILED"
    watcher.assert_seen()

    ramp_model.close()


@pytest.mark.parametrize("error_type", [NoDataOnDetectorError, MSAFileError, ValueError])
def test_do_correction_wcs_failure(
    caplog,
    monkeypatch,
    error_type,
):
    ramp_model = helpers.make_small_ramp_model()

    # mock an error in the _make_processed_rate_image function
    def mock_wcs_error(*args, **kwargs):
        raise error_type("test error")

    monkeypatch.setattr(cfn, "_make_processed_rate_image", mock_wcs_error)

    if error_type in [NoDataOnDetectorError, MSAFileError]:
        # specific errors are caught and handled gracefully
        cleaned, _, _, _, status = cfn.do_correction(ramp_model)
        assert cleaned is ramp_model
        assert status == "FAILED"
        assert "Cannot assign a WCS" in caplog.text
    else:
        # other errors are just raised
        with pytest.raises(error_type, match="test error"):
            cfn.do_correction(ramp_model)

    ramp_model.close()


def test_do_correction_no_fit_by_channel(log_watcher):
    ramp_model = helpers.make_small_ramp_model()

    # fit_by_channel is only used for NIR data -
    # log a warning, but step still completes
    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise",
        message="can only be used for full-frame NIR",
    )
    cleaned, _, _, _, status = cfn.do_correction(ramp_model, fit_by_channel=True)
    assert status == "COMPLETE"
    watcher.assert_seen()

    ramp_model.close()
    cleaned.close()


@pytest.mark.parametrize("exptype", ["MIR_IMAGE", "NRC_IMAGE", "NIS_IMAGE"])
def test_do_correction_fft_not_allowed(log_watcher, exptype):
    ramp_model = helpers.make_small_ramp_model()
    ramp_model.meta.exposure.type = exptype

    # not allowed for MIRI, NIRCAM, NIRISS
    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise",
        message=f"cannot be applied to exp_type {exptype}",
    )
    cleaned, _, _, _, status = cfn.do_correction(ramp_model, fit_method="fft")
    assert cleaned is ramp_model
    assert status == "FAILED"
    watcher.assert_seen()

    ramp_model.close()


@pytest.mark.parametrize("none_value", [None, "none", "None"])
def test_do_correction_no_background(none_value):
    ramp_model = helpers.make_small_ramp_model()

    # Don't remove background before fitting noise
    cleaned, _, _, _, _ = cfn.do_correction(ramp_model, background_method=none_value)

    # Output data is all zero: uniform level is removed
    assert np.allclose(cleaned.data, 0.0)

    ramp_model.close()
    cleaned.close()


@pytest.mark.parametrize("ndim", [2, 3])
def test_do_correction_user_mask(tmp_path, ndim):
    ramp_model = helpers.make_small_ramp_model()

    if ndim == 3:
        mask = np.full((ramp_model.shape[0], ramp_model.shape[2], ramp_model.shape[3]), True)
        mask_model = datamodels.CubeModel(mask)
    else:
        mask = np.full(ramp_model.shape[-2:], True)
        mask_model = datamodels.ImageModel(mask)
    user_mask = str(tmp_path / "mask.fits")
    mask_model.save(user_mask)
    mask_model.close()

    cleaned, output_mask, _, _, _ = cfn.do_correction(
        ramp_model, user_mask=user_mask, save_mask=True
    )

    assert np.all(output_mask.data == mask_model.data)
    assert np.allclose(cleaned.data, ramp_model.data)

    ramp_model.close()
    cleaned.close()
    output_mask.close()


@pytest.mark.parametrize("input_type", ["rate", "rateints", "ramp"])
def test_do_correction_user_mask_mismatch(tmp_path, input_type, log_watcher):
    shape = (3, 5, 20, 20)
    if input_type == "rate":
        model = helpers.make_small_rate_model(shape)
    elif input_type == "rateints":
        model = helpers.make_small_rateints_model(shape)
    else:
        model = helpers.make_small_ramp_model(shape)

    mask = np.full((10, 10), True)
    mask_model = datamodels.ImageModel(mask)
    user_mask = str(tmp_path / "mask.fits")
    mask_model.save(user_mask)
    mask_model.close()

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Mask does not match"
    )
    cleaned, output_mask, _, _, status = cfn.do_correction(
        model, user_mask=user_mask, save_mask=True
    )

    watcher.assert_seen()
    assert status == "FAILED"
    assert output_mask is None

    model.close()
    cleaned.close()


def test_do_correction_user_mask_mismatch_integ(tmp_path, log_watcher):
    shape = (3, 5, 20, 20)
    model = helpers.make_small_rateints_model(shape)

    mask = np.full((2, 20, 20), True)
    mask_model = datamodels.CubeModel(mask)
    user_mask = str(tmp_path / "mask.fits")
    mask_model.save(user_mask)
    mask_model.close()

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Mask does not match"
    )
    cleaned, output_mask, _, _, status = cfn.do_correction(
        model, user_mask=user_mask, save_mask=True
    )

    watcher.assert_seen()
    assert status == "FAILED"
    assert output_mask is None

    model.close()
    cleaned.close()


@pytest.mark.parametrize("none_value", [None, "none", "None"])
def test_do_correction_user_mask_none(none_value):
    ramp_model = helpers.make_small_ramp_model()

    # User mask is ignored, even if it is a string: no error is raised
    cleaned, _, _, _, status = cfn.do_correction(ramp_model, user_mask=none_value)

    # uniform data, correction has no effect
    assert cleaned.data.shape == ramp_model.shape
    assert np.allclose(cleaned.data, ramp_model.data)
    assert status == "COMPLETE"

    ramp_model.close()
    cleaned.close()


@pytest.mark.parametrize("subarray", ["SUBS200A1", "ALLSLITS"])
def test_do_correction_fft_subarray(subarray):
    ramp_model = helpers.make_small_ramp_model()
    ramp_model.meta.exposure.type = "NRS_FIXEDSLIT"
    ramp_model.meta.subarray.slowaxis = 1
    ramp_model.meta.subarray.name = subarray

    cleaned, _, _, noise, _ = cfn.do_correction(ramp_model, fit_method="fft", save_noise=True)

    # uniform data, correction has no effect
    assert cleaned.data.shape == ramp_model.data.shape
    assert np.allclose(cleaned.data, ramp_model.data)
    assert np.allclose(noise.data, 0.0)

    ramp_model.close()
    cleaned.close()
    noise.close()


def test_do_correction_fft_full():
    rate_model = helpers.make_nirspec_fs_model()

    cleaned, _, _, noise, _ = cfn.do_correction(rate_model, fit_method="fft", save_noise=True)

    # uniform data, correction has no effect
    assert cleaned.data.shape == rate_model.data.shape
    assert np.allclose(cleaned.data, rate_model.data)
    assert np.allclose(noise.data, 0.0)

    rate_model.close()
    cleaned.close()
    noise.close()


def test_do_correction_clean_fails(monkeypatch, log_watcher):
    ramp_model = helpers.make_small_ramp_model()
    ramp_model.meta.exposure.type = "NRS_FIXEDSLIT"
    ramp_model.meta.subarray.slowaxis = 1

    # Add some noise so that input and output are
    # expected to be different
    rng = np.random.default_rng(seed=123)
    ramp_model.data += rng.normal(0, 0.1, size=ramp_model.data.shape)
    output_model = ramp_model.copy()

    cleaned, _, _, _, status = cfn.do_correction(output_model, fit_method="fft")
    assert not np.allclose(cleaned.data, ramp_model.data)
    assert status == "COMPLETE"

    # Mock a None-value returned from cleaning function
    monkeypatch.setattr(cfn, "fft_clean_subarray", lambda *args, **kwargs: None)

    # Call again
    output_model = ramp_model.copy()
    watcher = log_watcher("jwst.clean_flicker_noise.clean_flicker_noise", message="Cleaning failed")
    cleaned, _, _, _, status = cfn.do_correction(output_model, fit_method="fft")

    # Error message issued, status is failed,
    # output data is the same as input
    watcher.assert_seen()
    assert status == "FAILED"
    assert np.allclose(cleaned.data, ramp_model.data)

    ramp_model.close()
    cleaned.close()


@pytest.mark.parametrize("save_type", ["noise", "background"])
@pytest.mark.parametrize("input_type", ["rate", "rateints", "ramp"])
def test_do_correction_save_intermediate(save_type, input_type):
    shape = (3, 5, 20, 20)
    if input_type == "rate":
        model = helpers.make_small_rate_model(shape)
    elif input_type == "rateints":
        model = helpers.make_small_rateints_model(shape)
    else:
        model = helpers.make_small_ramp_model(shape)

    save_bg = save_type == "background"
    save_noise = save_type == "noise"
    cleaned, _, background, noise, status = cfn.do_correction(
        model, save_background=save_bg, save_noise=save_noise
    )

    # Output background model always matches input shape
    # and datamodel type
    if save_bg:
        assert background.data.shape == model.data.shape
        assert type(background) is type(model)
        background.close()
    else:
        assert background is None
    if save_noise:
        assert noise.data.shape == model.data.shape
        assert type(noise) is type(model)
        noise.close()
    else:
        assert noise is None

    model.close()


@pytest.mark.parametrize("input_type", ["rate", "rateints", "ramp"])
def test_do_correction_with_flat_unity(tmp_path, input_type, log_watcher):
    # make input data
    shape = (3, 5, 20, 20)
    if input_type == "rate":
        model = helpers.make_small_rate_model(shape)
    elif input_type == "rateints":
        model = helpers.make_small_rateints_model(shape)
    else:
        model = helpers.make_small_ramp_model(shape)

    # make a flat image matching the input data
    flat = helpers.make_flat_model(model, shape=shape[-2:], value=1.0)
    flat_file = str(tmp_path / "flat.fits")
    flat.save(flat_file)

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Dividing by flat"
    )
    cleaned, _, _, _, status = cfn.do_correction(
        model, flat_filename=flat_file, background_method=None
    )
    watcher.assert_seen()
    assert status == "COMPLETE"

    # output is flat with uniform flat, background is perfectly removed
    assert np.all(cleaned.data == 0.0)

    model.close()
    flat.close()


@pytest.mark.parametrize("apply_flat", [True, False])
@pytest.mark.parametrize("input_type", ["rate", "rateints", "ramp"])
def test_do_correction_with_flat_structure(tmp_path, log_watcher, input_type, apply_flat):
    # make input data
    shape = (3, 5, 20, 20)
    if input_type == "rate":
        model = helpers.make_small_rate_model(shape)
    elif input_type == "rateints":
        model = helpers.make_small_rateints_model(shape)
    else:
        model = helpers.make_small_ramp_model(shape)

    # make a flat image matching the input data
    flat = helpers.make_flat_model(model, shape=shape[-2:])
    if apply_flat:
        flat_file = str(tmp_path / "flat.fits")
        flat.save(flat_file)
    else:
        flat_file = None

    # multiply the data by the flat to mock real structure
    model.data *= flat.data

    input_model = model.copy()
    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Dividing by flat"
    )
    cleaned, _, _, _, status = cfn.do_correction(model, flat_filename=flat_file)
    assert status == "COMPLETE"

    if apply_flat:
        watcher.assert_seen()

        # output is the same as input: flat structure is not removed
        assert np.all(cleaned.data == input_model.data)
    else:
        watcher.assert_not_seen()

        # output is not the same as input: flat structure is fit as background/noise
        assert not np.all(cleaned.data == input_model.data)

    model.close()
    flat.close()


def test_do_correction_with_flat_subarray(tmp_path, log_watcher):
    # make input data
    shape = (3, 5, 20, 20)
    model = helpers.make_small_rate_model(shape)

    # make a flat image larger than the input data
    flat_shape = (50, 50)
    flat = helpers.make_flat_model(model, shape=flat_shape)
    flat_file = str(tmp_path / "flat.fits")
    flat.save(flat_file)

    # multiply the data by the flat to mock real structure
    model.data *= flat.data[:20, :20]

    watcher = log_watcher(
        "jwst.clean_flicker_noise.clean_flicker_noise", message="Extracting matching subarray"
    )
    cleaned, _, _, _, status = cfn.do_correction(model, flat_filename=flat_file)
    assert status == "COMPLETE"
    watcher.assert_seen()

    # output is the same as input: flat structure is not removed by the
    # cleaning process
    assert np.all(cleaned.data == model.data)

    model.close()
    flat.close()


def test_do_correction_median_image_one_int(caplog):
    """Test that median image aborts for <2 integrations."""
    model = helpers.make_nirspec_fs_model()
    data_copy = model.data.copy()

    cleaned, _, _, _, status = cfn.do_correction(model, background_method="median_image")
    assert status == "FAILED"
    assert "cannot be used with nints=1" in caplog.text

    # output data is unchanged
    np.testing.assert_allclose(cleaned.data, data_copy)

    model.close()


def test_do_correction_median_image_failure(caplog, monkeypatch):
    """Test that errors in median image calculation are handled."""
    model = helpers.make_niriss_soss_rateints()
    data_copy = model.data.copy()

    # mock an error in the median image creation
    def mock_make_median(*args, **kwargs):
        raise ValueError("test error")

    monkeypatch.setattr(cfn, "make_median_image", mock_make_median)

    cleaned, _, _, _, status = cfn.do_correction(model, background_method="median_image")
    assert status == "FAILED"
    assert "could not be created" in caplog.text

    # output data is unchanged
    np.testing.assert_allclose(cleaned.data, data_copy)

    model.close()


def test_do_correction_median_image_rateints(caplog):
    """Test that median image correction works with rateints input."""
    model = helpers.make_niriss_soss_rateints()
    data_copy = model.data.copy()

    cleaned, _, bg_model, _, status = cfn.do_correction(
        model, background_method="median_image", save_background=True
    )
    assert status == "COMPLETE"

    # output data is still unchanged for flat input
    np.testing.assert_allclose(cleaned.data, data_copy)

    # background matches input
    assert isinstance(bg_model, datamodels.CubeModel)
    np.testing.assert_allclose(bg_model.data, data_copy)

    model.close()
    bg_model.close()
