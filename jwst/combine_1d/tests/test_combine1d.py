"""Test operations in Combine1dStep."""

import numpy as np
import pytest
import stdatamodels.jwst.datamodels as dm
from astropy import units as u

from jwst.combine_1d import Combine1dStep
from jwst.combine_1d.combine1d import check_exptime, check_monotonic
from jwst.datamodels.container import ModelContainer
from jwst.datamodels.utils.flat_multispec import (
    determine_vector_and_meta_columns,
    make_empty_recarray,
)
from jwst.datamodels.utils.tests.wfss_helpers import N_SOURCES, wfss_multi
from jwst.extract_1d import spec_wcs


@pytest.fixture
def two_spectra():
    spec1 = create_spec_model(flux=1e-9)
    spec2 = create_spec_model(flux=1e-9)
    ms = dm.MultiSpecModel()
    ms.meta.exposure.exposure_time = 1.0
    ms.meta.exposure.integration_time = 2.0
    ms.spec.append(spec1)
    ms.spec.append(spec2)
    yield ms
    ms.close()


@pytest.fixture
def three_spectra():
    ms = dm.MultiSpecModel()
    ms.meta.exposure.exposure_time = 1
    for _ in range(3):
        spec = create_spec_model(flux=1e-9)
        spec.source_id = 0
        spec.spectral_order = 1
        ms.spec.append(spec)
    yield ms
    ms.close()


def test_dq(two_spectra):
    """Test that DQ exclusion works."""
    ms = two_spectra
    spec1 = ms.spec[0]
    spec2 = ms.spec[1]

    # Make one pixel bad by being large.
    # Result should be large
    bad_pix = 5
    spec1.spec_table["FLUX"][bad_pix] = 1.0
    result = Combine1dStep.call(ms)
    assert np.isclose(result.spec[0].spec_table["FLUX"][bad_pix], 0.5)

    # Now mark that pixel bad.
    # Result should not just contain the second spectrum value.
    spec1.spec_table["DQ"][bad_pix] = dm.dqflags.pixel["DO_NOT_USE"]
    result_dq = Combine1dStep.call(ms)
    assert np.isclose(
        result_dq.spec[0].spec_table["FLUX"][bad_pix], spec2.spec_table["FLUX"][bad_pix]
    )


def test_err():
    """Test error propagation."""
    spec1 = create_spec_model(flux=1.0, error=0.1)
    spec2 = create_spec_model(flux=1.0, error=0.2)
    ms = dm.MultiSpecModel()
    ms.meta.exposure.exposure_time = 1
    ms.spec.append(spec1)
    ms.spec.append(spec2)

    result = Combine1dStep.call(ms)

    expected_error = np.sqrt(0.1**2 + 0.2**2) / 2
    assert np.allclose(result.spec[0].spec_table["FLUX"], 1.0)
    assert np.allclose(result.spec[0].spec_table["ERROR"], expected_error)
    assert np.allclose(result.spec[0].spec_table["SURF_BRIGHT"], 1.0)
    assert np.allclose(result.spec[0].spec_table["SB_ERROR"], expected_error)


def test_nan(two_spectra):
    """Test that nan exclusion works."""
    ms = two_spectra
    spec1 = ms.spec[0]
    spec2 = ms.spec[1]

    # Make one pixel bad by being nan, without being marked as DO_NOT_USE.
    # Result should just contain the second spectrum value
    bad_pix = 5
    spec1.spec_table["FLUX"][bad_pix] = np.nan
    result = Combine1dStep.call(ms)
    assert np.isclose(result.spec[0].spec_table["FLUX"][bad_pix], spec2.spec_table["FLUX"][bad_pix])


def test_sigmaclip(three_spectra):
    """Test that sigma clipping works."""
    ms = three_spectra
    spec1 = ms.spec[0]
    spec2 = ms.spec[1]

    # Make one pixel bad by being large.
    # Result should be large
    bad_pix = 5
    spec1.spec_table["FLUX"][bad_pix] = 1.0
    result = Combine1dStep.call(ms)
    assert np.isclose(result.spec[0].spec_table["FLUX"][bad_pix], 1 / 3)
    result.close()

    # Now process with sigma_clipping turned on
    # Result should not just contain the second and third spectra values.
    result_sc = Combine1dStep.call(ms, sigma_clip=3)
    assert np.isclose(
        result_sc.spec[0].spec_table["FLUX"][bad_pix], spec2.spec_table["FLUX"][bad_pix]
    )
    result_sc.close()


@pytest.mark.parametrize("casing", ["upper", "lower"])
@pytest.mark.parametrize(
    "exptime",
    ["exposure_time", "integration_time", "unit_weight", "effexptm", "effinttm", "unit weight"],
)
def test_exptime_keys(exptime, casing):
    if casing == "upper":
        exptime = exptime.upper()

    spec1 = create_spec_model(flux=1.0, error=0.1)
    spec2 = create_spec_model(flux=2.0, error=0.2)

    ms1 = dm.MultiSpecModel()
    ms1.meta.exposure.exposure_time = 1.0
    ms1.meta.exposure.integration_time = 2.0
    ms1.spec.append(spec1)

    ms2 = dm.MultiSpecModel()
    ms2.meta.exposure.exposure_time = 2.0
    ms2.meta.exposure.integration_time = 1.0
    ms2.spec.append(spec2)

    result = Combine1dStep.call(ModelContainer([ms1, ms2]), exptime_key=exptime)
    if "exp" in exptime.lower():
        # closer to 2
        assert np.allclose(result.spec[0].spec_table["FLUX"], 1 + 2 / 3)
    elif "int" in exptime.lower():
        # closer to 1
        assert np.allclose(result.spec[0].spec_table["FLUX"], 1 + 1 / 3)
    else:
        # equidistant
        assert np.allclose(result.spec[0].spec_table["FLUX"], 1.5)


def test_bad_exptime(caplog):
    # Bad key is translated to unit_weight if checked
    assert check_exptime("bad") == "unit_weight"
    assert "Don't understand exptime_key" in caplog.text


def create_spec_model(npoints=10, flux=1e-9, error=1e-10, wave_range=(11, 13)):
    """Create a SpecModel."""
    wavelength = np.arange(*wave_range, step=(wave_range[1] - wave_range[0]) / npoints)
    flux = np.full(npoints, flux)
    error = np.full(npoints, error)

    surf_bright = np.full(npoints, flux)
    sb_error = np.full(npoints, error)

    var = np.zeros(npoints)
    dq = np.zeros(npoints)
    background = np.zeros(npoints)
    berror = np.zeros(npoints)
    npixels = np.zeros(npoints)

    # This data type is used for creating an output table.
    spec_dtype = dm.SpecModel().get_dtype("spec_table")

    otab = np.array(
        list(
            zip(
                wavelength,
                flux,
                error,
                var,
                var,
                var,
                surf_bright,
                sb_error,
                var,
                var,
                var,
                dq,
                background,
                berror,
                var,
                var,
                var,
                npixels,
                strict=False,
            ),
        ),
        dtype=spec_dtype,
    )

    spec_model = dm.SpecModel(spec_table=otab)

    # Make a fake WCS
    ra, dec = 5.6, -72.3
    wave = [2.2, 3.3] * u.micron
    spec_model.meta.wcs = spec_wcs.create_spectral_wcs(ra, dec, wave)

    return spec_model


def create_spec_model_nonmonotonic(npoints=10, flux=1e-9, error=1e-10, wave_range=(5, 12)):
    """Create a SpecModel."""
    wavelength = np.arange(*wave_range, step=(wave_range[1] - wave_range[0]) / npoints)

    # To break monotonicity, swap the last two elements.
    if npoints > 1:
        wavelength[-1], wavelength[-2] = wavelength[-2], wavelength[-1]

    flux = np.full(npoints, flux)
    error = np.full(npoints, error)

    surf_bright = np.full(npoints, flux)
    sb_error = np.full(npoints, error)

    var = np.zeros(npoints)
    dq = np.zeros(npoints)
    background = np.zeros(npoints)
    berror = np.zeros(npoints)
    npixels = np.zeros(npoints)

    # This data type is used for creating an output table.
    spec_dtype = dm.SpecModel().get_dtype("spec_table")

    otab = np.array(
        list(
            zip(
                wavelength,
                flux,
                error,
                var,
                var,
                var,
                surf_bright,
                sb_error,
                var,
                var,
                var,
                dq,
                background,
                berror,
                var,
                var,
                var,
                npixels,
                strict=False,
            ),
        ),
        dtype=spec_dtype,
    )

    spec_model = dm.SpecModel(spec_table=otab)

    return spec_model


@pytest.fixture(scope="function")
def wfss_multiexposure():
    return wfss_multi()


def test_wfss_multi_input(wfss_multiexposure, log_watcher):
    """Smoke test to ensure combine_1d works with WFSSMultiSpecModel"""

    # all input spectra should have valid data, so this log message should not trigger
    watcher = log_watcher(
        "jwst.combine_1d.combine1d", message="elements of output had no corresponding input data"
    )
    result = Combine1dStep.call(wfss_multiexposure)
    watcher.assert_not_seen()

    assert isinstance(result, dm.WFSSMultiCombinedSpecModel)
    assert result is not wfss_multiexposure

    tab = result.spec[0].spec_table
    assert len(tab) == N_SOURCES
    assert result.meta.cal_step.combine_1d == "COMPLETE"
    assert np.allclose(tab["FLUX"], 1.0)
    assert np.allclose(tab["CONTAM"], 0.1)
    assert np.allclose(tab["CONTAMCORR_FLUX"], 0.9)
    # test contam index is right after flux
    names = tab.dtype.names
    flux_idx = names.index("FLUX")
    assert names[flux_idx + 1] == "CONTAM"
    assert names[flux_idx + 2] == "CONTAMCORR_FLUX"
    sb_idx = names.index("SURF_BRIGHT")
    assert names[sb_idx + 1] == "CONTAMSB"
    assert names[sb_idx + 2] == "CONTAMCORR_SURF_BRIGHT"

    # check that metadata was passed through correctly
    assert np.allclose(tab["SOURCE_RA"], 0.0)
    assert np.allclose(tab["SOURCE_DEC"], 0.0)
    assert np.all(tab["SOURCE_TYPE"] == "POINT")

    assert result.spec[0].dispersion_direction == 3


@pytest.fixture()
def tso_multi_spec():
    """Make a populated TSOMultiSpecModel with default spectral values and some metadata."""
    tso_spec = dm.TSOSpecModel()
    input_schema = dm.SpecModel().schema
    in_cols = input_schema["properties"]["spec_table"]["datatype"]
    out_cols = tso_spec.schema["properties"]["spec_table"]["datatype"]
    all_cols, is_vector = determine_vector_and_meta_columns(in_cols, out_cols)

    # Make an empty table to populate
    n_rows = 10
    n_spectra = 5
    wave = np.array([1.2, 2.1, 3.4, 3.9, 4.5, 5.6, 6.9, 7.1, 7.8, 8.8])
    flux = np.ones(10)
    dq = np.zeros(10, dtype=np.uint32)
    defaults = tso_spec.schema["properties"]["spec_table"]["default"]
    spec_table = make_empty_recarray(n_rows, n_spectra, all_cols, is_vector, defaults=defaults)
    spec_table["WAVELENGTH"] = wave
    spec_table["FLUX"] = flux
    spec_table["DQ"] = dq
    spec_table["N_ALONGDISP"] = 10
    tso_spec.spec_table = spec_table
    for column in tso_spec.spec_table.columns.values():
        column.unit = "s"

    # Make a fake WCS
    ra, dec = 5.6, -72.3
    wcsobj = spec_wcs.create_spectral_wcs(ra, dec, wave)

    # Add spectra to a multispec model
    tso_multi = dm.TSOMultiSpecModel()
    tso_multi.meta.exposure.exposure_time = 2.0
    for i in range(3):
        spec = tso_spec.copy()

        # Add some metadata
        spec.source_id = i + 1
        spec.name = f"test {i + 1}"
        spec.meta.wcs = wcsobj
        spec.meta.wcs.pipeline[0].transform.name = "test"
        spec.spec_table["INT_NUM"] = i + 1

        tso_multi.spec.append(spec)
    return tso_multi


@pytest.mark.parametrize("with_wcs", [True, False])
def test_tso_multi_input(tso_multi_spec, with_wcs):
    """Smoke test to ensure combine_1d works with TSOMultiSpecModel"""
    if not with_wcs:
        for spec in tso_multi_spec.spec:
            spec.meta.wcs = None

    result = Combine1dStep.call(tso_multi_spec)
    assert result.meta.cal_step.combine_1d == "COMPLETE"
    assert len(result.spec) == 1

    tbl = result.spec[0].spec_table
    assert tbl["FLUX"].shape == (10,)  # N_ALONGDISP
    np.testing.assert_allclose(
        tbl["WAVELENGTH"], [1.2, 2.1, 3.4, 3.9, 4.5, 5.6, 6.9, 7.1, 7.8, 8.8]
    )
    np.testing.assert_allclose(tbl["FLUX"], 1)
    np.testing.assert_allclose(tbl["DQ"], 0)
    np.testing.assert_allclose(tbl["WEIGHT"], 30)  # N_INPUT x EXPTIME
    np.testing.assert_allclose(tbl["N_INPUT"], 15)  # 5 x 3


def test_allnan_skip(wfss_multiexposure, caplog):
    """Test that all-nan spectra are skipped."""
    # Set all flux values to NaN
    for spec in wfss_multiexposure.spec:
        spec.spec_table["FLUX"][:] = np.nan
        spec.spectral_order = 1

    result = Combine1dStep.call(wfss_multiexposure)
    assert isinstance(result, wfss_multiexposure.__class__)
    assert result.meta.cal_step.combine_1d == "SKIPPED"

    log_messages = [
        # message when a single spectrum has no valid flux values
        "Input spectrum 5 order 1 from group_id 1 has no valid flux values; skipping.",
        # message when no valid input spectra at all are found
        "No valid input spectra found in WFSSMultiSpecModel",
    ]
    for log_text in log_messages:
        assert log_text in caplog.text


def test_allnan_skip_non_wfss(caplog, three_spectra):
    """Test that all-nan spectra are skipped."""
    # Set all flux values to NaN
    for spec in three_spectra.spec:
        spec.spec_table["FLUX"][:] = np.nan

    result = Combine1dStep.call(three_spectra)
    assert result.meta.cal_step.combine_1d == "SKIPPED"

    # message when a single spectrum has no valid flux values
    msg1 = "Input spectrum 0 order 1 has no valid flux values; skipping."
    assert msg1 in caplog.text

    # message when no valid input spectra are found for the source
    msg2 = "No valid input spectra found for source. Skipping."
    assert msg2 in caplog.text

    # message when no valid input spectra at all are found
    msg3 = "No valid input spectra found in WFSSMultiSpecModel"
    assert msg2 in caplog.text


def test_output_is_not_input(two_spectra):
    """Test that input is not modified."""
    result = Combine1dStep.call(two_spectra)

    # Successful completion
    assert result.meta.cal_step.combine_1d == "COMPLETE"

    # Input is not modified
    assert result is not two_spectra
    assert two_spectra.meta.cal_step.combine_1d is None


def test_combination_error(caplog):
    """Test an error in combination."""
    bad_model = dm.ImageModel()
    result = Combine1dStep.call(bad_model)

    # Step is skipped
    assert result.meta.cal_step.combine_1d == "SKIPPED"
    assert result is not bad_model
    assert "Invalid input model" in caplog.text

    # Input is not modified
    assert result is not bad_model
    assert bad_model.meta.cal_step.combine_1d is None


def test_monotonic():
    # test_strictly_increasing
    assert check_monotonic([400, 500, 600, 700]) is True

    # test_strictly_decreasing
    assert check_monotonic([700, 600, 500, 400]) is True

    # test_not_monotonic
    assert check_monotonic([400, 600, 500, 700]) is False

    # test_duplicates_return_false
    # Documentation says duplicates should return False
    assert check_monotonic([400, 500, 500, 600]) is False

    # test_single_element
    assert check_monotonic([500]) is True

    # test_empty_list():
    assert check_monotonic([]) is True

    # test_numpy_array_input
    # Ensuring it handles actual numpy arrays, not just lists
    arr = np.array([1.1, 1.2, 1.3])
    assert check_monotonic(arr) is True


def test_combine1d_wavelength_merging_test():
    """Test that Combine1dStep ignores a spectrum with non-monotonic wavelengths."""

    # 1. Setup Input Spectra: monotonic
    spec1 = create_spec_model(flux=1e-9, wave_range=(5, 12))
    # 2. Set up non-monotonuc wavelength
    spec2 = create_spec_model_nonmonotonic(flux=1e-9, wave_range=(5, 12))

    ms = dm.MultiSpecModel()
    ms.meta.exposure.exposure_time = 1.0
    ms.meta.exposure.integration_time = 2.0
    ms.spec.append(spec1)
    ms.spec.append(spec2)

    # 2. Initialize and Run the Step
    step = Combine1dStep()
    result = step.run(ms)

    # 3. get wavelengths
    combined_wave = result.spec[0].spec_table["WAVELENGTH"]
    spec1_wave = spec1.spec_table["WAVELENGTH"]

    # 4. Assert they are the same within a small tolerance
    assert np.allclose(combined_wave, spec1_wave, atol=1e-12)

    # 5. Assert monotonic
    assert np.all(np.diff(combined_wave) > 0)

    # 6. Test only 1 spectra was used to make the final combined spectra
    n_input = result.spec[0].spec_table["N_INPUT"]
    assert np.all(n_input == 1)


def test_container_with_valid_spectra():
    """Test that input spectra in a container can be combined."""
    spec1 = create_spec_model(flux=1.0)
    spec2 = create_spec_model(flux=2.0)
    spec3 = create_spec_model(flux=3.0)
    spec4 = create_spec_model(flux=4.0)
    ms1 = dm.MultiSpecModel()
    ms1.spec.append(spec1)
    ms1.spec.append(spec2)
    ms1.meta.exposure.exposure_time = 1
    ms2 = dm.MultiSpecModel()
    ms2.spec.append(spec3)
    ms2.spec.append(spec4)
    ms2.meta.exposure.exposure_time = 1

    container = ModelContainer([ms1, ms2])

    result = Combine1dStep.call(container)
    assert isinstance(result, dm.MultiCombinedSpecModel)
    assert result.meta.cal_step.combine_1d == "COMPLETE"
    assert len(result.spec) == 1
    assert np.allclose(result.spec[0].spec_table["FLUX"], 2.5)


def test_container_with_invalid_model():
    """Test that invalid spectra in a container are skipped."""
    spec1 = create_spec_model(flux=1.0)
    spec2 = create_spec_model(flux=2.0)
    container = ModelContainer([spec1, spec2])

    result = Combine1dStep.call(container)
    assert isinstance(result, ModelContainer)
    assert result is not container
    assert result[0] is not spec1
    assert result[1] is not spec2
    assert result[0].meta.cal_step.combine_1d == "SKIPPED"
    assert result[1].meta.cal_step.combine_1d == "SKIPPED"
    assert np.allclose(result[0].spec_table["FLUX"], 1.0)
    assert np.allclose(result[1].spec_table["FLUX"], 2.0)


def test_container_no_valid_data():
    """Test that invalid data in a container are skipped."""
    spec1 = create_spec_model(flux=np.nan)
    ms1 = dm.MultiSpecModel()
    ms1.spec.append(spec1)
    ms1.meta.exposure.exposure_time = 1
    ms2 = dm.MultiSpecModel()
    ms2.spec.append(spec1)
    ms2.meta.exposure.exposure_time = 1

    container = ModelContainer([ms1, ms2])

    result = Combine1dStep.call(container)
    assert isinstance(result, ModelContainer)
    assert result is not container
    assert result[0] is not ms1
    assert result[1] is not ms2
    assert result[0].meta.cal_step.combine_1d == "SKIPPED"
    assert result[1].meta.cal_step.combine_1d == "SKIPPED"
    assert np.all(np.isnan(result[0].spec[0].spec_table["FLUX"]))
