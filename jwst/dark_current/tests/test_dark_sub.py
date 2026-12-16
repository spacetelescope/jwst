"""Unit tests for dark-current correction using JWST data models directly."""

import warnings

import numpy as np
import pytest
from numpy.testing import assert_allclose
from stdatamodels.jwst.datamodels import DarkMIRIModel, DarkModel, RampModel, dqflags

from jwst.dark_current.dark_current_step import DarkCurrentStep
from jwst.dark_current.dark_sub import average_dark_frames_3d as average_dark_frames
from jwst.dark_current.dark_sub import do_correction

TFRAME = 10.73677
NGROUPS_DARK = 10
DELIM = "-" * 80


@pytest.fixture(scope="function")
def setup_nrc_cube():
    """Create NIRCam science and dark reference models."""

    def _cube(readpatt, ngroups, nframes, groupgap, nrows, ncols):
        data_model = RampModel((1, ngroups, nrows, ncols))
        data_model.meta.subarray.xstart = 1
        data_model.meta.subarray.ystart = 1
        data_model.meta.subarray.xsize = ncols
        data_model.meta.subarray.ysize = nrows
        data_model.meta.exposure.ngroups = ngroups
        data_model.meta.exposure.groupgap = groupgap
        data_model.meta.exposure.nframes = nframes
        data_model.meta.exposure.frame_time = TFRAME
        data_model.meta.exposure.group_time = (nframes + groupgap) * TFRAME
        data_model.meta.instrument.name = "NIRCAM"
        data_model.meta.instrument.detector = "NRCA1"
        data_model.meta.observation.date = "2017-10-01"
        data_model.meta.observation.time = "00:00:00"

        dark_model = DarkModel((NGROUPS_DARK, 2048, 2048))
        dark_model.meta.subarray.xstart = 1
        dark_model.meta.subarray.ystart = 1
        dark_model.meta.subarray.xsize = 2048
        dark_model.meta.subarray.ysize = 2048
        dark_model.meta.exposure.ngroups = NGROUPS_DARK
        dark_model.meta.exposure.groupgap = 0
        dark_model.meta.exposure.nframes = 1
        dark_model.meta.instrument.name = "NIRCAM"
        dark_model.meta.description = "Fake data."
        dark_model.meta.telescope = "JWST"
        dark_model.meta.reftype = "DarkModel"
        dark_model.meta.author = "Alicia"
        dark_model.meta.pedigree = "Dummy"
        dark_model.meta.useafter = "2015-10-01T00:00:00"
        return data_model, dark_model

    return _cube


def _params():
    """Readout patterns for testing frame averaging."""
    readpatterns = dict(
        DEEP8=dict(nframes=8, nskip=12),
        DEEP2=dict(nframes=2, nskip=18),
        MEDIUM8=dict(nframes=8, nskip=2),
        MEDIUM2=dict(nframes=2, nskip=8),
        SHALLOW4=dict(nframes=4, nskip=1),
        SHALLOW2=dict(nframes=2, nskip=3),
        BRIGHT2=dict(nframes=2, nskip=0),
        BRIGHT1=dict(nframes=1, nskip=1),
        RAPID=dict(nframes=1, nskip=0),
    )
    return [
        (name, 3, values["nframes"], values["nskip"], 20, 20)
        for name, values in readpatterns.items()
    ]


@pytest.mark.parametrize("readpatt, ngroups, nframes, groupgap, nrows, ncols", _params())
def test_frame_averaging(setup_nrc_cube, readpatt, ngroups, nframes, groupgap, nrows, ncols):
    """Frame averaging and group gaps reproduce a manual average."""
    data, dark = setup_nrc_cube(readpatt, ngroups, nframes, groupgap, nrows, ncols)
    dark.data[:, 10, 10] = np.arange(NGROUPS_DARK)
    avg_dark = average_dark_frames(dark, ngroups, nframes, groupgap)

    assert isinstance(avg_dark, DarkModel)

    total_frames = nframes * ngroups + groupgap * (ngroups - 1)
    starts = np.arange(0, total_frames, nframes + groupgap)
    manual_avg = np.zeros(ngroups, dtype=np.float32)

    for group, start in enumerate(starts):
        with np.errstate(divide="ignore", invalid="ignore"), warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", category=RuntimeWarning, message="Mean of empty slice"
            )
            manual_avg[group] = np.mean(dark.data[start : start + nframes, 10, 10])

    # Check the pipeline averaging equals manual averaging
    assert_allclose(manual_avg, avg_dark.data[:, 10, 10], rtol=1e-5)

    # Check that meta data gets properly updated
    assert avg_dark.meta.exposure.nframes == nframes
    assert avg_dark.meta.exposure.ngroups == ngroups
    assert avg_dark.meta.exposure.groupgap == groupgap


def test_sub_by_frame(make_rampmodel, make_darkmodel):
    """Subtract matching single-frame dark groups directly."""
    ngroups, ysize, xsize = 10, 200, 200
    dm_ramp = make_rampmodel(1, ngroups, ysize, xsize)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(ngroups - 1):
        dm_ramp.data[0, i] = i

    # Create dark reference file model with more frames than science data
    dark = make_darkmodel(15, ysize, xsize)
    for i in range(14):
        dark.data[0, i] = i * 0.1

    outfile, avg_dark = do_correction(dm_ramp, dark)

    assert isinstance(outfile, RampModel)

    # Check output data file is equal to the difference found when
    # subtracting ref file from sci file
    np.testing.assert_array_equal(
        np.squeeze(outfile.data),
        dm_ramp.data[0] - dark.data[0, :ngroups],
        err_msg="dark file should be subtracted from sci file",
    )


def test_nan(make_rampmodel, make_darkmodel):
    """NaN dark reference values are treated as zero."""
    dm_ramp = make_rampmodel(1, 10, 200, 200)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(9):
        dm_ramp.data[0, i] = i
    dark = make_darkmodel(15, 200, 200)

    # Create dark reference file model with more frames than science data
    for i in range(14):
        dark.data[0, i] = i * 0.1

    # Set NaN in dark file
    dark.data[0, 5, 100, 100] = np.nan
    outfile, avg_dark = do_correction(dm_ramp, dark)

    # Check that the NaN dark reference pixel was set to 0 (nothing subtracted)
    assert outfile.data[0, 5, 100, 100] == 5.0


def test_dq_combine(make_rampmodel, make_darkmodel):
    """Reference DQ flags are combined with science PIXELDQ."""
    dm_ramp = make_rampmodel(1, 5, 200, 200)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(1, 4):
        dm_ramp.data[0, i] = i

    # Set DQ flags in science pixel DQ and reference DQ
    dark = make_darkmodel(7, 200, 200)
    jump_det = dqflags.pixel["JUMP_DET"]
    saturated = dqflags.pixel["SATURATED"]
    do_not_use = dqflags.pixel["DO_NOT_USE"]
    dm_ramp.pixeldq[50, 50] = jump_det
    dm_ramp.pixeldq[50, 51] = saturated
    dark.dq[0, 0, 50, 50] = do_not_use
    dark.dq[0, 0, 50, 51] = do_not_use

    outfile, avg_dark = do_correction(dm_ramp, dark)

    # Check DQ flags are correctly added
    assert outfile.pixeldq[50, 50] == np.bitwise_or(jump_det, do_not_use)
    assert outfile.pixeldq[50, 51] == np.bitwise_or(saturated, do_not_use)


def test_2_int(make_rampmodel, make_darkmodel):
    """MIRI dark subtraction uses the matching integration."""
    dm_ramp = make_rampmodel(2, 10, 200, 200)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(9):
        dm_ramp.data[:, i] = i

    # Create dark reference file model
    dark = make_darkmodel(15, 200, 200)
    for i in range(14):
        dark.data[0, i] = i * 0.1
        dark.data[1, i] = i * 0.2

    outfile, avg_dark = do_correction(dm_ramp, dark)

    # Check that the output data file is equal to the difference
    # found when subtracting ref file from sci file
    np.testing.assert_array_equal(outfile.data[0], dm_ramp.data[0] - dark.data[0, :10])
    np.testing.assert_array_equal(outfile.data[1], dm_ramp.data[1] - dark.data[1, :10])


def test_frame_avg(make_rampmodel, make_darkmodel):
    """Averaged dark frames are subtracted group by group."""
    dm_ramp = make_rampmodel(1, 5, 1024, 1032)
    dm_ramp.meta.exposure.nframes = 4
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(4):
        dm_ramp.data[:, i] = i + 1

    # Create dark reference file model
    dark = make_darkmodel(20, 1024, 1032)
    for i in range(19):
        dark.data[0, i] = i * 0.1

    outfile, avg_dark = do_correction(dm_ramp, dark)

    # this will result in average values of 0.15, 0.55, 0.95, and 1.35
    # these values are then subtracted from frame values of 1, 2, 3 and 4
    assert outfile.data[0, 0, 500, 500] == pytest.approx(0.85)
    assert outfile.data[0, 1, 500, 500] == pytest.approx(1.45)
    assert outfile.data[0, 2, 500, 500] == pytest.approx(2.05)
    assert outfile.data[0, 3, 500, 500] == pytest.approx(2.65)


def test_basic_step(make_rampmodel, make_darkmodel):
    """The step returns a distinct, corrected RampModel."""
    dm_ramp = make_rampmodel(1, 10, 200, 200)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(9):
        dm_ramp.data[0, i] = i

    # Create dark reference file model
    dark = make_darkmodel(15, 200, 200)
    for i in range(14):
        dark.data[0, i] = i * 0.1

    output = DarkCurrentStep.call(dm_ramp, override_dark=dark)

    assert isinstance(output, RampModel)
    assert output.meta.cal_step.dark_sub == "COMPLETE"

    # Check that output is not input
    assert output is not dm_ramp
    assert dm_ramp.meta.cal_step.dark_sub is None

    # test that the output data file is equal to the difference
    # found when subtracting ref file from sci file
    np.testing.assert_array_equal(np.squeeze(output.data), dm_ramp.data[0] - dark.data[0, :10])


def test_average_dark_current(make_rampmodel, make_darkmodel):
    """The configured average dark current is propagated to the output."""
    dm_ramp = make_rampmodel(1, 10, 200, 200)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(9):
        dm_ramp.data[0, i] = i

    # Create dark reference file model
    dark = make_darkmodel(15, 200, 200)
    for i in range(14):
        dark.data[0, i] = i * 0.1

    output = DarkCurrentStep.call(dm_ramp, override_dark=dark, average_dark_current=1.234)

    assert output.meta.cal_step.dark_sub == "COMPLETE"
    assert output.average_dark_current[199, 199] == pytest.approx(1.234)


def test_no_dark(make_rampmodel):
    """A missing reference skips the step without changing the input."""
    dm_ramp = make_rampmodel(1, 10, 200, 200)
    assert dm_ramp.meta.cal_step.dark_sub is None

    output = DarkCurrentStep.call(dm_ramp, override_dark="N/A")
    assert output is not dm_ramp
    assert dm_ramp.meta.cal_step.dark_sub is None
    assert output.meta.cal_step.dark_sub == "SKIPPED"


def test_dark_extrapolation(make_rampmodel, make_darkmodel, setup_nrc_cube):
    """
    Extrapolate 4D MIRI and 3D NIRCam dark references in place.

    Check that the dark is extrapolated when it has insufficient
    frames to cover the science input.

    MIRI uses multi-integration 4-D darks, while NIR instruments
    use 3-D single-int darks. Extrapolation code branches depending
    on dark shape, so test both.
    """
    nints, ngroups, nrows, ncols = 2, 20, 1024, 1032
    dm_ramp = make_rampmodel(nints, ngroups, nrows, ncols)
    dm_ramp.meta.exposure.nframes = 1
    dm_ramp.meta.exposure.groupgap = 0

    # Create input data for step
    for i in range(ngroups):
        dm_ramp.data[:, i] = i + 1

    # Create dark reference file model
    dark = make_darkmodel(10, nrows, ncols)
    for i in range(10):
        dark.data[0, i] = i * 0.1
        dark.data[1, i] = i * 0.3

    # apply correction (using _data so inputs are modified to be checked below)
    outfile, avg_dark = do_correction(dm_ramp, dark)

    assert_allclose(outfile.data[0, :, 500, 500], np.linspace(1.0, 18.1, ngroups), rtol=1e-5)
    assert_allclose(dark.data[0, :, 500, 500], np.linspace(0.0, 1.9, ngroups), rtol=1e-5)
    assert_allclose(outfile.data[1, :, 500, 500], np.linspace(1.0, 14.3, ngroups), rtol=1e-5)
    assert_allclose(dark.data[1, :, 500, 500], np.linspace(0.0, 5.7, ngroups), rtol=1e-5)

    # Add ramp values to dark model data array
    nrc_ngroups = 40
    data, dark = setup_nrc_cube("rp", nrc_ngroups, nframes=1, groupgap=0, nrows=2048, ncols=2048)
    dark.data[:, 10, 10] = np.arange(NGROUPS_DARK) * 0.2
    data.data[:, :, 10, 10] = np.arange(1, nrc_ngroups + 1)

    outfile, avg_dark = do_correction(data, dark)

    assert_allclose(outfile.data[0, :, 10, 10], np.linspace(1, 32.2, nrc_ngroups), rtol=1e-5)
    assert_allclose(dark.data[:, 10, 10], np.linspace(0, 7.8, nrc_ngroups), rtol=1e-5)


@pytest.fixture(scope="function")
def make_rampmodel():
    """Make a MIRI RampModel."""

    def _ramp(nints, ngroups, ysize, xsize):
        dm_ramp = RampModel(data=np.full((nints, ngroups, ysize, xsize), 1.0))
        dm_ramp.meta.instrument.name = "MIRI"
        dm_ramp.meta.observation.date = "2018-01-01"
        dm_ramp.meta.observation.time = "00:00:00"
        dm_ramp.meta.subarray.xstart = 1
        dm_ramp.meta.subarray.xsize = xsize
        dm_ramp.meta.subarray.ystart = 1
        dm_ramp.meta.subarray.ysize = ysize
        dm_ramp.meta.description = "Fake data."
        return dm_ramp

    return _ramp


@pytest.fixture(scope="function")
def make_darkmodel():
    """Make a MIRI DarkMIRIModel."""

    def _dark(ngroups, ysize, xsize):
        dark = DarkMIRIModel(data=np.full((2, ngroups, ysize, xsize), 1.0))
        dark.meta.instrument.name = "MIRI"
        dark.meta.date = "2018-01-01"
        dark.meta.time = "00:00:00"
        dark.meta.subarray.xstart = 1
        dark.meta.subarray.xsize = xsize
        dark.meta.subarray.ystart = 1
        dark.meta.subarray.ysize = ysize
        dark.meta.exposure.nframes = 1
        dark.meta.exposure.ngroups = ngroups
        dark.meta.exposure.groupgap = 0
        dark.meta.description = "Fake data."
        dark.meta.reftype = "DarkModel"
        dark.meta.author = "Alicia"
        dark.meta.pedigree = "Dummy"
        dark.meta.useafter = "2015-10-01T00:00:00"
        return dark

    return _dark
