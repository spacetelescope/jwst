import pytest

from jwst.regtest.st_fitsdiff import STFITSDiff as FITSDiff
from jwst.stpipe import Step

# Mark all tests in this module
pytestmark = [pytest.mark.bigdata]


@pytest.fixture(scope="module")
def run_sw_det1pipeline(rtdata_module, resource_tracker):
    """Run calwebb_detector1 on NIRCam imaging long data"""
    rtdata = rtdata_module
    rtdata.get_data("nircam/dhs/jw04453010001_02106_00001_nrca1_genheader_uncal.fits")

    # Run detector1 pipeline only on one of the _uncal files
    args = [
        "calwebb_detector1",
        rtdata.input,
        "--steps.dq_init.save_results=True",
        "--steps.saturation.save_results=True",
        "--steps.superbias.save_results=True",
        "--steps.refpix.save_results=True",
        "--steps.linearity.save_results=True",
        "--steps.dark_current.save_results=True",
        "--steps.jump.save_results=True",
        "--steps.jump.rejection_threshold=50.0",
    ]
    with resource_tracker.track():
        Step.from_cmdline(args)


def test_log_tracked_resources_swdet1(log_tracked_resources, run_sw_det1pipeline):
    log_tracked_resources()


@pytest.fixture(scope="module")
def run_lw_det1pipeline(rtdata_module, resource_tracker):
    """Run calwebb_detector1 on NIRCam DHS long-wave data"""
    rtdata = rtdata_module
    rtdata.get_data("nircam/dhs/jw04453010001_02106_00001_nrcalong_genheader_uncal.fits")

    # Run detector1 pipeline only on one of the _uncal files
    args = [
        "calwebb_detector1",
        rtdata.input,
        "--steps.dq_init.save_results=True",
        "--steps.saturation.save_results=True",
        "--steps.superbias.save_results=True",
        "--steps.refpix.save_results=True",
        "--steps.linearity.save_results=True",
        "--steps.dark_current.save_results=True",
        "--steps.jump.save_results=True",
        "--steps.jump.rejection_threshold=50.0",
    ]
    with resource_tracker.track():
        Step.from_cmdline(args)


def test_log_tracked_resources_lwdet1(log_tracked_resources, run_lw_det1pipeline):
    log_tracked_resources()


@pytest.fixture(scope="module")
def run_sw_spec2pipeline(run_sw_det1pipeline, rtdata_module, resource_tracker):
    """Run calwebb_spec2 on NIRCam DHS short-wave data"""
    rtdata = rtdata_module
    rtdata.input = "jw04453010001_02106_00001_nrca1_genheader_rateints.fits"

    # Run spec2 pipeline on rateints file
    args = [
        "calwebb_spec2",
        rtdata.input,
        "--steps.assign_wcs.save_results=True",
        "--steps.extract_2d.save_results=True",
        "--steps.srctype.save_results=True",
        "--steps.extract_1d.save_results=True",
    ]
    with resource_tracker.track():
        Step.from_cmdline(args)


def test_log_tracked_resources_sw_spec2(log_tracked_resources, run_sw_spec2pipeline):
    log_tracked_resources()


@pytest.fixture(scope="module")
def run_sw_stripe1_spec2pipeline(rtdata_module, resource_tracker):
    """Run calwebb_spec2 on NIRCam DHS short-wave data using a STRIPE1 subarray"""
    rtdata = rtdata_module
    rtdata.get_data("nircam/dhs/jw04453029001_02102_00001-seg001_nrca2_rateints.fits")

    # Run spec2 pipeline on rateints file
    args = [
        "calwebb_spec2",
        rtdata.input,
        "--steps.assign_wcs.save_results=True",
        "--steps.extract_2d.save_results=True",
        "--steps.extract_1d.save_results=True",
    ]
    with resource_tracker.track():
        Step.from_cmdline(args)


def test_log_tracked_resources_sw_stripe1_spec2(log_tracked_resources, run_sw_spec2pipeline):
    log_tracked_resources()


@pytest.fixture(scope="module")
def run_lw_spec2pipeline(run_lw_det1pipeline, rtdata_module, resource_tracker):
    """Run calwebb_detector1 on NIRCam imaging long data"""
    rtdata = rtdata_module
    rtdata.input = "jw04453010001_02106_00001_nrcalong_genheader_rateints.fits"

    # Run spec2 pipeline on rateints file
    args = [
        "calwebb_spec2",
        rtdata.input,
        "--steps.assign_wcs.save_results=True",
        "--steps.extract_2d.save_results=True",
        "--steps.srctype.save_results=True",
        "--steps.extract_1d.save_results=True",
    ]
    with resource_tracker.track():
        Step.from_cmdline(args)


def test_log_tracked_resources_lw_spec2(log_tracked_resources, run_lw_spec2pipeline):
    log_tracked_resources()


@pytest.fixture(scope="module")
def run_sw_stripe1_spec2_new_subarray(rtdata_module, resource_tracker):
    """Run calwebb_spec2 on NIRCam DHS short-wave data using a STRIPE1 subarray"""
    rtdata = rtdata_module
    regions_file = "jwst_nircam_regions_0019.asdf"
    specwcs_file = "jwst_nircam_specwcs_0264.asdf"
    rtdata.get_data(f"nircam/dhs/{regions_file}")
    rtdata.get_data(f"nircam/dhs/{specwcs_file}")
    rtdata.get_data("nircam/dhs/jw04453029001_02102_00001-seg001_nrca2_newsub_rateints.fits")

    # Run spec2 pipeline on rateints file
    args = [
        "calwebb_spec2",
        rtdata.input,
        "--steps.assign_wcs.save_results=True",
        "--steps.extract_2d.save_results=True",
        "--steps.extract_1d.save_results=True",
        f"--steps.assign_wcs.override_regions={regions_file}",
        f"--steps.assign_wcs.override_specwcs={specwcs_file}",
    ]
    Step.from_cmdline(args)


@pytest.mark.parametrize(
    "suffix",
    [
        "dq_init",
        "saturation",
        "superbias",
        "refpix",
        "linearity",
        "dark_current",
        "jump",
        "rate",
        "rateints",
    ],
)
def test_nircam_dhs_sw_det1(run_sw_det1pipeline, rtdata_module, fitsdiff_default_kwargs, suffix):
    """Regression test of detector1 pipeline performed on NIRCam DHS mock data."""
    rtdata = rtdata_module
    rtdata.input = "jw04453010001_02106_00001_nrca1_genheader_uncal.fits"
    output = "jw04453010001_02106_00001_nrca1_genheader_" + suffix + ".fits"
    rtdata.output = output
    rtdata.get_truth(f"truth/test_nircam_dhs/{output}")

    diff = FITSDiff(rtdata.output, rtdata.truth, **fitsdiff_default_kwargs)
    assert diff.identical, diff.report()


@pytest.mark.parametrize(
    "suffix",
    [
        "dq_init",
        "saturation",
        "superbias",
        "refpix",
        "linearity",
        "dark_current",
        "jump",
        "rate",
        "rateints",
    ],
)
def test_nircam_dhs_lw_det1(run_lw_det1pipeline, rtdata_module, fitsdiff_default_kwargs, suffix):
    """Regression test of detector1 pipeline performed on NIRCam DHS mock data."""
    rtdata = rtdata_module
    rtdata.input = "jw04453010001_02106_00001_nrcalong_genheader_uncal.fits"
    output = "jw04453010001_02106_00001_nrcalong_genheader_" + suffix + ".fits"
    rtdata.output = output
    rtdata.get_truth(f"truth/test_nircam_dhs/{output}")

    diff = FITSDiff(rtdata.output, rtdata.truth, **fitsdiff_default_kwargs)
    assert diff.identical, diff.report()


@pytest.mark.parametrize(
    "suffix",
    [
        "assign_wcs",
        "extract_2d",
        "srctype",
        "calints",
        "x1dints",
    ],
)
def test_nircam_dhs_sw_spec2(run_sw_spec2pipeline, rtdata_module, fitsdiff_default_kwargs, suffix):
    """Regression test of detector1 pipeline performed on NIRCam DHS mock data."""
    rtdata = rtdata_module
    rtdata.input = "jw04453010001_02106_00001_nrca1_genheader_rateints.fits"
    output = "jw04453010001_02106_00001_nrca1_genheader_" + suffix + ".fits"
    rtdata.output = output
    rtdata.get_truth(f"truth/test_nircam_dhs/{output}")

    diff = FITSDiff(rtdata.output, rtdata.truth, **fitsdiff_default_kwargs)
    assert diff.identical, diff.report()


@pytest.mark.parametrize(
    "suffix",
    [
        "assign_wcs",
        "extract_2d",
        "calints",
        "x1dints",
    ],
)
def test_nircam_dhs_sw_stripe1_spec2(
    run_sw_stripe1_spec2pipeline, rtdata_module, fitsdiff_default_kwargs, suffix
):
    """Regression test of detector1 pipeline performed on NIRCam DHS mock data."""
    rtdata = rtdata_module
    rtdata.input = "jw04453029001_02102_00001-seg001_nrca2_rateints.fits"
    output = "jw04453029001_02102_00001-seg001_nrca2_" + suffix + ".fits"
    rtdata.output = output
    rtdata.get_truth(f"truth/test_nircam_dhs/{output}")

    diff = FITSDiff(rtdata.output, rtdata.truth, **fitsdiff_default_kwargs)
    assert diff.identical, diff.report()


@pytest.mark.parametrize(
    "suffix",
    [
        "assign_wcs",
        "extract_2d",
        "srctype",
        "calints",
        "x1dints",
    ],
)
def test_nircam_dhs_lw_spec2(run_lw_spec2pipeline, rtdata_module, fitsdiff_default_kwargs, suffix):
    """Regression test of detector1 pipeline performed on NIRCam DHS mock data."""
    rtdata = rtdata_module
    rtdata.input = "jw04453010001_02106_00001_nrcalong_genheader_rateints.fits"
    output = "jw04453010001_02106_00001_nrcalong_genheader_" + suffix + ".fits"
    rtdata.output = output
    rtdata.get_truth(f"truth/test_nircam_dhs/{output}")

    diff = FITSDiff(rtdata.output, rtdata.truth, **fitsdiff_default_kwargs)
    assert diff.identical, diff.report()


@pytest.mark.parametrize(
    "suffix",
    [
        "assign_wcs",
        "extract_2d",
        "calints",
        "x1dints",
    ],
)
def test_nircam_dhs_sw_stripe1_spec2_newsub(
    run_sw_stripe1_spec2_new_subarray, rtdata_module, fitsdiff_default_kwargs, suffix
):
    """Regression test of detector1 pipeline performed on NIRCam DHS mock data."""
    rtdata = rtdata_module
    rtdata.input = "jw04453029001_02102_00001-seg001_nrca2_newsub_rateints.fits"
    output = "jw04453029001_02102_00001-seg001_nrca2_newsub_" + suffix + ".fits"
    rtdata.output = output
    rtdata.get_truth(f"truth/test_nircam_dhs/{output}")

    fitsdiff_default_kwargs["ignore_keywords"].append("R_REGION")
    fitsdiff_default_kwargs["ignore_keywords"].append("R_SPCWCS")
    diff = FITSDiff(rtdata.output, rtdata.truth, **fitsdiff_default_kwargs)
    assert diff.identical, diff.report()
