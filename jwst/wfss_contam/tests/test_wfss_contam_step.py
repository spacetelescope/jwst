from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
import stdatamodels.jwst.datamodels as dm

from jwst.tests.helpers import _help_pytest_warns
from jwst.wfss_contam.wfss_contam_step import WfssContamStep


@pytest.fixture(scope="module")
def multicutoutmodel(
    tmp_path_factory, direct_image_with_gradient, segmentation_map, source_catalog, grism_wcs
):
    model = dm.MultiSlitModel()
    # add metadata
    model.meta.instrument.name = "NIRISS"
    model.meta.instrument.detector = "NIS"
    model.meta.instrument.filter = "GR150C"
    model.meta.instrument.pupil = "F200W"
    model.meta.observation.date = "2023-05-30"
    model.meta.observation.time = "12:00:00"

    model.meta.exposure.type = "NIS_WFSS"
    model.meta.subarray.xsize = 2048
    model.meta.subarray.ysize = 2048

    # save direct image and segmentation map to file, then point model to those
    tmp_path = tmp_path_factory.mktemp("data")
    dim = str(tmp_path / "direct_image.fits")
    direct_image_with_gradient.save(dim)
    seg = str(tmp_path / "segmentation_map.fits")
    segmentation_map.save(seg)
    srccat = str(tmp_path / "source_catalog.ecsv")
    source_catalog.write(srccat, format="ascii.ecsv")
    model.meta.direct_image = dim
    model.meta.segmentation_map = seg
    model.meta.source_catalog = srccat

    # add a cutout model with the grism WCS
    for i in range(len(source_catalog)):
        this_source = source_catalog[i]
        cutout = dm.SlitModel()
        cutout.meta.wcs = grism_wcs
        cutout.meta.wcsinfo.spectral_order = 1
        cutout.source_id = this_source["label"]
        cutout.xstart = int(this_source["xcentroid"] - 10)
        cutout.ystart = int(this_source["ycentroid"] - 10)
        cutout.data = np.ones((20, 20))
        cutout.xsize = cutout.data.shape[1]
        cutout.ysize = cutout.data.shape[0]
        model.slits.append(cutout)

    return model


def test_wfss_contam_step(tmp_cwd, multicutoutmodel):
    """
    Smoke test that the step runs with some user-defined options enabled.

    Right now none of the cutouts overlap with the simulated cutouts because of the
    incompatibility between a WCS taken from a random real image and the mock data.
    This could be fixed in the future by mocking the WCS object.
    """
    result = WfssContamStep.call(
        multicutoutmodel,
        output_file="multicutout_model",
        save_results=True,
        save_simulated_image=True,
        magnitude_limit=25,
        orders=[1],
    )
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "COMPLETE"
    for i, slit in enumerate(multicutoutmodel.slits):
        result_slit = result.slits[i]
        assert result_slit.contamcorr_data is not None
        assert slit.contamcorr_data is None
        np.testing.assert_allclose(result_slit.data, slit.data)
        np.testing.assert_allclose(
            result_slit.contam + result_slit.contamcorr_data, slit.data, rtol=1e-6
        )
    assert Path("multicutout_model_simul.fits").exists()
    result.close()


def test_wfss_contam_step_defaults(tmp_cwd, multicutoutmodel):
    """
    Smoke test that the step runs with all default options.
    Also check that input is not modified by the step.
    """
    input_copy = multicutoutmodel.copy()

    result = WfssContamStep.call(multicutoutmodel)
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "COMPLETE"

    # Input is not modified
    assert result is not multicutoutmodel

    # Original data is preserved, and corrected data is attached separately.
    assert multicutoutmodel.meta.cal_step.wfss_contam is None
    assert all(slit.contamcorr_data is not None for slit in result.slits)
    assert all(slit.contamcorr_data is None for slit in multicutoutmodel.slits)
    i_modified = [
        i
        for i in range(len(multicutoutmodel.slits))
        if (not np.allclose(multicutoutmodel.slits[i].data, input_copy.slits[i].data))
    ]
    if len(i_modified) > 0:
        raise AssertionError(f"Cutouts modified: {i_modified}")
    result.close()


def test_wfss_contam_skip_maglimit(tmp_cwd, multicutoutmodel):
    """
    Test that the step is skipped if no sources meet the magnitude limit.
    """
    result = WfssContamStep.call(
        multicutoutmodel,
        save_simulated_image=True,
        magnitude_limit=0,  # very bright, so no sources will meet this
        orders=[1],
    )
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "SKIPPED"
    result.close()


def test_wfss_contam_skip_bad_order(tmp_cwd, multicutoutmodel):
    """
    Test that the step is skipped if no valid spectral orders are found.
    """
    result = WfssContamStep.call(
        multicutoutmodel,
        save_simulated_image=True,
        magnitude_limit=25,
        orders=[99],
    )
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "SKIPPED"
    result.close()


def test_wfss_contam_step_cube_direct_image(
    tmp_cwd, multicutoutmodel, direct_image_cube_with_gradient
):
    """
    Smoke test that the step completes when the direct image is a WFSSCubeModel.

    Reuses the multicutoutmodel fixture (cutouts, WCS, segmentation map, source catalog)
    but just swaps in the cube as the direct image.
    """
    direct_image_cube_with_gradient.save("direct_image_cube.fits")
    model = deepcopy(multicutoutmodel)
    model.meta.direct_image = str(Path("direct_image_cube.fits").resolve())
    result = WfssContamStep.call(model, magnitude_limit=25, orders=[1])
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "COMPLETE"
    result.close()


def test_wfss_contam_step_with_foreoptics(tmp_cwd, multicutoutmodel, foreoptics_ref_model):
    """Smoke test that the step reads a foreoptics reference file."""
    foreoptics_path = str(Path("foreoptics.fits").resolve())
    foreoptics_ref_model.save(foreoptics_path)

    with WfssContamStep.call(
        multicutoutmodel, magnitude_limit=25, orders=[1], override_fore=foreoptics_path
    ) as result:
        assert isinstance(result, dm.MultiSlitModel)
        assert result.meta.cal_step.wfss_contam == "COMPLETE"
        assert result.meta.ref_file.fore.name == foreoptics_path


def test_wfss_contam_step_with_polyfit(tmp_cwd, multicutoutmodel):
    """Smoke test that the step completes when polyfit_degree and n_iterations are set."""
    result = WfssContamStep.call(multicutoutmodel, orders=[1], polyfit_degree=2, n_iterations=2)
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "COMPLETE"
    result.close()


def test_wfss_contam_step_with_trace_pdt(tmp_cwd, multicutoutmodel):
    """Smoke test that the step completes when pdt is requested."""
    result = WfssContamStep.call(multicutoutmodel, magnitude_limit=25, orders=[1], pdt_spacing=100)
    assert isinstance(result, dm.MultiSlitModel)
    assert result.meta.cal_step.wfss_contam == "COMPLETE"
    result.close()


@pytest.mark.parametrize("save_contam_images", [True, False])
def test_deprecated_save_contam_images(tmp_cwd, multicutoutmodel, save_contam_images):
    with (
        _help_pytest_warns(),
        pytest.warns(DeprecationWarning, match="The 'save_contam_images' parameter is deprecated"),
    ):
        WfssContamStep.call(
            multicutoutmodel, save_contam_images=save_contam_images, magnitude_limit=0
        )
