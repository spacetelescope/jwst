import numpy as np
import pytest
from crds import getreferences

from jwst import datamodels
from jwst.guider_cds.guider_cds import guider_cds
from jwst.guider_cds.guider_cds_step import GuiderCdsStep
from jwst.guider_cds.tests.helpers import make_guider_image


@pytest.fixture
def make_guider_image_and_refs():
    """Generate science image and fetch references."""
    image = make_guider_image()
    refs = getreferences(image, reftypes=["gain", "readnoise"])
    gain_model = datamodels.GainModel(refs["gain"])
    readnoise_model = datamodels.ReadnoiseModel(refs["gain"])

    return image, gain_model, readnoise_model


def test_guider_cds_fineguide_mode(make_guider_image_and_refs):
    """Test the fine guiding mode."""

    model, gain_model, readnoise_model = make_guider_image_and_refs

    truth = np.zeros(model.data.shape)

    result = guider_cds(model, gain_model, readnoise_model)

    n_int = model.data.shape[0]
    imshape = (model.data.shape[2], model.data.shape[3])

    slope_int_cube = np.zeros((n_int,) + imshape, dtype=np.float32)

    for num_int in range(0, n_int):
        data_sect = model.data[num_int, :, :, :]
        first_4 = data_sect[:4, :, :].mean(axis=0)
        last_4 = data_sect[-4:, :, :].mean(axis=0)
        slope_int_cube[num_int, :, :] = last_4 - first_4

        truth = slope_int_cube / model.meta.exposure.group_time

    assert np.allclose(result.data, truth)


@pytest.mark.parametrize("exptype", ["FGS_ACQ1", "FGS_ACQ2", "FGS_TRACK"])
def test_guider_cds_acq_track_modes(exptype, make_guider_image_and_refs):
    """Test acq and track exptypes."""

    model, gain_model, readnoise_model = make_guider_image_and_refs
    model.meta.exposure.type = exptype

    truth = np.zeros(model.data.shape)

    result = guider_cds(model, gain_model, readnoise_model)

    n_int = model.data.shape[0]
    imshape = (model.data.shape[2], model.data.shape[3])
    slope_int_cube = np.zeros((n_int,) + imshape, dtype=np.float32)

    for num_int in range(0, n_int):
        data_sect = model.data[num_int, :, :, :]
        grp_last = data_sect[1, :, :]
        grp_first = data_sect[0, :, :]
        slope_int_cube[num_int, :, :] = grp_last - grp_first

        truth = slope_int_cube / model.meta.exposure.group_time

    assert np.allclose(result.data, truth)


@pytest.mark.parametrize("exptype", ["FGS_ID-IMAGE", "FGS_ID-STACK"])
def test_guider_cds_id_modes(exptype, make_guider_image_and_refs):
    """Test fgs id exptypes."""

    model, gain_model, readnoise_model = make_guider_image_and_refs
    model.meta.exposure.type = exptype

    result = guider_cds(model, gain_model, readnoise_model)

    n_int = model.data.shape[0]
    imshape = (model.data.shape[2], model.data.shape[3])

    truth = np.zeros((1,) + imshape)

    for num_int in range(0, n_int):
        data_sect = model.data[num_int, :, :, :]
        grp_last = data_sect[1, :, :]
        grp_first = data_sect[0, :, :]

        if num_int == 0:
            diff_int0 = grp_last - grp_first
        if num_int == 1:
            diff_int1 = grp_last - grp_first

    truth[0, :, :] = np.minimum(diff_int1, diff_int0) / model.meta.exposure.group_time

    assert np.allclose(result.data[0, :, :], truth[0, :, :])


def test_unit_assignment(make_guider_image_and_refs):
    """Test that correct units are returned."""

    model, gain_model, readnoise_model = make_guider_image_and_refs

    result = guider_cds(model, gain_model, readnoise_model)

    assert result.meta.bunit_data == "DN/s"


def test_table_extensions(make_guider_image_and_refs):
    """Test that tables are assigned to result of pipeline."""

    model, gain_model, readnoise_model = make_guider_image_and_refs

    table_names = (
        "planned_star_table",
        "flight_star_table",
        "pointing_table",
        "centroid_table",
        "track_sub_table",
    )
    for table_name in table_names:
        table = np.zeros(2, dtype=model.get_dtype(table_name))
        for index, name in enumerate(table.dtype.names):
            table[name] = [b"A", b"B"] if table.dtype[name].kind == "S" else [index + 1, index + 2]
        setattr(model, table_name, table)

    result = guider_cds(model, gain_model, readnoise_model)

    for table_name in table_names:
        assert table_name in result
        input_table = getattr(model, table_name)
        output_table = getattr(result, table_name)
        assert output_table.colnames == input_table.colnames
        for name in input_table.colnames:
            np.testing.assert_array_equal(output_table[name], input_table[name])


def test_err_nonzero(make_guider_image_and_refs):
    """Make sure that the ERR array in output are not all zero."""

    model, gain_model, readnoise_model = make_guider_image_and_refs

    result = guider_cds(model, gain_model, readnoise_model)

    assert result.err.max() > 0


def test_step_call_succeeds(make_guider_image_and_refs):
    model, gain_model, readnoise_model = make_guider_image_and_refs

    result = GuiderCdsStep.call(model, override_gain=gain_model, override_readnoise=readnoise_model)
    assert result.meta.cal_step.guider_cds == "COMPLETE"

    # Input is not modified
    assert result is not model
    assert model.meta.cal_step.guider_cds is None


def test_step_call_no_gain(caplog, make_guider_image_and_refs):
    model, _, _ = make_guider_image_and_refs

    result = GuiderCdsStep.call(model, override_gain="N/A")
    assert result.meta.cal_step.guider_cds == "SKIPPED"
    assert "No GAIN reference file found" in caplog.text

    # Input is not modified
    assert result is not model
    assert model.meta.cal_step.guider_cds is None


def test_step_call_no_readnoise(caplog, make_guider_image_and_refs):
    model, _, _ = make_guider_image_and_refs

    result = GuiderCdsStep.call(model, override_readnoise="N/A")
    assert result.meta.cal_step.guider_cds == "SKIPPED"
    assert "No READNOISE reference file found" in caplog.text

    # Input is not modified
    assert result is not model
    assert model.meta.cal_step.guider_cds is None
