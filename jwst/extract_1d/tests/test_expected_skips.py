import numpy as np
import stdatamodels.jwst.datamodels as dm

from jwst.combine_1d import Combine1dStep
from jwst.extract_1d import Extract1dStep
from jwst.photom import PhotomStep
from jwst.tests import spec_cal_mock_wcs_helpers as helpers


def test_expected_skip_niriss_soss_full():
    with helpers.niriss_soss_full_mock_wcs() as model:
        result = Extract1dStep().process(model)
        result2 = PhotomStep().process(result)
        result3 = Combine1dStep().process(result)
        assert result2.meta.cal_step.photom == "SKIPPED"
        assert result2.meta.cal_step.extract_1d == "SKIPPED"
        assert result3.meta.cal_step.combine_1d == "SKIPPED"
        assert np.all(result2.data == model.data)

        # make sure input is not modified
        assert result is not model
        assert result2 is not model
        assert result3 is not model
        assert model.meta.cal_step.extract_1d is None
        assert model.meta.cal_step.photom is None
        assert model.meta.cal_step.combine_1d is None


def test_expected_skip_niriss_soss_f277w():
    with helpers.niriss_soss_f277w_mock_wcs() as model:
        result = Extract1dStep().process(model)
        result2 = PhotomStep().process(result)
        result3 = Combine1dStep().process(result)
        assert result2.meta.cal_step.photom == "SKIPPED"
        assert result2.meta.cal_step.extract_1d == "SKIPPED"
        assert result3.meta.cal_step.combine_1d == "SKIPPED"
        assert np.all(result2.data == model.data)

        # make sure input is not modified
        assert result is not model
        assert result2 is not model
        assert result3 is not model
        assert model.meta.cal_step.extract_1d is None
        assert model.meta.cal_step.photom is None
        assert model.meta.cal_step.combine_1d is None


def test_expected_skip_unexpected_model():
    model = dm.MultiExposureModel()
    result = Extract1dStep().process(model)
    assert result.meta.cal_step.extract_1d == "SKIPPED"

    # make sure input is not modified
    assert result is not model
    assert model.meta.cal_step.extract_1d is None

    model.close()
    result.close()
