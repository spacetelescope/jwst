"""Unit tests for imprint correction."""

import json

import numpy as np
from stdatamodels.jwst.datamodels import ImageModel

from jwst.imprint import ImprintStep


def make_imagemodel(ysize, xsize, value=None):
    """Make an image model for testing."""
    im = ImageModel()
    if value is None:
        rng = np.random.default_rng(seed=42)
        im.data = rng.random((ysize, xsize))
    else:
        im.data = np.full((ysize, xsize), value)
    im.dq = im.get_default("dq")
    return im


def asn_json_for_one():
    """Return fake ASN data for one imprint."""
    sci_filename = "jw01802011001_tstsci_rate.fits"
    imp_filename = "jw01802011001_tstimp_rate.fits"
    asn_json = {
        "asn_type": "spec2",
        "asn_rule": "candidate_Asn_Lv2Spec",
        "program": "01802",
        "asn_id": "o011",
        "asn_pool": "jw01802_20230909t141412_pool.csv",
        "target": "7",
        "products": [
            {
                "name": "jw01802011001_02101_00002_nrs1",
                "members": [
                    {"expname": sci_filename, "exptype": "science", "exposerr": "null"},
                    {"expname": "ignore_me.fits", "exptype": "science", "exposerr": "null"},
                    {"expname": imp_filename, "exptype": "imprint", "exposerr": "null"},
                ],
            },
            {"name": "ignore_this_product", "members": []},
        ],
    }
    return asn_json, sci_filename, imp_filename


def test_step_from_asn(tmp_cwd):
    """Test that the results are all zeros when subtracting an image from itself."""
    asn_json, sci_filename, imp_filename = asn_json_for_one()
    asn_filename = "jw01802-o011_spec2_00046_asn.json"
    with open(asn_filename, "w") as f:
        json.dump(asn_json, f)

    im = make_imagemodel(10, 10)
    im.save(sci_filename)
    im.save(imp_filename)

    result = ImprintStep.call(asn_filename)

    assert result.meta.cal_step.imprint_subtract == "COMPLETE"
    assert result.data.sum() == 0

    # Input is not modified
    assert result is not im
    assert im.meta.cal_step.imprint_subtract is None

    im.close()


def test_step_from_model():
    """Test that the results are all zeros when subtracting an image from itself."""
    im = make_imagemodel(10, 10)
    imprint = [im]
    result = ImprintStep.call(im, imprint)

    assert result.meta.cal_step.imprint_subtract == "COMPLETE"
    assert result.data.sum() == 0

    # Input is not modified
    assert result is not im
    assert im.meta.cal_step.imprint_subtract is None


def test_step_single_imprint():
    # Make science and imprint with mismatched background flags
    science = make_imagemodel(10, 10)
    science.meta.observation.bkgdtarg = False
    imprint = make_imagemodel(10, 10)
    imprint.meta.observation.bkgdtarg = True

    result = ImprintStep.call(science, [imprint])

    # for a single imprint, it's used anyway
    assert result.meta.cal_step.imprint_subtract == "COMPLETE"
    assert result.data.sum() == 0


def test_step_match_dither():
    # Make imprints with a range of dither positions
    science = make_imagemodel(10, 10, value=3.0)
    science.meta.dither.position_number = 2

    imprints = []
    for i in range(4):
        imprint = make_imagemodel(10, 10, value=i)
        imprint.meta.dither.position_number = i + 1
        imprints.append(imprint)

    result = ImprintStep.call(science, imprints)

    # The matching imprint is used (i=1, value=1.0)
    assert result.meta.cal_step.imprint_subtract == "COMPLETE"
    assert np.all(result.data == 2.0)


def test_step_match_background():
    # Make science and imprint with mismatched background flags
    science = make_imagemodel(10, 10, value=3.0)
    science.meta.observation.bkgdtarg = False
    imprint_bg = make_imagemodel(10, 10, value=2.0)
    imprint_bg.meta.observation.bkgdtarg = True
    imprint_sci = make_imagemodel(10, 10, value=1.0)
    imprint_sci.meta.observation.bkgdtarg = False

    result = ImprintStep.call(science, [imprint_bg, imprint_sci])

    # The matching imprint is used
    assert result.meta.cal_step.imprint_subtract == "COMPLETE"
    assert np.all(result.data == 2.0)


def test_step_match_background_mismatched_dither(tmp_cwd, caplog):
    # Make science and imprint with mismatched background flags
    # and dither positions
    science = make_imagemodel(10, 10, value=3.0)
    science.meta.observation.bkgdtarg = False
    science.meta.dither.position_number = 2
    imprint_bg = make_imagemodel(10, 10, value=2.0)
    imprint_bg.meta.observation.bkgdtarg = True
    imprint_bg.meta.dither.position_number = 1
    imprint_sci = make_imagemodel(10, 10, value=1.0)
    imprint_sci.meta.observation.bkgdtarg = False
    imprint_sci.meta.dither.position_number = 1

    imprint_bg.save("imprint_bg.fits")
    imprint_sci.save("imprint_sci.fits")

    step = ImprintStep()
    result = step.process(science, input_imprint_list="imprint_bg.fits,imprint_sci.fits")

    # The matching imprint is used
    assert result.meta.cal_step.imprint_subtract == "COMPLETE"
    assert np.all(result.data == 2.0)

    # Also test other accepted imprint list input types

    step2 = ImprintStep()
    result2 = step2.process(science, input_imprint_list="imprint_sci.fits")
    assert result2.meta.cal_step.imprint_subtract == "COMPLETE"
    assert np.all(result2.data == 2.0)

    step3 = ImprintStep()
    step3.imprint_list = [imprint_bg, imprint_sci]
    result3 = step3.process(science)
    assert result3.meta.cal_step.imprint_subtract == "COMPLETE"
    assert np.all(result3.data == 2.0)

    caplog.clear()
    step4 = ImprintStep()
    step4.imprint_list = []
    result4 = step4.process(science)
    assert result4.meta.cal_step.imprint_subtract == "SKIPPED"
    assert "No imprint list provided" in caplog.text

    step5 = ImprintStep()
    result5 = step5.process(science, input_imprint_list="imprint_sci.fits,")
    assert result5.meta.cal_step.imprint_subtract == "COMPLETE"
    assert np.all(result5.data == 2.0)

    caplog.clear()
    step6 = ImprintStep()
    result6 = step6.process(science, input_imprint_list=",")
    assert result6.meta.cal_step.imprint_subtract == "SKIPPED"
    assert "No imprint list provided" in caplog.text

    caplog.clear()
    step7 = ImprintStep()
    result7 = step7.process(science, input_imprint_list="")
    assert result7.meta.cal_step.imprint_subtract == "SKIPPED"
    assert "No imprint list provided" in caplog.text

    imprint_bg.close()
    imprint_sci.close()


def test_step_no_match():
    science = make_imagemodel(10, 10, value=3.0)
    science.meta.dither.position_number = 5

    # Make imprints with a range of dither positions,
    # none of which match the science
    imprints = []
    for i in range(4):
        imprint = make_imagemodel(10, 10, value=i)
        imprint.meta.dither.position_number = i + 1
        imprints.append(imprint)

    result = ImprintStep.call(science, imprints)

    # No match is found
    assert result.meta.cal_step.imprint_subtract == "SKIPPED"
    assert np.all(result.data == 3.0)

    # Input is not modified
    assert result is not science
    assert science.meta.cal_step.imprint_subtract is None
