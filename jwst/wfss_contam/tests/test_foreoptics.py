import numpy as np

from jwst.wfss_contam.foreoptics import pre_reject_outside_pom


def test_pre_reject_outside_pom(foreoptics_ref_model, source_catalog, grism_wcs):

    sky_to_direct = grism_wcs.get_transform("world", "detector")
    good_mask = pre_reject_outside_pom(source_catalog, foreoptics_ref_model, sky_to_direct)
    assert np.sum(good_mask) == 38
