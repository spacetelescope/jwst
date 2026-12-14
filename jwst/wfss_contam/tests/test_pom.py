from jwst.wfss_contam.pom import pre_reject_outside_pom


def test_pre_reject_outside_pom(foreoptics_ref_model, source_catalog, grism_wcs):

    # TODO: this is trivial right now because all sources in the catalog are within the POM
    sky_to_direct = grism_wcs.get_transform("world", "detector")
    good_mask = pre_reject_outside_pom(source_catalog, foreoptics_ref_model, sky_to_direct)
    assert good_mask is not None  # TODO: useful assert statements
