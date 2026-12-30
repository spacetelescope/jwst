"""
Test NIRCAM grism extract_2d functionality.

Notes:
No images are needed here to check the location
and size of bounding boxes.

NIRCAM and NIRISS WFSS use the same code, testing with NIRCAM
settings here for functionality. In the future, full data
regression tests will provide the truth between instruments.

For the testing catalog:
objects 9 and 19 should have order 1 extracted
object 25 should have partial boxes for both orders
object 26 should be excluded
"""

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import MaskedColumn, QTable
from astropy.utils.data import get_pkg_data_filename
from gwcs import wcs
from stdatamodels.jwst.datamodels import CubeModel, ImageModel, MultiSlitModel, SlitModel

from jwst.assign_wcs import AssignWcsStep, nircam
from jwst.assign_wcs.util import create_grism_bbox
from jwst.extract_2d.extract_2d_step import Extract2dStep
from jwst.extract_2d.grisms import (
    extract_grism_objects,
    extract_tso_object,
    radec_to_source_ids,
)

# Allowed settings for nircam
tsgrism_filters = ["F277W", "F444W", "F322W2", "F356W"]

# Default wcs information
# This is set for a standard nircam image just as an example
# It does not test the validity of the absolute results
# for create_tso_wcsimage, set the width of the output image to this value:
NIRCAM_TSO_WIDTH = 10
wcs_image_kw = {
    "wcsaxes": 2,
    "ra_ref": 53.1490299775,
    "dec_ref": -27.8168745624,
    "v2_ref": 86.103458,
    "v3_ref": -493.227512,
    "roll_ref": 45.04234459270135,
    "crpix1": 1024.5,
    "crpix2": 1024.5,
    "crval1": 53.1490299775,
    "crval2": -27.8168745624,
    "cdelt1": 1.81661111111111e-05,
    "cdelt2": 1.8303611111111e-05,
    "ctype1": "RA---TAN",
    "ctype2": "DEC--TAN",
    "pc1_1": -0.707688557183348,
    "pc1_2": 0.7065245261360363,
    "pc2_1": 0.7065245261360363,
    "pc2_2": 1.75306861111111e-05,
    "cunit1": "deg",
    "cunit2": "deg",
}

wcs_wfss_kw = {
    "wcsaxes": 2,
    "ra_ref": 53.1423683802,
    "dec_ref": -27.8171119969,
    "v2_ref": 86.103458,
    "v3_ref": -493.227512,
    "roll_ref": 45.04234459270135,
    "crpix1": 1024.5,
    "crpix2": 1024.5,
    "crval1": 53.1423683802,
    "crval2": -27.8171119969,
    "cdelt1": 1.74460027777777e-05,
    "cdelt2": 1.75306861111111e-05,
    "ctype1": "RA---TAN",
    "ctype2": "DEC--TAN",
    "pc1_1": -0.7076885519484576,
    "pc1_2": 0.7065245313795517,
    "pc2_1": 0.7065245313795517,
    "pc2_2": 0.7076885519484576,
    "cunit1": "deg",
    "cunit2": "deg",
}

wcs_tso_kw = {
    "wcsaxes": 2,
    "ra_ref": 86.9875,
    "dec_ref": 23.423,
    "v2_ref": 95.043034,
    "v3_ref": -556.150466,
    "roll_ref": 359.9521,
    "v3i_yang": -0.37562675,
    "vparity": -1,
}


def create_hdul(
    detector="NRCALONG",
    channel="LONG",
    module="A",
    filtername="F335M",
    exptype="NRC_IMAGE",
    pupil="CLEAR",
    subarray="FULL",
    wcskeys=wcs_image_kw,
):
    hdul = fits.HDUList()
    phdu = fits.PrimaryHDU()
    phdu.header["telescop"] = "JWST"
    phdu.header["filename"] = "test+" + filtername
    phdu.header["instrume"] = "NIRCAM"
    phdu.header["channel"] = channel
    phdu.header["detector"] = detector
    phdu.header["FILTER"] = filtername
    phdu.header["PUPIL"] = pupil
    phdu.header["MODULE"] = module
    phdu.header["time-obs"] = "8:59:37"
    phdu.header["date-obs"] = "2023-01-05"
    phdu.header["exp_type"] = exptype
    phdu.header["SUBARRAY"] = subarray
    phdu.header["SUBSIZE1"] = 2048
    phdu.header["SUBSIZE2"] = 2048
    phdu.header["SUBSTRT1"] = 1
    phdu.header["SUBSTRT2"] = 1
    phdu.header["XOFFSET"] = 5.0  # random offset for testing
    phdu.header["YOFFSET"] = 1.45
    scihdu = fits.ImageHDU()
    scihdu.header["EXTNAME"] = "SCI"
    scihdu.header.update(wcskeys)
    hdul.append(phdu)
    hdul.append(scihdu)
    return hdul


def create_wfss_wcs(pupil, filtername="F335M"):
    """Help create WFSS GWCS object."""
    hdul = create_hdul(exptype="NRC_WFSS", filtername=filtername, pupil=pupil, wcskeys=wcs_wfss_kw)
    im = ImageModel(hdul)
    ref = get_reference_files(im)
    pipeline = nircam.create_pipeline(im, ref)
    wcsobj = wcs.WCS(pipeline)
    return wcsobj


def create_wfss_image(pupil, filtername="F444W"):
    hdul = create_hdul(exptype="NRC_WFSS", filtername=filtername, pupil=pupil, wcskeys=wcs_wfss_kw)
    hdul["sci"].data = np.ones((hdul[0].header["SUBSIZE1"], hdul[0].header["SUBSIZE2"]))
    im = ImageModel(hdul)
    im.dq = im.get_default("dq")
    im.err = im.get_default("err")
    return AssignWcsStep.call(im)


def create_tso_wcsimage(filtername="F277W", subarray=False):
    """Help create tsgrism GWCS object."""
    if subarray:
        subarray = "SUBGRISM256"
    else:
        subarray = "FULL"
    hdul = create_hdul(
        exptype="NRC_TSGRISM",
        pupil="GRISMR",
        filtername=filtername,
        detector="NRCALONG",
        subarray=subarray,
        wcskeys=wcs_tso_kw,
    )
    hdul["sci"].header["SUBSIZE1"] = NIRCAM_TSO_WIDTH

    if subarray:
        hdul["sci"].header["SUBSIZE2"] = 256
        subsize = 256
    else:
        hdul["sci"].header["SUBSIZE2"] = 2048
        subsize = 2048

    hdul["sci"].data = np.ones((2, subsize, NIRCAM_TSO_WIDTH))
    im = CubeModel(hdul)
    im.meta.wcsinfo.siaf_xref_sci = 887.0
    im.meta.wcsinfo.siaf_yref_sci = 35.0
    im.meta.dither.x_offset = 0
    im.meta.dither.y_offset = 1.45
    aswcs = AssignWcsStep()
    return aswcs.process(im)


def get_reference_files(datamodel):
    """Get the reference files associated with extract 2d."""
    refs = {}
    step = Extract2dStep()
    for reftype in Extract2dStep.reference_file_types:
        refs[reftype] = step.get_reference_file(datamodel, reftype)
    return refs


@pytest.fixture(params=tsgrism_filters)
def tsgrism_inputs(request):
    def _add_missing_key(missing_key=None):
        tso_kw = wcs_tso_kw.copy()
        tso_kw.update({"xref_sci": 887.0, "yref_sci": 35.0})

        if missing_key is not None:
            tso_kw[missing_key] = None

        hdu = create_hdul(
            exptype="NRC_TSGRISM",
            pupil="GRISMR",
            filtername=request.param,
            detector="NRCALONG",
            subarray="SUBGRISM256",
            wcskeys=tso_kw,
            channel="LONG",
            module="A",
        )

        image_model = CubeModel(hdu)

        return image_model, get_reference_files(image_model)

    return _add_missing_key


@pytest.mark.parametrize("key", ["xref_sci", "yref_sci"])
def test_extract_tso_object_fails_without_xref_yref(tsgrism_inputs, key):
    with pytest.raises(ValueError):
        image_model, refs = tsgrism_inputs(missing_key=key)
        extract_tso_object(image_model, reference_files=refs)


@pytest.mark.filterwarnings("ignore: Card is too long")
def test_create_box_fits():
    """Make sure that a box is created around a source catalog object.
    This version allows use of the FITS WCS to translate the source location

    The objects selected here should be contained on the image
    """
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    hdul = create_hdul(exptype="NRC_WFSS", pupil="GRISMR", wcskeys=wcs_wfss_kw)
    im = ImageModel(hdul)
    # Add fake data to pass a shape to wfss_imaging_wcs
    im.data = np.zeros((512, 512))
    aswcs = AssignWcsStep()
    imwcs = aswcs.run(im)
    imwcs.meta.source_catalog = source_catalog
    refs = get_reference_files(im)
    test_boxes = create_grism_bbox(imwcs, refs, mmag_extract=99.0)

    assert len(test_boxes) >= 2  # the catalog has 4 objects
    for sid in [9, 19]:
        ids = [source for source in test_boxes if source.sid == sid]
        assert len(ids) == 1
        assert ids[0].xcentroid > 0
        assert ids[0].ycentroid > 0
        if sid == 19:
            assert [1] == list(ids[0].order_bounding.keys())
        if sid == 9:
            assert [1] == list(ids[0].order_bounding.keys())


def test_create_box_gwcs():
    """Make sure that a box is created around a source catalog object.
    This version allows use of the GWCS to translate the source location.

    This is currently expected to fail because of the distortion
    reference file. The settings and catalog used should produce
    first order trace boxes for the objects.
    """
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    hdul = create_hdul(exptype="NRC_WFSS", pupil="GRISMR", wcskeys=wcs_wfss_kw)
    im = ImageModel(hdul)
    # Add fake data to pass a shape to wfss_imaging_wcs
    # The data array is not relevant
    im.data = np.zeros((512, 512))
    aswcs = AssignWcsStep()
    imwcs = aswcs.run(im)
    imwcs.meta.source_catalog = source_catalog
    refs = get_reference_files(im)
    test_boxes = create_grism_bbox(imwcs, refs, mmag_extract=99.0)
    assert len(test_boxes) >= 2  # the catalog has 4 objects
    for sid in [9, 19]:
        ids = [source for source in test_boxes if source.sid == sid]
        assert len(ids) == 1
        assert ids[0].xcentroid > 0
        assert ids[0].ycentroid > 0
        if sid == 19:
            assert [1] == list(ids[0].order_bounding.keys())
        if sid == 9:
            assert [1] == list(ids[0].order_bounding.keys())


def setup_image_cat():
    """basic setup for image header and references."""
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    hdul = create_hdul(exptype="NRC_WFSS", pupil="GRISMR", wcskeys=wcs_wfss_kw)
    im = ImageModel(hdul)
    # Add fake data to pass a shape to wfss_imaging_wcs
    im.data = np.zeros((512, 512))
    im.meta.source_catalog = source_catalog
    aswcs = AssignWcsStep()
    imwcs = aswcs.run(im)
    refs = get_reference_files(im)

    return imwcs, refs


@pytest.mark.filterwarnings("ignore: Card is too long")
def test_create_specific_orders():
    """Test that boxes only for the specified orders
    are created.. instead of the default in the reference
    file.

     Notes
     -----
     The filter warning is for fits card length

     objects 9 and 19 should have order 1 extracted
     object 25 should have partial boxes for both orders
     object 26 should have order 2 excluded at order 1 partial
    """
    imwcs, refs = setup_image_cat()
    extract_orders = [1]  # just extract the first order
    test_boxes = create_grism_bbox(imwcs, refs, mmag_extract=99.0, extract_orders=extract_orders)

    for sid in [9, 19]:
        ids = [source for source in test_boxes if source.sid == sid]
        assert len(ids) == 1
        assert [1] == list(ids[0].order_bounding.keys())


def test_create_grism_bbox_catalog_fields():
    """Source properties come from the corresponding validated catalog rows."""
    imwcs, refs = setup_image_cat()
    catalog = QTable.read(imwcs.meta.source_catalog, format="ascii.ecsv")
    boxes = create_grism_bbox(imwcs, refs, mmag_extract=99.0, extract_orders=[1])

    assert boxes
    for box in boxes:
        row = catalog[catalog["label"] == box.sid][0]
        assert box.isophotal_abmag == row["isophotal_abmag"]
        assert box.is_extended == row["is_extended"]
        for field in ("sky_centroid", "sky_bbox_ll", "sky_bbox_lr", "sky_bbox_ul", "sky_bbox_ur"):
            assert getattr(box, field).separation(row[field]).arcsec == pytest.approx(0.0, abs=1e-8)


@pytest.mark.parametrize("invalid", ["masked", "nan"])
def test_create_grism_bbox_invalid_magnitudes(tmp_path, invalid):
    """Masked and NaN magnitudes do not select sources, even if their IDs are requested."""
    imwcs, refs = setup_image_cat()
    catalog = QTable.read(imwcs.meta.source_catalog, format="ascii.ecsv")
    mag = MaskedColumn(catalog["isophotal_abmag"])
    if invalid == "masked":
        mag.mask = catalog["label"] == 9
    else:
        mag[catalog["label"] == 9] = np.nan
    catalog.replace_column("isophotal_abmag", mag)
    path = tmp_path / "masked_catalog.ecsv"
    catalog.write(path, format="ascii.ecsv")
    imwcs.meta.source_catalog = str(path)

    boxes = create_grism_bbox(
        imwcs, refs, mmag_extract=99.0, extract_orders=[1], source_ids=[9, 19]
    )
    assert [box.sid for box in boxes] == [19]


def test_create_grism_bbox_none_defined(log_watcher):
    imwcs, refs = setup_image_cat()

    watcher = log_watcher("jwst.assign_wcs.util", message="No grism objects saved", level="warning")
    grism_objects = create_grism_bbox(imwcs, refs, mmag_extract=-100.0)
    watcher.assert_seen()
    assert isinstance(grism_objects, list)
    assert len(grism_objects) == 0


@pytest.mark.parametrize("subarray", [True, False])
def test_extract_tso_subarray(subarray):
    """Test extraction of a TSO object.

    NRC_TSGRISM mode doesn't use the catalog since
    objects are always in the same place on the
    detector. This does an actual test of the
    extraction with a small CubeModel
    """

    wcsimage = create_tso_wcsimage(subarray=subarray)
    refs = get_reference_files(wcsimage)
    outmodel = extract_tso_object(wcsimage, reference_files=refs)
    assert isinstance(outmodel, SlitModel)
    assert outmodel.source_xpos == (outmodel.meta.wcsinfo.siaf_xref_sci - 1)
    assert outmodel.source_ypos == 34
    assert outmodel.source_id == 1
    assert outmodel.xstart > 0
    assert outmodel.ystart > 0
    assert outmodel.meta.wcsinfo.spectral_order == 1
    wcs_test_xpix = 6
    np.testing.assert_allclose(
        wcs_test_xpix, outmodel.meta.wcs.invert(*outmodel.meta.wcs(wcs_test_xpix, 10))[0], atol=2e-2
    )
    # These are the sizes of the valid wavelength regions
    # not the size of the cutout
    assert outmodel.ysize > 0
    assert outmodel.xsize > 0
    with pytest.raises(TypeError):
        extract_tso_object(wcsimage, reference_files=refs, extract_orders=1)
    with pytest.raises(TypeError):
        extract_tso_object(wcsimage, reference_files=refs, extract_orders=["1"])
    with pytest.raises(NotImplementedError):
        extract_tso_object(wcsimage, reference_files=refs, extract_orders=[1, 2])
    with pytest.raises(TypeError):
        extract_tso_object(wcsimage, reference_files="myspecwcs.asdf")
    with pytest.raises(KeyError):
        extract_tso_object(wcsimage, reference_files={})
    del outmodel


def test_extract_tso_height():
    """
    Test extraction of a TSO object with given height.

    NRC_TSGRISM mode doesn't use the catalog since
    objects are always in the same place on the
    detector. This does an actual test of the
    extraction with a small CubeModel
    """
    wcsimage = create_tso_wcsimage(subarray=False)
    refs = get_reference_files(wcsimage)
    outmodel = extract_tso_object(wcsimage, tsgrism_extract_height=50, reference_files=refs)

    assert isinstance(outmodel, SlitModel)

    original_source_y = 34
    shifted_source_y = 25
    assert outmodel.source_xpos == (outmodel.meta.wcsinfo.siaf_xref_sci - 1)
    assert outmodel.source_ypos == shifted_source_y
    assert outmodel.source_id == 1
    assert outmodel.xstart > 0
    assert outmodel.ystart > 0
    assert outmodel.meta.wcsinfo.spectral_order == 1

    # These are the sizes of the valid wavelength regions
    # not the size of the cutout
    assert outmodel.ysize > 0
    assert outmodel.xsize > 0

    # check the size of the cutout
    num, ysize, xsize = outmodel.data.shape
    assert num == wcsimage.data.shape[0]
    assert ysize == 50
    assert xsize == NIRCAM_TSO_WIDTH

    # check the cutout WCS is shifted appropriately
    xin, order = 5, 1
    orig_ra, orig_dec, orig_lam, _ = wcsimage.meta.wcs(xin, original_source_y, order)
    ra, dec, lam, _ = outmodel.meta.wcs(xin, shifted_source_y)
    assert np.allclose([ra, dec, lam], [orig_ra, orig_dec, orig_lam])

    orig_xout, orig_yout, _ = wcsimage.meta.wcs.backward_transform(
        orig_ra, orig_dec, orig_lam, order
    )
    xout, yout = outmodel.meta.wcs.backward_transform(ra, dec, lam, order)

    # X should round trip within a few hundredths of a pixel
    assert np.allclose([orig_xout, xout], xin, atol=0.02)

    # Y should round trip within a few tenths -- the source position is close
    # to the trace at x0 but not exactly on top of it
    assert np.isclose(orig_yout, original_source_y, atol=0.2)
    assert np.isclose(yout, shifted_source_y, atol=0.2)

    del outmodel


@pytest.mark.parametrize("source_ids", [None, 9, [19, 25]])
def test_radec_to_source_ids(source_ids):
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    # object 9
    ra1 = 53.1377366
    dec1 = -27.80858321
    # object 19
    ra2 = 53.15786615
    dec2 = -27.81442243

    # single RA/Dec
    source_ids_1 = radec_to_source_ids(
        source_catalog, source_ids=source_ids, source_ra=[ra1], source_dec=[dec1]
    )

    # multiple RA/Dec
    source_ids_2 = radec_to_source_ids(
        source_catalog, source_ids=source_ids, source_ra=[ra1, ra2], source_dec=[dec1, dec2]
    )

    if source_ids == [19, 25]:
        assert len(source_ids_1) == 3
        assert len(source_ids_2) == 3
        np.testing.assert_allclose(source_ids_1, source_ids_2)
    else:
        assert len(source_ids_1) == 1
        assert source_ids_1[0] == 9
        assert len(source_ids_2) == 2
        assert 9 in source_ids_2
        assert 19 in source_ids_2


def test_radec_to_source_ids_radec_length_mismatch():
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    with pytest.raises(ValueError, match="source_ra and source_dec must have the same length."):
        radec_to_source_ids(source_catalog, source_ra=[0.0, 0.0], source_dec=[0.0])


def test_radec_to_source_ids_bad_catalog(tmp_path):
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    catalog = QTable.read(source_catalog, format="ascii.ecsv")
    catalog.replace_column("sky_centroid", np.ones((len(catalog), 2)))
    path = tmp_path / "bad_catalog.ecsv"
    catalog.write(path, format="ascii.ecsv")

    with pytest.raises(ValueError, match="Bad source catalog .*sky_centroid.*SkyCoord"):
        radec_to_source_ids(str(path), source_ra=[53.0], source_dec=[-27.0])


def test_radec_to_source_ids_radec_without_both():
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    with pytest.raises(ValueError, match="source_ra must be provided if source_dec is provided."):
        radec_to_source_ids(source_catalog, source_dec=[0.0])
    with pytest.raises(ValueError, match="source_dec must be provided if source_ra is provided."):
        radec_to_source_ids(source_catalog, source_ra=[0.0])


@pytest.mark.parametrize("source_ids_in", [None, [9, 19], 25])
def test_radec_to_source_ids_none(source_ids_in):
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    source_ids = radec_to_source_ids(source_catalog, source_ids=source_ids_in)
    if source_ids_in is None:
        assert source_ids is None
    else:
        np.testing.assert_allclose(source_ids, np.atleast_1d(source_ids_in))


def test_radec_to_source_ids_no_match():
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    ra = 0.0
    dec = 0.0
    with pytest.raises(
        ValueError, match="source_ra and source_dec were provided, but no sources were found"
    ):
        radec_to_source_ids(source_catalog, source_ra=[ra], source_dec=[dec], max_sep=0.5)


@pytest.mark.filterwarnings("ignore: Card is too long")
@pytest.mark.parametrize("nbright", [None, 1, 2])
@pytest.mark.parametrize("source_ids", [None, [19, 25], 19])
def test_extract_wfss_object(nbright, source_ids):
    """Test extraction of a WFSS object.

    Test extraction of 2 objects into a MultiSlitModel.
    The data is all ones, this just tests extraction
    on the detector of expected locations.

    """
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    wcsimage = create_wfss_image(pupil="GRISMR")
    wcsimage.meta.source_catalog = source_catalog
    refs = get_reference_files(wcsimage)
    outmodel = extract_grism_objects(
        wcsimage,
        reference_files=refs,
        compute_wavelength=False,
        nbright=nbright,
        source_ids=source_ids,
    )
    assert isinstance(outmodel, MultiSlitModel)

    # expected names, source ids depend on inputs
    if source_ids is None:
        source_ids = [9, 19, 25]
    if nbright is None:
        nbright = 3
    expected_ids = [25, 9, 19]  # sorted by magnitude
    if source_ids is not None:
        expected_ids = [sid for sid in expected_ids if sid in np.atleast_1d(source_ids)]

    # check the number of sources was as expected
    n_expected = min(nbright, len(np.atleast_1d(source_ids)))
    assert len(outmodel.slits) == n_expected

    # Check that the source IDs and names are as expected
    ids = [slit.source_id for slit in outmodel.slits]
    assert ids == expected_ids[:n_expected]  # ordered by magnitude

    # Compare SRCDEC and SRCRA values
    if nbright is None and source_ids is None:
        assert np.isclose(outmodel[1].source_dec, -27.80858320887945)
        assert np.isclose(outmodel[1].source_ra, 53.13773660029234)

    names = [slit.name for slit in outmodel.slits]
    assert names == [str(sid) for sid in expected_ids[:n_expected]]

    with pytest.raises(TypeError):
        extract_tso_object(wcsimage, reference_files="myspecwcs.asdf")
    with pytest.raises(KeyError):
        extract_tso_object(wcsimage, reference_files={})
    with pytest.raises(ValueError):
        wcsimage.meta.exposure.type = "NIS_IMAGE"
        extract_tso_object(wcsimage, reference_files=refs)
    with pytest.raises(ValueError):
        wcsimage.meta.instrument.name = "NIRISS"
        extract_tso_object(wcsimage, reference_files=refs)


def test_wfss_extract_custom_height():
    """Test WFSS extraction with a user supplied half height.

    Notes
    -----
    The filter warning is for fits card length

    objects 9 and 19 should have order 1 extracted
    object 25 should have partial boxes for both orders
    object 26 should have order 2 excluded at order 1 partial
    """
    imwcs, refs = setup_image_cat()
    imwcs.meta.wcsinfo.instance["dispersion_direction"] = 1
    extract_orders = [1]  # just extract the first order
    test_boxes = create_grism_bbox(
        imwcs, refs, mmag_extract=99.0, extract_orders=extract_orders, wfss_extract_half_height=5
    )

    for sid in [9, 19]:
        ids = [source for source in test_boxes if source.sid == sid]
        assert len(ids) == 1
        assert [1] == list(ids[0].order_bounding.keys())
        y_extent = ids[0].order_bounding[1][0]
        assert y_extent[1] - y_extent[0] == 10


def test_wfss_extract_custom_wavelength_range():
    """Test WFSS extraction with a user supplied wavelength_range."""
    imwcs, refs = setup_image_cat()
    test_boxes = create_grism_bbox(imwcs, mmag_extract=99.0, wavelength_range={1: (3.177, 3.4)})
    for sid in [9, 19]:
        ids = [source for source in test_boxes if source.sid == sid]
        assert len(ids) == 1
        assert [1] == list(ids[0].order_bounding.keys())


def test_output_is_not_input_wfss():
    source_catalog = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.extract_2d.tests"
    )
    model = create_wfss_image(pupil="GRISMR")
    model.meta.source_catalog = source_catalog

    result = Extract2dStep.call(model)

    # successful completion
    assert result.meta.cal_step.extract_2d == "COMPLETE"

    # input is not modified
    assert result is not model
    assert model.meta.cal_step.extract_2d is None


def test_output_is_not_input_tsgrism():
    model = create_tso_wcsimage(subarray=True)
    result = Extract2dStep.call(model)

    # successful completion
    assert result.meta.cal_step.extract_2d == "COMPLETE"

    # input is not modified
    assert result is not model
    assert model.meta.cal_step.extract_2d is None
