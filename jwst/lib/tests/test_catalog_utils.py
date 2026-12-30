import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.table import MaskedColumn, QTable
from astropy.utils.data import get_pkg_data_filename
from astropy.utils.diff import report_diff_values

from jwst.lib.catalog_utils import read_source_catalog
from jwst.source_catalog import SourceCatalogStep
from jwst.source_catalog.tests.helpers import make_nircam_model


@pytest.fixture
def nircam_model():
    return make_nircam_model()


def test_read_source_catalog(nircam_model, tmp_path):
    """Ensure read_source_catalog can read a real source catalog file."""

    step = SourceCatalogStep(
        snr_threshold=0.5, npixels=10, bkg_boxsize=50, kernel_fwhm=2.0, save_results=False
    )
    cat = step.run(nircam_model)

    # in memory
    cat_in_memory = read_source_catalog(cat)
    assert len(cat_in_memory) > 0

    # from file
    catpath = tmp_path / "test.ecsv"
    catstr = str(catpath)
    cat.write(catpath, format="ascii.ecsv", overwrite=True)
    cat_from_str = read_source_catalog(catstr)
    identical = report_diff_values(cat_in_memory, cat_from_str)
    assert identical, f"Catalogs read in memory and from file str differ: {identical}"


def test_read_source_catalog_invalid_input():
    """Test that read_source_catalog raises appropriate errors for invalid inputs."""

    # Test empty string
    with pytest.raises(ValueError, match="Empty catalog filename"):
        read_source_catalog("")

    # Test file not found
    with pytest.raises(FileNotFoundError, match="Could not find catalog"):
        read_source_catalog("nonexistent_catalog.ecsv")

    # Test invalid type
    with pytest.raises(
        TypeError, match="Need to input string name of catalog or astropy.table.table.QTable"
    ):
        read_source_catalog(12345)


@pytest.fixture
def wfss_catalog():
    path = get_pkg_data_filename(
        "data/step_SourceCatalogStep_cat.ecsv", package="jwst.assign_wcs.tests"
    )
    return QTable.read(path, format="ascii.ecsv")


@pytest.mark.parametrize("from_file", [False, True])
def test_read_source_catalog_missing_columns(wfss_catalog, tmp_path, from_file):
    wfss_catalog.remove_columns(["label", "sky_bbox_ll"])
    catalog = wfss_catalog
    if from_file:
        path = tmp_path / "missing.ecsv"
        catalog.write(path, format="ascii.ecsv")
        catalog = str(path)

    with pytest.raises(ValueError, match="Bad source catalog .*missing required columns") as exc:
        read_source_catalog(catalog)
    assert "label" in str(exc.value)
    assert "sky_bbox_ll" in str(exc.value)
    assert ("missing.ecsv" if from_file else "in-memory") in str(exc.value)


@pytest.mark.parametrize(
    "column", ["sky_centroid", "sky_bbox_ll", "sky_bbox_lr", "sky_bbox_ul", "sky_bbox_ur"]
)
@pytest.mark.parametrize("from_file", [False, True])
def test_read_source_catalog_bad_coordinate(wfss_catalog, tmp_path, column, from_file):
    wfss_catalog.replace_column(column, np.ones((len(wfss_catalog), 2)))
    catalog = wfss_catalog
    if from_file:
        path = tmp_path / "bad_coordinates.ecsv"
        catalog.write(path, format="ascii.ecsv")
        catalog = str(path)

    with pytest.raises(ValueError, match=rf"Bad source catalog .*{column}.*SkyCoord"):
        read_source_catalog(catalog)


def test_read_source_catalog_bad_coordinate_frame(wfss_catalog):
    wfss_catalog.replace_column(
        "sky_centroid",
        SkyCoord(
            l=np.ones(len(wfss_catalog)),
            b=np.ones(len(wfss_catalog)),
            unit="deg",
            frame="galactic",
        ),
    )
    with pytest.raises(ValueError, match="sky_centroid.*RA/Dec"):
        read_source_catalog(wfss_catalog)


def test_read_source_catalog_duplicate_labels(wfss_catalog):
    wfss_catalog["label"][1] = wfss_catalog["label"][0]
    with pytest.raises(ValueError, match="label.*unique"):
        read_source_catalog(wfss_catalog)


def test_read_source_catalog_masked_label(wfss_catalog):
    labels = MaskedColumn(wfss_catalog["label"], mask=[True, False, False, False])
    wfss_catalog.replace_column("label", labels)
    with pytest.raises(ValueError, match="label.*unmasked"):
        read_source_catalog(wfss_catalog)


def test_read_source_catalog_malformed_ecsv(tmp_path):
    path = tmp_path / "malformed.ecsv"
    path.write_text("not an ECSV catalog\n")
    with pytest.raises(ValueError, match="Bad source catalog .*malformed.ecsv.*ECSV"):
        read_source_catalog(str(path))
