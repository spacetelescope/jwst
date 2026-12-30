"""Utilities for naming source catalogs."""

import logging
import re
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import QTable

log = logging.getLogger(__name__)

__all__ = ["replace_suffix_ext", "read_source_catalog"]


def read_source_catalog(catalog_name):
    """
    Read and validate a source catalog.

    Parameters
    ----------
    catalog_name : str or `~astropy.table.QTable`
        Either the filename of a source catalog in ECSV format, or an
        existing Astropy QTable containing the catalog data.

    Returns
    -------
    catalog : `~astropy.table.QTable`
        The source catalog as a table.

    Raises
    ------
    ValueError
        If the catalog is malformed or lacks required fields.
    FileNotFoundError
        If the specified catalog file cannot be found.
    TypeError
        If the input is neither a string filename nor a QTable instance.
    """
    if isinstance(catalog_name, str):
        if len(catalog_name) == 0:
            err_text = "Empty catalog filename"
            log.error(err_text)
            raise ValueError(err_text)
        try:
            catalog = QTable.read(catalog_name, format="ascii.ecsv")
        except FileNotFoundError as e:
            log.error(f"Could not find catalog file: {e}")
            raise FileNotFoundError(f"Could not find catalog: {e}") from None
        except (ValueError, UnicodeError) as e:
            raise ValueError(f"Bad source catalog {catalog_name}: could not read ECSV: {e}") from e
        description = repr(catalog_name)
    elif isinstance(catalog_name, QTable):
        catalog = catalog_name
        description = "(in-memory QTable)"
    else:
        err_text = "Need to input string name of catalog or astropy.table.table.QTable instance"
        log.error(err_text)
        raise TypeError(err_text)

    sky_fields = ("sky_centroid", "sky_bbox_ll", "sky_bbox_lr", "sky_bbox_ul", "sky_bbox_ur")
    other_fields = (
        "label",
        "xcentroid",
        "ycentroid",
        "isophotal_abmag",
        "isophotal_abmag_err",
        "is_extended",
    )
    missing = set(sky_fields + other_fields) - set(catalog.colnames)
    if missing:
        raise ValueError(
            f"Bad source catalog {description}: missing required columns: "
            f"{', '.join(sorted(missing))}"
        )

    for name in sky_fields:
        column = catalog[name]
        if (
            not isinstance(column, SkyCoord)
            or column.shape != (len(catalog),)
            or not hasattr(column, "ra")
            or not hasattr(column, "dec")
        ):
            raise ValueError(
                f"Bad source catalog {description}: column {name!r} must contain "
                "one RA/Dec SkyCoord per source, as in a SourceCatalogStep catalog; "
                f"got {type(column).__name__} with shape {column.shape}."
            )

    labels = catalog["label"]
    if np.any(np.ma.getmaskarray(labels)) or len(np.unique(labels)) != len(labels):
        raise ValueError(
            f"Bad source catalog {description}: column 'label' must contain unique, unmasked IDs."
        )

    return catalog


def replace_suffix_ext(filename, old_suffix_list, new_suffix, output_ext="ecsv", output_dir=None):
    """
    Replace the suffix and extension of a filename.

    If the last suffix in the input filename is in the
    ``old_suffix_list`` then it is replaced by the ``new_suffix``.
    Otherwise, the ``new_suffix`` is appended to the input filename.

    Parameters
    ----------
    filename : str
        The filename to modify.

    old_suffix_list : list of str
        The list of filename suffixes that will be replaced.

    new_suffix : str
        The new filename suffix.

    output_ext : str, optional
        The extension of the output filename.  The default is 'ecsv'.

    output_dir : str or `None`, optional
        The output directory name.  If `None` then the current directory
        will be used.

    Returns
    -------
    result : str
        The modified filename.

    Examples
    --------
    >>> from jwst.lib.catalog_utils import replace_suffix_ext
    >>> replace_suffix_ext("jw12345_nrca_i2d.fits", ["i2d"], "cat")
    'jw12345_nrca_cat.ecsv'

    >>> replace_suffix_ext("jw12345_nrca_cal.fits", ["i2d"], "cat")
    'jw12345_nrca_cal_cat.ecsv'

    >>> replace_suffix_ext("my_custom_file.fits", ["i2d"], "cat")
    'my_custom_file_cat.ecsv'

    >>> old_suffixes = ["calints", "crfints"]
    >>> replace_suffix_ext("jw12345_nrca_calints.fits", old_suffixes, "phot")
    'jw12345_nrca_phot.ecsv'
    >>> replace_suffix_ext("jw12345_nrca_crfints.fits", old_suffixes, "phot")
    'jw12345_nrca_phot.ecsv'

    >>> replace_suffix_ext("jw12345_nrca_i2d.fits", ["i2d"], "cat", output_dir="/jwst/my_catalogs")
    '/jwst/my_catalogs/jw12345_nrca_cat.ecsv'
    """
    name = Path(filename).stem
    remove_suffix = "^(.+?)(_(" + "|".join(old_suffix_list) + "))?$"
    match = re.match(remove_suffix, name)
    name = match.group(1)

    output_path = f"{name}_{new_suffix}.{output_ext}"
    if output_dir is not None:
        output_path = str((Path(output_dir) / output_path).expanduser().absolute())

    return output_path
