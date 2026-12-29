"""Handle the pickoff mirror and fore-optics for WFSS modes."""

import warnings

import numpy as np
from gwcs.utils import to_index


def get_pom_extent(foreoptics_model):
    """
    Find the box outside of which the fore-optics mask is always zero.

    Parameters
    ----------
    foreoptics_model : `~stdatamodels.jwst.datamodels.WFSSForeModel`
        The fore-optics model that defines the POM mask.

    Returns
    -------
    x_min, x_max, y_min, y_max : int
        Centers of the outermost non-zero mask pixels, in detector-frame coordinates.
    """
    # the mask is defined such that the detector-frame 0,0 is at xstart,ystart
    good_y, good_x = np.nonzero(foreoptics_model.mask)
    xstart = foreoptics_model.meta.xstart
    ystart = foreoptics_model.meta.ystart
    return (
        np.min(good_x) - xstart,
        np.max(good_x) - xstart,
        np.min(good_y) - ystart,
        np.max(good_y) - ystart,
    )


def pre_reject_outside_pom(source_catalog, foreoptics_model, sky_to_detector):
    """
    Remove sources that fall completely off the POM from the catalog.

    Keep sources that fall partially on the POM for now, as they will be rejected later.
    In this function we do not care at all about fore-optics, only the outer box of the mask
    representing the POM. All the rest of the fore-optics is ignored, even if all vertices
    of the bounding box fall in zero-throughput regions. The reason is it's hard to distinguish
    a source that is partially in a zero-throughput region from one that is completely blocked.
    Those cases are easier to deal with later when we apply the true throughput mask.

    Parameters
    ----------
    source_catalog : `~astropy.table.QTable`
        The catalog of sources with sky bounding boxes.
    foreoptics_model : `~stdatamodels.jwst.datamodels.WFSSForeModel`
        The fore-optics model that defines the POM mask.
    sky_to_detector : callable
        A function that maps sky coordinates to the direct-frame coordinates of the grism
        observation, which is the plane on which the foremodel ref file has been defined.
        This should be the "world" to "detector" transform.

    Returns
    -------
    good_mask : `numpy.ndarray`
        Boolean array indicating which sources are at least partially on the POM.
    """
    ra_corners = np.array(
        [
            source_catalog["sky_bbox_ll"].ra.value,
            source_catalog["sky_bbox_lr"].ra.value,
            source_catalog["sky_bbox_ul"].ra.value,
            source_catalog["sky_bbox_ur"].ra.value,
        ]
    )
    dec_corners = np.array(
        [
            source_catalog["sky_bbox_ll"].dec.value,
            source_catalog["sky_bbox_lr"].dec.value,
            source_catalog["sky_bbox_ul"].dec.value,
            source_catalog["sky_bbox_ur"].dec.value,
        ]
    )
    n_sources = np.shape(ra_corners)[-1]
    ra = np.asarray(ra_corners).reshape(-1)
    dec = np.asarray(dec_corners).reshape(-1)
    with warnings.catch_warnings():
        # For some filters/orients, the trace polynomial is quadratic.
        # This case is solved analytically by the transform, finding two roots.
        # The polynomial is not well-defined far from the actual grism detector region, so sometimes
        # both roots are in the "valid" 0 < t < 1 region. This is expected here, because this code
        # block can see any pixel on the i2d image, not just those that would be expected to land
        # near the grism-frame detector, and in fact the computation of these bounds are used
        # to reject sources that fall completely off the detector.
        warnings.filterwarnings(
            "ignore", category=RuntimeWarning, message=".*the trace polynomial is not monotonic"
        )
        x, y, _, _ = sky_to_detector(ra, dec, 1.0, 1)  # ra, dec, wavelength, order
    x = x.reshape(4, n_sources).T
    y = y.reshape(4, n_sources).T

    # There can be zero-throughput regions scattered throughout the mask, but
    # here we only pre-reject regions outside the non-zero regions of the mask.
    x_min, x_max, y_min, y_max = get_pom_extent(foreoptics_model)

    # easiest case: all corners of the source are outside the POM
    outside_pom = (
        np.all(x < x_min, axis=1)
        | np.all(x > x_max, axis=1)
        | np.all(y < y_min, axis=1)
        | np.all(y > y_max, axis=1)
    )
    return ~outside_pom


def foreoptics_flat_throughput(x, y, foreoptics_model):
    """
    Make a 1-D array of throughput values for input detector-frame coordinates.

    Wavelength-dependent throughput values are just returned as their
    MASKINDX special values, to be handled later. Coordinates are assigned
    to the nearest pixel; positions outside the mask have zero throughput.
    The nearest-pixel approximation is ok because the fore-optics mask
    and throughputs is only accurate to +/- 1 pixel anyway.

    Parameters
    ----------
    x, y : array-like
        The x- and y-coordinates of the input pixels.
        Note these are floating-point values because they've been transformed
        from the i2d image plane into the detector plane.
    foreoptics_model : `~stdatamodels.jwst.datamodels.WFSSForeModel`
        The fore-optics model.

    Returns
    -------
    throughput : array-like
        A float array indicating the throughput for each input pixel, with
        wavelength-dependent pixels indicated by their MASKINDX.
    """
    mask = foreoptics_model.mask
    x = np.asarray(x) + foreoptics_model.meta.xstart
    y = np.asarray(y) + foreoptics_model.meta.ystart

    inside = (x >= -0.5) & (x < mask.shape[1] - 0.5) & (y >= -0.5) & (y < mask.shape[0] - 0.5)
    throughput = np.zeros(x.shape, dtype=mask.dtype)
    throughput[inside] = mask[to_index(y[inside]), to_index(x[inside])]
    return throughput


def foreoptics_wavelength_dependent_throughput(x, y, wavelength, foreoptics_model):
    """
    Get foreoptics throughput for all mask regions including wavelength-dependent regions.

    Parameters
    ----------
    x : array-like
        The x-coordinates of the direct image pixels.
    y : array-like
        The y-coordinates of the direct image pixels.
    wavelength : float or array-like
        The wavelength at which to evaluate the throughput, either a scalar
        or broadcastable to the shape of the input coordinates.
    foreoptics_model : `~stdatamodels.jwst.datamodels.WFSSForeModel`
        The fore-optics model.

    Returns
    -------
    throughput : array-like
        The foreoptics throughput for the specified pixels and wavelength.
    """
    throughput = foreoptics_flat_throughput(x, y, foreoptics_model)
    wavelength = np.broadcast_to(np.asarray(wavelength), throughput.shape)
    maskindx_map = {tbl.maskindx: tbl.throughput for tbl in foreoptics_model.throughputs}
    is_special = (throughput < 0) | (throughput > 1)

    unique_special = np.unique(throughput[is_special])
    for indx in unique_special:
        if indx not in maskindx_map:
            raise ValueError(f"Mask special index {indx} not found in throughputs table.")
        # Find the extension corresponding to this special region
        tab = maskindx_map[indx]
        tab_wl, tab_trans = tab["WAVELENGTH"], tab["TRANSMISSION"]

        # Find the pixels corresponding to this special region
        is_this_region = throughput == indx
        pixel_wl = wavelength[is_this_region]
        # Interpolate the transmission for these pixels
        pixel_trans = np.interp(pixel_wl, tab_wl, tab_trans)
        # Assign the computed transmission back to the throughput array
        throughput[is_this_region] = pixel_trans

    return throughput
