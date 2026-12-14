"""Handle the pickoff mirror and fore-optics for WFSS modes."""

import warnings

import numpy as np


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
    x = x.reshape(n_sources, 4)
    y = y.reshape(n_sources, 4)

    # the mask is defined such that the detector-frame 0,0 is at xstart,ystart
    # we don't care about special regions here, only zero-throughput areas
    mask = foreoptics_model.mask.astype(bool) == 0
    xstart = foreoptics_model.meta.xstart
    ystart = foreoptics_model.meta.ystart

    # figure out the region outside which the mask is always zero.
    # There can be zero-throughput regions scattered throughout the mask, but
    # here we only pre-reject regions outside the non-zero regions of the mask.
    non_zero_y, non_zero_x = np.where(mask)
    x_min = np.min(non_zero_x) - xstart
    x_max = np.max(non_zero_x) - xstart
    y_min = np.min(non_zero_y) - ystart
    y_max = np.max(non_zero_y) - ystart

    # easiest case: all corners of the source are outside the POM
    outside_pom = (
        np.all(x < x_min, axis=1)
        | np.all(x > x_max, axis=1)
        | np.all(y < y_min, axis=1)
        | np.all(y > y_max, axis=1)
    )
    return ~outside_pom
