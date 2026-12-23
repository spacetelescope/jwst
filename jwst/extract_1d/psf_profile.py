import logging
from pathlib import Path

import numpy as np
from scipy import ndimage, optimize
from stdatamodels.jwst import datamodels

from jwst.adaptive_trace_model.trace_model import median_crossdisp_profile
from jwst.extract_1d.extract1d import extract1d
from jwst.extract_1d.source_location import middle_from_wcs, nod_pair_location, trace_from_wcs

__all__ = ["psf_profile"]

log = logging.getLogger(__name__)

HORIZONTAL = 1
VERTICAL = 2
"""Dispersion direction, predominantly horizontal or vertical."""

NOD_PAIR_PATTERN = ["ALONG-SLIT-NOD", "2-POINT-NOD"]


def open_psf(psf_refname, slit_name):
    """
    Open the PSF reference file.

    Parameters
    ----------
    psf_refname : str or `~stdatamodels.jwst.datamodels.JwstDataModel`
        The name of the PSF reference file.
    slit_name : str or None
        The slit name for the data.

    Returns
    -------
    psf_model : `~stdatamodels.jwst.datamodels.SpecPsfModel`
        Returns the EPSF model.
    """
    if not isinstance(psf_refname, datamodels.JwstDataModel) and not Path(psf_refname).exists():
        raise FileNotFoundError(f"PSF reference file {psf_refname} does not exist")
    with datamodels.open(psf_refname) as psf_model:
        return_data = True
        if isinstance(psf_model, datamodels.SpecPsfModel):
            apertures = psf_model.apertures
            return_data = False
        elif isinstance(psf_model, datamodels.MultiSlitModel):
            apertures = psf_model.slits
        else:
            apertures = None

        if apertures is not None:
            # Get the right PSF aperture
            slit_name = str(slit_name).upper()
            psf_aperture = None
            for aperture in apertures:
                aper_name = str(aperture.name).upper()
                if aper_name in ["NONE", "ANY"] or aper_name == slit_name:
                    psf_aperture = aperture
                    break

            if psf_aperture is None:
                raise ValueError(f"No matching aperture found in PSF model for slit={slit_name}")
        else:
            # assume the data model is the matching slit
            psf_aperture = psf_model

    if return_data:
        return psf_aperture.data
    return psf_aperture


def _normalize_profile(profile, dispaxis):
    """Normalize a spatial profile along the cross-dispersion axis."""
    if dispaxis == HORIZONTAL:
        psum = np.nansum(profile, axis=0)
        nz = psum != 0
        profile[:, nz] = profile[:, nz] / psum[nz]
        profile[:, ~nz] = 0.0
    else:
        psum = np.nansum(profile, axis=1)
        nz = psum != 0
        profile[nz, :] = profile[nz, :] / psum[nz, None]
        profile[~nz, :] = 0.0
    profile[~np.isfinite(profile)] = 0.0


def _make_cutout_profile(
    xidx, yidx, psf_subpix, psf_data, dispaxis, extra_shift=0.0, nod_offset=None
):
    """
    Make a spatial profile corresponding to the data cutout.

    Input index values should already contain the shift to the trace location
    in the cross-dispersion direction and any wavelength shifts necessary
    in the dispersion direction.

    Parameters
    ----------
    xidx : ndarray of float
        Index array for x values.
    yidx : ndarray of float
        Index array for y values.
    psf_subpix : float
        Scaling factor for pixel size in the PSF data.
    psf_data : ndarray of float
        2D PSF model.
    dispaxis : int
        Dispersion axis.
    extra_shift : float, optional
        An extra shift for the primary trace location, to be added to the
        cross-dispersion indices.
    nod_offset : float, optional
        If not None, a negative trace is added to the spatial profile,
        with a cross-dispersion shift of ``nod_offset``.

    Returns
    -------
    profiles : list of ndarray of float
        2D spatial profiles containing the primary trace and, optionally,
        a negative trace for a nod pair.  The profiles are normalized along
        the cross-dispersion axis.
    """
    # Add an extra spatial shift to the primary trace
    if dispaxis == HORIZONTAL:
        xmap = xidx
        ymap = yidx + extra_shift * psf_subpix
    else:
        xmap = xidx + extra_shift * psf_subpix
        ymap = yidx

    sprofile = np.full(ymap.shape, 0.0)
    is_finite = np.isfinite(ymap) & np.isfinite(xmap)
    sprofile[is_finite] = ndimage.map_coordinates(
        psf_data, [ymap[is_finite], xmap[is_finite]], order=1
    )

    if nod_offset is None:
        return [sprofile]

    # Make an additional profile for the negative nod if desired
    if dispaxis == HORIZONTAL:
        ymap += psf_subpix * nod_offset
    else:
        xmap += psf_subpix * nod_offset

    nod_profile = np.full(ymap.shape, 0.0)
    nod_profile[is_finite] = ndimage.map_coordinates(
        psf_data, [ymap[is_finite], xmap[is_finite]], order=1
    )

    return [sprofile, nod_profile * -1]


def _profile_residual(
    shifts_to_optimize, cutout, cutout_var, xidx, yidx, psf_subpix, psf_data, dispaxis, fit_bkg=True
):
    """
    Residual function to minimize for optimizing trace locations.

    Call ``_make_cutout_profile`` to generate a profile from input parameters.
    Call ``extract1d`` to generate a scene model from the data and the new profile.
    Compute a residual value from the sum of ``(model - cutout) ** 2 / cutout_var``.

    Parameters
    ----------
    shifts_to_optimize : list of float
        The first value is used as the ``extra_shift`` parameter to
        ``_make_cutout_profile``.  If two are provided, the second value is
        used as the ``nod_offset`` parameter to ``_make_cutout_profile``.
        If only one value is provided, no nod offset is applied.
    cutout : ndarray
        Input data array, trimmed to the bounding box.
    cutout_var : ndarray
        Input variance, matching the data array, used for weighting the
        output residuals.
    xidx : ndarray of float
        Index array for x values.
    yidx : ndarray of float
        Index array for y values.
    psf_subpix : float
        Scaling factor for pixel size in the PSF data.
    psf_data : ndarray of float
        2D PSF model.
    dispaxis : int
        Dispersion axis.
    fit_bkg : bool, optional
        If `True`, background subtraction is performed during extraction.

    Returns
    -------
    float
        The residual value to minimize.
    """
    if len(shifts_to_optimize) > 1:
        nod_offset = shifts_to_optimize[1]
    else:
        nod_offset = None
    sprofiles = _make_cutout_profile(
        xidx,
        yidx,
        psf_subpix,
        psf_data,
        dispaxis,
        extra_shift=shifts_to_optimize[0],
        nod_offset=nod_offset,
    )
    extract_kwargs = {
        "extraction_type": "optimal",
        "fit_bkg": fit_bkg,
        "bkg_fit_type": "poly",
        "bkg_order": 0,
    }
    if dispaxis == HORIZONTAL:
        empty_var = np.zeros_like(cutout)
        result = extract1d(cutout, sprofiles, cutout_var, empty_var, empty_var, **extract_kwargs)
        model = result[-1]
    else:
        sprofiles = [profile.T for profile in sprofiles]
        empty_var = np.zeros_like(cutout.T)
        result = extract1d(
            cutout.T, sprofiles, cutout_var.T, empty_var, empty_var, **extract_kwargs
        )
        model = result[-1].T
    return np.nansum((model - cutout) ** 2 / cutout_var)


def _median_profile_from_trace(psf_data, alpha, dispaxis):
    """
    Create a median profile from an input trace model.

    Input data is collapsed along the wavelength axis at common spatial
    coordinates.

    Parameters
    ----------
    psf_data : ndarray
        2D trace model.
    alpha : ndarray
        2D spatial coordinates for each pixel in ``psf_data``.
    dispaxis : int
        Dispersion axis.

    Returns
    -------
    median_profile : ndarray
        2D array
    center_col : ndarray or None
        Column the profile is centered on at each row (peak of median profile).
        None if dispersion axis is horizontal.
    center_row : ndarray or None
        Row the profile is centered on at each column (peak of median profile).
        None if dispersion axis is vertical
    """
    # Collapse the trace along wavelengths, inverting the dispersion direction if needed
    if dispaxis == HORIZONTAL:
        alpha_xdisp, medprof, _, _ = median_crossdisp_profile(
            psf_data, np.ones_like(psf_data), alpha
        )
    else:
        alpha_xdisp, medprof, _, _ = median_crossdisp_profile(
            psf_data.T, np.ones_like(psf_data.T), alpha.T
        )

    if medprof is None:
        raise ValueError("Cannot construct median profile: no valid data")

    # Effective index into median profile
    sort_idx = np.argsort(alpha_xdisp)
    valid_alpha = np.isfinite(alpha_xdisp[sort_idx])
    alpha_idx = np.interp(
        alpha,
        alpha_xdisp[sort_idx][valid_alpha],
        sort_idx[valid_alpha],
        left=np.nan,
        right=np.nan,
    )

    # Map profile back onto input spatial coordinates
    median_profile = np.full(psf_data.shape, np.nan)
    is_finite = np.isfinite(alpha_idx)
    median_profile[is_finite] = ndimage.map_coordinates(medprof, [alpha_idx[is_finite]], order=1)

    # Peak of profile at each wavelength
    if dispaxis == HORIZONTAL:
        center_col = None
        center_row = np.nanargmax(median_profile, axis=0)
    else:
        center_col = np.nanargmax(median_profile, axis=1)
        center_row = None

    return median_profile, center_col, center_row


def psf_profile(
    input_model,
    trace,
    wl_array,
    psf_ref_name,
    optimize_shifts=True,
    model_nod_pair=True,
    use_trace_model=False,
    median_profile=True,
    oversample=None,
):
    """
    Create a spatial profile from a PSF reference.

    Provides PSF-based profiles for point sources in slit-like data containing
    one positive trace and, optionally, one negative trace resulting from nod
    subtraction.  The location of the positive trace should be provided in the
    ``trace`` input parameter; the negative trace location will be guessed from
    the input metadata. If a negative trace is modeled, it is recommended that
    ``optimize_shifts`` also be set to `True`, to improve the initial guess for the
    trace location.

    Parameters
    ----------
    input_model : `~stdatamodels.jwst.datamodels.JwstDataModel`
        This can be either the input science file or one
        `~stdatamodels.jwst.datamodels.SlitModel` out of
        a list of slits.
    trace : ndarray or None
        Array of source cross-dispersion position values, one for each
        dispersion element in the input model data.  If None, the source
        is assumed to be at the center of the slit.
    wl_array : ndarray
        Array of wavelength values, matching the input model data shape, for
        each pixel in the array.
    psf_ref_name : str
        PSF reference filename. May contain either a
        `~stdatamodels.jwst.datamodels.SpecPsfModel` or a trace model matching
        the data shape of the input model (e.g. the spline model produced as
        intermediate output by
        `~jwst.adaptive_trace_model.adaptive_trace_model_step.AdaptiveTraceModelStep`).
    optimize_shifts : bool, optional
        If `True`, the spatial location of the trace will be optimized by
        minimizing the residuals in a scene model compared to the data in
        the first integration of ``input_model``.
    model_nod_pair : bool, optional
        If `True`, and if background subtraction has taken place, a negative
        PSF will be modeled at the mirrored spatial location of the positive
        trace.
    use_trace_model : bool, optional
        If `True` and a ``trace_model`` attribute is present in the data,
        the trace model will be directly used as the PSF profile instead
        of any reference file provided.
    median_profile : bool, optional
        If `True`, a median profile will be constructed from the input PSF
        reference data and used instead of the full wavelength-dependent model.
        This may be useful in the case of trace models constructed from the
        data with poor signal-to-noise in some regions of the spectrum. Ignored
        if the input PSF reference is a `~stdatamodels.jwst.datamodels.SpecPsfModel`.
    oversample : float or None, optional
        Spatial pixel scaling factor, compared to detector scale. If not provided,
        input is assumed to be unchanged from detector scale.

    Returns
    -------
    profile : ndarray
        Spatial profile matching the input data.
    lower_limit : int
        Lower limit of the aperture in the cross-dispersion direction.
        For PSF profiles, this is always set to the lower edge of the bounding box,
        since the full array may have non-zero weight.
    upper_limit : int
        Upper limit of the aperture in the cross-dispersion direction.
        For PSF profiles, this is always set to the upper edge of the bounding box,
        since the full array may have non-zero weight.
    """
    # Get the data cutout
    data_shape = input_model.data.shape[-2:]
    dispaxis = input_model.meta.wcsinfo.dispersion_direction
    wcs = input_model.meta.wcs
    bbox = wcs.bounding_box

    y0 = int(np.ceil(bbox[1][0]))
    y1 = int(np.ceil(bbox[1][1]))
    x0 = int(np.ceil(bbox[0][0]))
    x1 = int(np.ceil(bbox[0][1]))
    if dispaxis == HORIZONTAL:
        limits = (y0, y1)
    else:
        limits = (x0, x1)

    if input_model.data.ndim == 3:
        # use the first integration only
        cutout = input_model.data[0, y0:y1, x0:x1]
        cutout_var = input_model.var_rnoise[0, y0:y1, x0:x1]
    else:
        cutout = input_model.data[y0:y1, x0:x1]
        cutout_var = input_model.var_rnoise[y0:y1, x0:x1]
    cutout_wl = wl_array[y0:y1, x0:x1]

    # Get an index grid for the data cutout
    cutout_shape = cutout.shape
    _y, _x = np.mgrid[: cutout_shape[0], : cutout_shape[1]]

    # Get the nominal center of the cutout
    middle_disp, middle_xdisp, middle_wl = middle_from_wcs(wcs, bbox, dispaxis)

    # Read in reference file or trace model
    if use_trace_model:
        if getattr(input_model, "trace_model", None) is None:
            raise ValueError("No trace model found in input")
        log.info("Using input trace model as the profile")
        psf_model = input_model.trace_model
    else:
        slit_name = getattr(input_model, "name", None)
        psf_model = open_psf(psf_ref_name, slit_name)

    # Check for trace model style psf
    exp_type = input_model.meta.exposure.type
    if not hasattr(psf_model, "wave"):
        if psf_model.shape == data_shape:
            # Ignore any negative data in the model
            psf_model[psf_model < 0] = 0.0
        else:
            raise TypeError(
                f"PSF file {psf_ref_name} could not be read as SpecPsfModel or "
                f"interpreted as a trace model matching the data."
            )

        # Trace model PSF: matches input data shape and size
        psf_data = psf_model[y0:y1, x0:x1]
        psf_subpix = 1.0
        wave_idx = None

        # Make a median profile by collapsing along spatial coordinates:
        # needs slit coordinates for the cutout array
        if exp_type.startswith("MIR"):
            alpha, _, _ = wcs.transform(wcs.available_frames[0], "alpha_beta", _x + x0, _y + y0)
        elif exp_type.startswith("NRS"):
            _, alpha, _ = wcs.transform(wcs.available_frames[0], "slit_frame", _x + x0, _y + y0)
        else:
            raise ValueError("Unsupported exposure type")
        medprof, psf_center_col, psf_center_row = _median_profile_from_trace(
            psf_data, alpha, dispaxis
        )

        # If desired, replace the psf data with the median profile, mapped onto the array
        if median_profile:
            psf_data = medprof

        # Take the PSF center from the median profile at the middle dispersion location
        if dispaxis == HORIZONTAL:
            psf_center_row = psf_center_row[int(np.round(middle_disp))]
        else:
            psf_center_col = psf_center_col[int(np.round(middle_disp))]

    else:
        # Reference file PSF: 1D wavelengths, typically oversampled
        psf_data = psf_model.data
        psf_subpix = psf_model.subpix
        psf_center_row = psf_model.center_row
        psf_center_col = psf_model.center_col

        # Account for any input data scaling, compared to detector scale
        if oversample is not None:
            psf_subpix /= oversample

        # Get the effective index into the 1D PSF wavelengths from the data wavelengths
        psf_wave = psf_model.wave
        sort_idx = np.argsort(psf_wave)
        valid_wave = np.isfinite(psf_wave[sort_idx])
        wave_idx = np.interp(
            cutout_wl,
            psf_wave[sort_idx][valid_wave],
            sort_idx[valid_wave],
            left=np.nan,
            right=np.nan,
        )

        if median_profile:
            log.warning("Median profile parameter is ignored for PSF reference files.")

        # There shouldn't be any negative data in PSF models, but ignore any present,
        # just in case.
        psf_data[psf_data < 0] = 0.0

    # Normalize the PSF at each wavelength and scale to pixel size for flux conservation
    _normalize_profile(psf_data, dispaxis)
    psf_data *= psf_subpix

    if trace is None:
        # Don't try to model a negative pair if we don't have a trace to start
        if model_nod_pair:
            log.warning("Cannot model a negative nod without position information")
            model_nod_pair = False

        # Set the location to the middle of the cross-dispersion
        # all the way across the array
        location = middle_xdisp
        if dispaxis == HORIZONTAL:
            trace = trace_from_wcs(
                exp_type, data_shape, bbox, wcs, middle_disp, middle_xdisp, dispaxis
            )
        else:
            trace = trace_from_wcs(
                exp_type, data_shape, bbox, wcs, middle_xdisp, middle_disp, dispaxis
            )

    else:
        # Nominal location from the middle dispersion point
        location = trace[int(np.round(middle_disp))]

    # For trace model style PSF, the trace shape is encoded in psf data:
    # set the additional trace to a flat array at the source location.
    if wave_idx is None:
        trace[:] = location

    # Trim the trace to the data cutout
    if dispaxis == HORIZONTAL:
        trace = trace[x0:x1]
    else:
        trace = trace[y0:y1]

    # Check if we need to add a negative nod pair trace
    nod_offset = None
    if model_nod_pair:
        nod_subtracted = str(input_model.meta.cal_step.bkg_subtract) == "COMPLETE"
        pattype_ok = str(input_model.meta.dither.primary_type) in NOD_PAIR_PATTERN
        if not nod_subtracted:
            log.info("Input data was not nod-subtracted. A negative trace will not be modeled.")
        elif not pattype_ok:
            log.info("Input data was not a two-point nod. A negative trace will not be modeled.")
        else:
            nod_center = nod_pair_location(input_model, middle_wl)
            if np.isnan(nod_center) or (np.abs(location - nod_center) < 2):
                log.warning("Nod center could not be estimated from the WCS.")
                log.warning("The negative nod will not be modeled.")
            else:
                if not optimize_shifts:
                    log.warning("Negative nod locations are currently approximations only.")
                    log.warning(
                        "PSF location optimization is recommended when negative nods are modeled."
                    )
                nod_offset = location - nod_center

    # Scale the trace location to the subsampled psf and
    # add the wavelength and spatial shifts to the coordinates to map to
    if use_trace_model:
        # No shift needed: the trace model should match the location closely
        psf_shift = np.zeros_like(trace)
    else:
        psf_location = trace - bbox[0][0]
        if dispaxis == HORIZONTAL:
            psf_shift = psf_center_row - (psf_location * psf_subpix)
        else:
            psf_shift = psf_center_col - (psf_location * psf_subpix)

    if dispaxis == HORIZONTAL:
        if wave_idx is not None:
            xidx = wave_idx
        else:
            xidx = _x
        yidx = _y * psf_subpix + psf_shift
    else:
        xidx = _x * psf_subpix + psf_shift[:, None]
        if wave_idx is not None:
            yidx = wave_idx
        else:
            yidx = _y

    # If desired, add additional spatial shifts to the starting locations of
    # the primary trace (and negative nod pair trace if necessary)
    if optimize_shifts:
        log.info("Optimizing trace locations")
        if nod_offset is None:
            (extra_shift,) = optimize.minimize(
                _profile_residual,
                [0.0],
                (cutout, cutout_var, xidx, yidx, psf_subpix, psf_data, dispaxis),
                method="Nelder-Mead",
            ).x
        else:
            extra_shift, nod_offset = optimize.minimize(
                _profile_residual,
                [0.0, nod_offset],
                (cutout, cutout_var, xidx, yidx, psf_subpix, psf_data, dispaxis),
                method="Nelder-Mead",
            ).x
        location -= extra_shift
    else:
        extra_shift = 0.0

    log.info(f"Centering profile on spectrum at {location:.2f}, wavelength {middle_wl:.2f}")
    if nod_offset is not None:
        log.info(
            f"Also modeling a negative trace at {location - nod_offset:.2f} "
            f"(offset: {nod_offset:.2f})"
        )

    # Make a spatial profile from the shifted PSF data
    sprofiles = _make_cutout_profile(
        xidx,
        yidx,
        psf_subpix,
        psf_data,
        dispaxis,
        extra_shift=extra_shift,
        nod_offset=nod_offset,
    )

    # Make the output profile, matching the input data
    output_y = _y + y0
    output_x = _x + x0
    valid = (output_y >= 0) & (output_y < y1) & (output_x >= 0) & (output_x < x1)
    profiles = []
    for sprofile in sprofiles:
        profile = np.full(data_shape, 0.0)
        profile[output_y[valid], output_x[valid]] = sprofile[valid]
        profiles.append(profile)

    return profiles, *limits
