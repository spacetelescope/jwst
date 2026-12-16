"""Dark-current subtraction using JWST data models directly."""

import logging
import warnings

import numpy as np
from stdatamodels.jwst import datamodels

log = logging.getLogger(__name__)

__all__ = [
    "average_dark_frames_3d",
    "average_dark_frames_4d",
    "do_correction",
    "extrapolate_dark",
    "subtract_dark",
]


def _new_dark(dark_model, data, nframes, ngroups, groupgap):
    """
    Build an averaged dark reference with the source reference metadata.

    Parameters
    ----------
    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        The input dark model on which to create a new dark model.
    data : ndarray
        The data from the inputted ramp model.
    nframes : int
        The number of frames in a group.
    ngroups : int
        The number of groups in an integration.
    groupgap : int
        The number of skipped frames between groups.

    Returns
    -------
    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        The new dark model to return to the step, if desired.
    """
    cls = datamodels.DarkMIRIModel if data.ndim == 4 else datamodels.DarkModel
    result = cls(data=data, dq=np.array(dark_model.dq, copy=True))
    result.update(dark_model)
    result.meta.exposure.nframes = nframes
    result.meta.exposure.ngroups = ngroups
    result.meta.exposure.groupgap = groupgap
    return result


def do_correction(science_model, dark_model, dark_output=None):
    """
    Return a corrected RampModel and optionally a processed dark model.

    Perform dark-current subtraction on JWST data models. The science input
    is not modified. Dark extrapolation modifies the reference. ``dark_output``
    controls whether the processed dark model is returned; the caller is
    responsible for saving it.

    Parameters
    ----------
    science_model : ~stdatamodels.jwst.datamodels.RampModel
        Input ramp model.

    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        Input dark model.

    dark_output : str
        String of path where output dark model is to be saved.

    Returns
    -------
    output : ~stdatamodels.jwst.datamodels.RampModel
        Processed ramp model.

    processed_dark : `~stdatamodels.jwst.datamodels.DarkModel` or \
                     `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        New dark model with averaged frames
    """
    sci_nints, sci_ngroups = science_model.data.shape[:2]
    sci_nframes = science_model.meta.exposure.nframes
    sci_groupgap = science_model.meta.exposure.groupgap
    drk_nints = dark_model.data.shape[0] if dark_model.data.ndim == 4 else 1
    drk_ngroups = (
        dark_model.data.shape[1] if dark_model.data.ndim == 4 else dark_model.data.shape[0]
    )
    drk_nframes = dark_model.meta.exposure.nframes
    drk_groupgap = dark_model.meta.exposure.groupgap

    log.info(
        "Science data nints=%d, ngroups=%d, nframes=%d, groupgap=%d",
        sci_nints,
        sci_ngroups,
        sci_nframes,
        sci_groupgap,
    )
    log.info(
        "Dark data nints=%d, ngroups=%d, nframes=%d, groupgap=%d",
        drk_nints,
        drk_ngroups,
        drk_nframes,
        drk_groupgap,
    )

    # Check compatibility before doing any work on the dark reference.
    if drk_nframes > sci_nframes or drk_groupgap > sci_groupgap:
        log.warning(
            "The value of nframes or groupgap in the dark data is "
            "greater than that of the science data. "
            "Input will be returned without subtracting dark current."
        )
        output = science_model.copy()
        output.meta.cal_step.dark_sub = "SKIPPED"
        return output, None

    # Preserve the original extrapolation side effect expected by callers.
    working_dark = dark_model
    sci_total_frames = sci_ngroups * sci_nframes + (sci_ngroups - 1) * sci_groupgap
    drk_total_frames = drk_ngroups * drk_nframes + (drk_ngroups - 1) * drk_groupgap
    if sci_total_frames > drk_total_frames:
        log.warning("Not enough data in dark reference file to match to science data.")
        log.warning("Dark reference will be extrapolated to match length of science file.")
        frames_to_extrapolate = sci_total_frames - drk_total_frames
        groups_to_extrapolate = int(
            np.ceil((frames_to_extrapolate + drk_groupgap) / (drk_nframes + drk_groupgap))
        )
        extrapolate_dark(working_dark, groups_to_extrapolate)

    # The original routine replaced NaNs in the reference before subtraction.
    working_dark.data[np.isnan(working_dark.data)] = 0.0
    if sci_nframes == drk_nframes and sci_groupgap == drk_groupgap:
        processed_dark = working_dark
    elif working_dark.data.ndim == 4:
        processed_dark = average_dark_frames_4d(
            working_dark, sci_nints, sci_ngroups, sci_nframes, sci_groupgap
        )
    else:
        processed_dark = average_dark_frames_3d(
            working_dark, sci_ngroups, sci_nframes, sci_groupgap
        )

    output = subtract_dark(science_model, processed_dark)
    output.meta.cal_step.dark_sub = "COMPLETE"
    return output, processed_dark if dark_output is not None else None


def average_dark_frames_3d(dark_model, ngroups, nframes, groupgap):
    """
    Average a 3D dark reference to the science group structure.

    Parameters
    ----------
    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        Input dark model.
    ngroups : int
        The number of groups in an integration.
    nframes : int
        The number of frames in a group.
    groupgap : int
        The number of skipped frames between groups.

    Returns
    -------
    DarkModel : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        New dark model with averaged frames
    """
    source = dark_model.data
    data = np.zeros((ngroups, *source.shape[1:]), dtype=np.float32)

    # Loop over the groups of the input science data, copying or
    # averaging the dark frames to match the group structure
    start = 0
    for group in range(ngroups):
        end = start + nframes
        if nframes == 1:
            # If only 1 frame, just copy the dark frames.
            log.debug("copy dark frame %d", start)
            data[group] = source[start]
        else:
            # Otherwise generate new group by taking the mean of the SCI array nframes.
            log.debug("average dark frames %d to %d", start + 1, end)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
                warnings.filterwarnings("ignore", "invalid value", RuntimeWarning)
                data[group] = source[start:end].mean(axis=0)
        start = end + groupgap

    return _new_dark(dark_model, data, nframes, ngroups, groupgap)


def average_dark_frames_4d(dark_model, nints, ngroups, nframes, groupgap):
    """
    Average integration-dependent MIRI dark frames.

    Parameters
    ----------
    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        Input dark model.
    nints : int
        The number of integrations in an exposure
    ngroups : int
        The number of groups in an integration.
    nframes : int
        The number of frames in a group.
    groupgap : int
        The number of skipped frames between groups.

    Returns
    -------
    DarkModel : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        New dark model with averaged frames
    """
    source = dark_model.data
    dint = source.shape[0]
    data = np.zeros((dint, ngroups, *source.shape[2:]), dtype=np.float32)

    # Loop over valid integrations in dark reference file
    # Loop over the groups of the input science data, copying or
    # averaging the dark frames to match the group structure
    for it in range(min(dint, nints)):
        start = 0
        for group in range(ngroups):
            end = start + nframes
            if nframes == 1:
                # If there's only 1 frame per group, just copy the dark frames
                log.debug("copy dark frame %d", start)
                data[it, group] = source[it, start]
            else:
                # Otherwise average nframes into a new group: take the mean of
                # the SCI arrays and the quadratic sum of the ERR arrays.
                log.debug("average dark frames %d to %d", start + 1, end)
                data[it, group] = source[it, start:end].mean(axis=0)
            start = end + groupgap
    return _new_dark(dark_model, data, nframes, ngroups, groupgap)


def subtract_dark(science_model, dark_model):
    """
    Subtract dark signal and propagate reference DQ into pixel DQ.

    Parameters
    ----------
    science_model : ~stdatamodels.jwst.datamodels.RampModel
        Input ramp model.

    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        Input dark model.

    Returns
    -------
    output : ~stdatamodels.jwst.datamodels.RampModel
        The processed ramp model with the dark current subtracted.
    """
    output = science_model.copy()
    science = science_model.data
    dark = dark_model.data
    int_start = science_model.meta.exposure.integration_start

    if int_start is None:
        int_start = 1

    dark_nints = dark.shape[0] if dark.ndim == 4 else 1
    if dark.ndim == 4:
        # MIRI dark reference file has a DQ plane for each integration,
        # so we collapse the dark DQ planes into a single 2-D array
        darkdq = np.array(dark_model.dq[0, 0], copy=True)
        for i in range(1, dark_nints):
            darkdq = np.bitwise_or(darkdq, dark_model.dq[i, 0])
    else:
        # All other instruments have a single 2D dark DQ array
        darkdq = dark_model.dq

    output.pixeldq = np.bitwise_or(science_model.pixeldq, darkdq)

    # Loop over all integrations in input science data
    for i in range(science.shape[0]):
        if dark.ndim == 4:
            # MIRI data
            # Apply the first dark_nints-1 integrations from the dark ref file
            # to the first few science integrations. There's an additional
            # check of the starting integration number in case the science
            # data are segmented.
            #
            # else
            #
            # For science integrations beyond the number of
            # dark integrations, use the last dark integration
            dark_sci = dark[i] if i < dark_nints and int_start == 1 else dark[-1]
        else:
            # Use single-integration dark data
            dark_sci = dark

        for j in range(science.shape[1]):
            # subtract the dark from the science data
            output.data[i, j] = science[i, j] - dark_sci[j]

    return output


def extrapolate_dark(dark_model, ngroups):
    """
    Extend a 3D or 4D dark reference in place by ``ngroups``.

    Extrapolate a dark data array to cover the specified additional
    number of groups.

    Modifies the dark_data input in-place; dark_data.data may be
    4-dimensional, as MIRI uses multi-integration darks, or
    3-dimensional single integration darks for NIR instruments.

    Parameters
    ----------
    dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                `~stdatamodels.jwst.datamodels.DarkMIRIModel`
        Input dark model.
    ngroups : int
        The number of groups in an integration.
    """

    def _extrapolate_int(arr, count):
        """
        Extrapolate using rate derived from difference of last two groups.

        Parameters
        ----------
        arr : ndarray
            Dark array to extrapolate.
        count : int
            The number of groups to add to the dark array's ngroups.

        Returns
        -------
        arr : ndarray
            Extrapolated array.
        """
        rate = arr[-1] - arr[-2]
        extra = np.arange(1, count + 1).reshape(-1, 1, 1) * rate + arr[-1]
        return np.concatenate((arr, extra))

    if ngroups <= 0:
        return

    data = dark_model.data
    if data.ndim == 4:
        result = np.stack([_extrapolate_int(integration, ngroups) for integration in data])
    else:
        result = _extrapolate_int(data, ngroups)

    dark_model.data = result
    dark_model.meta.exposure.ngroups += ngroups
