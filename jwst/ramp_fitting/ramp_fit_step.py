"""Fit ramps creating an ImageModel and CubeModel from RampModel."""

import logging

import numpy as np
from stcal.ramp_fitting import ramp_fit
from stcal.ramp_fitting.likely_fit import LIKELY_MIN_NGROUPS
from stdatamodels.jwst import datamodels
from stdatamodels.jwst.datamodels import dqflags

from jwst.lib import reffile_utils
from jwst.stpipe import Step

log = logging.getLogger(__name__)

__all__ = ["RampFitStep"]


def get_reference_file_subarrays(model, readnoise_model, gain_model):
    """
    Get read noise and gain reference arrays.

    Get readnoise array for calculation of variance of noiseless ramps, and
    the gain array in case optimal weighting is to be done. The returned
    readnoise has been multiplied by the gain.

    Parameters
    ----------
    model : `~stdatamodels.jwst.datamodels.RampModel`
        Input data model.
    readnoise_model : `~stdatamodels.jwst.datamodels.ReadnoiseModel`
        Readnoise for all pixels.
    gain_model : `~stdatamodels.jwst.datamodels.GainModel`
        Gain for all pixels.

    Returns
    -------
    readnoise_2d : ndarray
        Readnoise 2D subarray
    gain_2d : ndarray
        Gain 2D subarray
    """
    if reffile_utils.ref_matches_sci(model, gain_model):
        gain_2d = gain_model.data
    else:
        log.info("Extracting gain subarray to match science data")
        gain_2d = reffile_utils.get_subarray_model(model, gain_model).data

    if reffile_utils.ref_matches_sci(model, readnoise_model):
        readnoise_2d = readnoise_model.data
    else:
        log.info("Extracting readnoise subarray to match science data")
        readnoise_2d = reffile_utils.get_subarray_model(model, readnoise_model).data

    return readnoise_2d, gain_2d


def create_image_model(input_model, image_info):
    """
    Create an ImageModel from the computed arrays from ramp_fit.

    Parameters
    ----------
    input_model : `~stdatamodels.jwst.datamodels.RampModel`
        Input ramp model for which the output image model is created.
    image_info : tuple
        The ramp fitting arrays needed for the image model.

    Returns
    -------
    out_model : `~stdatamodels.jwst.datamodels.ImageModel`
        The output image model to be returned from the ramp_fit step.
    """
    # Create output datamodel
    out_model = datamodels.ImageModel(image_info["slope"].shape)

    # ... and add all keys from input
    out_model.update(input_model)

    # Populate with output arrays
    out_model.data = image_info["slope"]
    out_model.dq = image_info["dq"]
    out_model.var_poisson = image_info["var_poisson"]
    out_model.var_rnoise = image_info["var_rnoise"]
    out_model.err = image_info["err"]

    return out_model


def create_integration_model(input_model, integ_info, int_times, int_times_stripe=None):
    """
    Create an ImageModel from the computed arrays from ramp_fit.

    Parameters
    ----------
    input_model : `~stdatamodels.jwst.datamodels.RampModel`
        Input ramp model for which the output cube model is created.
    integ_info : tuple
        The ramp fitting arrays needed for the cube model for each integration.
    int_times : `~astropy.io.fits.FITS_rec` or None
        Integration times.
    int_times_stripe : `~astropy.io.fits.FITS_rec` or None
        Integration times table for superstripe data.

    Returns
    -------
    int_model : `~stdatamodels.jwst.datamodels.CubeModel`
        The output cube model to be returned from the ramp_fit step.
    """
    # Create output datamodel
    int_model = datamodels.CubeModel(integ_info["slope"].shape)

    # ... and add all keys from input
    int_model.update(input_model)

    # Populate with output arrays
    int_model.data = integ_info["slope"]
    int_model.dq = integ_info["dq"]
    int_model.var_poisson = integ_info["var_poisson"]
    int_model.var_rnoise = integ_info["var_rnoise"]
    int_model.err = integ_info["err"]
    int_model.int_times = int_times
    if int_times_stripe is not None and len(int_times_stripe) > 0:
        int_model.int_times_stripe = int_times_stripe

    return int_model


def create_optional_results_model(input_model, opt_info):
    """
    Create an ImageModel from the computed arrays from ramp_fit.

    Parameters
    ----------
    input_model : `~stdatamodels.jwst.datamodels.RampModel`
        The input ramp model used to create the optional results product.
    opt_info : tuple
        The ramp fitting arrays needed for the output model.

    Returns
    -------
    opt_model : `~stdatamodels.jwst.datamodels.RampFitOutputModel`
        The optional output model to be returned from the ramp_fit step.
    """
    opt_model = datamodels.RampFitOutputModel(
        slope=opt_info["slope"],
        sigslope=opt_info["sigslope"],
        var_poisson=opt_info["var_poisson"],
        var_rnoise=opt_info["var_rnoise"],
        yint=opt_info["yint"],
        sigyint=opt_info["sigyint"],
        pedestal=opt_info["pedestal"],
        weights=opt_info["weights"],
        crmag=opt_info["crmag"],
    )

    opt_model.meta.filename = input_model.meta.filename
    opt_model.update(input_model)  # ... and add all keys from input

    return opt_model


class RampFitStep(Step):
    """Fit ramp data to determine the mean count rate."""

    class_alias = "ramp_fit"

    spec = """
        algorithm = option('OLS_C', 'LIKELY', default='OLS_C')
        save_opt = boolean(default=False) # Save optional output
        opt_name = string(default='')  # Override the default name for the optional output
        int_name = string(default='')  # Override the default name for the per-integration product.
        firstgroup = integer(default=None)   # Ignore groups before this one (zero indexed)
        lastgroup = integer(default=None)   # Ignore groups after this one (zero indexed)
        suppress_one_group = boolean(default=True)  # Suppress saturated ramps with good 0th group
        skip_jump_detect = boolean(default=False)  # Skip likelihood-based jump detection
        maximum_cores = string(default='1') # cores for multiprocessing. Can be an integer, 'half', 'quarter', or 'all'
        skip_jump_detect = boolean(default=False)  # Skip likelihood-based jump detection
    """  # noqa: E501

    weighting = "optimal"  # Only weighting allowed for Build 7.1

    reference_file_types = ["readnoise", "gain"]

    def process(self, step_input):
        """
        Fit ramps using the specified ramp fitting algorithm.

        Parameters
        ----------
        step_input : str or `~stdatamodels.jwst.datamodels.RampModel`
            The input file name or ramp model to fit the ramps.

        Returns
        -------
        out_model : `~stdatamodels.jwst.datamodels.ImageModel`
            The output 2-D image model with the fit ramps.

        int_model : `~stdatamodels.jwst.datamodels.CubeModel`
            The output 3-D image model with the fit ramps for each integration.
        """
        # Open the input data model
        result = self.prepare_output(step_input, open_as_type=datamodels.RampModel)

        max_cores = self.maximum_cores
        readnoise_filename = self.get_reference_file(result, "readnoise")
        gain_filename = self.get_reference_file(result, "gain")

        read_times = getattr(result.meta.exposure, "read_times", None)
        if read_times is not None and len(read_times) > 0 and self.algorithm.upper() != "LIKELY":
            log.warning("Setting the algorithm to LIKELY for unevenly sampled exposure")
            self.algorithm = "LIKELY"

        ngroups = result.data.shape[1]
        if self.algorithm.upper() == "LIKELY" and ngroups < LIKELY_MIN_NGROUPS:
            log.info(
                f"When selecting the LIKELY ramp fitting algorithm the"
                f" ngroups needs to be a minimum of {LIKELY_MIN_NGROUPS},"
                f" but ngroups = {ngroups}.  Due to this, the ramp fitting algorithm"
                f" is being changed to OLS_C"
            )
            self.algorithm = "OLS_C"

        log.info(f"Using READNOISE reference file: {readnoise_filename}")
        log.info(f"Using GAIN reference file: {gain_filename}")

        with (
            datamodels.ReadnoiseModel(readnoise_filename) as readnoise_model,
            datamodels.GainModel(gain_filename) as gain_model,
        ):
            # Try to retrieve the gain factor from the gain reference file.
            # If found, store it in the science model meta data, so that it's
            # available later in the gain_scale step, which avoids having to
            # load the gain ref file again in that step.
            if gain_model.meta.exposure.gain_factor is not None:
                result.meta.exposure.gain_factor = gain_model.meta.exposure.gain_factor

            # Get gain arrays, subarrays if desired.
            readnoise_2d, gain_2d = get_reference_file_subarrays(
                result, readnoise_model, gain_model
            )

        log.info(f"Using algorithm = {self.algorithm}")
        log.info(f"Using weighting = {self.weighting}")

        int_times = result.int_times

        if result.int_times_stripe is not None and len(result.int_times_stripe) > 0:
            int_times_stripe = result.int_times_stripe
        else:
            int_times_stripe = None

        # Set the DO_NOT_USE bit in the groupdq values for groups before firstgroup
        # and groups after lastgroup
        firstgroup = self.firstgroup
        lastgroup = self.lastgroup
        groupdqflags = dqflags.group

        if firstgroup is not None or lastgroup is not None:
            set_groupdq(firstgroup, lastgroup, ngroups, result.groupdq, groupdqflags)

        # Run ramp_fit(), ignoring all DO_NOT_USE groups, and return the
        # ramp fitting arrays for the ImageModel, the CubeModel, and the
        # RampFitOutputModel.
        image_info, integ_info, opt_info = ramp_fit.ramp_fit(
            result,
            self.save_opt,
            readnoise_2d,
            gain_2d,
            self.algorithm,
            self.weighting,
            max_cores,
            dqflags.pixel,
            suppress_one_group=self.suppress_one_group,
            skip_jump_detect=self.skip_jump_detect,
        )

        # Save the OLS_C optional fit product, if it exists.
        # It is created only if self.save_opt is True and the algorithm is OLS_C.
        if opt_info is not None:
            opt_model = create_optional_results_model(result, opt_info)
            if self.opt_name:
                filename = self.opt_name
            else:
                filename = result.meta.filename
            self.save_model(opt_model, "fitopt", output_file=filename, force=True)

        # For the LIKELY algorithm, save chi-square array.
        if self.save_opt and self.algorithm.lower() == "likely" and "chisq" in image_info:
            # Create output datamodel
            chisq_model = datamodels.ImageModel(image_info["chisq"].shape)
            chisq_model.update(result)
            chisq_model.data = image_info["chisq"]
            if self.opt_name:
                filename = self.opt_name
            else:
                filename = result.meta.filename
            self.save_model(chisq_model, "likely_chisq", output_file=filename, force=True)

        # Create models from possibly updated info
        out_model, int_model = None, None
        if image_info is not None and integ_info is not None:
            out_model = create_image_model(result, image_info)
            out_model.meta.bunit_data = "DN/s"
            out_model.meta.bunit_err = "DN/s"
            out_model.meta.cal_step.ramp_fit = "COMPLETE"
            if (result.meta.exposure.type in ["NRS_IFU", "MIR_MRS"]) or (
                result.meta.exposure.type in ["NRS_AUTOWAVE", "NRS_LAMP"]
                and result.meta.instrument.lamp_mode == "IFU"
            ):
                out_model = datamodels.IFUImageModel(out_model)

            int_model = create_integration_model(result, integ_info, int_times, int_times_stripe)
            int_model.meta.bunit_data = "DN/s"
            int_model.meta.bunit_err = "DN/s"
            int_model.meta.cal_step.ramp_fit = "COMPLETE"

        # The ramp model is no longer needed:
        # delete it if it is not the same as the step input
        if result is not step_input:
            del result

        return out_model, int_model


def set_groupdq(firstgroup, lastgroup, ngroups, groupdq, groupdqflags):
    """
    Set the groupdq flags based on the values of firstgroup and lastgroup.

    Parameters
    ----------
    firstgroup : int or None
        The first group to be used in the ramp fitting
    lastgroup : int or None
        The last group to be used in the ramp fitting
    ngroups : int
        The number of groups in the ramp
    groupdq : ndarray
        The groupdq array to be modified in place
    groupdqflags : dict
        The groupdq flags dict
    """
    dnu = groupdqflags["DO_NOT_USE"]
    if firstgroup is None:
        firstgroup = 0

    if lastgroup is None:
        lastgroup = ngroups - 1

    if firstgroup < 0:
        log.warning("first group < 0, reset to 0")
        firstgroup = 0

    if lastgroup >= ngroups:
        log.warning(f"Last group number >= #groups ({ngroups}), reset to {ngroups - 1}")

    if firstgroup >= lastgroup:
        log.warning(f"firstgroup ({firstgroup}) cannot be >= lastgroup ({lastgroup})")
        log.warning("Group selectors ignored")
        firstgroup = 0
        lastgroup = ngroups - 1

    if firstgroup > 0:
        groupdq[:, :firstgroup] = np.bitwise_or(groupdq[:, :firstgroup], dnu)

    if lastgroup < (ngroups - 1):
        groupdq[:, (lastgroup + 1) :] = np.bitwise_or(groupdq[:, (lastgroup + 1) :], dnu)
