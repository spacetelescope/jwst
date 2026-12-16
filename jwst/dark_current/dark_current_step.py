"""Perform dark current correction."""

import logging

import numpy as np
from stdatamodels.jwst import datamodels

from jwst.dark_current import dark_sub
from jwst.stpipe import Step

__all__ = ["DarkCurrentStep", "save_dark_data_as_dark_model"]

log = logging.getLogger(__name__)


class DarkCurrentStep(Step):
    """Subtract dark current from the input science data."""

    class_alias = "dark_current"
    spec = """
    dark_output = output_file(default = None) # Dark model or averaged dark subtracted
    average_dark_current = float(default=None) # Average dark current in e-/sec
    """
    reference_file_types = ["dark"]

    def process(self, step_input):
        """
        Perform the dark current subtraction step.

        Parameters
        ----------
        step_input : str or `~stdatamodels.jwst.datamodels.RampModel`
            Filename or input datamodel to be corrected.

        Returns
        -------
        out_ramp : `~stdatamodels.jwst.datamodels.RampModel`
            The science model with dark current subtracted from the data array.
        """
        result = self.prepare_output(step_input, open_as_type=datamodels.RampModel)
        dark_name = self.get_reference_file(result, "dark")
        log.info("Using DARK reference file %s", dark_name)
        if dark_name == "N/A":
            log.warning("No DARK reference file found")
            log.warning("Dark current step will be skipped")
            result.meta.cal_step.dark_sub = "SKIPPED"
            return result

        dark_output = self.dark_output
        if dark_output is not None:
            dark_output = self.make_output_path(basepath=dark_output, suffix=False)

        instrument = result.meta.instrument.name
        if instrument == "MIRI":
            dark_type = datamodels.DarkMIRIModel
        elif instrument == "NIRSPEC":
            dark_type = datamodels.DarkNirspecModel
        else:
            dark_type = datamodels.DarkModel

        with dark_type(dark_name) as dark_model:
            # Store user-defined average_dark_current in model, if provided
            # A user-defined value will take precedence over any value present
            # in dark reference file
            self.set_average_dark_current(result, dark_model)

            # Do correction
            out_ramp, processed_dark = dark_sub.do_correction(result, dark_model, dark_output)
            if processed_dark is not None and dark_output is not None:
                save_dark_data_as_dark_model(processed_dark, dark_output)
        return out_ramp

    def set_average_dark_current(self, input_model, dark_model):
        """
        Assign average dark current.

        Take the three possible locations specifying
        the average dark current and assign them to the
        input model, in priority order:

        1. Any value provided to the step parameter, either from
           the user or a parameter reference file
        2. The 2-D array stored in ``dark_model.average_dark_current``
        3. The scalar value stored in ``dark_model.meta.exposure.average_dark_current``

        Parameters
        ----------
        input_model : `~stdatamodels.jwst.datamodels.RampModel`
            The input datamodel containing the 4-D ramp array.
        dark_model : `~stdatamodels.jwst.datamodels.DarkModel` or \
                     `~stdatamodels.jwst.datamodels.DarkMIRIModel`
            The dark reference file datamodel.
        """
        if self.average_dark_current is not None:
            input_model.average_dark_current = (
                input_model.get_default("average_dark_current") + self.average_dark_current
            )
            log.info(
                "Using Poisson noise from average dark current %s e-/sec", self.average_dark_current
            )
        elif (
            dark_model.average_dark_current is None
            or np.sum(dark_model.average_dark_current) == 0.0
        ):
            scalar = dark_model.meta.exposure.average_dark_current
            if scalar is None:
                scalar = 0.0
            input_model.average_dark_current = (
                input_model.get_default("average_dark_current") + scalar
            )
        elif np.shape(input_model.average_dark_current) != np.shape(
            dark_model.average_dark_current
        ):
            log.warning("DarkModel average_dark_current does not match shape of data.")
            log.warning("Dark current from reference file cannot be applied.")
        else:
            input_model.average_dark_current = dark_model.average_dark_current


def save_dark_data_as_dark_model(dark_model, output_name):
    """
    Save an already-constructed, processed dark reference model.

    Parameters
    ----------
    dark_model : `~stdatamodels.jwst.datamodels.DarkMIRIModel` or \
                 `~stdatamodels.jwst.datamodels.DarkModel`
        The input dark model from reference.

    output_name : str
        The path name to write the output.
    """
    dark_model.save(output_name)
