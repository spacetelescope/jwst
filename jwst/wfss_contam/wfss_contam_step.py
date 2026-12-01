import logging
import warnings
from pathlib import Path

from stdatamodels.jwst import datamodels

from jwst.lib.suffix import remove_suffix
from jwst.stpipe import Step
from jwst.wfss_contam import wfss_contam

__all__ = ["WfssContamStep"]

log = logging.getLogger(__name__)


class WfssContamStep(Step):
    """Perform contamination correction of WFSS spectra."""

    class_alias = "wfss_contam"

    spec = """
        save_simulated_image = boolean(default=True)  # Save full-frame simulated image
        save_contam_images = boolean(default=None)  # Deprecated; has no effect
        maximum_cores = string(default='1')
        skip = boolean(default=True)
        orders = list(default=None)  # Spectral orders to process, e.g. 1, or 1,2,3
        magnitude_limit = float(default=None) # Isophotal AB magnitude limit for sources to be included in the contamination correction
        wl_oversample = integer(default=2) # oversampling factor for wavelength grid
        max_pixels_per_chunk = integer(default=5000) # max number of pixels to disperse at once
        polyfit_degree = integer(default=None)  # Degree of polynomial fit to spectral shape
        n_iterations = integer(default=1)  # Number of contamination-correction iterations
        l2_alpha = float(default=0.1)  # L2 regularization strength for polynomial spectral fit
        rejection_threshold = float(default=0.1)  # Threshold for rejecting polynomial fits based on fitted constant term coefficient
        interp_spacing = integer(default=None)  # Spacing of grid points per spatial axis for the trace lookup table; None disables spatial interpolation and uses the full transform at every pixel
        interp_wl_oversample = float(default=None)  # Oversampling factor for the trace lookup table's wavelength grid; None matches the grid specified by wl_oversample
        save_pdt = boolean(default=False)  # Save pixel dispersion tables for reuse
        force_recompute_pdt = boolean(default=False)  # Ignore any existing pixel dispersion table cache
        pdt_directory = string(default=None)  # Location to save PDT files. Defaults to <input root>_pdt under output_dir
    """  # noqa: E501

    reference_file_types = ["photom", "wavelengthrange"]

    def process(self, input_data):
        """
        Run the WFSS contamination correction step.

        Parameters
        ----------
        input_data : str or `~stdatamodels.jwst.datamodels.MultiSlitModel`
            The input file name or data model containing 2-D cutouts for
            each identified source.

        Returns
        -------
        output_model : `~stdatamodels.jwst.datamodels.MultiSlitModel`
            A datamodel containing contamination-corrected source cutouts,
            simulated cutouts, and contamination estimates.
        """
        if self.save_contam_images is not None:
            msg = (
                "The 'save_contam_images' parameter is deprecated and has no effect. "
                "It will be removed in a future release, and attempting to specify it will "
                "raise an error."
            )
            warnings.warn(msg, DeprecationWarning, stacklevel=2)
            log.warning(msg)

        output_model = self.prepare_output(input_data, open_as_type=datamodels.MultiSlitModel)
        pdt_directory = self.pdt_directory
        if pdt_directory is None:
            stem = Path(output_model.meta.filename or "wfss").stem
            pdt_directory = Path(self.output_dir or ".") / f"{remove_suffix(stem)[0]}_pdt"
        load_pdt = not self.force_recompute_pdt and Path(pdt_directory).is_dir()

        # Get the wavelengthrange ref file
        waverange_ref = self.get_reference_file(output_model, "wavelengthrange")
        log.info(f"Using WAVELENGTHRANGE reference file {waverange_ref}")

        # Get the photom ref file
        photom_ref = self.get_reference_file(output_model, "photom")
        log.info(f"Using PHOTOM reference file {photom_ref}")

        # Get requested orders
        orders = [int(o) for o in self.orders] if self.orders else None

        with (
            datamodels.WavelengthrangeModel(waverange_ref) as waverange_model,
            datamodels.open(photom_ref) as photom_model,
        ):
            result, simul = wfss_contam.contam_corr(
                output_model,
                waverange_model,
                photom_model,
                self.maximum_cores,
                orders=orders,
                magnitude_limit=self.magnitude_limit,
                oversample_factor=self.wl_oversample,
                max_pixels_per_chunk=self.max_pixels_per_chunk,
                polyfit_degree=self.polyfit_degree,
                n_iterations=self.n_iterations,
                l2_alpha=self.l2_alpha,
                rejection_threshold=self.rejection_threshold,
                interp_spacing=self.interp_spacing,
                interp_wl_oversample=self.interp_wl_oversample,
                save_pdt=self.save_pdt,
                load_pdt=load_pdt,
                pdt_directory=pdt_directory,
            )
        if simul is None:
            # Input model is returned as result, no intermediate models created
            output_model.meta.cal_step.wfss_contam = "SKIPPED"
            return output_model

        # Save intermediate results, if requested
        if self.save_simulated_image:
            simul_path = self.save_model(simul, suffix="simul", force=True)
            log.info(f'Full-frame simulated grism image saved to "{simul_path}"')
        simul.close()

        # If the step succeeded, it created a new output model, so
        # close the input if it was opened here.
        if output_model is not input_data:
            output_model.close()

        result.update(output_model)
        return result
