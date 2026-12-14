import logging

import numpy as np
from astropy.table import Table, vstack
from stdatamodels.jwst import datamodels

from jwst.adaptive_trace_model import adaptive_trace_model_step
from jwst.extract_1d import extract_1d_step
from jwst.lib.pipe_utils import is_tso
from jwst.model_blender.blender import ModelBlender
from jwst.outlier_detection import outlier_detection_step
from jwst.photom import photom_step
from jwst.pixel_replace import pixel_replace_step
from jwst.stpipe import Pipeline
from jwst.stpipe.utilities import invariant_filename, summary_step_status
from jwst.tso_photometry import tso_photometry_step
from jwst.white_light import white_light_step

__all__ = ["Tso3Pipeline"]

log = logging.getLogger(__name__)


class Tso3Pipeline(Pipeline):
    """
    Apply level 3 processing to TSO-mode data from any JWST instrument.

    Included steps are: outlier_detection, tso_photometry, adaptive_trace_model,
    pixel_replace, extract_1d, photom, and white_light.
    """

    class_alias = "calwebb_tso3"

    spec = """
        save_results = boolean(default=True)  # Save output products by default
    """  # noqa: E501

    # Define alias to steps
    step_defs = {
        "outlier_detection": outlier_detection_step.OutlierDetectionStep,
        "tso_photometry": tso_photometry_step.TSOPhotometryStep,
        "adaptive_trace_model": adaptive_trace_model_step.AdaptiveTraceModelStep,
        "pixel_replace": pixel_replace_step.PixelReplaceStep,
        "extract_1d": extract_1d_step.Extract1dStep,
        "photom": photom_step.PhotomStep,
        "white_light": white_light_step.WhiteLightStep,
    }

    def process(self, input_data):
        """
        Run the TSO3Pipeline on the input association.

        Parameters
        ----------
        input_data : Level3 Association, json format
            The exposures to process.
        """
        log.info("Starting calwebb_tso3...")
        asn_exptypes = ["science"]

        input_models = self.prepare_output(input_data, asn_exptypes=asn_exptypes)

        # Sanity check the input data
        input_tsovisit = is_tso(input_models[0])
        if not input_tsovisit:
            log.error("INPUT DATA ARE NOT TSO MODE. ABORTING PROCESSING.")
            return

        # Overriding the Step.save_model method for the following steps.
        # These steps may save intermediate files, resulting in meta.filename
        # being modified. This can affect the filenames of subsequent
        # steps.
        self.outlier_detection.save_model = invariant_filename(self.outlier_detection.save_model)
        self.pixel_replace.save_model = invariant_filename(self.pixel_replace.save_model)
        self.adaptive_trace_model.save_model = invariant_filename(
            self.adaptive_trace_model.save_model
        )

        if self.output_file is None:
            self.output_file = input_models.asn_table["products"][0]["name"]

        # This asn_id assignment is important as it allows outlier detection
        # to know the asn_id since that step receives the cube as input.
        self.asn_id = input_models.asn_table["asn_id"]
        self.outlier_detection.mode = "tso"

        # Input may consist of multiple exposures, so loop over each of them
        input_exptype = None
        for i, cube in enumerate(input_models):
            if input_exptype is None:
                input_exptype = cube.meta.exposure.type

            # Can't do outlier detection if there isn't a stack of images
            if len(cube.data.shape) < 3:
                log.warning("Input data are 2D; skipping outlier_detection")
                break

            log.info("Performing outlier detection on input images ...")
            cube = self.outlier_detection.run(cube)

            # Save crfints products
            if cube.meta.cal_step.outlier_detection == "COMPLETE":
                log.info("Saving crfints products with updated DQ arrays ...")
                # preserve output filename
                original_filename = cube.meta.filename

                # ensure output filename will not have duplicate asn_id
                if self.asn_id is not None and "_" + self.asn_id in original_filename:
                    original_filename = original_filename.replace("_" + self.asn_id, "")
                self.save_model(
                    cube, output_file=original_filename, suffix="crfints", asn_id=self.asn_id
                )
                cube.meta.filename = original_filename
            input_models[i] = cube

        # Create final photometry results as a single output
        # regardless of how many input members there may be
        phot_result_list = []

        # Imaging
        if input_exptype == "NRC_TSIMAGE" or (input_exptype == "MIR_IMAGE" and input_tsovisit):
            # Create name for extracted photometry (Level 3) product
            phot_tab_suffix = "phot"

            for cube in input_models:
                # Extract Photometry from imaging data
                phot_result_list.append(self.tso_photometry.run(cube))

        # Spectroscopy
        else:
            # Create name for extracted white-light (Level 3) product
            phot_tab_suffix = "whtlt"

            # Working with spectroscopic TSO data;
            # define output for x1d (level 3) products
            x1d_result = datamodels.TSOMultiSpecModel()
            x1d_result.update(input_models[0], only="PRIMARY")
            nint = input_models[0].meta.exposure.nints
            int_times_dtype = x1d_result.get_dtype("int_times")
            x1d_result.int_times = np.zeros((nint,), dtype=int_times_dtype)

            nstripe = 0
            stripe_times = getattr(input_models[0], "int_times_stripe", None)
            if stripe_times is not None and len(stripe_times) > 0:
                # Pad stripe table with zeros if the input has fewer than nrows.
                # Copying metadata preserves units
                nstripe = np.max(stripe_times["stripe_number"])
                nrows = nint * nstripe
                output_stripe_times = Table(
                    [
                        column.copy(data=np.zeros((nrows, *column.shape[1:]), dtype=column.dtype))
                        for column in stripe_times.itercols()
                    ],
                    meta=stripe_times.meta,
                )
                ncopy = min(len(stripe_times), nrows)
                output_stripe_times[:ncopy] = stripe_times[:ncopy]
                x1d_result.int_times_stripe = output_stripe_times

            # Remove source_type from the output model, if it exists, to prevent
            # the creation of an empty SCI extension just for that keyword.
            x1d_result.meta.target.source_type = None

            # For each exposure in the TSO...
            atm_status = []
            pr_status = []
            blender = ModelBlender()
            for cube in input_models:
                # model the spectral trace
                cube = self.adaptive_trace_model.run(cube)
                atm_status.append(cube.meta.cal_step.adaptive_trace_model)

                # interpolate pixels that have a NaN value
                cube = self.pixel_replace.run(cube)
                pr_status.append(cube.meta.cal_step.pixel_replace)

                # Process spectroscopic TSO data
                # extract 1D
                log.info("Extracting 1-D spectra ...")
                result = self.extract_1d.run(cube)
                for row in cube.int_times:
                    # Subtract one to assign 1-indexed int_nums to int_times array locations
                    x1d_result.int_times[row[0] - 1] = row

                cube_stripe_times = getattr(cube, "int_times_stripe", None)
                if nstripe > 0 and cube_stripe_times is not None:
                    for row in cube_stripe_times:
                        idx = (row[0] - 1) * nstripe + row[1] - 1
                        x1d_result.int_times_stripe[idx] = row

                # SOSS F277W may return None - don't bother with that
                if (result is None) or (result.meta.cal_step.extract_1d == "SKIPPED"):
                    continue

                if input_exptype == "NIS_SOSS":
                    # SOSS data have yet to be photometrically calibrated
                    # Calibrate 1D spectra here.
                    result = self.photom.run(result)

                x1d_result.spec.extend(result.spec)
                blender.accumulate(result)

            # Skip remaining processing if no spectra were extracted
            if len(x1d_result.spec) == 0:
                log.warning("extract_1d step could not be completed for any integrations")
                log.warning("x1dints products will not be created.")
            else:
                # perform white-light photometry on all 1d extracted data
                log.info("Performing white-light photometry")
                phot_result_list.append(self.white_light.run(x1d_result))

                # Update blended metadata
                blender.finalize_model(x1d_result)

                # Update some metadata from the association
                x1d_result.meta.asn.pool_name = input_models.asn_table["asn_pool"]
                x1d_result.meta.asn.table_name = input_models.asn_table_name

                # Update cal step status for optional steps
                x1d_result.meta.cal_step.adaptive_trace_model = summary_step_status(atm_status)
                x1d_result.meta.cal_step.pixel_replace = summary_step_status(pr_status)

                # Set S_REGION to allow the x1dints file to show up in MAST spatial queries
                self._populate_tso_spectral_sregion(x1d_result, input_models)

                # Save the final x1d Multispec model
                self.save_model(x1d_result, suffix="x1dints")

        # Done with all the inputs
        if input_models is not input_data:
            input_models.close()

        # Check for all null photometry results before saving
        all_none = np.all([(x is None) for x in phot_result_list])
        if all_none:
            log.warning("Could not create a photometric catalog; all results are null")
        else:
            # Otherwise, save results to a photometry catalog file
            phot_results = vstack(phot_result_list)
            phot_results.meta["number_of_integrations"] = len(phot_results)
            phot_tab_name = self.make_output_path(suffix=phot_tab_suffix, ext="ecsv")
            log.info(f"Writing Level 3 photometry catalog {phot_tab_name}")
            phot_results.write(phot_tab_name, format="ascii.ecsv", overwrite=True)

        # All done. Nothing to return, because all products have
        # been created here.
        return

    def _populate_tso_spectral_sregion(self, model, cal_model_list):
        """
        Generate cumulative S_REGION footprint from input images.

        Take the input S_REGION values from all input models, and combine
        them using a polygon union to create a cumulative footprint for the output
        TSO spectral product.
        The union is performed in pixel coordinates to avoid distortion,
        so the WCS of the first input model is used to convert to and from sky coordinates.

        Parameters
        ----------
        model : `~stdatamodels.jwst.datamodels.TSOMultiSpecModel`
            The newly generated TSOMultiSpecModel made as part of
            the save operation for spec3 processing of TSO data.

        cal_model_list : `~jwst.datamodels.ModelContainer`
            The input models provided to Tso3Pipeline by the
            input association.
        """
        if (len(cal_model_list) == 0) or (len(model.spec) == 0):
            log.warning("No input or output models provided; cannot set S_REGION.")
            return

        input_sregions = [
            w.meta.wcsinfo.s_region for w in cal_model_list if w.meta.wcsinfo.hasattr("s_region")
        ]
        if len(input_sregions) == 0:
            log.warning(
                "No input model(s) have an `s_region` attribute; output S_REGION will not be set."
            )
            return
        if len(input_sregions) < len(cal_model_list):
            log.warning(
                "One or more input model(s) are missing an `s_region` attribute; "
                "output S_REGION will be set to first available value."
            )
        if not all(s == input_sregions[0] for s in input_sregions):
            log.warning(
                "Input models have different S_REGION values; this is unexpected for tso3 data. "
                "Setting output S_REGION to the value of the first model."
            )
        model.spec[0].s_region = input_sregions[0]
