"""Remove NIRSpec MSA imprint structure from an exposure."""

import logging
from collections import defaultdict

from stdatamodels.jwst import datamodels

from jwst.stpipe import Step

__all__ = ["ImprintStep"]

log = logging.getLogger(__name__)


class ImprintStep(Step):
    """
    Remove NIRSpec MSA imprint structure from an exposure.

    The imprint structure is removed by subtracting a separate
    imprint (a.k.a. leakcal) exposure.
    """

    class_alias = "imprint_subtract"

    spec = """
        imprint_list = force_list(default=None)  # List of imprint files.
    """  # noqa: E501

    def process(self, input_data, input_imprint_list=None):
        """
        Subtract an imprint image from the input data.

        If a single imprint image is provided, it is directly subtracted
        without further checks.

        If multiple imprint images are provided, the background target
        flag (``meta.dither.observation.bkgdtarg``) is checked for a match to
        the input data.  If there is a single imprint image matching the
        input data's background flag, then it is directly subtracted without
        further checks.

        If there are multiple imprint images that match the input data's
        background flag, then the imprint is checked for an
        observation ID (``meta.observation.observation_number``) and
        dither position index (``meta.dither.position_number``).  If there is
        a match, then the matching imprint image is subtracted from the
        input data.  If there is no match, then the step is skipped for the
        input data.

        Parameters
        ----------
        input_data : str or `~stdatamodels.jwst.datamodels.JwstDataModel`
            Input exposure to be corrected.
        input_imprint_list : list of str or `~stdatamodels.jwst.datamodels.JwstDataModel`, optional
            Imprint exposures associated with the input.
            This is ignored if ``input_data`` is an ASN file.

        Returns
        -------
        `~stdatamodels.jwst.datamodels.JwstDataModel`
            The imprint subtracted exposure.
        """
        asn = self.load_as_level2_asn(input_data)
        output_model, members_by_type = self._asn_get_data(asn)

        # Open the input science image and get its dither pattern position number
        pos_no = output_model.meta.dither.position_number
        obs_no = output_model.meta.observation.observation_number
        is_bkgd = output_model.meta.observation.bkgdtarg

        # Get the imprint files to be subtracted
        if len(members_by_type["imprint"]) >= 1:
            imprint = members_by_type["imprint"]
        elif input_imprint_list is not None:
            if isinstance(input_imprint_list, str):
                if "," in input_imprint_list:
                    imprint = input_imprint_list.split(sep=",")
                else:
                    imprint = [input_imprint_list]
            else:
                imprint = input_imprint_list
        else:
            imprint = self.imprint_list

        # Make sure to catch a trailing comma and ignore it
        if imprint is not None:
            imprint = [imp for imp in imprint if imp]

        # Make sure that the imprint list is not empty for this case,
        # or report and skip the step
        if imprint is None or len(imprint) == 0:
            log.warning("* No imprint list provided * Skipping step.")
            output_model.meta.cal_step.imprint_subtract = "SKIPPED"
            return output_model

        # Check all the imprints to see if there is a direct match for the input
        imprint_models = []
        match_model = None
        for imprint_exp in imprint:
            imprint_model = datamodels.open(imprint_exp)
            imprint_pos_no = imprint_model.meta.dither.position_number
            imprint_obs_no = imprint_model.meta.observation.observation_number
            imprint_bkg = imprint_model.meta.observation.bkgdtarg

            if len(imprint) == 1:
                # Exactly one imprint provided: use it.
                match_model = datamodels.open(imprint[0])
                imprint_models.append(match_model)
            elif is_bkgd != imprint_bkg:
                # More than one imprint and imprint does not match input's
                # background status. Don't consider it further.
                imprint_model.close()
            else:
                # Keep the open model for further checks
                imprint_models.append(imprint_model)

                # Check if there is a direct match to the current
                # observation and dither position.
                if pos_no == imprint_pos_no and obs_no == imprint_obs_no:
                    match_model = imprint_model
                    break

        # Check for a single imprint intended for use with all dither positions.
        if match_model is None and len(imprint_models) == 1:
            # No direct match found - use the only one available.
            match_model = imprint_models[0]

        if match_model is not None:
            # Subtract the matching imprint image
            log.info(
                f"Subtracting imprint image {match_model.meta.filename} "
                f"from {output_model.meta.filename}"
            )
            output_model.data -= match_model.data
            output_model.dq |= match_model.dq

            # Update the step status and close the imprint model
            output_model.meta.cal_step.imprint_subtract = "COMPLETE"
        else:
            log.warning(f"No matching imprint image found for {output_model.meta.filename}")
            log.warning("Step will be skipped")
            output_model.meta.cal_step.imprint_subtract = "SKIPPED"

        # Close any open imprint models
        for model in imprint_models:
            model.close()

        return output_model

    def _asn_get_data(self, asn):
        """
        Get the targets and catalog from an association.

        Parameters
        ----------
        asn : `~jwst.associations.lib.rules_level2_base.DMSLevel2bBase`
            Input association.

        Returns
        -------
        sci : `~stdatamodels.jwst.datamodels.JwstDataModel`
            Input target data model.
        members_by_type : dict
            Dictionary mapping member types to respective files.
        """
        members_by_type = defaultdict(list)

        if len(asn["products"]) > 1:
            log.warning("Multiple products in input association. Using only the first one.")

        exp_product = asn["products"][0]
        for member in exp_product["members"]:
            members_by_type[member["exptype"].lower()].append(member["expname"])

        # Get the science member. Technically there should only be one. Even if
        # there are more, we'll just get the first one found.
        science_member = members_by_type["science"]
        if len(science_member) != 1:
            log.warning("Wrong number of science exposures found in %s", exp_product["name"])
            log.warning("    Using only first one.")

        science_member = science_member[0]
        log.info("Working on input %s ...", science_member)

        sci = self.prepare_output(science_member)

        return sci, members_by_type
