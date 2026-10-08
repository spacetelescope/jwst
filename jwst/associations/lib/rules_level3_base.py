"""Base classes which define the Level3 Associations."""

import logging
import re
from collections import defaultdict, deque
from os.path import split
from pathlib import Path

from jwst.associations import Association, ListCategory, libpath
from jwst.associations.exceptions import (
    AssociationNotValidError,
)
from jwst.associations.format_template import FormatTemplate
from jwst.associations.lib.acid import ACID
from jwst.associations.lib.constraint import (
    Constraint,
    SimpleConstraint,
)
from jwst.associations.lib.counter import Counter
from jwst.associations.lib.dms_base import (
    _EMPTY,
    IMAGE2_NONSCIENCE_EXP_TYPES,
    IMAGE2_SCIENCE_EXP_TYPES,
    SPEC2_SCIENCE_EXP_TYPES,
    Constraint_TargetAcq,
    DMSAttrConstraint,
    DMSBaseMixin,
)
from jwst.associations.lib.member import Member
from jwst.associations.lib.prune import prune
from jwst.associations.lib.utilities import evaluate, is_iterable
from jwst.associations.registry import RegistryMarker
from jwst.lib.suffix import remove_suffix

__all__ = [
    "ASN_SCHEMA",
    "AsnMixin_AuxData",
    "AsnMixin_Coronagraphy",
    "AsnMixin_Science",
    "AsnMixin_Spectrum",
    "AsnMixin_Lv3WFSS",
    "Constraint",
    "Constraint_Base",
    "Constraint_IFU",
    "Constraint_Image",
    "Constraint_MSA",
    "Constraint_Obsnum",
    "Constraint_Optical_Path",
    "Constraint_Spectral",
    "Constraint_Target",
    "DMS_Level3_Base",
    "DMSAttrConstraint",
    "ListCategory",
    "SimpleConstraint",
    "Utility",
]

# Configure logging
logger = logging.getLogger(__name__)

# The schema that these associations must adhere to.
ASN_SCHEMA = RegistryMarker.schema(libpath() / "asn_schema_jw_level3.json")

# DMS file name templates
_LEVEL1B_REGEX = r"(?P<path>.+)(?P<type>_uncal)(?P<extension>\..+)"
_DMS_POOLNAME_REGEX = r"jw(\d{5})_(\d{8}[Tt]\d{6})_pool"

# Product name regex's
_REGEX_ACID_VALUE = r"(o\d{3}|(c|a)\d{4})"

# Exposures that should have received Level2b processing
LEVEL2B_EXPTYPES = []
LEVEL2B_EXPTYPES.extend(IMAGE2_SCIENCE_EXP_TYPES)
LEVEL2B_EXPTYPES.extend(IMAGE2_NONSCIENCE_EXP_TYPES)
LEVEL2B_EXPTYPES.extend(SPEC2_SCIENCE_EXP_TYPES)

# Association Candidates that should have more than one observation
MULTI_OBS_AC_TYPES = ["group", "background", "mosaic"]


def _fix_subarray(subarray):
    """
    Remove dashes or underscores to avoid a downstream CAOM failure.

    Parameters
    ----------
    subarray : str
        The subarray to strip.

    Returns
    -------
    str
        The subarray stripped of dashes or underscores.
    """
    return "-" + subarray.replace("-", "").replace("_", "")


class DMS_Level3_Base(DMSBaseMixin, Association):
    """Base class for DMS Level 3 associations."""

    # Set the validation schema
    schema_file = ASN_SCHEMA.schema

    # Attribute values that are indicate the
    # attribute is not specified.
    INVALID_VALUES = _EMPTY

    # Make sequences type-dependent
    sequences: defaultdict = defaultdict(Counter)

    def __init__(self, *args, **kwargs):
        super(DMS_Level3_Base, self).__init__(*args, **kwargs)

        # Initialize validity checks
        self.validity.update(
            {
                "has_science": {
                    "validated": False,
                    "check": lambda member: member["exptype"] == "science",
                },
            }
        )

        # Other presumptions on the association
        if "constraints" not in self.data:
            self.data["constraints"] = "No constraints"
        if "asn_type" not in self.data:
            self.data["asn_type"] = "user_built"
        if "asn_id" not in self.data:
            self.data["asn_id"] = "a3001"
        if "target" not in self.data:
            self.data["target"] = "none"
        if "asn_pool" not in self.data:
            self.data["asn_pool"] = "none"

    @property
    def current_product(self):
        """
        Return the last product in the list.

        Returns
        -------
        dict
            The last product in the data list.
        """
        return self.data["products"][-1]

    @property
    def dms_product_name(self):
        """
        DMS product name.

        Returns
        -------
        product_name : str
            The product name.
        """
        return self._dms_product_name(self)

    @staticmethod
    def _dms_product_name(association):
        """
        Define product name.

        Parameters
        ----------
        association : `~jwst.associations.association.Association`
            Association to get the name from.

        Returns
        -------
        product_name : str
            The product name.
        """
        target = association.get_target()

        instrument = association.get_instrument()

        opt_elem = association.get_opt_element()

        slit_name = association.get_slit_name()
        if slit_name:
            slit_name = "-" + slit_name

        exposure = association.get_exposure()
        if exposure:
            exposure = "-" + exposure

        subarray = association.get_subarray()
        if subarray:
            subarray = _fix_subarray(subarray)

        product_name = "jw{program}-{acid}_{target}_{instrument}_{opt_elem}{slit_name}{subarray}"
        product_name = product_name.format(
            program=association.data["program"],
            acid=association.acid.id,
            target=target,
            instrument=instrument,
            opt_elem=opt_elem,
            slit_name=slit_name,
            subarray=subarray,
            exposure=exposure,
        )

        return product_name.lower()

    def update_asn(self, item=None, member=None):
        """
        Update association meta information.

        Parameters
        ----------
        item : dict or None
            Item to use as a source. If not given, item-specific
            information will be left unchanged.
        member : `~jwst.associations.lib.member.Member` or None
            An association member to use as source.
            If not given, member-specific information will be update
            from current association/product membership.

        Notes
        -----
        If both ``item`` and ``member`` are given,
        information in ``member`` will take precedence.
        """
        super(DMS_Level3_Base, self).update_asn(item=item, member=member)

        # Constraints
        self.data["constraints"] = str(self.constraints)

        # ID
        self.data["asn_id"] = self.acid.id

        # Target
        self.data["target"] = self.get_target()

        # Item-based information
        if item is not None:
            # Program
            if self.data["program"] == "noprogram":
                self.data["program"] = "{:0>5s}".format(item["program"])

            # Pool
            if self.data["asn_pool"] == "none":
                self.data["asn_pool"] = Path(item.meta["pool_file"]).name
                parsed_name = re.search(_DMS_POOLNAME_REGEX, self.data["asn_pool"].split(".")[0])
                if parsed_name is not None:
                    pool_meta = {
                        "program_id": parsed_name.group(1),
                        "version": parsed_name.group(2),
                    }
                    self.meta["pool_meta"] = pool_meta

        # Product-based updates
        product = self.current_product
        product["name"] = self.dms_product_name

    def make_member(self, item):
        """
        Create a member from the item.

        Parameters
        ----------
        item : dict
            The item to create member from.

        Returns
        -------
        member : `~jwst.associations.lib.member.Member`
            The member.
        """
        try:
            exposerr = item["exposerr"]
        except KeyError:
            exposerr = None

        # Get exposure type
        exptype = self.get_exposure_type(item)

        # Determine expected member name
        expname = Utility.rename_to_level2(
            item["filename"],
            exp_type=item["exp_type"],
            use_integrations=(
                self.is_item_coron(item)
                |
                # NIS_AMI used to use cal files;
                # now switched to calints
                self.is_item_ami(item)
                | self.is_item_tso(item)
            ),
            member_exptype=exptype,
        )

        member = Member(
            {
                "expname": expname,
                "exptype": exptype,
                "exposerr": exposerr,
                "asn_candidate": item["asn_candidate"],
            },
            item=item,
        )
        return member

    def make_fixedslit_bkg(self):
        """
        Add a background to a MIR_lrs-fixedslit observation.

        Returns
        -------
        list of `~jwst.associations.association.Association`
            The list of associations.
        """
        # check to see if these are nodded backgrounds, if they are setup
        # the background members, otherwise return the original association
        # to test for the string 'nod' we need to copy and pop the value out of the set
        if "nod" not in self.constraints["patttype_spectarg"].found_values.copy().pop():
            return [self]

        for product in self["products"]:
            members = product["members"]
            # Split out the science exposures
            science_exps = [member for member in members if member["exptype"] == "science"]
            # if there is only one science observation it cannot be the background
            # return with original association.
            if len(science_exps) < 2:
                return [self]

            # Create new members for each science exposure in the association,
            # using the base name + _x1d as background.
            results = []
            # Loop over all science exposures in the association
            for science_exp in science_exps:
                sci_name = science_exp["expname"]
                science_exp["expname"] = sci_name
                # Construct the name for the background file
                bkg_name = remove_suffix(Path(split(science_exp["expname"])[1]).stem)[0]
                bkg_name = bkg_name + "_x1d.fits"
                now_background = Member(science_exp)
                now_background["expname"] = bkg_name
                now_background["exptype"] = "background"
                # Add the background file to the association table
                members.append(now_background)

            if self.is_valid:
                results.append(self)

            return results

    def _init_hook(self, item):
        """Post-check and pre-add initialization."""
        super(DMS_Level3_Base, self)._init_hook(item)

        # Set which sequence counter should be used.
        self.sequence = self.sequences[self.data["asn_type"]]

        # Create the product.
        self.new_product()

        # Update meta data
        self.update_asn(item=item)

    def _add(self, item):
        """Add item to this association."""
        member = self.make_member(item)
        if self.is_member(member):
            return

        self.update_validity(member)
        members = self.current_product["members"]
        members.append(member)
        if member["exposerr"] not in _EMPTY:
            logger.warning(
                'Member {} has exposure error "{}"'.format(item["filename"], member["exposerr"])
            )

        # Update meta info
        self.update_asn(item=item, member=member)

    def _add_items(self, items, product_name=None, with_exptype=False, **kwargs):  # noqa: ARG002
        """
        Force adding items to the association.

        Parameters
        ----------
        items : list of obj
            A list of items to make members of the association.
        product_name : str or None
            The name of the product to add the items to.
            If the product does not already exist, it will be created.
            If None, the default DMS Level 3 naming
            conventions will be attempted.
        with_exptype : bool
            If `True`, each item is expected to be a 2-tuple with
            the first element being the item to add as ``expname``
            and the second items is the ``exptype``.
        **kwargs
            Allows other keyword arguments used by other subclasses.

        Notes
        -----
        This is a low-level shortcut into adding members, such as file names,
        to an association. All defined shortcuts and other initializations are
        bypassed, resulting in a potentially unusable association.
        """
        if product_name is None:
            raise AssociationNotValidError("Product name needs to be specified")

        self.new_product(product_name)
        members = self.current_product["members"]
        for item in items:
            exptype = "science"
            if with_exptype:
                item, exptype = item
            member = Member({"expname": item, "exptype": exptype}, item=item)
            self.update_validity(member)
            members.append(member)
        self.current_sequence = next(self.sequence)

    def __repr__(self):
        try:
            file_name, json_repr = self.ioregistry["json"].dump(self)
        except Exception:
            return str(self.__class__)
        return json_repr

    def __str__(self):
        result_list = []
        result_list.append("{} with {} products".format(self.asn_name, len(self.data["products"])))
        result_list.append("Rule={}".format(self.data["asn_rule"]))
        result_list.append(self.data["constraints"])
        result_list.append("Products:")
        for product in self.data["products"]:
            result_list.append(
                "\t{} with {} members".format(product["name"], len(product["members"]))
            )
        result = "\n".join(result_list)
        return result


@RegistryMarker.utility
class Utility:
    """Utility functions that understand DMS Level 3 associations."""

    @staticmethod
    def resequence(associations):
        """Resequence the numbering for the Level 3 association types."""
        counters = defaultdict(lambda: defaultdict(Counter))
        for asn in associations:
            asn.current_sequence = next(counters[asn.data["asn_id"]][asn.data["asn_type"]])

    @staticmethod
    def rename_to_level2(
        level1b_name, exp_type=None, use_integrations=False, member_exptype="science"
    ):
        """
        Rename a Level 1b exposure to a Level2 name.

        The basic transform is changing the suffix ``uncal`` to
        ``cal``, ``calints``, or ``rate``.

        Parameters
        ----------
        level1b_name : str
            The Level 1b exposure name.
        exp_type : str
            JWST exposure type. If not specified,
            it will be presumed that the name
            should get a Level 2b name.
        use_integrations : bool
            Use "calints" instead of "cal" as the suffix.
        member_exptype : str
            The association member exposure type, such as "science".

        Returns
        -------
        str
            The Level 2b name.
        """
        match = re.match(_LEVEL1B_REGEX, level1b_name)
        if match is None or match.group("type") != "_uncal":
            logger.warning(
                f'Item FILENAME="{level1b_name}" is not a Level 1b name. '
                "Cannot transform to Level 2b."
            )
            return level1b_name

        if (member_exptype == "background") or exp_type in ("mir_wfss", "nis_wfss", "nrc_wfss"):
            suffix = "x1d"
        else:
            if exp_type in LEVEL2B_EXPTYPES:
                suffix = "cal"
            else:
                suffix = "rate"

        if use_integrations:
            suffix += "ints"

        level2_name = "".join([match.group("path"), "_", suffix, match.group("extension")])
        return level2_name

    @staticmethod
    def get_candidate_list(value):
        """
        Parse the candidate list from a item value.

        Parameters
        ----------
        value : str
            The value from the item to parse. Usually
            ``item['ASN_CANDIDATE']``.

        Returns
        -------
        list of `~jwst.associations.lib.acid.ACID`
            The list of parsed candidates.
        """
        result = []
        evaled = evaluate(value)
        if is_iterable(evaled):
            result = [ACID(v) for v in evaled]
        return result

    @staticmethod
    @RegistryMarker.callback("finalize")
    def finalize(associations):
        """
        Check validity and duplications in an association list.

        Parameters
        ----------
        associations : list of `~jwst.associations.association.Association`
            List of associations.

        Returns
        -------
        finalized_associations : list of `~jwst.associations.association.Association`
            The validated list of associations.
        """
        finalized_asns = []
        lv3_asns = []
        for asn in associations:
            if isinstance(asn, DMS_Level3_Base):
                finalized = asn.finalize()
                if finalized is not None:
                    lv3_asns.extend(finalized)
            else:
                finalized_asns.append(asn)

        lv3_asns = prune(lv3_asns)

        # Ensure sequencing is correct.
        Utility.resequence(lv3_asns)

        # Merge lists and return
        return finalized_asns + lv3_asns


# ---------
# Utilities
# ---------

format_product = FormatTemplate(
    key_formats={"source_id": ["{:s}"], "expspcin": ["{:0>2s}"], "slit_name": ["{:s}"]}
)
"""Define default product name filling."""


def dms_product_name_noopt(asn):
    """
    Define product name without any optical elements.

    Parameters
    ----------
    asn : `~jwst.associations.association.Association`
        The association for which the product
        name is to be created.

    Returns
    -------
    str
        The product name.
    """
    target = asn.get_target()

    instrument = asn.get_instrument()

    product_name = "jw{}-{}_{}_{}".format(asn.data["program"], asn.acid.id, target, instrument)
    return product_name.lower()


def dms_product_name_sources(asn):
    """
    Produce source-based product names.

    Parameters
    ----------
    asn : `~jwst.associations.association.Association`
        The association for which the product
        name is to be created.

    Returns
    -------
    str
        The product name.
    """
    instrument = asn.get_instrument()

    opt_elem = asn.get_opt_element()

    slit_name = asn.get_slit_name()
    if slit_name:
        slit_name = "-" + slit_name

    subarray = asn.get_subarray()
    if subarray:
        subarray = _fix_subarray(subarray)

    product_name_format = (
        "jw{program}-{acid}_{source_id}_{instrument}_{opt_elem}{slit_name}{subarray}"
    )
    product_name = format_product(
        product_name_format,
        program=asn.data["program"],
        acid=asn.acid.id,
        instrument=instrument,
        opt_elem=opt_elem,
        slit_name=slit_name,
        subarray=subarray,
    )

    return product_name.lower()


def dms_product_name_wfss(asn):
    """
    Produce product names for WFSS observations.

    For this mode, the x1d products contain all sources
    in the same product, and so the source ID is not
    included in the product name.

    Parameters
    ----------
    asn : `~jwst.associations.association.Association`
        The association for which the product
        name is to be created.

    Returns
    -------
    str
        The product name.
    """
    target = asn.get_target()

    instrument = asn.get_instrument()

    opt_elem = asn.get_opt_element()

    slit_name = asn.get_slit_name()
    if slit_name:
        slit_name = "-" + slit_name

    subarray = asn.get_subarray()
    if subarray:
        subarray = _fix_subarray(subarray)

    product_name_format = "jw{program}-{acid}_{target}_{instrument}_{opt_elem}{slit_name}{subarray}"
    product_name = format_product(
        product_name_format,
        program=asn.data["program"],
        acid=asn.acid.id,
        target=target,
        instrument=instrument,
        opt_elem=opt_elem,
        slit_name=slit_name,
        subarray=subarray,
    )

    return product_name.lower()


def dms_product_name_nrsfs_sources(asn):
    """
    Produce source-based product names for NIRSpec fixed-slit observations.

    For this mode, the product names have a placeholder for the
    slit name, to be filled in later by the pipeline.

    Parameters
    ----------
    asn : `~jwst.associations.association.Association`
        The association for which the product
        name is to be created.

    Returns
    -------
    str
        The product name.
    """
    target = asn.get_target()

    instrument = asn.get_instrument()

    opt_elem = asn.get_opt_element()

    subarray = asn.get_subarray()
    if subarray:
        subarray = _fix_subarray(subarray)

    product_name_format = (
        "jw{program}-{acid}_{target}-{source_id}_{instrument}_{opt_elem}-{slit_name}{subarray}"
    )
    product_name = format_product(
        product_name_format,
        program=asn.data["program"],
        acid=asn.acid.id,
        target=target,
        instrument=instrument,
        opt_elem=opt_elem,
        subarray=subarray,
    )

    return product_name.lower()


def dms_product_name_coronimage(asn):
    """
    Produce image-based product name for coronagraphic data.

    Parameters
    ----------
    asn : `~jwst.associations.association.Association`
        The association for which the product
        name is to be created.

    Returns
    -------
    str
        The product name.
    """
    target = asn.get_target()

    instrument = asn.get_instrument()

    opt_elem = asn.get_opt_element()

    exposure = asn.get_exposure()
    if exposure:
        exposure = "-" + exposure

    subarray = asn.get_subarray()
    if subarray:
        subarray = _fix_subarray(subarray)

    suffix = "-image3"

    product_name = "jw{program}-{acid}_{target}_{instrument}_{opt_elem}{subarray}{suffix}"
    product_name = product_name.format(
        program=asn.data["program"],
        acid=asn.acid.id,
        target=target,
        instrument=instrument,
        opt_elem=opt_elem,
        subarray=subarray,
        suffix=suffix,
        exposure=exposure,
    )

    return product_name.lower()


# -----------------
# Basic constraints
# -----------------


class Constraint_Base(Constraint):
    """Select on program and instrument."""

    def __init__(self):
        super(Constraint_Base, self).__init__(
            [
                DMSAttrConstraint(
                    name="program",
                    sources=["program"],
                ),
                DMSAttrConstraint(
                    name="instrument",
                    sources=["instrume"],
                ),
            ],
            name="base",
        )


class Constraint_IFU(DMSAttrConstraint):
    """Constrain on IFU exposures."""

    def __init__(self):
        super(Constraint_IFU, self).__init__(
            name="exp_type",
            sources=["exp_type"],
            value=("mir_mrs|mir_flatmrs|nrs_autowave|nrs_ifu"),
            force_unique=False,
        )


class Constraint_Image(DMSAttrConstraint):
    """Select on exposure type."""

    def __init__(self):
        super(Constraint_Image, self).__init__(
            name="exp_type",
            sources=["exp_type"],
            value=("nrc_image|mir_image|nis_image|fgs_image|nrs_mimf"),
        )


class Constraint_MSA(Constraint):
    """Constrain on NIRSpec MSA exposures that are spectral."""

    def __init__(self):
        super(Constraint_MSA, self).__init__(
            [
                DMSAttrConstraint(
                    name="exp_type", sources=["exp_type"], value="nrs_msaspec", force_unique=False
                ),
                DMSAttrConstraint(
                    name="is_msa",
                    sources=["msametfl"],
                    force_unique=False,
                ),
            ],
            name="msa_spectral",
        )


class Constraint_Obsnum(DMSAttrConstraint):
    """Select on OBSNUM."""

    def __init__(self):
        super(Constraint_Obsnum, self).__init__(
            name="obs_num",
            sources=["obs_num"],
            force_unique=False,
            required=False,
        )


class Constraint_Optical_Path(Constraint):
    """Select on optical path."""

    def __init__(self):
        super(Constraint_Optical_Path, self).__init__(
            [
                DMSAttrConstraint(
                    name="opt_elem",
                    sources=["filter"],
                    required=False,
                ),
                DMSAttrConstraint(
                    name="opt_elem2",
                    sources=["pupil", "grating"],
                    required=False,
                ),
                Constraint(
                    [
                        DMSAttrConstraint(
                            name="fxd_slit2",
                            sources=["fxd_slit"],
                            value=["s200a1|s200a2"],
                            force_unique=False,
                            required=False,
                        ),
                        DMSAttrConstraint(
                            name="fxd_slit",
                            sources=["fxd_slit"],
                            required=False,
                        ),
                    ],
                    reduce=Constraint.any,
                ),
                DMSAttrConstraint(name="subarray", sources=["subarray"]),
            ]
        )


class Constraint_Spectral(DMSAttrConstraint):
    """Constrain on spectral exposure types."""

    def __init__(self):
        super(Constraint_Spectral, self).__init__(
            name="exp_type",
            sources=["exp_type"],
            value=(
                "mir_lrs-fixedslit|mir_wfss|nrc_grism|nrc_wfss|nrs_autoflat|nrs_autowave|nrs_fixedslit"
            ),
            force_unique=False,
        )


class Constraint_Target(Constraint):
    """Select on target."""

    def __init__(self, association=None):
        constraints = [
            Constraint(
                [
                    DMSAttrConstraint(
                        name="acdirect",
                        sources=["asn_candidate"],
                        value=r"\[\('c\d{4}', 'direct_image'\)\]",
                    ),
                    SimpleConstraint(name="target", sources=lambda _: "000"),
                ]
            )
        ]
        if association is None:
            constraints.append(
                DMSAttrConstraint(
                    name="target",
                    sources=["targetid"],
                )
            )
        else:
            constraints.append(
                DMSAttrConstraint(
                    name="target",
                    sources=["targetid"],
                    onlyif=lambda item: association.get_exposure_type(item) != "background",
                    force_reprocess=ListCategory.EXISTING,
                    only_on_match=True,
                )
            )
        super(Constraint_Target, self).__init__(constraints, reduce=Constraint.any)


# Base Mixins


class AsnMixin_AuxData:
    """Process special and non-science exposures as science."""

    def get_exposure_type(self, item, default="science"):
        """
        Override to force exposure type to always be science.

        Parameters
        ----------
        item : dict
            The pool entry for which the exposure type is determined.
        default : str or None
            The default exposure type.
            If None, routine will raise `LookupError`.

        Returns
        -------
        exposure_type : str
            Returns "science" for most exposures, or
            "target_acquisition" for ``mir_tacq``.
        """
        passthrough_exptype = ["target_acquisition"]
        exp_type = super().get_exposure_type(item, default=default)
        if exp_type in passthrough_exptype:
            return exp_type
        return "science"


class AsnMixin_Coronagraphy:
    """Basic overrides for Coronagraphy associations."""

    def __init__(self, *args, **kwargs):
        # PSF is required
        self.validity.update(
            {"has_psf": {"validated": False, "check": lambda entry: entry["exptype"] == "psf"}}
        )

        super().__init__(*args, **kwargs)

    def _init_hook(self, item):
        """Post-check and pre-add initialization."""
        self.data["asn_type"] = "coron3"
        super()._init_hook(item)


class AsnMixin_Science(DMS_Level3_Base):
    """Basic science constraints."""

    def __init__(self, *args, **kwargs):
        # Setup target acquisition inclusion
        constraint_acqs = Constraint(
            [
                Constraint_TargetAcq(),
                DMSAttrConstraint(
                    name="acq_obsnum",
                    sources=["obs_num"],
                    value=lambda: "(" + "|".join(self.constraints["obs_num"].found_values) + ")",
                    force_unique=False,
                ),
            ],
            name="acq_constraint",
            work_over=ListCategory.EXISTING,
        )

        # Put all constraints together.
        self.constraints = Constraint(
            [
                Constraint_Base(),
                DMSAttrConstraint(sources=["is_imprt"], force_undefined=True),
                Constraint(
                    [
                        Constraint([self.constraints, Constraint_Obsnum()], name="rule"),
                        constraint_acqs,
                    ],
                    name="acq_check",
                    reduce=Constraint.any,
                ),
            ],
            name="dmsbase_top",
        )

        super(AsnMixin_Science, self).__init__(*args, **kwargs)

    def finalize(self):
        """
        Ensure MULTI_OBS_ACs have multiple unique obs values.

        Returns
        -------
        associations : `~jwst.associations.association.Association` or None
            List of fully-qualified associations that this association
            represents.
            `None` if a complete association cannot be produced.
        """
        if self.acid.type.lower() in MULTI_OBS_AC_TYPES:
            if len(self.constraints["obs_num"].found_values) <= 1:
                return

        return super(AsnMixin_Science, self).finalize()


class AsnMixin_Spectrum(AsnMixin_Science):
    """All things that are spectrum."""

    def _init_hook(self, item):
        """Post-check and pre-add initialization."""
        self.data["asn_type"] = "spec3"
        super(AsnMixin_Spectrum, self)._init_hook(item)


class AsnMixin_Lv3WFSS(AsnMixin_Spectrum):
    """Utility and overrides for Level 3 WFSS associations."""

    def add_catalog_members(self):
        """Add catalog and direct image member based on direct image members."""
        directs = self.members_by_type("direct_image")
        if not directs:
            raise AssociationNotValidError(
                f"{self.__class__.__name__} has no required direct image exposures"
            )

        sciences = self.members_by_type("science")
        if not sciences:
            raise AssociationNotValidError(
                f"{self.__class__.__name__} has no required science exposure"
            )
        science = sciences[0]

        # Find direct image basename
        self.direct_image = self.find_closest_direct(science, directs)
        lv3_direct_image_root = self._dms_dir_product_name(self)  # noqa: SLF001

        # Remove all direct images from the association.
        members = self.current_product["members"]
        direct_idxs = [
            idx for idx, member in enumerate(members) if member["exptype"] == "direct_image"
        ]
        deque(list.pop(members, idx) for idx in sorted(direct_idxs, reverse=True))

        members.append(
            Member({"expname": lv3_direct_image_root + "_i2d.fits", "exptype": "direct_image"})
        )

    def members_by_type(self, member_type):
        """
        Get list of members by their exposure type.

        Returns
        -------
        list of str
            List of members.
        """
        member_type = member_type.lower()
        try:
            members = self.current_product["members"]
        except KeyError:
            result = []
        else:
            result = [member for member in members if member_type == member["exptype"].lower()]

        return result

    def finalize(self):
        """
        Finalize the association.

        For WFSS, this involves taking all the direct image exposures,
        determine which one is first after last science exposure,
        and creating the catalog name from that image.

        Returns
        -------
        associations : list of `~jwst.associations.association.Association` or None
            List of fully-qualified associations that this association
            represents.
            `None` if a complete association cannot be produced.
        """
        try:
            self.add_catalog_members()
        except AssociationNotValidError as err:
            logger.debug("%s: %s", self.__class__.__name__, str(err))
            return None
        return super(AsnMixin_Lv3WFSS, self).finalize()

    def get_exposure_type(self, item, default="science"):
        """
        Modify exposure type depending on dither pointing index.

        If an imaging exposure has been found, treat it as a direct image.

        Parameters
        ----------
        item : `~jwst.associations.lib.member.Member`
            The item to pull exposure type from.
        default : str
            The default value if no exposure type is present, defaults to "science".

        Returns
        -------
        str
            The exposure type of the item.
        """
        exp_type = super(AsnMixin_Lv3WFSS, self).get_exposure_type(item, default)
        if exp_type == "science" and item["exp_type"] in ["nis_image", "nrc_image", "mir_image"]:
            exp_type = "direct_image"

        return exp_type

    def find_closest_direct(self, directs):
        """
        Find the direct image that is closest to the science.

        For NIRCam observations, there should only be one long-wavelength
        direct image mosaic in a given direct_image candidate. Find it
        by searching for 'long' filenames. All ``[a|b]long`` filenames
        should belong to the same level 3 product, which will be
        associated to the grism image.

        For NIRISS, only one direct image optical path should
        be associated with a given grism image.

        Parameters
        ----------
        directs : list of dict
            The available direct members.

        Returns
        -------
        closest : dict
            The direct image that is the "closest".
        """
        long_directs = [d for d in directs if "long" in d["expname"]]
        if len(long_directs) == 0:
            long_directs.append(directs[0])  # If the search fails, just use the first.
        if len(long_directs) > 1:
            long_directs.sort(key=lambda x: x["expname"])
        return long_directs[0]

    @staticmethod
    def _dms_dir_product_name(association):
        """
        Define product name.

        Parameters
        ----------
        association : `~jwst.associations.association.Association`
            Association to get the name from.

        Returns
        -------
        product_name : str
            The product name.
        """
        target = association.get_target()

        instrument = association.get_instrument()

        opt_elem = association.get_dir_opt_element()

        exposure = association.get_exposure()
        if exposure:
            exposure = "-" + exposure

        subarray = association.get_subarray()
        if subarray:
            subarray = "-" + subarray

        product_name = "jw{program}-{acid}_{target}_{instrument}_{opt_elem}{subarray}"
        product_name = product_name.format(
            program=association.data["program"],
            acid=association.acid.id,
            target=target,
            instrument=instrument,
            opt_elem=opt_elem,
            subarray=subarray,
            exposure=exposure,
        )

        return product_name.lower()
