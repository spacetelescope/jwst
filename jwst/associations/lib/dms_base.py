"""Association attributes common to DMS-based rules."""

from jwst.associations.exceptions import (
    AssociationNotValidError,
)
from jwst.associations.lib.acid import ACIDMixin
from jwst.associations.lib.constraint import AttrConstraint, Constraint, SimpleConstraint
from jwst.associations.lib.counter import Counter
from jwst.associations.lib.diff import MultiDiffError, compare_asns
from jwst.associations.lib.utilities import getattr_from_list

__all__ = [
    "Constraint_NIRCamImageNoDisperser",
    "Constraint_NotBkgd",
    "Constraint_NotBkgdOrTSO",
    "Constraint_NotTSO",
    "Constraint_TargetAcq",
    "Constraint_TSO",
    "Constraint_WFSC",
    "DMSAttrConstraint",
    "DMSBaseMixin",
]

# Default product name
PRODUCT_NAME_DEFAULT = "undefined"

# DMS file name templates
_ASN_NAME_TEMPLATE_STAMP = "jw{program}-{acid}_{stamp}_{type}_{sequence:05d}_asn"
_ASN_NAME_TEMPLATE = "jw{program}-{acid}_{type}_{sequence:05d}_asn"

# Acquisition and Confirmation images
ACQ_EXP_TYPES = (
    "mir_tacq",
    "mir_taconfirm",
    "nis_taconfirm",
    "nis_tacq",
    "nrc_taconfirm",
    "nrc_tacq",
    "nrs_confirm",
    "nrs_msata",
    "nrs_taconfirm",
    "nrs_tacq",
    "nrs_taslit",
    "nrs_verify",
    "nrs_wata",
)

# Exposure EXP_TYPE to Association EXPTYPE mapping
EXPTYPE_MAP = {
    "mir_darkall": "dark",
    "mir_darkimg": "dark",
    "mir_darkmrs": "dark",
    "mir_flatimage": "flat",
    "mir_flatmrs": "flat",
    "mir_flatimage-ext": "flat",
    "mir_flatmrs-ext": "flat",
    "mir_tacq": "target_acquisition",
    "mir_taconfirm": "target_acquisition",
    "nis_dark": "dark",
    "nis_focus": "engineering",
    "nis_lamp": "engineering",
    "nis_tacq": "target_acquisition",
    "nis_taconfirm": "target_acquisition",
    "nrc_dark": "dark",
    "nrc_focus": "engineering",
    "nrc_led": "engineering",
    "nrc_tacq": "target_acquisition",
    "nrc_taconfirm": "target_acquisition",
    "nrs_autoflat": "autoflat",
    "nrs_autowave": "autowave",
    "nrs_confirm": "target_acquisition",
    "nrs_dark": "dark",
    "nrs_focus": "engineering",
    "nrs_image": "engineering",
    "nrs_lamp": "engineering",
    "nrs_msata": "target_acquisition",
    "nrs_tacq": "target_acquisition",
    "nrs_taconfirm": "target_acquisition",
    "nrs_taslit": "target_acquisition",
    "nrs_wata": "target_acquisition",
}

# Coronographic exposures
CORON_EXP_TYPES = ["mir_4qpm", "mir_lyot", "nrc_coron"]

# Exposures that get Level2b processing
IMAGE2_SCIENCE_EXP_TYPES = [
    "fgs_image",
    "mir_4qpm",
    "mir_image",
    "mir_lyot",
    "nis_ami",
    "nis_image",
    "nrc_coron",
    "nrc_image",
    "nrs_mimf",
    "nrc_tsimage",
]

IMAGE2_NONSCIENCE_EXP_TYPES = [
    "mir_coroncal",
    "nis_focus",
    "nrc_focus",
    "nrs_focus",
    "nrs_image",
]
IMAGE2_NONSCIENCE_EXP_TYPES.extend(ACQ_EXP_TYPES)

SPEC2_SCIENCE_EXP_TYPES = [
    "mir_lrs-fixedslit",
    "mir_lrs-slitless",
    "mir_mrs",
    "mir_wfss",
    "nis_soss",
    "nis_wfss",
    "nrc_tsgrism",
    "nrc_wfss",
    "nrs_fixedslit",
    "nrs_ifu",
    "nrs_msaspec",
    "nrs_brightobj",
]

# Modifiers from the pool that define the primary use of
# an exposure.
#
# Note: Order is important with the first items taking
# higher precedence. This depends on Python dicts ordering
# by order of key addition.
SPECIAL_EXPOSURE_MODIFIERS = {
    "psf": ["is_psf"],
    "imprint": ["is_imprt"],
    "background": ["bkgdtarg"],
}

# Exposures that are always TSO
TSO_EXP_TYPES = ["nrc_tsimage", "nrc_tsgrism", "nrs_brightobj"]

# Define the valid optical paths vs detector for NIRSpec Fixed-slit Science
# Tuples are (SLIT, GRATING, FILTER, DETECTOR)
# All A-slits are represented by SLIT == 'a'.
NRS_FSS_VALID_OPTICAL_PATHS = (
    ("a", "prism", "clear", "nrs1"),
    ("a", "g395h", "f290lp", "nrs1"),
    ("a", "g395h", "f290lp", "nrs2"),
    ("a", "g235h", "f170lp", "nrs1"),
    ("a", "g235h", "f170lp", "nrs2"),
    ("a", "g140h", "f100lp", "nrs1"),
    ("a", "g140h", "f100lp", "nrs2"),
    ("a", "g140h", "f070lp", "nrs1"),
    ("a", "g395m", "f290lp", "nrs1"),
    ("a", "g235m", "f170lp", "nrs1"),
    ("a", "g140m", "f100lp", "nrs1"),
    ("a", "g140m", "f070lp", "nrs1"),
    ("s200b1", "prism", "clear", "nrs2"),
    ("s200b1", "g395h", "f290lp", "nrs2"),
    ("s200b1", "g235h", "f170lp", "nrs2"),
    ("s200b1", "g140h", "f100lp", "nrs2"),
    ("s200b1", "g140h", "f070lp", "nrs1"),
    ("s200b1", "g140h", "f070lp", "nrs2"),
    ("s200b1", "g395m", "f290lp", "nrs2"),
    ("s200b1", "g235m", "f170lp", "nrs2"),
    ("s200b1", "g140m", "f100lp", "nrs2"),
    ("s200b1", "g140m", "f070lp", "nrs1"),
    ("s200b1", "g140m", "f070lp", "nrs2"),
)

NRS_FSS_VALID_LAMP_OPTICAL_PATHS = (
    ("prism", "line4", "nrs1"),
    ("prism", "line4", "nrs2"),
    ("prism", "flat5", "nrs1"),
    ("prism", "flat5", "nrs2"),
    ("prism", "test", "nrs1"),
    ("prism", "test", "nrs2"),
    ("g395h", "flat3", "nrs1"),
    ("g395h", "flat3", "nrs2"),
    ("g395h", "line3", "nrs1"),
    ("g395h", "line3", "nrs2"),
    ("g235h", "flat2", "nrs1"),
    ("g235h", "flat2", "nrs2"),
    ("g235h", "line2", "nrs1"),
    ("g235h", "line2", "nrs2"),
    ("g140h", "flat1", "nrs1"),
    ("g140h", "flat1", "nrs2"),
    ("g140h", "ref", "nrs1"),
    ("g140h", "ref", "nrs2"),
    ("g140h", "line1", "nrs1"),
    ("g140h", "line1", "nrs2"),
    ("g140h", "flat4", "nrs1"),
    ("g140h", "flat4", "nrs2"),
    ("g395m", "flat3", "nrs1"),
    ("g395m", "flat3", "nrs2"),
    ("g395m", "line3", "nrs1"),
    ("g395m", "line3", "nrs2"),
    ("g235m", "flat2", "nrs1"),
    ("g235m", "flat2", "nrs2"),
    ("g235m", "line2", "nrs1"),
    ("g235m", "line2", "nrs2"),
    ("g140m", "flat1", "nrs1"),
    ("g140m", "flat1", "nrs2"),
    ("g140m", "line1", "nrs1"),
    ("g140m", "line1", "nrs2"),
    ("g140m", "flat4", "nrs1"),
    ("g140m", "flat4", "nrs2"),
)

# Define the valid optical paths vs detector for NIRSpec IFU Science
# Tuples are (GRATING, FILTER, DETECTOR)
# The only combinations that result in data on the NRS2 detector are
# g140h/f100lp, g235h/f170lp, and g395h/f290lp.
NRS_IFU_VALID_OPTICAL_PATHS = (
    ("prism", "clear", "nrs1"),
    ("g140m", "f070lp", "nrs1"),
    ("g140m", "f100lp", "nrs1"),
    ("g235m", "f170lp", "nrs1"),
    ("g395m", "f290lp", "nrs1"),
    ("g140h", "f070lp", "nrs1"),
    ("g140h", "f100lp", "nrs1"),
    ("g140h", "f100lp", "nrs2"),
    ("g235h", "f170lp", "nrs1"),
    ("g235h", "f170lp", "nrs2"),
    ("g395h", "f290lp", "nrs1"),
    ("g395h", "f290lp", "nrs2"),
)


# Define the uncalibrated filters for NIRISS SOSS
# Data taken with these filters should not be processed beyond
# level 2a.
NIS_SOSS_UNCALIBRATED_FILTERS = ("f277w",)


# Key that uniquely identifies members.
MEMBER_KEY = "expname"

# Non-specified values found in DMS Association Pools
_EMPTY = (
    None,
    "",
    "NULL",
    "Null",
    "null",
    "--",
    "N",
    "n",
    "F",
    "f",
    "FALSE",
    "false",
    "False",
    "N/A",
    "n/a",
)

# Degraded status information
_DEGRADED_STATUS_OK = "No known degraded exposures in association."
_DEGRADED_STATUS_NOTOK = (
    "One or more members have an error associated with them."
    "\nDetails can be found in the member.exposerr attribute."
)


class DMSBaseMixin(ACIDMixin):
    """Association attributes common to DMS-based rules."""

    sequence = Counter(start=1)
    """
    The sequence number of the current association.
    Associations of the same type are sequenced.
    """

    def __init__(self, *args, **kwargs):
        super(DMSBaseMixin, self).__init__(*args, **kwargs)

        self._acid = None
        self._asn_name = None
        self.current_sequence = None
        if "degraded_status" not in self.data:
            self.data["degraded_status"] = _DEGRADED_STATUS_OK
        if "program" not in self.data:
            self.data["program"] = "noprogram"

    @classmethod
    def create(cls, item, version_id=None):
        """
        Create association if item belongs.

        Parameters
        ----------
        item : dict
            The item to initialize the association with.

        version_id : str or None
            Version ID to use in the name of this association.
            If None, nothing is added.

        Returns
        -------
        asn : `~jwst.associations.association.Association` or None
            The association or, if the item does not
            match this rule, None

        reprocess : list of `~jwst.associations.lib.process_list.ProcessList`
            List of items to process again.
        """
        asn, reprocess = super(DMSBaseMixin, cls).create(item, version_id)
        if not asn:
            return None, reprocess
        asn.current_sequence = next(asn.sequence)
        return asn, reprocess

    @property
    def acid(self):
        """
        Association candidate ID.

        Returns
        -------
        str
            The association candidate ID.
        """
        acid = self._acid
        if self._acid is None:
            acid = self.acid_from_constraints()
        return acid

    @property
    def asn_name(self):
        """
        The association name.

        The name that identifies this association. When dumped,
        will form the basis for the suggested file name.

        Typically, it is generated based on the current state of
        the association, but can be overridden.

        Returns
        -------
        str
            The association name in lowercase.
        """
        if self._asn_name:
            return self._asn_name

        program = self.data["program"]
        version_id = self.version_id
        asn_type = self.data["asn_type"]
        sequence = self.current_sequence

        if version_id:
            name = _ASN_NAME_TEMPLATE_STAMP.format(
                program=program,
                acid=self.acid.id,
                stamp=version_id,
                type=asn_type,
                sequence=sequence,
            )
        else:
            name = _ASN_NAME_TEMPLATE.format(
                program=program,
                acid=self.acid.id,
                type=asn_type,
                sequence=sequence,
            )
        return name.lower()

    @asn_name.setter
    def asn_name(self, name):
        """Override calculated association name."""
        self._asn_name = name

    @property
    def current_product(self):
        """
        Return last entry in products list.

        Returns
        -------
        dict
            Last entry in products list.
        """
        return self.data["products"][-1]

    @property
    def from_items(self):
        """
        The list of items that contributed to the association.

        Returns
        -------
        list
            List of items contributing to association.
        """
        try:
            items = [member.item for product in self["products"] for member in product["members"]]
        except KeyError:
            items = []
        return items

    @property
    def item_ids(self):
        """
        Set of all item IDs in all products of this association.

        Returns
        -------
        set
            Set of item IDs.
        """
        return {item["filename"] for item in self.from_items}

    @property
    def member_ids(self):
        """
        Set of all member IDs in all products of this association.

        Returns
        -------
        set
            Set of member IDs.
        """
        member_ids = {member[MEMBER_KEY] for member in self["product"]["members"]}
        return member_ids

    @property
    def validity(self):
        """
        Keeper of the validity tests.

        Returns
        -------
        dict
            Dictionary of validity tests.
        """
        try:
            validity = self._validity
        except AttributeError:
            self._validity = {}
            validity = self._validity
        return validity

    @validity.setter
    def validity(self, item):
        """Set validity dictionary."""
        self._validity = item

    def get_exposure_type(self, item, default="science"):
        """
        Determine the exposure type of an association pool item.

        Parameters
        ----------
        item : dict
            The association pool entry to determine the exposure type of.

        default : str or None
            The default exposure type.
            If None, routine will raise `LookupError`.

        Returns
        -------
        exposure_type : str
            Exposure type. Can be one of:

            - 'science': Item contains science data
            - 'target_acquisition': Item contains target acquisition data
            - 'autoflat': NIRSpec AUTOFLAT
            - 'autowave': NIRSpec AUTOWAVE
            - 'psf': PSF
            - 'imprint': MSA/IFU Imprint/Leakcal

        Raises
        ------
        LookupError
            When ``default`` is None and an exposure type cannot be determined.
        """
        return get_exposure_type(item, default=default, association=self)

    def is_member(self, new_member):
        """
        Check if member is already a member of product members list.

        Parameters
        ----------
        new_member : `~jwst.associations.lib.member.Member`
            The member to check for.

        Returns
        -------
        bool
            `True` if member is already in current product members list.
        """
        try:
            current_members = self.current_product["members"]
        except KeyError:
            return False

        for member in current_members:
            if member == new_member:
                return True
        return False

    def is_item_member(self, item):
        """
        Check if item is a member of this association.

        Parameters
        ----------
        item : dict
            The item to check for.

        Returns
        -------
        bool
            `True` if item is a member.
        """
        return item["filename"] in self.item_ids

    def is_item_ami(self, item):
        """
        Determine whether the specific item represents AMI data or not.

        This simply includes items with ``EXP_TYPE='NIS_AMI'``.

        Parameters
        ----------
        item : dict
            The item to check for.

        Returns
        -------
        bool
            Item represents an AMI exposure.
        """
        # If not a science exposure, such as target acquisitions,
        # then other indicators do not apply.
        if item["pntgtype"] != "science":
            return False

        # Target acquisitions are never AMI
        if item["exp_type"] in ACQ_EXP_TYPES:
            return False

        # Check for AMI exposure type
        try:
            is_ami = self.item_getattr(item, ["exp_type"])[1] in ["nis_ami"]
        except KeyError:
            is_ami = False

        return is_ami

    def is_item_coron(self, item):
        """
        Determine whether the specific item is coronagraphic data.

        This will include all items in CORON_EXP_TYPES (both NIRCam and MIRI),
        **except** for NIRCam short-wave detectors included in a
        coronagraphic exposure but do not have an occulter in their field-of-view.

        Parameters
        ----------
        item : dict
            The item to check for.

        Returns
        -------
        bool
            Item represents a true CORON exposure.
        """
        # If not a science exposure, such as target acquisitions,
        # then other indicators do not apply.
        if item["pntgtype"] != "science":
            return False

        # Target acquisitions are never Coron
        if item["exp_type"] in ACQ_EXP_TYPES:
            return False

        # Check for coronagraphic exposure type
        try:
            is_coron = self.item_getattr(item, ["exp_type"])[1] in CORON_EXP_TYPES
        except KeyError:
            is_coron = False
            return is_coron

        # Now do a special check for NRC_CORON exposures using full-frame readout,
        # which include extra detectors that do *not* have an occulter in them
        if item["exp_type"] == "nrc_coron" and item["subarray"] == "full":
            if item["pupil"] == "maskbar" and item["detector"] in ["nrca1", "nrca2", "nrca3"]:
                is_coron = False
            if item["pupil"] == "maskrnd" and item["detector"] in ["nrca1", "nrca3", "nrca4"]:
                is_coron = False

        return is_coron

    def is_item_tso(self, item, other_exp_types=None):
        """
        Determine whether given item is TSO.

        This is used to determine the naming of files,
        i.e., "rate" vs "rateints" and "cal" vs "calints".

        Parameters
        ----------
        item : dict
            The item to check for.

        other_exp_types : list of str or None
            List of other exposure types to consider TSO-like.

        Returns
        -------
        bool
            Item represents a TSO exposure.
        """
        # If not a science exposure, such as target acquisitions,
        # then other TSO indicators do not apply.
        if item["pntgtype"] != "science":
            return False

        # Target acquisitions are never TSO
        if item["exp_type"] in ACQ_EXP_TYPES:
            return False

        # Setup exposure list
        all_exp_types = TSO_EXP_TYPES.copy()
        if other_exp_types:
            all_exp_types += other_exp_types

        # Go through all other TSO indicators.
        try:
            is_tso = self.constraints["is_tso"].value == "t"
        except (AttributeError, KeyError):
            # No such constraint is defined. Just continue on.
            is_tso = False
        try:
            is_tso = is_tso or self.item_getattr(item, ["tsovisit"])[1] == "t"
        except KeyError:
            pass
        try:
            is_tso = is_tso or self.item_getattr(item, ["exp_type"])[1] in all_exp_types
        except KeyError:
            pass
        return is_tso

    def item_getattr(self, item, attributes):
        """
        Return value from any of a list of attributes.

        Parameters
        ----------
        item : dict
            Item to retrieve from.

        attributes : list
            List of attributes.

        Returns
        -------
        tuple
            Returns the attribute and the value from
            which the value was taken, in the form of
            ``(attribute, value)``.

        Raises
        ------
        KeyError
            None of the attributes are found in the dictionary.
        """
        return item_getattr(item, attributes, self)

    def new_product(self, product_name=PRODUCT_NAME_DEFAULT):
        """
        Start a new product.

        Parameters
        ----------
        product_name : str
            Product name.
        """
        product = {"name": product_name, "members": []}
        try:
            self.data["products"].append(product)
        except (AttributeError, KeyError):
            self.data["products"] = [product]

    def update_asn(self, item=None, member=None):  # noqa: ARG002
        """
        Update association meta information.

        Parameters
        ----------
        item : dict or None
            Item to use as a source. If not given, item-specific
            information will be left unchanged.

        member : `~jwst.associations.lib.member.Member` or None
            An association member to use as source.
            If not given, member-specific information will be updated
            from current association/product membership.

        Notes
        -----
        If both ``item`` and ``member`` are given,
        information in ``member`` will take precedence.
        """
        self.update_degraded_status()

    def update_degraded_status(self):
        """Update association degraded status."""
        if self.data["degraded_status"] == _DEGRADED_STATUS_OK:
            for product in self.data["products"]:
                for member in product["members"]:
                    try:
                        exposerr = member["exposerr"]
                    except KeyError:
                        continue
                    else:
                        if exposerr not in _EMPTY:
                            self.data["degraded_status"] = _DEGRADED_STATUS_NOTOK
                            break

    def update_validity(self, entry):
        """Update validity checks for validity tests that aren't validated."""
        for test in self.validity.values():
            if not test["validated"]:
                test["validated"] = test["check"](entry)

    @classmethod
    def reset_sequence(cls):
        """Reset sequence counter to one."""
        cls.sequence = Counter(start=1)

    @classmethod
    def validate(cls, asn, error_on_fail=True):
        """
        Validate candidate against all association validity tests.

        Parameters
        ----------
        asn : `~jwst.associations.association.Association`
            The association candidate to validate.

        error_on_fail : bool
            On validation error, throw exception instead of
            changing return status.

        Returns
        -------
        bool
            `True` if candidate is valid. When invalid, an exception is raised
            if ``error_on_fail`` is `True`, otherwise `False`.

        Raises
        ------
        jwst.associations.exceptions.AssociationNotValidError
            Validation failed and ``error_on_fail`` is `True`.
        """
        result = super(DMSBaseMixin, cls).validate(asn, error_on_fail=error_on_fail)
        if not result:
            return result

        if isinstance(asn, DMSBaseMixin):
            try:
                result = all(test["validated"] for test in asn.validity.values())
            except (AttributeError, KeyError):
                if error_on_fail:
                    raise AssociationNotValidError("Validation failed") from None
                else:
                    return False
            if not result:
                if error_on_fail:
                    raise AssociationNotValidError("Validation failed validity tests.")
                else:
                    return False

        return True

    def get_exposure(self):
        """
        Get string representation of the exposure ID.

        Returns
        -------
        exposure : str
            The Level3 Product name representation
            of the exposure and activity ID.
        """
        exposure = ""
        try:
            activity_id = format_list(self.constraints["activity_id"].found_values)
        except KeyError:
            pass
        else:
            if activity_id not in _EMPTY:
                exposure = f"{activity_id:0>2s}"
        return exposure

    def get_instrument(self):
        """
        Get string representation of the instrument.

        Returns
        -------
        instrument : str
            The Level3 Product name representation
            of the instrument.
        """
        instrument = format_list(self.constraints["instrument"].found_values)
        return instrument

    def get_opt_element(self):
        """
        Get string representation of the optical elements.

        This includes only elements contained in the filter/pupil
        wheels of the instrument.

        Returns
        -------
        opt_elem : str
            The Level3 Product name representation
            of the optical elements.
        """
        # Retrieve all the optical elements
        opt_elems = []
        for opt_elem in ["opt_elem", "opt_elem2"]:
            try:
                values = list(self.constraints[opt_elem].found_values)
            except KeyError:
                pass
            else:
                values.sort(key=str.lower)
                value = format_list(values)
                if value not in _EMPTY:
                    opt_elems.append(value)

        # Build the string. Sort the elements in order to
        # create data-independent results
        opt_elems.sort(key=str.lower)
        opt_elem = "-".join(opt_elems)
        if opt_elem == "":
            opt_elem = "clear"

        return opt_elem

    def get_slit_name(self):
        """
        Get string representation of the slit name (NIRSpec fixed-slit only).

        Returns
        -------
        slit_name : str
            The Level3 Product name representation
            of the slit name.
        """
        # Retrieve all the slit names (sometimes there can be 2)
        slit_names = []
        for fxd_slit in ["fxd_slit", "fxd_slit2"]:
            try:
                values = list(self.constraints[fxd_slit].found_values)
            except KeyError:
                pass
            else:
                values.sort(key=str.lower)
                value = format_list(values)
                if value not in _EMPTY and value not in slit_names:
                    slit_names.append(value)

        # Build the string. Sort the elements in order to
        # create data-independent results
        slit_names.sort(key=str.lower)
        slit_name = "-".join(slit_names)

        # Slit name may be empty string
        return slit_name

    def get_subarray(self):
        """
        Get string representation of the subarray.

        Returns
        -------
        subarray : str
            The Level3 Product name representation
            of the subarray.
        """
        result = ""
        try:
            subarray = format_list(self.constraints["subarray"].found_values)
        except KeyError:
            subarray = None
        if subarray == "full":
            subarray = None
        if subarray is not None:
            result = subarray

        return result

    def get_target(self):
        """
        Get string representation of the target.

        Returns
        -------
        target : str
            The Level3 Product name representation
            of the target or source ID.
        """
        attrs = self.constraints.get_all_attr("found_values", name="target")
        if attrs:
            value = attrs[0][1]
        else:
            value = []
        target_id = format_list(value)
        target = f"t{str(target_id):0>3s}"
        return target

    def get_grating(self):
        """
        Get string representation of the grating in use.

        Returns
        -------
        grating : str
            The Level3 Product name representation
            of the grating in use.
        """
        grating_id = format_list(self.constraints["grating"].found_values)
        grating = f"{str(grating_id):0>3s}"
        return grating

    def __eq__(self, other):
        """
        Compare equality of two associations.

        Parameters
        ----------
        other : `~jwst.associations.association.Association`
            The other association to compare against.

        Returns
        -------
        bool
            `True` if other association is equal to self.
        """
        result = NotImplemented
        if isinstance(other, DMSBaseMixin):
            try:
                compare_asns(self, other)
            except MultiDiffError:
                result = False
            else:
                result = True

        return result

    def __ne__(self, other):
        """
        Compare inequality of two associations.

        Parameters
        ----------
        other : `~jwst.associations.association.Association`
            The other association to compare against.

        Returns
        -------
        bool
            `True` if other association is not equal to self.
        """
        if isinstance(other, DMSBaseMixin):
            return not self.__eq__(other)

        return NotImplemented


# -----------------
# Basic constraints
# -----------------


class DMSAttrConstraint(AttrConstraint):
    """
    DMS-focused attribute constraint.

    Forces definition of invalid values.
    """

    def __init__(self, **kwargs):
        if kwargs.get("invalid_values", None) is None:
            kwargs["invalid_values"] = _EMPTY

        super(DMSAttrConstraint, self).__init__(**kwargs)


class Constraint_NIRCamImageNoDisperser(Constraint):
    """Constraint for engineering imaging templated data."""

    def __init__(self, *args, **kwargs):  # noqa: ARG002
        super(Constraint_NIRCamImageNoDisperser, self).__init__(
            [
                # Exclude any candidate with EXP_TYPE=NRC_IMAGE and any
                # PUPIL value containing "DHS" or "GRISM".
                Constraint(
                    [
                        DMSAttrConstraint(
                            name="exp_type",
                            sources=["exp_type"],
                            value="nrc_image",
                        ),
                        DMSAttrConstraint(
                            name="pupil",
                            sources=["pupil"],
                            value="gdhs0|gdhs60|grismc|grismr|grismv2|grismv3",
                        ),
                    ],
                    reduce=Constraint.notall,
                ),
            ],
            name="is_image_no_disperser",
        )


class Constraint_TargetAcq(SimpleConstraint):
    """
    Select on target acquisition exposures.

    Parameters
    ----------
    association : `~jwst.associations.association.Association`
        If specified, use the
        :meth:`~jwst.associations.lib.dms_base.DMSBaseMixin.get_exposure_type`
        method of the association rather than the utility version.
    """

    def __init__(self, association=None):
        if association is None:
            _get_exposure_type = get_exposure_type
        else:
            _get_exposure_type = association.get_exposure_type

        super(Constraint_TargetAcq, self).__init__(
            name="target_acq", value="target_acquisition", sources=_get_exposure_type
        )


class Constraint_TSO(Constraint):
    """Match on Time-Series Observations (TSO)."""

    def __init__(self, *args, **kwargs):  # noqa: ARG002
        super(Constraint_TSO, self).__init__(
            [
                DMSAttrConstraint(sources=["pntgtype"], value="science"),
                Constraint(
                    [
                        DMSAttrConstraint(
                            sources=["tsovisit"],
                            value="t",
                        ),
                        DMSAttrConstraint(
                            sources=["exp_type"],
                            value="|".join(TSO_EXP_TYPES),
                        ),
                    ],
                    reduce=Constraint.any,
                ),
            ],
            name="is_tso",
        )


class Constraint_NotBkgd(Constraint):
    """Match on non-background-target observations."""

    def __init__(self, *args, **kwargs):  # noqa: ARG002
        super(Constraint_NotBkgd, self).__init__(
            [DMSAttrConstraint(name="bkgdtarg", sources=["bkgdtarg"], force_unique=False)],
            reduce=Constraint.notany,
        )


class Constraint_NotBkgdOrTSO(Constraint):
    """Match on non-background, non-TSO observations."""

    def __init__(self, *args, **kwargs):  # noqa: ARG002
        super(Constraint_NotBkgdOrTSO, self).__init__(
            [
                DMSAttrConstraint(name="bkgdtarg", sources=["bkgdtarg"]),
                Constraint_TSO(),
            ],
            reduce=Constraint.notany,
        )


class Constraint_NotTSO(Constraint):
    """Match on non-TSO observations."""

    def __init__(self, *args, **kwargs):  # noqa: ARG002
        super(Constraint_NotTSO, self).__init__(
            [Constraint_TSO()],
            reduce=Constraint.notany,
        )


class Constraint_WFSC(Constraint):
    """Match on Wave Front Sensing and Control (WFSC) Observations."""

    def __init__(self, *args, **kwargs):  # noqa: ARG002
        super(Constraint_WFSC, self).__init__(
            [
                Constraint(
                    [
                        DMSAttrConstraint(
                            name="wfsc", sources=["visitype"], value=".+wfsc.+", force_unique=True
                        )
                    ]
                )
            ]
        )


# #########
# Utilities
# #########


def format_list(alist):
    """
    Format a list according to DMS naming specs.

    Parameters
    ----------
    alist : list
        The list of strings.

    Returns
    -------
    str
        A formatted string generated from the list of strings provided.
    """
    return "-".join(alist)


def get_exposure_type(item, default="science", association=None):
    """
    Determine the exposure type of an association pool item.

    Parameters
    ----------
    item : dict
        The pool entry to determine the exposure type of.
    default : str or None
        The default exposure type.
        If None, routine will raise `LookupError`.
    association : `~jwst.associations.association.Association`
        An association, if provided.

    Returns
    -------
    exposure_type : str
        Exposure type. Can be one of:

        - 'science': Item contains science data
        - 'target_acquisition': Item contains target acquisition data
        - 'autoflat': NIRSpec AUTOFLAT
        - 'autowave': NIRSpec AUTOWAVE
        - 'psf': PSF
        - 'imprint': MSA/IFU Imprint/Leakcal

    Raises
    ------
    LookupError
        When ``default`` is None and an exposure type cannot be determined.
    """

    # Specify how attributes of the item are retrieved.
    def _item_attr(item, sources):
        """
        Get attribute value of an item.

        This simplifies the call to :func:`item_getattr`.

        Parameters
        ----------
        item : object or dict
            The item with attributes.
        sources : str or list of str
            The attributes to get values for.

        Returns
        -------
        value
            The attribute value of the item.
        """
        source, value = item_getattr(item, sources, association=association)
        return value

    # Define default type.
    result = default

    # Retrieve pointing type. This decides the basic exposure type.
    # If the pointing is not science, we're done.
    try:
        result = _item_attr(item, ["pntgtype"])
    except KeyError:
        pass
    else:
        if result != "science":
            return result

    # We have a science exposure. Refine further.
    #
    # Base type off of exposure type.
    try:
        exp_type = _item_attr(item, ["exp_type"])
    except KeyError:
        raise LookupError("Exposure type cannot be determined") from None

    result = EXPTYPE_MAP.get(exp_type, default)

    if result is None:
        raise LookupError("Cannot determine exposure type")

    # If result is not science, we're done.
    if result != "science":
        return result

    # For `science` data, compare against special modifiers
    # to further refine the type.
    for special, source in SPECIAL_EXPOSURE_MODIFIERS.items():
        try:
            _item_attr(item, source)
        except KeyError:
            pass
        else:
            result = special
            break

    return result


def item_getattr(item, attributes, association=None):
    """
    Return value from any of a list of attributes.

    Parameters
    ----------
    item : dict
        Item to retrieve from.

    attributes : list
        List of attributes.

    Returns
    -------
    tuple
        Returns the value and the attribute from
        which the value was taken.

    Raises
    ------
    KeyError
        None of the attributes are found in the dictionary.
    """
    if association is None:
        invalid_values = _EMPTY
    else:
        invalid_values = association.INVALID_VALUES
    return getattr_from_list(item, attributes, invalid_values=invalid_values)


def get_detector(item):
    """
    Retrieve the detector from the given item.

    Parameters
    ----------
    item : dict
        Item to retrieve from.

    Returns
    -------
    detector : str
        Detector name.
    """
    _, detector = item_getattr(item, ["detector"])
    return detector


def nrsfss_valid_detector(item):
    """
    Check that a slit/grating/filter combo can appear on the detector.

    Returns
    -------
    bool
        `True` if the slit + grating + filter combination can generate data on the detector.
    """
    try:
        _, detector = item_getattr(item, ["detector"])
        _, nrs_filter = item_getattr(item, ["filter"])
        _, grating = item_getattr(item, ["grating"])
        _, slit = item_getattr(item, ["fxd_slit"])
    except KeyError:
        return False

    # Reduce all A slits to just 'a'.
    if slit != "s200b1":
        slit = "a"

    return (slit, grating, nrs_filter, detector) in NRS_FSS_VALID_OPTICAL_PATHS


def nrsifu_valid_detector(item):
    """
    Check that a grating/filter combo can appear on the detector.

    Returns
    -------
    bool
        `True` if the grating + filter combination can generate data on the detector.
    """
    _, exp_type = item_getattr(item, ["exp_type"])
    if exp_type != "nrs_ifu":
        return True

    try:
        _, detector = item_getattr(item, ["detector"])
        _, nrs_filter = item_getattr(item, ["filter"])
        _, grating = item_getattr(item, ["grating"])
    except KeyError:
        return False

    return (grating, nrs_filter, detector) in NRS_IFU_VALID_OPTICAL_PATHS


def nrslamp_valid_detector(item):
    """
    Check that a grating/lamp combo can appear on the detector.

    Returns
    -------
    bool
        `True` if the grating + lamp combination can generate data on the detector.
    """
    try:
        _, detector = item_getattr(item, ["detector"])
        _, grating = item_getattr(item, ["grating"])
        _, opmode = item_getattr(item, ["opmode"])
    except KeyError:
        return False

    if opmode in ["msaspec"]:
        # All settings can result in data on both detectors,
        # depending on which MSA shutters are open
        return True

    elif opmode in ["ifu"]:
        # Need lamp value for IFU mode
        try:
            _, lamp = item_getattr(item, ["lamp"])
        except KeyError:
            return False

        # Just a checklist of paths:
        if grating in ["g395h", "g235h"]:
            # long-wave, high-res gratings result in data on both detectors
            return True
        elif grating in ["g395m", "g235m", "g140m"] and detector == "nrs1":
            # all medium-res gratings result in data only on NRS1 detector
            return True
        elif grating == "prism" and detector == "nrs1":
            # prism results in data only on NRS1 detector
            return True
        elif grating == "g140h":
            # short-wave, high-res grating results in data on both detectors,
            # except when lamp FLAT4 is in use (no data on NRS2)
            if not (detector == "nrs2" and lamp == "flat4"):
                return True

    elif opmode in ["fixedslit"]:
        # All slits illuminated by lamps, regardless of grating or subarray
        try:
            _, lamp = item_getattr(item, ["lamp"])
        except KeyError:
            return False

        return (grating, lamp, detector) in NRS_FSS_VALID_LAMP_OPTICAL_PATHS

    # Nothing has matched. Not valid.
    return False


def nrccoron_valid_detector(item):
    """
    Check that a coronagraphic mask + detector combo is valid.

    Returns
    -------
    bool
        `True` if the mask + detector combination should be calibrated.
    """
    try:
        _, detector = item_getattr(item, ["detector"])
        _, subarray = item_getattr(item, ["subarray"])
        _, pupil = item_getattr(item, ["pupil"])
    except KeyError:
        return False

    # Just a checklist of paths:
    if subarray == "full":
        # maskbar has occulted target only in detector nrca4
        if pupil == "maskbar" and detector in ["nrca1", "nrca2", "nrca3"]:
            return False
        # maskrnd has occulted target only in detector nrca2
        elif pupil == "maskrnd" and detector in ["nrca1", "nrca3", "nrca4"]:
            return False
        else:
            return True
    else:
        return True


def nissoss_calibrated_filter(item):
    """
    Check that a NIRISS filter is calibrated.

    Returns
    -------
    bool
        `True` if filter is to be calibrated.
    """
    _, exp_type = item_getattr(item, ["exp_type"])
    if exp_type != "nis_soss":
        return True

    try:
        _, nis_filter = item_getattr(item, ["filter"])
    except KeyError:
        return False

    return nis_filter not in NIS_SOSS_UNCALIBRATED_FILTERS
