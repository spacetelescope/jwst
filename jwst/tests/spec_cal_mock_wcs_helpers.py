"""Mock spectral data in cal format with simple mocked WCS."""

import gwcs
import numpy as np
import stdatamodels.jwst.datamodels as dm
from astropy.modeling.models import Identity, Mapping, Scale, Shift
from stcal.alignment import wcs_bbox_from_shape

from jwst.exp_to_source import multislit_to_container

__all__ = [
    "simple_wcs",
    "simple_wcs_transpose",
    "simple_wcs_ifu",
    "nirspec_fs_mock_wcs",
    "nirspec_mos_mock_wcs",
    "nirspec_bots_mock_wcs",
    "miri_lrs_fs_mock_wcs",
    "miri_mrs_mock_wcs",
    "nircam_dhs_mock_wcs",
    "niriss_wfss_l2_mock_wcs",
    "niriss_wfss_l3_mock_wcs",
    "niriss_soss_sub256_mock_wcs",
    "niriss_soss_sub96_mock_wcs",
    "niriss_soss_superstripe_mock_wcs",
    "niriss_soss_full_mock_wcs",
    "niriss_soss_f277w_mock_wcs",
]


def simple_wcs():
    """
    Mock a simple horizontal dispersion WCS.

    Returns
    -------
    wcs : `~gwcs.wcs.WCS`
        The WCS object.
    """
    shape = (50, 50)
    ycenter = shape[0] // 2.0

    # Set up for a simple spatial scale of 0.1 arcsec/pix
    cdelt1 = 1e-7 / 3600  # negligible in RA to avoid cos(Dec) effects
    cdelt2 = 0.1 / 3600  # 0.1 arcsec / pixel in Dec
    cdelt3 = 0.01

    crval1 = 45.0
    crval2 = 45.1
    crval3 = 7.5

    ra = Shift(1 - ycenter) | Scale(cdelt1) | Shift(crval1)
    dec = Shift(1 - ycenter) | Scale(cdelt2) | Shift(crval2)
    wave = Scale(cdelt3) | Shift(crval3)
    det2slit = Mapping((1, 1, 0), n_inputs=2) | Identity(2) & wave
    slit2world = ra & dec & Identity(1)

    input_frame = gwcs.Frame2D(name="detector")
    slit_frame = gwcs.CoordinateFrame(
        name="slit_frame",
        naxes=3,
        axes_order=(0, 1, 2),
        axes_type=["SPATIAL", "SPATIAL", "SPECTRAL"],
    )
    output_frame = gwcs.CoordinateFrame(
        name="world", naxes=3, axes_order=(0, 1, 2), axes_type=["SPATIAL", "SPATIAL", "SPECTRAL"]
    )
    pipeline = [(input_frame, det2slit), (slit_frame, slit2world), (output_frame, None)]
    wcs = gwcs.WCS(pipeline)

    # Add a bounding box
    wcs.bounding_box = wcs_bbox_from_shape(shape)

    return wcs


def simple_wcs_transpose():
    """
    Mock a simple vertical dispersion WCS.

    Returns
    -------
    wcs : `~gwcs.wcs.WCS`
        The WCS object.
    """
    shape = (50, 50)
    xcenter = shape[1] // 2.0

    # Set up for a simple spatial scale of 0.1 arcsec/pix
    cdelt1 = 1e-7 / 3600  # negligible in RA to avoid cos(Dec) effects
    cdelt2 = 0.1 / 3600  # 0.1 arcsec / pixel in Dec
    cdelt3 = -0.01

    crval1 = 45.0
    crval2 = 45.1
    crval3 = 7.5

    ra = Shift(1 - xcenter) | Scale(cdelt1) | Shift(crval1)
    dec = Shift(1 - xcenter) | Scale(cdelt2) | Shift(crval2)
    wave = Scale(cdelt3) | Shift(crval3)
    mapping = Mapping((0, 0, 1), n_inputs=2)
    transform = mapping | ra & dec & wave

    input_frame = gwcs.Frame2D(name="detector")
    output_frame = gwcs.CoordinateFrame(
        name="world", naxes=3, axes_order=(0, 1, 2), axes_type=["SPATIAL", "SPATIAL", "SPECTRAL"]
    )
    wcs = gwcs.WCS(transform, input_frame=input_frame, output_frame=output_frame)

    # Add a bounding box
    wcs.bounding_box = wcs_bbox_from_shape(shape)

    return wcs


def simple_wcs_ifu():
    """
    Mock a simple IFU WCS.

    Returns
    -------
    wcs : `~gwcs.wcs.WCS`
        The WCS object.
    """
    shape = (10, 50, 50)
    xcenter = shape[1] // 2.0

    cdelt1 = 0.1
    cdelt2 = 1e-7
    cdelt3 = -0.01

    crval1 = 45.0
    crval2 = 45.1
    crval3 = 7.5

    ra = Shift(1 - xcenter) | Scale(cdelt1) | Shift(crval1)
    dec = Scale(cdelt2) | Shift(crval2)
    wave = Scale(cdelt3) | Shift(crval3)
    mapping = Mapping((0, 1, 2), n_inputs=3)
    transform = mapping | ra & dec & wave

    input_frame = gwcs.CoordinateFrame(
        name="detector", naxes=3, axes_order=(0, 1, 2), axes_type=["SPATIAL", "SPATIAL", "SPECTRAL"]
    )
    output_frame = gwcs.CoordinateFrame(
        name="world", naxes=3, axes_order=(0, 1, 2), axes_type=["SPATIAL", "SPATIAL", "SPECTRAL"]
    )
    wcs = gwcs.WCS(transform, input_frame=input_frame, output_frame=output_frame)

    return wcs


def _int_times_table(n_entry, int1_times=None, num_superstripe=0):
    """
    Make an integration times table, to store as ``model.int_times`` or ``model.int_times_stripe``.

    Parameters
    ----------
    n_entry : int
        Length of the integration table to create
    int1_times : list
        List of 6 time entries corresponding to the values for the first
        integration for MJD UTC start, mid and end; BJD TDB start, mid, and end.
    num_superstripe : int, optional
        If greater than 0, the output table contains the stripe number as well
        as the integration number, matching the format for ``int_times_stripe``
        instead of ``int_times``.

    Returns
    -------
    int_times : ndarray
        Record array with expected time fields. Integrations are regularly
        spaced, with a little noise in the recorded time.
    """
    if int1_times is None:
        int1_times = [
            59729.04367729,
            59729.04378181,
            59729.04388632,
            59729.04731706,
            59729.04742158,
            59729.04752609,
        ]
    integrations = []
    rng = np.random.default_rng(seed=42)
    for i in range(n_entry):
        # add new integrations with regular spacing, plus a little noise for non-trivial tests
        new_times = [t + 3.2e-5 * i + 1e-7 * rng.random() for t in int1_times]
        if num_superstripe > 0:
            int_num = i // num_superstripe + 1
            stripe = i % num_superstripe + 1
            new_int = tuple([int_num, stripe] + new_times)
        else:
            new_int = tuple([i + 1] + new_times)
        integrations.append(new_int)

    dtype = [
        ("integration_number", "i4"),
        ("int_start_MJD_UTC", "f8"),
        ("int_mid_MJD_UTC", "f8"),
        ("int_end_MJD_UTC", "f8"),
        ("int_start_BJD_TDB", "f8"),
        ("int_mid_BJD_TDB", "f8"),
        ("int_end_BJD_TDB", "f8"),
    ]
    if num_superstripe > 0:
        dtype.insert(1, ("stripe_number", "i4"))

    integration_table = np.array(integrations, dtype=dtype)
    return integration_table


def nirspec_fs_mock_wcs():
    """
    Mock one slit in NIRSpec FS mode.

    Returns
    -------
    SlitModel
        The mock model.
    """
    model = dm.SlitModel()
    model.meta.instrument.name = "NIRSPEC"
    model.meta.instrument.detector = "NRS1"
    model.meta.instrument.filter = "F290LP"
    model.meta.instrument.grating = "G395H"
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.instrument.fixed_slit = "S200A1"
    model.meta.exposure.nints = 1
    model.meta.exposure.type = "NRS_FIXEDSLIT"
    model.meta.subarray.name = "ALLSLITS"
    model.source_type = "EXTENDED"
    model.source_xpos = 0.0
    model.source_ypos = 0.0

    model.meta.wcsinfo.dispersion_direction = 1
    model.meta.wcs = simple_wcs()

    model.data = np.arange(50 * 50, dtype=float).reshape((50, 50))
    model.var_poisson = model.data * 0.02
    model.var_rnoise = model.data * 0.02
    model.var_flat = model.data * 0.05
    return model


def nirspec_mos_mock_wcs():
    """
    Mock three slits in NIRSpec MOS mode.

    Returns
    -------
    MultiSlitModel
        The mock model.
    """
    model = dm.MultiSlitModel()
    model.meta.instrument.name = "NIRSPEC"
    model.meta.instrument.detector = "NRS1"
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.exposure.type = "NRS_MSASPEC"
    model.meta.exposure.nints = 1

    nslit = 3
    for i in range(nslit):
        slit = nirspec_fs_mock_wcs()
        slit.name = str(i + 1)
        model.slits.append(slit)

    return model


def nirspec_bots_mock_wcs():
    """
    Mock a single slit with 10 integrations in NIRSpec BOTS mode.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = dm.CubeModel()
    model.meta.instrument.name = "NIRSPEC"
    model.meta.instrument.detector = "NRS1"
    model.meta.instrument.filter = "F290LP"
    model.meta.instrument.grating = "G395H"
    model.meta.observation.date = "2022-05-30"
    model.meta.observation.time = "01:03:16.369"
    model.meta.instrument.fixed_slit = "S1600A1"
    model.meta.exposure.type = "NRS_BRIGHTOBJ"
    model.meta.subarray.name = "SUB2048"
    model.meta.exposure.nints = 10
    model.meta.exposure.segment_number = 2
    model.meta.visit.tsovisit = True

    model.name = "S1600A1"
    model.meta.target.source_type = "POINT"
    model.meta.wcsinfo.dispersion_direction = 1
    model.meta.wcs = simple_wcs()
    model.meta.aperture.position_angle = 150.0

    model.data = np.arange(10 * 50 * 50, dtype=float).reshape((10, 50, 50))
    model.var_poisson = model.data * 0.02
    model.var_rnoise = model.data * 0.02
    model.var_flat = model.data * 0.05

    # Add an int_times table
    model.int_times = _int_times_table(10)

    return model


def miri_lrs_fs_mock_wcs():
    """
    Mock a spectral image in MIRI LRS FS mode.

    Returns
    -------
    ImageModel
        The mock model.
    """
    model = dm.ImageModel()
    model.meta.instrument.name = "MIRI"
    model.meta.instrument.detector = "MIRIMAGE"
    model.meta.instrument.filter = "P750L"
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.exposure.nints = 1
    model.meta.exposure.type = "MIR_LRS-FIXEDSLIT"
    model.meta.subarray.name = "FULL"
    model.meta.target.source_type = "EXTENDED"
    model.meta.dither.dithered_ra = 45.0
    model.meta.dither.dithered_dec = 45.0

    model.meta.wcsinfo.dispersion_direction = 2
    model.meta.wcs = simple_wcs_transpose()

    model.data = np.arange(50 * 50, dtype=float).reshape((50, 50))
    model.dq = np.zeros((50, 50), dtype=np.uint32)
    model.err = model.data * 0.02
    model.var_poisson = model.data * 0.02
    model.var_rnoise = model.data * 0.02
    model.var_flat = model.data * 0.05
    return model


def miri_mrs_mock_wcs():
    """
    Mock an IFU cube in MIRI MRS mode.

    Returns
    -------
    IFUCubeModel
        The mock model.
    """
    model = dm.IFUCubeModel()
    model.meta.instrument.name = "MIRI"
    model.meta.instrument.detector = "MIRIFULONG"
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.exposure.type = "MIR_MRS"
    model.meta.subarray.name = "FULL"

    model.meta.wcsinfo.dispersion_direction = 2
    model.meta.photometry.pixelarea_steradians = 1.0
    model.meta.wcs = simple_wcs_ifu()
    model.meta.aperture.position_angle = 150.0

    model.data = np.arange(10 * 50 * 50, dtype=float).reshape((10, 50, 50))
    model.var_poisson = model.data * 0.02
    model.var_rnoise = model.data * 0.02
    model.var_flat = model.data * 0.05
    model.weightmap = np.full_like(model.data, 1.0)
    return model


def nircam_dhs_mock_wcs():
    """
    Mock a substripe MultiSlitModel in NIRCam DHS TSGRISM mode.

    Returns
    -------
    MultiSlitModel
        The mock model.
    """
    model = dm.MultiSlitModel()
    model.meta.instrument.name = "NIRCAM"
    model.meta.instrument.detector = "NRCA1"
    model.meta.observation.date = "2026-02-18"
    model.meta.observation.time = "06:24:45.569"
    model.meta.exposure.type = "NRC_TSGRISM"
    intend = 3
    model.meta.exposure.integration_start = 1
    model.meta.exposure.integration_end = intend
    model.meta.exposure.nints = intend
    model.int_times = _int_times_table(3)
    for _ in range(2):
        submodel = dm.SlitModel()
        submodel.meta.wcsinfo.dispersion_direction = 1
        submodel.meta.photometry.pixelarea_steradians = 1.0
        submodel.meta.wcs = simple_wcs()

        submodel.data = np.arange(intend * 50 * 50, dtype=float).reshape((intend, 50, 50))
        submodel.var_poisson = submodel.data * 0.02
        submodel.var_rnoise = submodel.data * 0.02
        submodel.var_flat = submodel.data * 0.05
        submodel.update(model)
        model.slits.append(submodel)
    return model


def niriss_wfss_l2_mock_wcs():
    """
    Mock 3 slits in NIRISS WFSS mode, level 2 style.

    The slits correspond to a single exposure, with one slit per extracted source.

    Returns
    -------
    MultiSlitModel
        The mock model.
    """
    model = dm.MultiSlitModel()
    model.meta.instrument.name = "NIRISS"
    model.meta.instrument.detector = "NIS"
    model.meta.instrument.filter = "GR150R"
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.observation.program_number = "1"
    model.meta.observation.observation_number = "1"
    model.meta.observation.visit_number = "1"
    model.meta.observation.visit_group = "1"
    model.meta.observation.sequence_id = "1"
    model.meta.observation.activity_id = "1"
    model.meta.observation.exposure_number = "5"
    model.meta.exposure.type = "NIS_WFSS"
    model.meta.wcsinfo = {}
    model.meta.wcsinfo.s_region = (
        "POLYGON ICRS  247.883569817 30.206692493 247.901987783 "
        "30.174116268 247.864126916 30.158804440 247.846405241 30.190721550"
    )

    slit0 = nirspec_fs_mock_wcs()
    # give contam a unique value so we know it has ended up in the right column later
    slit0.contam = np.zeros_like(slit0.data) + 3
    # same with contamcorr_data
    slit0.contamcorr_data = np.zeros_like(slit0.data) + 4

    nslit = 3
    for i in range(nslit):
        slit = slit0.copy()
        slit.name = str(i + 1)
        slit.source_id = 0
        slit.meta.exposure.type = "NIS_WFSS"
        model.slits.append(slit)

    return model


def niriss_wfss_l3_mock_wcs():
    """
    Mock 3 slits in NIRISS WFSS mode, level 3 style.

    Here the container has one MultiSlitModel per source, and each model has one
    slit per exposure.

    Returns
    -------
    list of SourceModelContainer
        The mock models.
    """
    model = niriss_wfss_l2_mock_wcs()
    for i, slit in enumerate(model.slits):
        slit.meta.filename = f"test{i}_s2d.fits"
    container_dict = multislit_to_container([model])
    sources = list(container_dict.values())
    model.close()
    return sources


def _niriss_soss_base():
    """
    Mock a multi-integration cube with metadata for NIRISS SOSS mode.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = dm.CubeModel()
    model.meta.instrument.name = "NIRISS"
    model.meta.instrument.detector = "NIS"
    model.meta.instrument.filter = "CLEAR"
    model.meta.instrument.pupil_position = 245.79
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.exposure.type = "NIS_SOSS"
    model.meta.exposure.nints = 3

    model.meta.target.source_type = "POINT"
    model.meta.wcsinfo.dispersion_direction = 1
    model.meta.wcs = simple_wcs()

    return model


def niriss_soss_sub256_mock_wcs():
    """
    Mock 3 integrations in NIRISS SOSS mode, subarray SUBSTRIP256.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = _niriss_soss_base()
    model.meta.subarray.name = "SUBSTRIP256"

    shape = (3, 256, 2048)
    model.data = np.ones(shape, dtype=np.float32)
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.err = model.data * 0.02
    model.var_poisson = model.data * 0.001
    model.var_rnoise = model.data * 0.001
    model.var_flat = model.data * 0.001
    return model


def niriss_soss_sub96_mock_wcs():
    """
    Mock 3 integrations in NIRISS SOSS mode, subarray SUBSTRIP96.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = _niriss_soss_base()
    model.meta.subarray.name = "SUBSTRIP96"

    shape = (3, 96, 2048)
    model.data = np.ones(shape, dtype=np.float32)

    # add a little noise to the data so fitting is more robust
    rng = np.random.default_rng(seed=77)
    noise = rng.standard_normal(shape) * 1e-6
    model.data += noise

    model.dq = np.zeros(shape, dtype=np.uint32)
    model.err = model.data * 0.02
    model.var_poisson = model.data * 0.001
    model.var_rnoise = model.data * 0.001
    model.var_flat = model.data * 0.001

    return model


def niriss_soss_superstripe_mock_wcs():
    """
    Mock 3 integrations in NIRISS SOSS mode with superstriping.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = niriss_soss_sub256_mock_wcs()
    model.meta.subarray.name = "SUB204STRIPE_SOSS"
    model.meta.visit.tsovisit = True
    model.int_times = _int_times_table(3)
    model.int_times_stripe = _int_times_table(30, num_superstripe=10)

    return model


def niriss_soss_full_mock_wcs():
    """
    Mock 3 integrations in NIRISS SOSS mode, subarray FULL.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = _niriss_soss_base()
    model.meta.subarray.name = "FULL"

    shape = (3, 2048, 2048)
    model.data = np.ones(shape, dtype=np.float32)
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.err = model.data * 0.02
    model.var_poisson = model.data * 0.001
    model.var_rnoise = model.data * 0.001
    model.var_flat = model.data * 0.001

    return model


def niriss_soss_f277w_mock_wcs():
    """
    Mock 3 integrations in NIRISS SOSS mode, filter F277W.

    Returns
    -------
    CubeModel
        The mock model.
    """
    model = dm.CubeModel((3, 3, 3))
    model.meta.instrument.name = "NIRISS"
    model.meta.instrument.detector = "NIS"
    model.meta.observation.date = "2023-07-22"
    model.meta.observation.time = "06:24:45.569"
    model.meta.instrument.name = "NIRISS"
    model.meta.instrument.detector = "NIS"
    model.meta.instrument.filter = "F277W"
    model.meta.exposure.type = "NIS_SOSS"
    model.meta.subarray.name = "FULL"
    model.data = np.arange(27).reshape((3, 3, 3))

    return model
