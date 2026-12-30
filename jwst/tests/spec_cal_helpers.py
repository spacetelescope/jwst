"""Mock spectral data in cal format with realistic WCS."""

import numpy as np
from stdatamodels.jwst import datamodels

from jwst.assign_wcs.assign_wcs_step import AssignWcsStep
from jwst.extract_2d.extract_2d_step import Extract2dStep
from jwst.tests.miri_rate_helpers import (
    miri_lrs_slit_rate_model,
    miri_lrs_slitless_rate_model,
    miri_mrs_rate_model,
)
from jwst.tests.nirspec_rate_helpers import (
    nirspec_fs_rate_model,
    nirspec_ifu_rate_model,
    nirspec_mos_rate_model,
)

__all__ = [
    "miri_lrs_slit_cal_model",
    "miri_lrs_slitless_cal_model",
    "miri_mrs_cal_model",
    "nirspec_ifu_cal_model",
    "nirspec_mos_cal_model",
    "nirspec_slit_cal_model",
]


def miri_lrs_slit_cal_model():
    """
    Create a mock MIRI LRS FS model.

    All data arrays are zero-filled.

    Returns
    -------
    model : `~stdatamodels.jwst.datamodels.SlitModel`
        The LRS slit datamodel.
    """
    model = miri_lrs_slit_rate_model()

    shape = model.data.shape
    model.err = np.zeros(shape)
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.var_poisson = np.zeros(shape)
    model.var_rnoise = np.zeros(shape)

    # Reassign model type
    model = datamodels.SlitModel(model)

    return model


def miri_lrs_slitless_cal_model():
    """
    Create a mock MIRI LRS slitless model.

    All data arrays are zero-filled.

    Returns
    -------
    model : `~stdatamodels.jwst.datamodels.SlitModel`
        The LRS slitless datamodel.
    """
    model = miri_lrs_slitless_rate_model()

    # Reassign model type
    model = datamodels.SlitModel(model)

    shape = model.data.shape
    model.err = np.zeros(shape)
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.var_poisson = np.zeros(shape)
    model.var_rnoise = np.zeros(shape)

    return model


def miri_mrs_cal_model(detector="MIRIFUSHORT", channel="12", band="SHORT", shape=(1024, 1032)):
    """
    Create a mock MIRI MRS model.

    Data, error, variance, and DQ planes are populated with flat data values.
    The data array is set to 1.0, error to 0.01, DQ and variances to 0.0.

    Parameters
    ----------
    detector : str, optional
        Detector name.
    channel : str, optional
        Channel name.
    band : str, optional
        Band name.
    shape : tuple of int
        Data shape.

    Returns
    -------
    model : `~stdatamodels.jwst.datamodels.IFUImageModel`
        The MRS datamodel.
    """
    # Make a rate model, but don't assign a WCS object
    model = miri_mrs_rate_model(
        detector=detector, channel=channel, band=band, shape=shape, with_wcs=False
    )

    # Run assign_wcs directly: some tests need the full step processing
    model = AssignWcsStep.call(model)

    model.data[:] = 1.0
    model.err = 0.01 * model.data
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.var_poisson = np.zeros(shape)
    model.var_rnoise = np.zeros(shape)
    model.var_flat = np.zeros(shape)

    return model


def nirspec_ifu_cal_model(wcs_style="coordinates"):
    """
    Create a mock NIRSpec IFU model.

    Data, error, variance, and DQ planes are populated with flat data values.
    Flat variance is not populated. Pathloss point is populated.

    The data array is set to 1.0, error to 0.01, DQ and variances to 0.0.

    Parameters
    ----------
    wcs_style : {"coordinates", "slice"}, optional
        WCS style to create.

    Returns
    -------
    model : `~stdatamodels.jwst.datamodels.IFUImageModel`
        The IFU datamodel.
    """
    shape = (2048, 2048)
    model = nirspec_ifu_rate_model(with_wcs=False)

    # assign a WCS
    if wcs_style == "coordinates":
        model = AssignWcsStep.call(model, nrs_ifu_slice_wcs=False)
    else:
        model = AssignWcsStep.call(model, nrs_ifu_slice_wcs=True)

    # add flat data
    model.data = np.ones(shape)
    model.err = 0.01 * model.data
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.var_poisson = np.zeros(shape)
    model.var_rnoise = np.zeros(shape)
    model.pathloss_point = np.zeros(shape)

    return model


def nirspec_mos_cal_model():
    """
    Create a mock NIRSpec MOS model.

    Calls assign_wcs and extract_2d.

    The data, dq, and variances are set to 0.0, error to 0.01.

    Returns
    -------
    model : `~stdatamodels.jwst.datamodels.MultiSlitModel`
        The MOS datamodel.
    """
    model = nirspec_mos_rate_model(with_wcs=False)

    shape = (2048, 2048)
    model.data = np.zeros(shape)
    model.err = np.full(shape, 0.01)
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.var_poisson = np.zeros(shape)
    model.var_rnoise = np.zeros(shape)
    model = AssignWcsStep.call(model)
    model = Extract2dStep.call(model)

    for slit in model.slits:
        slit.meta.photometry.pixelarea_steradians = 1.0
        slit.meta.photometry.pixelarea_arcsecsq = 1.0
        slit.meta.bunit_data = "MJy"

    return model


def nirspec_slit_cal_model():
    """
    Create a mock NIRSpec FS model.

    Calls assign_wcs and extract_2d.

    The data array is set to 1.0, error to 0.01, DQ and variances to 0.0.

    Returns
    -------
    model : `~stdatamodels.jwst.datamodels.MultiSlitModel`
        The FS datamodel.
    """
    model = nirspec_fs_rate_model(with_wcs=False)

    shape = (2048, 2048)
    model.data = np.ones(shape)
    model.err = model.data * 0.01
    model.dq = np.zeros(shape, dtype=np.uint32)
    model.var_poisson = np.zeros(shape)
    model.var_rnoise = np.zeros(shape)
    model = AssignWcsStep.call(model)
    model = Extract2dStep.call(model)

    for slit in model.slits:
        slit.meta.photometry.pixelarea_steradians = 1.0
        slit.meta.photometry.pixelarea_arcsecsq = 1.0
        if slit.name == model.meta.instrument.fixed_slit:
            slit.meta.bunit_data = "MJy"
        else:
            slit.meta.bunit_data = "MJy/sr"

    return model
