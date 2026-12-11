import logging

import numpy as np
from stdatamodels.jwst import datamodels

log = logging.getLogger(__name__)

__all__ = ["do_correction"]


def do_correction(sp_leak_ref, ch1b, ch3a):
    """
    Apply spectral leak correction to Channel 3A data using Channel 1B data.

    Using the spectral leak reference correction and spectrum containing
    Channel 1B to correct the Channel 3A spectrum.

    Parameters
    ----------
    sp_leak_ref : str
        Name of the spectral leak reference file defined by
        `~stdatamodels.jwst.datamodels.MirMrsPtCorrModel`.

    ch1b : ndarray
        Input Channel 1B spectrum.
    ch3a : ndarray
        Input Channel 3A spectrum.

    Returns
    -------
    output_model : `~stdatamodels.jwst.datamodels.RampModel`
        Spectral leak corrected science data.
    """
    wave1b = ch1b.spec[0].spec_table["WAVELENGTH"]
    spec1b = ch1b.spec[0].spec_table["FLUX"]

    wave3a = ch3a.spec[0].spec_table["WAVELENGTH"]
    spec3a = ch3a.spec[0].spec_table["FLUX"]

    with datamodels.MirMrsPtCorrModel(sp_leak_ref) as leak_ref:
        leak_wave = leak_ref.leakcor_table["wavelength"]
        leak_percent = leak_ref.leakcor_table["frac_leak"]

    # Spectral leak vector

    # Factor of 2 in 2*wavelb is  necessary because we're dealing with second order light.
    # Without this the interpolation simply uses the last point in the spectrum, which is close
    # enough to correct as won't be noticeable for BAND spectra, but for CH spectra can be
    # quite different.

    leak = np.interp(wave3a, 2 * wave1b, spec1b) * np.interp(wave3a, leak_wave, leak_percent)

    # Correct the data
    spec3a_corr = spec3a - leak

    # now check if there exists residual fringe corrected data
    spec3a_corr_rf = None

    if isinstance(ch1b, datamodels.MRSMultiSpecModel) and isinstance(
        ch3a, datamodels.MRSMultiSpecModel
    ):
        spec1b_rf = ch1b.spec[0].spec_table["RF_FLUX"]
        spec3a_rf = ch3a.spec[0].spec_table["RF_FLUX"]
        leak_rf = np.interp(wave3a, 2 * wave1b, spec1b_rf) * np.interp(
            wave3a, leak_wave, leak_percent
        )
        # Correct the data
        spec3a_corr_rf = spec3a_rf - leak_rf
    return spec3a_corr, spec3a_corr_rf
