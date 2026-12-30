import numpy as np
import stdatamodels.jwst.datamodels as dm

from jwst.datamodels.utils.tso_multispec import make_tso_specmodel

__all__ = [
    "make_spec_model",
    "make_tso_specmodel",
]


def make_spec_model(name="slit1", value=1.0):
    """
    Make a simple spectrum.

    Returns
    -------
    SpecModel
        The mock model.
    """
    wavelength = np.arange(20, dtype=np.float32)
    flux = np.full(10, value)
    error = 0.05 * flux
    f_var_poisson = error**2
    f_var_rnoise = np.zeros_like(flux)
    f_var_flat = np.zeros_like(flux)
    surf_bright = flux / 10
    sb_error = error / 10
    sb_var_poisson = f_var_poisson / 10**2
    sb_var_rnoise = f_var_rnoise / 10**2
    sb_var_flat = f_var_flat / 10**2
    dq = np.zeros(20, dtype=np.uint32)
    background = np.zeros_like(flux)
    berror = np.zeros_like(flux)
    b_var_poisson = np.zeros_like(flux)
    b_var_rnoise = np.zeros_like(flux)
    b_var_flat = np.zeros_like(flux)
    npixels = np.full(20, 10)

    spec_dtype = dm.SpecModel().get_dtype("spec_table")
    otab = np.array(
        list(
            zip(
                wavelength,
                flux,
                error,
                f_var_poisson,
                f_var_rnoise,
                f_var_flat,
                surf_bright,
                sb_error,
                sb_var_poisson,
                sb_var_rnoise,
                sb_var_flat,
                dq,
                background,
                berror,
                b_var_poisson,
                b_var_rnoise,
                b_var_flat,
                npixels,
                strict=False,
            ),
        ),
        dtype=spec_dtype,
    )

    spec_model = dm.SpecModel(spec_table=otab)
    spec_model.name = name

    return spec_model


def make_tso_spec_model(n_spectra=10):
    """
    Make a multi-integration, multi-spec model.

    Parameters
    ----------
    n_spectra : int, optional
        The number of integrations to generate spectra for.

    Returns
    -------
    TSOMultiSpecModel
        The composite spectral model.
    """
    spec_list = []
    for i in range(n_spectra):
        spec_model = make_spec_model(name=f"slit{i + 1}", value=i + 1)
        spec_list.append(spec_model)

    tso_spec = make_tso_specmodel(spec_list)
    model = dm.TSOMultiSpecModel()
    model.spec.append(tso_spec)
    return model
