import numpy as np
import pytest
from numpy.testing import assert_allclose

from jwst.wfss_contam.disperse import (
    _build_dispersed_image_of_source,
    _replace_nans,
    disperse,
)
from jwst.wfss_contam.trace_pdt import (
    build_trace_pdt,
    get_grism_detector_transform,
    native_wavelength_grid,
)

_SENS_WAVES = np.linspace(1.708, 2.28, 100)
_WMIN, _WMAX = _SENS_WAVES[0], _SENS_WAVES[-1]
_NAXIS = (300, 500)
_COORD_LIMITS = (0, _NAXIS[0] - 1, 0, _NAXIS[1] - 1)
_SOURCE_ID = 50


def _default_lambdas(grism_wcs, order=1, oversample_factor=2):
    """Compute the wavelength grid disperse() would use for the default test parameters."""
    imgxy_to_grismxy = get_grism_detector_transform(grism_wcs)
    nx, ny = _NAXIS
    return native_wavelength_grid(
        imgxy_to_grismxy,
        order,
        _WMIN,
        _WMAX,
        (nx - 1) / 2.0,
        (ny - 1) / 2.0,
        oversample_factor=oversample_factor,
    )


def test_disperse_oversample_same_result(grism_wcs, direct_image_with_gradient):
    """Coverage for bug where wavelength oversampling led to double-counted fluxes."""
    x0 = np.array([200.5])
    y0 = np.array([200.5])
    order = 1
    flxs = np.array([[1.0]])
    band_wave = np.array([2.0])
    source_id = np.array([50])
    naxis = (300, 500)
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = np.min(sens_waves), np.max(sens_waves)
    sens_resp = np.ones(100)
    direct_image_wcs = direct_image_with_gradient.meta.wcs
    imgxy_to_grismxy = get_grism_detector_transform(grism_wcs)
    nx, ny = naxis

    output_images = []
    for os in [2, 3]:
        lambdas = native_wavelength_grid(
            imgxy_to_grismxy,
            order,
            wmin,
            wmax,
            (nx - 1) / 2.0,
            (ny - 1) / 2.0,
            oversample_factor=os,
        )
        src = disperse(
            x0,
            y0,
            flxs,
            band_wave,
            source_id,
            order,
            lambdas,
            sens_waves,
            sens_resp,
            direct_image_wcs,
            grism_wcs,
            naxis,
        )
        output_images.append(src[source_id[0]]["image"])

    # different oversampling gives different effects at the ends
    # unsure if this is a bug or not, but the middle should definitely be the same
    assert_allclose(output_images[0][2:-2, :], output_images[1][2:-2], rtol=1e-5)
    assert "model_counts" not in src[source_id[0]]


def _disperse_one_pixel(fluxes, band_wavelengths, grism_wcs, direct_image_wcs, sens_resp=None):
    """Run disperse() for a single pixel with unit sensitivity, returning the output image."""
    x0 = np.array([200.5])
    y0 = np.array([200.5])
    source_id = np.array([50])
    naxis = (300, 500)
    sens_waves = np.linspace(1.708, 2.28, 100)
    if sens_resp is None:
        sens_resp = np.ones(100)
    lambdas = _default_lambdas(grism_wcs)
    src = disperse(
        x0,
        y0,
        fluxes,
        band_wavelengths,
        source_id,
        order=1,
        lambdas=lambdas,
        sens_waves=sens_waves,
        sens_resp=sens_resp,
        direct_image_wcs=direct_image_wcs,
        grism_wcs=grism_wcs,
        naxis=naxis,
    )
    return src[source_id[0]]["image"]


def test_disperse_n1_matches_n2_constant(grism_wcs, direct_image_with_gradient):
    """Test that the single-band case and the interp1d path agree when the SED is flat."""
    direct_image_wcs = direct_image_with_gradient.meta.wcs
    img_n1 = _disperse_one_pixel(
        fluxes=np.array([[1.0]]),
        band_wavelengths=np.array([2.0]),
        grism_wcs=grism_wcs,
        direct_image_wcs=direct_image_wcs,
    )
    img_n2 = _disperse_one_pixel(
        fluxes=np.array([[1.0], [1.0]]),
        band_wavelengths=np.array([1.708, 2.28]),
        grism_wcs=grism_wcs,
        direct_image_wcs=direct_image_wcs,
    )
    assert_allclose(img_n1, img_n2, rtol=1e-10)


def test_disperse_flux_extrapolation(grism_wcs, direct_image_with_gradient):
    """Test that extrapolation is flat outside the band coverage."""
    direct_image_wcs = direct_image_with_gradient.meta.wcs
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = float(sens_waves[0]), float(sens_waves[-1])
    wmid1 = wmin + 0.3 * (wmax - wmin)
    wmid2 = wmax - 0.3 * (wmax - wmin)

    img_extrap = _disperse_one_pixel(
        fluxes=np.array([[0.0], [2.0]]),
        band_wavelengths=np.array([wmid1, wmid2]),
        grism_wcs=grism_wcs,
        direct_image_wcs=direct_image_wcs,
    )
    # manual 4-plane SED that encodes the same flat extrapolation
    img_explicit = _disperse_one_pixel(
        fluxes=np.array([[0.0], [0.0], [2.0], [2.0]]),
        band_wavelengths=np.array([wmin, wmid1, wmid2, wmax]),
        grism_wcs=grism_wcs,
        direct_image_wcs=direct_image_wcs,
    )
    assert_allclose(img_extrap, img_explicit, rtol=1e-10)


def test_disperse_flux_distribution(grism_wcs, direct_image_with_gradient):
    """
    Test that multi-band input is being accounted for.

    Use a sensitivity curve that passes only the lower half of the wavelength range,
    so only the short wavelengths contribute to the output. Then test two SEDs
    with the same average flux but different wavelength dependence.
    """
    direct_image_wcs = direct_image_with_gradient.meta.wcs
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = float(sens_waves[0]), float(sens_waves[-1])

    # Sensitivity passes only the lower half of the wavelength range
    # This allows us to test that the interpolation is actually doing something
    sens_resp = np.zeros(100)
    sens_resp[:50] = 1.0

    bw = np.array([wmin, wmax])
    sum_falling = _disperse_one_pixel(
        np.array([[2.0], [0.0]]),
        bw,
        grism_wcs=grism_wcs,
        direct_image_wcs=direct_image_wcs,
        sens_resp=sens_resp,
    ).sum()
    sum_rising = _disperse_one_pixel(
        np.array([[0.0], [2.0]]),
        bw,
        grism_wcs=grism_wcs,
        direct_image_wcs=direct_image_wcs,
        sens_resp=sens_resp,
    ).sum()

    assert sum_falling / sum_rising > 2.0


def _disperse_one_pixel_with_basis(
    grism_wcs,
    direct_image_wcs,
    basis_models=None,
    foreoptics_model=None,
    fluxes=None,
    band_wavelengths=None,
    trace_pdt=None,
):
    """Run disperse() for a single pixel with flat unit sensitivity."""
    xs = np.array([200])
    ys = np.array([200])
    if fluxes is None:
        fluxes = np.array([[1.0]])
    if band_wavelengths is None:
        band_wavelengths = np.array([1.0, 2.0]) if len(fluxes) == 2 else np.array([2.0])
    source_ids = np.array([_SOURCE_ID])
    sens_resp = np.ones_like(_SENS_WAVES)
    lambdas = _default_lambdas(grism_wcs)
    return disperse(
        xs,
        ys,
        fluxes,
        band_wavelengths,
        source_ids,
        1,
        lambdas,
        _SENS_WAVES,
        sens_resp,
        direct_image_wcs,
        grism_wcs,
        _NAXIS,
        basis_models=basis_models,
        foreoptics_model=foreoptics_model,
        trace_pdt=trace_pdt,
    )


@pytest.mark.parametrize("mask_value", [0.4, 2, -1])
def test_disperse_foreoptics_throughput(
    grism_wcs, direct_image_with_gradient, foreoptics_ref_model, monkeypatch, mask_value
):
    """Apply flat and wavelength-dependent transmission to flux and basis images."""
    mask = np.full_like(foreoptics_ref_model.mask, mask_value)
    monkeypatch.setattr(foreoptics_ref_model, "mask", mask)
    basis = [lambda wave: wave]
    actual = _disperse_one_pixel_with_basis(
        grism_wcs, direct_image_with_gradient.meta.wcs, basis, foreoptics_ref_model
    )[_SOURCE_ID]
    if mask_value == 0.4:
        fluxes = np.array([[0.4]])
    elif mask_value == 2:
        fluxes = np.array([[0.2], [0.8]])
    else:
        fluxes = np.array([[0.4], [0.6]])
    expected = _disperse_one_pixel_with_basis(
        grism_wcs, direct_image_with_gradient.meta.wcs, basis, fluxes=fluxes
    )[_SOURCE_ID]
    assert_allclose(actual["image"], expected["image"], rtol=1e-6, atol=1e-12)
    assert_allclose(actual["model_counts"][0], expected["model_counts"][0], rtol=1e-6, atol=1e-12)


def test_disperse_foreoptics_multiband(
    grism_wcs, direct_image_with_gradient, foreoptics_ref_model, monkeypatch
):
    """Apply wavelength-dependent throughput after interpolating multi-band fluxes."""
    monkeypatch.setattr(foreoptics_ref_model, "mask", np.full_like(foreoptics_ref_model.mask, 2))
    wavelengths = _default_lambdas(grism_wcs)
    actual = _disperse_one_pixel_with_basis(
        grism_wcs,
        direct_image_with_gradient.meta.wcs,
        foreoptics_model=foreoptics_ref_model,
        fluxes=np.array([[2.0], [4.0]]),
    )[_SOURCE_ID]["image"]
    expected_flux = np.interp(wavelengths, [1, 2], [2, 4]) * np.interp(
        wavelengths, [1, 2], [0.2, 0.8]
    )
    expected = _disperse_one_pixel_with_basis(
        grism_wcs,
        direct_image_with_gradient.meta.wcs,
        fluxes=expected_flux[:, np.newaxis],
        band_wavelengths=wavelengths,
    )[_SOURCE_ID]["image"]
    assert_allclose(actual, expected, rtol=1e-6, atol=1e-12)


def test_disperse_foreoptics_with_trace_pdt(
    grism_wcs, direct_image_with_gradient, foreoptics_ref_model, monkeypatch
):
    """Apply the same fore-optics throughput when using a cached trace."""
    monkeypatch.setattr(foreoptics_ref_model, "mask", np.full_like(foreoptics_ref_model.mask, 0.4))
    trace_pdt = build_trace_pdt(grism_wcs, 1, _WMIN, _WMAX, _COORD_LIMITS, spacing=20)
    actual = _disperse_one_pixel_with_basis(
        grism_wcs,
        direct_image_with_gradient.meta.wcs,
        foreoptics_model=foreoptics_ref_model,
        trace_pdt=trace_pdt,
    )[_SOURCE_ID]["image"]
    expected = _disperse_one_pixel_with_basis(
        grism_wcs, direct_image_with_gradient.meta.wcs, trace_pdt=trace_pdt
    )[_SOURCE_ID]["image"]
    assert_allclose(actual, 0.4 * expected, rtol=1e-6, atol=1e-12)


def test_disperse_foreoptics_blocked_pixels(
    grism_wcs, direct_image_with_gradient, foreoptics_ref_model
):
    """Omit blocked pixels, including when a whole chunk is blocked."""
    with foreoptics_ref_model.copy() as fore:
        fore.mask[:] = 1
        fore.mask[199, 250] = 0
        kwargs = {
            "band_wavelengths": np.array([2.0]),
            "order": 1,
            "lambdas": _default_lambdas(grism_wcs),
            "sens_waves": _SENS_WAVES,
            "sens_resp": np.ones_like(_SENS_WAVES),
            "direct_image_wcs": direct_image_with_gradient.meta.wcs,
            "grism_wcs": grism_wcs,
            "naxis": _NAXIS,
        }
        actual = disperse(
            np.array([200, 201]),
            np.array([200, 200]),
            np.array([[5.0, 1.0]]),
            source_ids_per_pixel=np.array([50, 51]),
            foreoptics_model=fore,
            **kwargs,
        )
        expected = disperse(
            np.array([201]),
            np.array([200]),
            np.array([[1.0]]),
            source_ids_per_pixel=np.array([51]),
            **kwargs,
        )
        assert set(actual) == {51}
        assert_allclose(actual[51]["image"], expected[51]["image"])
        fore.mask[:] = 0
        assert (
            disperse(
                np.array([200]),
                np.array([200]),
                np.array([[1.0]]),
                source_ids_per_pixel=np.array([50]),
                foreoptics_model=fore,
                **kwargs,
            )
            is None
        )


def test_flux_models_output_structure(grism_wcs, direct_image_with_gradient):
    """Test that source dict has a model_counts list with one entry per input model."""
    models = [lambda x: x, lambda x: x**2]
    src = _disperse_one_pixel_with_basis(
        grism_wcs, direct_image_with_gradient.meta.wcs, basis_models=models
    )
    assert "model_counts" in src[_SOURCE_ID]
    assert len(src[_SOURCE_ID]["model_counts"]) == 2
    for mc in src[_SOURCE_ID]["model_counts"]:
        assert mc.shape == src[_SOURCE_ID]["image"].shape


def test_flux_models_scalar_scaling(grism_wcs, direct_image_with_gradient):
    """Test that scaling a flux model scales the output model_counts image."""
    wcs = direct_image_with_gradient.meta.wcs
    src1 = _disperse_one_pixel_with_basis(grism_wcs, wcs, basis_models=[lambda x: x])
    src3 = _disperse_one_pixel_with_basis(grism_wcs, wcs, basis_models=[lambda x: 3.0 * x])
    assert_allclose(src3[_SOURCE_ID]["model_counts"][0], 3.0 * src1[_SOURCE_ID]["model_counts"][0])


def test_flux_models_superposition(grism_wcs, direct_image_with_gradient):
    """
    The sum of two separate model images should equal the image from their combined model.

    This somewhat explains why using basis functions this way is mathematically valid.
    If the basis models are being linearly combined, it doesn't matter if they are combined
    before or after discretizing the dispersed image onto a pixel grid.
    """
    wcs = direct_image_with_gradient.meta.wcs
    f1 = lambda x: x
    f2 = lambda x: x**2
    fsum = lambda x: f1(x) + f2(x)

    src_sep = _disperse_one_pixel_with_basis(grism_wcs, wcs, basis_models=[f1, f2])
    src_sum = _disperse_one_pixel_with_basis(grism_wcs, wcs, basis_models=[fsum])

    combined = src_sep[_SOURCE_ID]["model_counts"][0] + src_sep[_SOURCE_ID]["model_counts"][1]
    assert_allclose(combined, src_sum[_SOURCE_ID]["model_counts"][0], rtol=1e-10)


def test_build_dispersed_image_of_source_accumulates_duplicates():
    """Duplicate coordinates should sum their flux contributions."""
    img = _build_dispersed_image_of_source(
        x=np.array([0, 0, 1]),
        y=np.array([0, 0, 1]),
        flux=np.array([1.0, 2.0, 3.0]),
        bounds=[0, 1, 0, 1],
    )
    assert_allclose(img, np.array([[3.0, 0.0], [0.0, 3.0]]))


def test_replace_nans():
    """Test that _replace_nans() does what we expect."""
    arr = np.array([[np.nan, np.nan, 3.0, np.nan, 5.0, np.nan]]).T
    arr = _replace_nans(arr)
    assert_allclose(arr, np.array([[3.0, 3.0, 3.0, 4.0, 5.0, 5.0]]).T)


def test_replace_nans_no_nans():
    """Test that _replace_nans() does nothing if there are no NaNs."""
    arr = np.array([[1.0, 2.0, 3.0]]).T
    filled = _replace_nans(arr)
    assert filled is arr


def test_disperse_with_trace_pdt_matches_exact(grism_wcs, direct_image_with_gradient):
    """Dispersing with a trace_pdt should match the exact per-pixel transform."""
    x0 = np.array([200.5])
    y0 = np.array([200.5])
    order = 1
    flxs = np.array([[1.0]])
    band_wave = np.array([2.0])
    source_id = np.array([50])
    direct_image_wcs = direct_image_with_gradient.meta.wcs

    trace_pdt = build_trace_pdt(grism_wcs, order, _WMIN, _WMAX, _COORD_LIMITS, spacing=20)
    lambdas = _default_lambdas(grism_wcs, order=order)

    common_kwargs = {
        "fluxes": flxs,
        "band_wavelengths": band_wave,
        "source_ids_per_pixel": source_id,
        "order": order,
        "lambdas": lambdas,
        "sens_waves": _SENS_WAVES,
        "sens_resp": np.ones(100),
        "direct_image_wcs": direct_image_wcs,
        "grism_wcs": grism_wcs,
        "naxis": _NAXIS,
    }
    exact = disperse(x0, y0, trace_pdt=None, **common_kwargs)
    approx = disperse(x0, y0, trace_pdt=trace_pdt, **common_kwargs)

    img_exact = exact[_SOURCE_ID]["image"]
    img_approx = approx[_SOURCE_ID]["image"]
    assert img_exact.shape == img_approx.shape
    assert_allclose(img_approx, img_exact, rtol=0.1)
