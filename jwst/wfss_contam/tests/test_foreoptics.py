import numpy as np
import pytest

from jwst.wfss_contam.foreoptics import (
    foreoptics_flat_throughput,
    foreoptics_wavelength_dependent_throughput,
    pre_reject_outside_pom,
)


def test_pre_reject_outside_pom(foreoptics_ref_model, source_catalog, grism_wcs):

    sky_to_direct = grism_wcs.get_transform("world", "detector")
    good_mask = pre_reject_outside_pom(source_catalog, foreoptics_ref_model, sky_to_direct)
    assert np.sum(good_mask) == 38


@pytest.mark.parametrize("dtype", [int, float])
def test_foreoptics_flat_throughput(foreoptics_ref_model, dtype, monkeypatch):
    """Look up flat and special values using detector coordinates."""
    monkeypatch.setattr(foreoptics_ref_model.meta, "ystart", 7)
    # Detector (0, 0) corresponds to mask (xstart, ystart).
    x = np.array([80, 81, 82, 83, 85], dtype=dtype)
    y = np.full(x.shape, 113, dtype=dtype)
    result = foreoptics_flat_throughput(x, y, foreoptics_ref_model)
    np.testing.assert_allclose(result, [0, 1, 0.4, 2, -1])


def test_foreoptics_flat_throughput_fractional_coordinates(foreoptics_ref_model):
    """Assign fractional coordinates to the nearest pixel."""
    x = [80.49, 80.5, 81.49, 81.5]
    np.testing.assert_allclose(
        foreoptics_flat_throughput(x, [120] * 4, foreoptics_ref_model), [0, 1, 1, 0.4]
    )


def test_foreoptics_flat_throughput_outside_mask(foreoptics_ref_model, monkeypatch):
    """Return zero outside each mask edge without wrapping negative indices."""
    mask = foreoptics_ref_model.mask.copy()
    mask[0, :] = mask[-1, :] = mask[:, 0] = mask[:, -1] = 1
    monkeypatch.setattr(foreoptics_ref_model, "mask", mask)
    x = [-50.51, 549.5, 80, 80]
    y = [120, 120, -0.51, 299.5]
    np.testing.assert_array_equal(foreoptics_flat_throughput(x, y, foreoptics_ref_model), 0)


def test_foreoptics_flat_throughput_nonfinite_coordinates(foreoptics_ref_model):
    """Reject coordinates that cannot be mapped to a pixel."""
    with pytest.raises(ValueError, match="coordinates must be finite"):
        foreoptics_flat_throughput([np.nan], [120], foreoptics_ref_model)


def test_foreoptics_wavelength_dependent_throughput(foreoptics_ref_model):
    """Interpolate special regions without changing flat values or the mask."""
    x = np.array([83, 84, 85, 86, 80, 81, 82])
    y = np.full(x.shape, 120)
    wavelength = np.array([1, 1.5, 2, 1.5, 1.5, 1.5, 1.5])
    original_mask = foreoptics_ref_model.mask.copy()

    result = foreoptics_wavelength_dependent_throughput(x, y, wavelength, foreoptics_ref_model)

    np.testing.assert_allclose(result, [0.2, 0.5, 0.6, 0.5, 0, 1, 0.4])
    np.testing.assert_array_equal(foreoptics_ref_model.mask, original_mask)


def test_foreoptics_wavelength_dependent_scalar_wavelength(foreoptics_ref_model):
    """Apply a single wavelength to multiple special regions."""
    x = np.array([83, 85])
    y = np.full(x.shape, 120)

    result = foreoptics_wavelength_dependent_throughput(x, y, 1.5, foreoptics_ref_model)

    np.testing.assert_allclose(result, [0.5, 0.5])


def test_foreoptics_missing_throughput_table(foreoptics_ref_model, monkeypatch):
    """Reject a special-region index without a matching throughput table."""
    mask = foreoptics_ref_model.mask.copy()
    mask[120, 137] = 3
    monkeypatch.setattr(foreoptics_ref_model, "mask", mask)
    with pytest.raises(ValueError, match="3"):
        foreoptics_wavelength_dependent_throughput(
            [87], [120], np.array([1.5]), foreoptics_ref_model
        )
