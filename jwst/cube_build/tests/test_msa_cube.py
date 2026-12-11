"""Unit tests for msa_cube.MSACubeData.

The slits used here carry a small, analytic GWCS (detector -> slit_frame -> world)
instead of a WCS from assign_wcs, so the tests need no reference files and the
expected sky positions and rotation angles are known exactly.
"""

import astropy.units as u
import gwcs
import numpy as np
import pytest
from astropy.coordinates import ICRS
from astropy.modeling import models
from stdatamodels.jwst.datamodels import IFUCubeModel, SlitModel, dqflags

from jwst.cube_build import msa_cube
from jwst.cube_build.msa_cube import MSACubeData

DO_NOT_USE = dqflags.pixel["DO_NOT_USE"]
NON_SCIENCE = dqflags.pixel["NON_SCIENCE"]

RA0 = 150.0  # deg
DEC0 = 2.0  # deg
LAM0 = 1.7  # micron, wavelength of detector column 0
DLAM = 0.001  # micron per detector column
PIX_ALONG = 0.1  # along-slit units per detector row
SHUTTER_WIDTH = 0.2  # arcsec on the sky for one full slit width (across = -0.5 .. 0.5)

# Shape of one slit cutout: 20 rows (along slit) x 100 columns (dispersion).
# 2000 pixels is above msa_cube's 1000-pixel threshold for picking the rotation slit.
SHAPE = (20, 100)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def make_slit(
    shape=SHAPE,
    ra=RA0,
    dec=DEC0,
    pa=30.0,
    along_scale=1.0,
    lam0=LAM0,
    nan_wave=False,
    name="slit1",
):
    """Return a SlitModel with an analytic NIRSpec-like WCS.

    detector -> slit_frame:
        across = 0, along = (y - yc) * PIX_ALONG, lam = lam0 + x * DLAM
    slit_frame -> world:
        a linear map where the along-slit axis points at position angle ``pa``
        (degrees east of north) with ``along_scale`` arcsec per along unit,
        and the across-slit axis is perpendicular with SHUTTER_WIDTH arcsec
        per unit.

    Parameters
    ----------
    nan_wave : bool
        If True the wavelength transform returns NaN everywhere.
    """
    ny, nx = shape
    yc = (ny - 1) / 2

    lam_model = models.Const1D(np.nan) if nan_wave else (models.Scale(DLAM) | models.Shift(lam0))
    d2s = models.Mapping((0, 1, 0)) | (
        models.Const1D(0.0) & (models.Shift(-yc) | models.Scale(PIX_ALONG)) & lam_model
    )

    k = 1 / 3600.0
    theta = np.deg2rad(pa)
    cosd = np.cos(np.deg2rad(dec))
    # columns: [across, along]; rows: [ra, dec]
    matrix = np.array(
        [
            [k * SHUTTER_WIDTH * np.cos(theta) / cosd, k * along_scale * np.sin(theta) / cosd],
            [-k * SHUTTER_WIDTH * np.sin(theta), k * along_scale * np.cos(theta)],
        ]
    )
    s2w = models.Mapping((0, 1, 2)) | (
        models.AffineTransformation2D(matrix=matrix, translation=[ra, dec]) & models.Identity(1)
    )

    detector = gwcs.Frame2D(name="detector")
    slit_frame = gwcs.CompositeFrame(
        [
            gwcs.Frame2D(name="slit_spatial", axes_order=(0, 1)),
            gwcs.SpectralFrame(name="slit_lam", axes_order=(2,), unit=(u.um,)),
        ],
        name="slit_frame",
    )
    world = gwcs.CompositeFrame(
        [
            gwcs.CelestialFrame(name="sky", axes_order=(0, 1), reference_frame=ICRS()),
            gwcs.SpectralFrame(name="spectral", axes_order=(2,), unit=(u.um,)),
        ],
        name="world",
    )
    wcs = gwcs.WCS([(detector, d2s), (slit_frame, s2w), (world, None)])
    wcs.bounding_box = ((-0.5, nx - 0.5), (-0.5, ny - 0.5))

    slit = SlitModel(shape)
    slit.name = name
    slit.data = np.ones(shape)
    slit.err = np.full(shape, 0.01)
    slit.var_rnoise = np.full(shape, 1e-4)
    slit.dq = np.zeros(shape, dtype=np.uint32)
    slit.slit_ymin = -yc * PIX_ALONG - PIX_ALONG / 2
    slit.slit_ymax = yc * PIX_ALONG + PIX_ALONG / 2
    slit.meta.wcs = wcs
    return slit


def make_cube(slits, **overrides):
    """Return an MSACubeData for the given slits with sensible defaults."""
    pars = {
        "source": {"slit_models": slits, "number_slits": len(slits)},
        "linear_wave": True,
        "scalexy": 0.1,
        "scalew": DLAM,
        "slit_frac": 1.0,
        "ra_center": None,
        "dec_center": None,
        "cube_pa": None,
        "nspax_x": None,
        "nspax_y": None,
        "debug_spaxel": "-1 -1 -1",
        "coord_system": "skyalign",
        "wavemin": None,
        "wavemax": None,
        "wavemin_ref": 0.6,
        "wavemax_ref": 5.3,
        "readnoise_weight": None,
        "wavelength_table": None,
        "suffix": "s3d",
    }
    pars.update(overrides)
    return MSACubeData(**pars)


def data_wave_range(shape=SHAPE, lam0=LAM0):
    """Wavelength range covered by a slit made with make_slit."""
    return lam0, lam0 + (shape[1] - 1) * DLAM


# ---------------------------------------------------------------------------
# setup_msacube_wcs: scales and wavelength range
# ---------------------------------------------------------------------------


class TestSetupWcsScales:
    def test_cdelt_from_scales(self):
        """cdelt1 and cdelt2 are set from scalexy and cdelt3 from scalew."""
        cube = make_cube([make_slit()], scalexy=0.15, scalew=0.002)
        cube.setup_msacube_wcs()
        assert cube.cdelt1 == 0.15
        assert cube.cdelt2 == 0.15
        assert cube.cdelt3 == 0.002

    def test_nonlinear_wave_leaves_cdelt3_unset(self):
        """With linear_wave=False, cdelt3 is not set and naxis3 comes from the wavelength table."""
        table = np.linspace(LAM0, LAM0 + 0.1, 25)
        cube = make_cube([make_slit()], linear_wave=False, wavelength_table=table)
        cube.setup_msacube_wcs()
        assert cube.cdelt3 is None
        assert cube.cube_wcs.naxis3 == len(table)


class TestSetupWcsWavelengthRange:
    def test_user_wavemin_wavemax_take_precedence(self):
        """User-set wavemin and wavemax override the wavelength range found from the data."""
        cube = make_cube([make_slit()], wavemin=1.72, wavemax=1.75)
        cube.setup_msacube_wcs()
        # set_wcs rounds the range out to a whole number of wavelength planes
        assert cube.cube_wcs.lambda_min == pytest.approx(1.72)
        assert cube.cube_wcs.lambda_max == pytest.approx(1.75, abs=DLAM)

    def test_wavelength_range_spans_all_slits(self):
        """The wavelength range runs from the bluest slit's minimum to the reddest slit's maximum."""
        slits = [make_slit(lam0=1.70, name="a"), make_slit(lam0=1.80, name="b")]
        cube = make_cube(slits, wavemin=None, wavemax=None, wavemin_ref=1.70, wavemax_ref=5.3)
        cube.setup_msacube_wcs()
        _, max_b = data_wave_range(lam0=1.80)
        assert cube.cube_wcs.lambda_min == pytest.approx(1.70, abs=DLAM)
        assert cube.cube_wcs.lambda_max == pytest.approx(max_b, abs=DLAM)


# ---------------------------------------------------------------------------
# setup_msacube_wcs: footprint and DQ filtering
# ---------------------------------------------------------------------------


class TestSetupWcsFootprint:
    def test_fully_flagged_slit_excluded_from_footprint(self):
        """A slit with every pixel flagged must not enlarge the cube."""
        good = make_slit(name="good")
        cube_one = make_cube([good])
        cube_one.setup_msacube_wcs()

        bad = make_slit(ra=RA0 + 10 / 3600, name="bad")  # 10 arcsec away
        bad.dq[:] = DO_NOT_USE
        cube_two = make_cube([good, bad])
        cube_two.setup_msacube_wcs()

        assert cube_two.cube_wcs.naxis1 == cube_one.cube_wcs.naxis1
        assert cube_two.cube_wcs.naxis2 == cube_one.cube_wcs.naxis2

    @pytest.mark.parametrize("flag", [DO_NOT_USE, NON_SCIENCE])
    def test_flagged_pixels_excluded_from_wavelength_range(self, flag):
        """Columns flagged at the red end must not set lambda_max."""
        slit = make_slit()
        slit.dq[:, 50:] = flag
        cube = make_cube([slit], wavemax_ref=5.3)
        cube.setup_msacube_wcs()
        expected_max = LAM0 + 49 * DLAM
        assert cube.cube_wcs.lambda_max == pytest.approx(expected_max, abs=DLAM)

    def test_second_slit_enlarges_footprint(self):
        """A second slit offset on the sky widens the cube's spatial size (naxis1)."""
        slit_a = make_slit(name="a")
        slit_b = make_slit(ra=RA0 + 5 / 3600 / np.cos(np.deg2rad(DEC0)), name="b")
        cube_one = make_cube([slit_a])
        cube_one.setup_msacube_wcs()
        cube_two = make_cube([slit_a, slit_b])
        cube_two.setup_msacube_wcs()
        assert cube_two.cube_wcs.naxis1 > cube_one.cube_wcs.naxis1

    def test_ra_dec_center_override(self):
        """User-set ra_center and dec_center become crval1 and crval2 of the cube."""
        cube = make_cube([make_slit()], ra_center=RA0 + 0.001, dec_center=DEC0 - 0.001)
        cube.setup_msacube_wcs()
        assert cube.cube_wcs.crval1 == pytest.approx(RA0 + 0.001)
        assert cube.cube_wcs.crval2 == pytest.approx(DEC0 - 0.001)


# ---------------------------------------------------------------------------
# setup_msacube_wcs: rotation angle
# ---------------------------------------------------------------------------


class TestSetupWcsRotation:
    @pytest.mark.parametrize("pa", [0.0, 30.0, 135.0, -60.0])
    def test_msaalign_rotation_from_slit(self, pa):
        """For msaalign the angle is 90 + position angle of the along-slit axis."""
        cube = make_cube([make_slit(pa=pa)], coord_system="msaalign")
        cube.setup_msacube_wcs()
        expected = 90.0 + pa
        assert cube.rot_angle == pytest.approx(expected, abs=1e-6)

    def test_skyalign_uses_cube_pa(self):
        """For skyalign cubes, rot_angle is taken from cube_pa when it is set."""
        cube = make_cube([make_slit()], coord_system="skyalign", cube_pa=42.0)
        cube.setup_msacube_wcs()
        assert cube.rot_angle == 42.0

    def test_skyalign_without_cube_pa_has_no_rotation(self):
        """For skyalign cubes with no cube_pa, rot_angle stays None."""
        cube = make_cube([make_slit()], coord_system="skyalign", cube_pa=None)
        cube.setup_msacube_wcs()
        assert cube.rot_angle is None

    def test_small_slit_not_used_for_rotation(self):
        """A slit with too few valid pixels does not set the rotation angle."""
        cube = make_cube([make_slit(shape=(10, 50))], coord_system="msaalign")
        cube.setup_msacube_wcs()
        assert cube.rot_angle is None

    def test_rotation_skips_small_first_slit(self):
        """The first slit with enough valid pixels sets the angle."""
        small = make_slit(shape=(10, 50), pa=10.0, name="small")
        big = make_slit(pa=30.0, name="big")
        cube = make_cube([small, big], coord_system="msaalign")
        cube.setup_msacube_wcs()
        assert cube.rot_angle == pytest.approx(120.0, abs=1e-6)

    @pytest.mark.filterwarnings("ignore:All-NaN slice encountered:RuntimeWarning")
    def test_nan_wavelength_raises(self):
        """A ValueError is raised for msaalign when the rotation slit has only NaN wavelengths."""
        cube = make_cube([make_slit(nan_wave=True)], coord_system="msaalign")
        with pytest.raises(ValueError, match="lam_med is NaN"):
            cube.setup_msacube_wcs()


# ---------------------------------------------------------------------------
# map_source_pixels_to_output_frame
# ---------------------------------------------------------------------------


def _cube_with_wcs(slit, **overrides):
    cube = make_cube([slit], **overrides)
    cube.setup_msacube_wcs()
    return cube


class TestMapSourcePixels:
    def test_all_good_pixels_returned(self):
        """With no bad pixels, every pixel in the slit is returned, along with all 8 corner arrays."""
        slit = make_slit()
        cube = _cube_with_wcs(slit)
        result = cube.map_source_pixels_to_output_frame(slit)
        x, y, flux, err, dq, var_rnoise, xi, eta, wave, dwave, corner, _, _ = result

        npix = SHAPE[0] * SHAPE[1]
        for arr in (x, y, flux, err, dq, var_rnoise, xi, eta, wave, dwave):
            assert arr.size == npix
        assert len(corner) == 8
        for arr in corner:
            assert arr.size == npix

    def test_bad_pixels_removed(self):
        """Pixels flagged DO_NOT_USE or NON_SCIENCE, or with NaN or Inf flux, are left out of the returned arrays and set to NaN in wave_pixel and dwave_pixel."""
        slit = make_slit()
        slit.dq[0, 0] = DO_NOT_USE
        slit.dq[1, 1] = NON_SCIENCE
        slit.data[2, 2] = np.nan
        slit.data[3, 3] = np.inf
        cube = _cube_with_wcs(slit)

        result = cube.map_source_pixels_to_output_frame(slit)
        flux, wave_pixel, dwave_pixel = result[2], result[11], result[12]

        assert flux.size == SHAPE[0] * SHAPE[1] - 4
        for row, col in [(0, 0), (1, 1), (2, 2), (3, 3)]:
            assert np.isnan(wave_pixel[row, col])
            assert np.isnan(dwave_pixel[row, col])
        assert np.isfinite(wave_pixel[5, 5])

    def test_wavelength_and_delta(self):
        """Each pixel's wavelength and wavelength step (delta lambda) match the slit's WCS."""
        slit = make_slit()
        cube = _cube_with_wcs(slit)
        result = cube.map_source_pixels_to_output_frame(slit)
        x, wave, dwave, wave_pixel = result[0], result[8], result[9], result[11]

        np.testing.assert_allclose(wave, LAM0 + x * DLAM)
        np.testing.assert_allclose(dwave, 0.9998 * DLAM, rtol=1e-6)
        assert wave_pixel.shape == SHAPE

    def test_pixel_values_passed_through(self):
        """Each returned flux comes from the detector pixel at the returned (x, y), so values are not shuffled or transposed."""
        slit = make_slit()
        slit.data = np.arange(SHAPE[0] * SHAPE[1], dtype=float).reshape(SHAPE)
        cube = _cube_with_wcs(slit)
        x, y, flux = cube.map_source_pixels_to_output_frame(slit)[:3]
        np.testing.assert_array_equal(flux, slit.data[y.astype(int), x.astype(int)])

    def test_xi_eta_centered_on_slit(self):
        """The cube is centered on the slit, so xi/eta are centered on zero."""
        slit = make_slit()
        cube = _cube_with_wcs(slit)
        result = cube.map_source_pixels_to_output_frame(slit)
        xi, eta = result[6], result[7]
        assert abs(np.mean(xi)) < 0.01
        assert abs(np.mean(eta)) < 0.01
        # 20 rows of 0.1 arcsec along the slit: about 1.9 arcsec between pixel centers
        assert np.hypot(np.ptp(xi), np.ptp(eta)) == pytest.approx(1.9 * 1.0, rel=0.05)

    def test_empty_slit(self, caplog):
        """A slit with no valid pixels logs a warning and returns empty arrays, with all-NaN wave_pixel and dwave_pixel."""
        slit = make_slit()
        slit.dq[:] = DO_NOT_USE
        cube = _cube_with_wcs(make_slit())
        with caplog.at_level("WARNING"):
            result = cube.map_source_pixels_to_output_frame(slit)

        assert "slit contains no valid data" in caplog.text
        assert all(arr.size == 0 for arr in result[:10])
        assert result[4].dtype == np.uint32
        assert result[10] == []
        assert np.all(np.isnan(result[11]))
        assert np.all(np.isnan(result[12]))


# ---------------------------------------------------------------------------
# build_msacube
#
# The drizzle C extension and setup_final_model are replaced with fakes here,
# so these tests check the slit loop and the bookkeeping in build_msacube.
# ---------------------------------------------------------------------------


@pytest.fixture
def fake_driz(monkeypatch):
    """Replace cube_wrapper_driz with a fake that records its calls.

    Every call adds flux = 2, weight = 1, var = 1, iflux = 1, exp_counter = 1
    to every spaxel, and ORs the input DQ of the first pixel into every spaxel.
    """
    calls = []

    def _fake(*args):
        calls.append(args)
        xcoord, ycoord, zcoord = args[1], args[2], args[3]
        dq = args[9]
        n = xcoord.size * ycoord.size * zcoord.size
        dq_value = dq[0] if dq.size else 0
        return (
            np.full(n, 2.0),
            np.ones(n),
            np.ones(n),
            np.ones(n),
            np.full(n, dq_value, dtype=np.uint32),
            np.ones(n, dtype=np.uint32),
        )

    monkeypatch.setattr(msa_cube, "cube_wrapper_driz", _fake)
    return calls


@pytest.fixture
def capture_final_model(monkeypatch):
    """Replace setup_final_model with a fake that records its arguments."""
    captured = {}

    def _fake(*args):
        captured["args"] = args
        return IFUCubeModel()

    monkeypatch.setattr(msa_cube.cube_lib, "setup_final_model", _fake)
    return captured


class TestBuildMsaCube:
    def test_one_drizzle_call_per_slit(self, fake_driz, capture_final_model):
        """The drizzle routine is called once for each slit."""
        slits = [make_slit(name="a"), make_slit(ra=RA0 + 2 / 3600, name="b")]
        cube = make_cube(slits)
        cube.setup_msacube_wcs()
        cube.build_msacube()
        assert len(fake_driz) == 2

    def test_slit_contributions_accumulate(self, fake_driz, capture_final_model):
        """Flux, weight, variance and exposure count from all slits are summed, then flux and variance are normalized by the weight."""
        slits = [make_slit(name="a"), make_slit(name="b"), make_slit(name="c")]
        cube = make_cube(slits)
        cube.setup_msacube_wcs()
        cube.build_msacube()

        # 3 slits: flux 6, weight 3 -> normalized flux 2; var 3 / 3**2
        np.testing.assert_allclose(cube.spaxel_flux, 2.0)
        np.testing.assert_allclose(cube.spaxel_weight, 3.0)
        np.testing.assert_allclose(cube.spaxel_var, 3.0 / 9.0)
        np.testing.assert_array_equal(cube.spaxel_exposure_counter, 3)

    def test_dq_combined_with_bitwise_or(self, fake_driz, capture_final_model):
        """DQ flags from different slits are combined with a bitwise OR."""
        sat = dqflags.pixel["SATURATED"]
        jump = dqflags.pixel["JUMP_DET"]
        slit_a, slit_b = make_slit(name="a"), make_slit(name="b")
        slit_a.dq[0, 0] = sat
        slit_b.dq[0, 0] = jump
        cube = make_cube([slit_a, slit_b])
        cube.setup_msacube_wcs()
        cube.build_msacube()
        np.testing.assert_array_equal(cube.spaxel_dq, sat | jump)

    def test_arguments_passed_to_final_model(self, fake_driz, capture_final_model):
        """setup_final_model gets the first slit as model_ref, the cube WCS, the exposure counter, drizzle weighting and slit_frac."""
        slits = [make_slit()]
        cube = make_cube(slits, slit_frac=0.7)
        cube.setup_msacube_wcs()
        result = cube.build_msacube()

        args = capture_final_model["args"]
        assert isinstance(result, IFUCubeModel)
        assert args[0] is slits[0]  # model_ref is the first slit
        assert args[1] is cube.cube_wcs
        assert args[6] is cube.spaxel_exposure_counter
        assert args[9] == "skyalign"
        assert args[10] == "drizzle"
        assert args[11] == "drizzle"
        assert args[16] == 0.7  # slit_frac

    def test_readnoise_weight_passed_to_driz(self, fake_driz, capture_final_model):
        """The readnoise_weight setting is passed to the drizzle routine."""
        cube = make_cube([make_slit()], readnoise_weight="readnoise")
        cube.setup_msacube_wcs()
        cube.build_msacube()
        assert fake_driz[0][0] == "readnoise"

    def test_empty_later_slit_skipped(self, fake_driz, capture_final_model):
        """A later slit with no valid pixels is skipped and not drizzled."""
        empty = make_slit(name="empty")
        empty.dq[:] = DO_NOT_USE
        good = make_slit(name="good")
        cube = make_cube([good])
        cube.setup_msacube_wcs()
        cube.source = {"slit_models": [good, empty], "number_slits": 2}
        cube.build_msacube()
        assert len(fake_driz) == 1
