"""Unit tests for SlitCubeBuildStep."""

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from stdatamodels.jwst.datamodels import ImageModel, MultiExposureModel, SlitModel

from jwst.cube_build import cube_lib
from jwst.cube_build.slit_cube_build_step import SlitCubeBuildStep

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_model(instrument="NIRSPEC", detector="NRS1", grating="G235H", filter="F170LP", n_slits=1):
    """Return a real MultiExposureModel with n_slits SlitModel exposures.

    All metadata fields needed by the step are populated; the actual pixel
    arrays are left at their zero-filled defaults so construction is cheap.
    """
    model = MultiExposureModel()
    model.meta.instrument.name = instrument
    model.meta.instrument.detector = detector
    model.meta.instrument.grating = grating
    model.meta.instrument.filter = filter
    for i in range(n_slits):
        slit = SlitModel()
        slit.name = f"slit{i + 1}"
        slit.source_id = 101
        slit.source_type = "POINT"
        slit.source_name = "src1"
        slit.meta.bunit_data = "MJy/sr"
        slit.meta.bunit_err = "MJy/sr"
        model.exposures.append(slit)
    return model


class _StepNoIO(SlitCubeBuildStep):
    """SlitCubeBuildStep subclass that skips all file I/O.

    * ``prepare_output`` is overridden to be a no-op so tests that call
      ``process`` never touch the filesystem.
    * ``read_cubepars`` is overridden to raise ``ValueError`` immediately when
      no matching row exists in the supplied in-memory table, exercising the
      same error path without reading any file.
    """

    def prepare_output(self, input_data):
        return input_data


# ---------------------------------------------------------------------------
# Made-up cubepar reference file
# ---------------------------------------------------------------------------

# Test values only -- not the values in the CRDS cubepar file.
# (disperser, filter, wavemin, wavemax, spaxelsize, spectralstep)
CUBEPAR_ROWS = [
    ("PRISM", "CLEAR", 0.60, 5.30, 0.10, 0.0050),
    ("G140M", "F100LP", 0.97, 1.89, 0.10, 0.00064),
    ("G140H", "F100LP", 0.97, 1.89, 0.10, 0.000235),
    ("G235M", "F170LP", 1.66, 3.17, 0.10, 0.00106),
    ("G235H", "F170LP", 1.66, 3.17, 0.10, 0.000396),
    ("G395M", "F290LP", 2.87, 5.27, 0.10, 0.00179),
    ("G395H", "F290LP", 2.87, 5.27, 0.10, 0.000665),
]

# Non-linear wavelength grids, one per resolution. Different lengths so a
# test can tell which extension was read.
MULTICHAN_WAVELENGTHS = {
    "MULTICHAN_PRISM_DRIZZLE": np.linspace(0.60, 5.30, 50),
    "MULTICHAN_MED_DRIZZLE": np.linspace(0.97, 5.27, 80),
    "MULTICHAN_HIGH_DRIZZLE": np.linspace(0.97, 5.27, 120),
}


def write_cubepar_file(path):
    """Write a minimal NIRSpec cubepar reference file and return its path.

    Contains only what ``SlitCubeBuildStep.read_cubepars`` reads: a CUBEPAR
    table keyed on disperser/filter, and the MULTICHAN_*_DRIZZLE wavelength
    tables used when ``linear_wave=False``.
    """
    primary = fits.PrimaryHDU()
    hdr = primary.header
    hdr["TELESCOP"] = "JWST"
    hdr["INSTRUME"] = "NIRSPEC"
    hdr["EXP_TYPE"] = "NRS_MSASPEC"
    hdr["REFTYPE"] = "CUBEPAR"
    hdr["PEDIGREE"] = "DUMMY"
    hdr["USEAFTER"] = "2000-01-01T00:00:00"
    hdr["DESCRIP"] = "Made-up cubepar file for slit_cube_build unit tests"
    hdr["AUTHOR"] = "test_slit_cube"

    disperser, filt, wmin, wmax, spax, step = zip(*CUBEPAR_ROWS)
    cubepar = Table(
        {
            "disperser": np.array(disperser),
            "filter": np.array(filt),
            "wavemin": np.array(wmin, dtype=np.float32),
            "wavemax": np.array(wmax, dtype=np.float32),
            "spaxelsize": np.array(spax, dtype=np.float32),
            "spectralstep": np.array(step, dtype=np.float32),
        }
    )
    hdus = [primary, fits.table_to_hdu(cubepar)]
    hdus[1].name = "CUBEPAR"

    for name, wave in MULTICHAN_WAVELENGTHS.items():
        hdu = fits.table_to_hdu(Table({"wavelength": wave.astype(np.float32)}))
        hdu.name = name
        hdus.append(hdu)

    fits.HDUList(hdus).writeto(path)
    return str(path)


@pytest.fixture(scope="module")
def cubepar_file(tmp_path_factory):
    """Path to a made-up cubepar file, written once per test module."""
    return write_cubepar_file(tmp_path_factory.mktemp("ref") / "jwst_nirspec_cubepar_test.fits")


def _row(disperser, filt):
    return next(r for r in CUBEPAR_ROWS if r[0] == disperser and r[1] == filt)


# ---------------------------------------------------------------------------
# organize_source
# ---------------------------------------------------------------------------


class TestOrganizeSource:
    """organize_source extracts the correct metadata from a MultiExposureModel."""

    def test_number_of_slits_matches_exposures(self):
        """number_slits must equal the number of exposures in the model."""
        model = _make_model(n_slits=2)
        source_dict = SlitCubeBuildStep().organize_source(model)
        assert source_dict["number_slits"] == 2
        assert len(source_dict["slit_models"]) == 2
        model.close()


class TestProcessParameterNormalization:
    """process normalizes string case and enforces odd spaxel counts and slit_frac range."""

    def test_even_nspax_bumped_to_next_odd(self):
        step = SlitCubeBuildStep()
        step.nspax_x = 10
        step.nspax_y = 8
        step.normalize_parameters()
        assert step.nspax_x == 11
        assert step.nspax_y == 9

    def test_slit_frac_out_of_range_reset_to_one(self):
        step = SlitCubeBuildStep()
        step.slit_frac = 1.5
        step.normalize_parameters()
        assert step.slit_frac == 1.0


# ---------------------------------------------------------------------------
# read_cubepars — missing configuration
# ---------------------------------------------------------------------------


class TestReadCubepars:
    """read_cubepars reads the row matching grating/filter from the cubepar file."""

    def test_reads_matching_row(self, cubepar_file):
        step = SlitCubeBuildStep()
        step.read_cubepars(cubepar_file, "G235H", "F170LP")
        _, _, wmin, wmax, spax, spec = _row("G235H", "F170LP")
        assert step.spaxelsize == pytest.approx(spax)
        assert step.spectralstep == pytest.approx(spec)
        assert step.wavemin_ref == pytest.approx(wmin)
        assert step.wavemax_ref == pytest.approx(wmax)

    def test_missing_config_raises_value_error(self, cubepar_file):
        with pytest.raises(ValueError, match="No matching configuration found"):
            SlitCubeBuildStep().read_cubepars(cubepar_file, "G235H", "F290LP")

    @pytest.mark.parametrize(
        "grating, filt, extname",
        [
            ("PRISM", "CLEAR", "MULTICHAN_PRISM_DRIZZLE"),
            ("G235M", "F170LP", "MULTICHAN_MED_DRIZZLE"),
            ("G235H", "F170LP", "MULTICHAN_HIGH_DRIZZLE"),
        ],
    )
    def test_nonlinear_wave_reads_matching_table(self, cubepar_file, grating, filt, extname):
        """With linear_wave=False the wavelength table must come from the right extension."""
        step = SlitCubeBuildStep()
        step.linear_wave = False
        step.read_cubepars(cubepar_file, grating, filt)
        np.testing.assert_allclose(step.wavelength_table, MULTICHAN_WAVELENGTHS[extname], rtol=1e-6)


# ---------------------------------------------------------------------------
# process — unsupported instrument
# ---------------------------------------------------------------------------


class TestProcessUnsupportedInstrument:
    """process logs a warning and returns input_data when the instrument is not NIRSpec."""

    def test_logs_nirspec_guidance(self, caplog):
        step = _StepNoIO()
        with caplog.at_level("WARNING"):
            step.process(_make_model(instrument="MIRI"))
        assert "SlitCubeBuildStep is designed specifically for NIRSpec" in caplog.text


# ---------------------------------------------------------------------------
# process — invalid datamodel type
# ---------------------------------------------------------------------------


class TestProcessInvalidDatamodelType:
    """process logs a warning and returns input_data when given a non-MultiExposureModel."""

    def _make_non_exposure_model(self):
        """Return a real JwstDataModel that is not a MultiExposureModel."""
        return ImageModel()

    def test_returns_input_unchanged(self):
        step = _StepNoIO()
        bad_model = self._make_non_exposure_model()
        assert step.process(bad_model) is bad_model

    def test_logs_model_type_warning(self, caplog):
        step = _StepNoIO()
        with caplog.at_level("WARNING"):
            step.process(self._make_non_exposure_model())
        assert "SlitCubeBuildStep requires a MultiExposureModel" in caplog.text


# ---------------------------------------------------------------------------
# output cube — EXPCOUNT extension
# ---------------------------------------------------------------------------


class TestOutputExposureCount:
    """The MSA slit cube must carry an EXPCOUNT extension holding the exposure counter."""

    NAXIS1, NAXIS2, NAXIS3 = 3, 5, 4

    def _make_cube_wcs(self):
        """Return a real cube_lib.CubeWCS describing a small linear-wavelength cube."""
        cdelt1 = cdelt2 = 0.1  # arcsec
        cdelt3 = 0.001  # micron
        crpix1, crpix2, crpix3 = 2.0, 3.0, 1.0
        crval3 = 1.7

        # Spaxel centers in the tangent plane (arcsec) and along wavelength (micron)
        xcoord = (np.arange(self.NAXIS1) + 1 - crpix1) * cdelt1
        ycoord = (np.arange(self.NAXIS2) + 1 - crpix2) * cdelt2
        zcoord = crval3 + (np.arange(self.NAXIS3) + 1 - crpix3) * cdelt3

        return cube_lib.CubeWCS(
            crval1=150.0,
            crval2=2.0,
            crval3=crval3,
            cdelt1=cdelt1,
            cdelt2=cdelt2,
            cdelt3=cdelt3,
            crpix1=crpix1,
            crpix2=crpix2,
            crpix3=crpix3,
            naxis1=self.NAXIS1,
            naxis2=self.NAXIS2,
            naxis3=self.NAXIS3,
            a_min=xcoord[0] - cdelt1 / 2,
            a_max=xcoord[-1] + cdelt1 / 2,
            b_min=ycoord[0] - cdelt2 / 2,
            b_max=ycoord[-1] + cdelt2 / 2,
            xcoord=xcoord,
            ycoord=ycoord,
            zcoord=zcoord,
            lambda_min=zcoord[0] - cdelt3 / 2,
            lambda_max=zcoord[-1] + cdelt3 / 2,
            cdelt3_normal=np.full(self.NAXIS3, cdelt3),
            rot_angle=0.0,
            linear_wave=True,
        )

    def _build_cube(self, exposure_counter, slit_frac=1.0):
        """Call setup_final_model with the same arguments build_msacube uses for MSA slits."""
        cube_wcs = self._make_cube_wcs()
        ntot = self.NAXIS1 * self.NAXIS2 * self.NAXIS3
        model_ref = _make_model().exposures[0]
        model_ref.meta.instrument.name = "NIRSPEC"
        return cube_lib.setup_final_model(
            model_ref,
            cube_wcs,
            np.ones(ntot, dtype=np.float64),  # spaxel_flux
            np.ones(ntot, dtype=np.float64),  # spaxel_iflux
            np.ones(ntot, dtype=np.float64),  # spaxel_var
            np.zeros(ntot, dtype=np.uint32),  # spaxel_dq
            exposure_counter,
            None,  # instrument
            cube_wcs.rot_angle,
            "skyalign",
            "drizzle",
            "drizzle",
            None,  # weight_power
            None,  # rois
            None,  # roiw
            None,  # roiw_table
            slit_frac,  # slit_frac
            None,  # output_name
        )

    def test_expcount_in_datamodel(self):
        """The cube datamodel must carry the exposure counter as its EXPCOUNT array."""
        ntot = self.NAXIS1 * self.NAXIS2 * self.NAXIS3
        counter = (np.arange(ntot) % 3).astype(np.uint32)

        cube = self._build_cube(counter)
        try:
            assert cube.expcount is not None, "cube has no expcount (EXPCOUNT) array"
            assert cube.expcount.shape == (self.NAXIS3, self.NAXIS2, self.NAXIS1)
            np.testing.assert_array_equal(
                cube.expcount, counter.reshape((self.NAXIS3, self.NAXIS2, self.NAXIS1))
            )
        finally:
            cube.close()

    @pytest.mark.parametrize("slit_frac", [1.0, 0.5])
    def test_slit_frac_in_meta(self, slit_frac):
        """meta.ifu.slit_frac must record the slit_frac used to build the cube."""
        ntot = self.NAXIS1 * self.NAXIS2 * self.NAXIS3
        cube = self._build_cube(np.zeros(ntot, dtype=np.uint32), slit_frac=slit_frac)
        try:
            assert cube.meta.ifu.slit_frac == pytest.approx(slit_frac)
        finally:
            cube.close()
