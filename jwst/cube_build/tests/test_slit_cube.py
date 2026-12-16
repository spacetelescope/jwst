"""Unit tests for SlitCubeBuildStep."""

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from stdatamodels.jwst.datamodels import (
    IFUCubeModel,
    ImageModel,
    MultiExposureModel,
    SlitModel,
    dqflags,
)

from jwst.cube_build import cube_lib, msa_cube
from jwst.cube_build.slit_cube_build_step import SlitCubeBuildStep

DO_NOT_USE = dqflags.pixel["DO_NOT_USE"]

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


def _small_cube_wcs(naxis=(3, 5, 4)):
    """A tiny linear-wavelength CubeWCS (naxis1, naxis2, naxis3)."""
    n1, n2, n3 = naxis
    cdelt1 = cdelt2 = 0.1
    cdelt3 = 0.001
    crpix1, crpix2 = (n1 + 1) / 2, (n2 + 1) / 2
    xcoord = (np.arange(n1) + 1 - crpix1) * cdelt1
    ycoord = (np.arange(n2) + 1 - crpix2) * cdelt2
    zcoord = 1.7 + np.arange(n3) * cdelt3
    return cube_lib.CubeWCS(
        crval1=150.0, crval2=2.0, crval3=zcoord[0],
        cdelt1=cdelt1, cdelt2=cdelt2, cdelt3=cdelt3,
        crpix1=crpix1, crpix2=crpix2, crpix3=1.0,
        naxis1=n1, naxis2=n2, naxis3=n3,
        a_min=xcoord[0] - cdelt1 / 2, a_max=xcoord[-1] + cdelt1 / 2,
        b_min=ycoord[0] - cdelt2 / 2, b_max=ycoord[-1] + cdelt2 / 2,
        xcoord=xcoord, ycoord=ycoord, zcoord=zcoord,
        lambda_min=zcoord[0] - cdelt3 / 2, lambda_max=zcoord[-1] + cdelt3 / 2,
        cdelt3_normal=np.full(n3, cdelt3), rot_angle=0.0, linear_wave=True,
    )  # fmt: skip


class _StepNoIO(SlitCubeBuildStep):
    """SlitCubeBuildStep subclass whose ``prepare_output`` is a no-op.

    Tests that call ``process`` directly get the model they pass in, with no
    copy and no file I/O.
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
        """Even nspax_x and nspax_y are bumped up to the next odd number."""
        step = SlitCubeBuildStep()
        step.nspax_x = 10
        step.nspax_y = 8
        step.normalize_parameters()
        assert step.nspax_x == 11
        assert step.nspax_y == 9

    def test_slit_frac_out_of_range_reset_to_one(self):
        """A slit_frac above 1 is reset to 1.0."""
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
        """Values are read from the row matching the grating and filter."""
        step = SlitCubeBuildStep()
        step.read_cubepars(cubepar_file, "G235H", "F170LP")
        _, _, wmin, wmax, spax, spec = _row("G235H", "F170LP")
        assert step.spaxelsize == pytest.approx(spax)
        assert step.spectralstep == pytest.approx(spec)
        assert step.wavemin_ref == pytest.approx(wmin)
        assert step.wavemax_ref == pytest.approx(wmax)

    def test_missing_config_raises_value_error(self, cubepar_file):
        """A grating/filter pair with no row in the table raises ValueError."""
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
        """A non-NIRSpec model logs a warning that the step is NIRSpec only."""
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
        """A model that is not a MultiExposureModel is returned as is."""
        step = _StepNoIO()
        bad_model = self._make_non_exposure_model()
        assert step.process(bad_model) is bad_model

    def test_logs_model_type_warning(self, caplog):
        """A model that is not a MultiExposureModel logs a warning naming the required type."""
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

    def _build_cube(self, exposure_counter, slit_frac=1.0):
        """Call setup_final_model with the same arguments build_msacube uses for MSA slits."""
        cube_wcs = _small_cube_wcs((self.NAXIS1, self.NAXIS2, self.NAXIS3))
        ntot = self.NAXIS1 * self.NAXIS2 * self.NAXIS3
        model_ref = _make_model().exposures[0]
        model_ref.meta.instrument.name = "NIRSPEC"
        readnoise_weight = 0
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
            readnoise_weight,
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


# ---------------------------------------------------------------------------
# Helpers for running process end to end
# ---------------------------------------------------------------------------


def _make_process_model(grating="G235H", filt="F170LP", n_slits=2, shape=(5, 6)):
    """MultiExposureModel whose exposures carry the grating/filter the step reads.

    ``process`` reads grating and filter from ``exposures[0]``, not from the
    top-level model, so they must be set on each slit.
    """
    model = _make_model(grating=grating, filter=filt, n_slits=n_slits)
    for slit in model.exposures:
        slit.meta.instrument.name = "NIRSPEC"
        slit.meta.instrument.grating = grating
        slit.meta.instrument.filter = filt
        slit.data = np.ones(shape, dtype=np.float32)
        slit.err = np.full(shape, 0.1, dtype=np.float32)
        slit.dq = np.zeros(shape, dtype=np.uint32)
        slit.var_rnoise = np.full(shape, 0.01, dtype=np.float32)
    return model


@pytest.fixture
def fake_msacube(monkeypatch):
    """Replace MSACubeData so ``process`` can run end to end without real WCSs.

    The fake records the keyword arguments the step passes in, and returns a
    small but real IFUCubeModel (built with cube_lib.setup_final_model) so the
    post-processing in ``process`` (footprint, S_REGION, keyword removal,
    step status) runs for real.

    Set ``captured["naxis"]`` before calling ``process`` to change the cube
    size reported by ``setup_msacube_wcs`` (used by the size-limit test).
    """
    captured = {"naxis": (3, 5, 4)}

    class FakeMSACubeData:
        def __init__(self, **pars):
            captured["pars"] = pars
            self.source = pars["source"]

        def setup_msacube_wcs(self):
            captured["setup_called"] = True
            self.cube_wcs = _small_cube_wcs(captured["naxis"])

        def build_msacube(self):
            captured["build_called"] = True
            wcs = _small_cube_wcs()  # always build a small cube
            ntot = wcs.naxis1 * wcs.naxis2 * wcs.naxis3
            readnoise_weight = 0
            return cube_lib.setup_final_model(
                self.source["slit_models"][0],
                wcs,
                np.ones(ntot),
                np.ones(ntot),
                np.ones(ntot),
                np.zeros(ntot, dtype=np.uint32),
                None,  # exposure counter (not needed here)
                None,
                wcs.rot_angle,
                "skyalign",
                "drizzle",
                "drizzle",
                readnoise_weight,
                None,
                None,
                None,
                None,
                1.0,
                None,
            )

    monkeypatch.setattr(msa_cube, "MSACubeData", FakeMSACubeData)
    return captured


def _run_process(cubepar_file, model=None, **step_pars):
    """Run ``process`` (no file I/O) with the made-up cubepar file."""
    step = _StepNoIO()
    step.override_cubepar = cubepar_file
    for key, value in step_pars.items():
        setattr(step, key, value)
    if model is None:
        model = _make_process_model()
    return step, step.process(model)


# ---------------------------------------------------------------------------
# process — parameters passed to MSACubeData
# ---------------------------------------------------------------------------


class TestProcessParameters:
    """process passes the right parameters to MSACubeData."""

    def test_default_scales_from_cubepar(self, cubepar_file, fake_msacube):
        """With scalexy/scalew left at 0, the cubepar values are passed on."""
        _run_process(cubepar_file)
        _, _, _, _, spax, spec = _row("G235H", "F170LP")
        pars = fake_msacube["pars"]
        assert pars["scalexy"] == pytest.approx(spax)
        assert pars["scalew"] == pytest.approx(spec)
        assert pars["wavelength_table"] is None

    def test_user_scales_take_precedence(self, cubepar_file, fake_msacube):
        """User-set scalexy and scalew are passed on instead of the cubepar values."""
        _run_process(cubepar_file, scalexy=0.25, scalew=0.003)
        pars = fake_msacube["pars"]
        assert pars["scalexy"] == 0.25
        assert pars["scalew"] == 0.003

    @pytest.mark.parametrize("variance_weighting, expected", [("readnoise", 1), (None, 0)])
    def test_readnoise_weight(self, cubepar_file, fake_msacube, variance_weighting, expected):
        """variance_weighting='readnoise' gives readnoise_weight=1; None gives 0."""
        _run_process(cubepar_file, variance_weighting=variance_weighting)
        assert fake_msacube["pars"]["readnoise_weight"] == expected

    def test_user_parameters_forwarded(self, cubepar_file, fake_msacube):
        """User parameters reach MSACubeData, with coord_system 'WORLD' normalized to 'skyalign'."""
        _run_process(
            cubepar_file,
            coord_system="WORLD",
            ra_center=150.01,
            dec_center=2.02,
            cube_pa=33.0,
            nspax_x=11,
            nspax_y=7,
            slit_frac=0.6,
            wavemin=1.8,
            wavemax=2.9,
            debug_spaxel="1 2 3",
        )
        pars = fake_msacube["pars"]
        assert pars["coord_system"] == "skyalign"
        assert pars["ra_center"] == 150.01
        assert pars["dec_center"] == 2.02
        assert pars["cube_pa"] == 33.0
        assert pars["nspax_x"] == 11
        assert pars["nspax_y"] == 7
        assert pars["slit_frac"] == 0.6
        assert pars["wavemin"] == 1.8
        assert pars["wavemax"] == 2.9
        assert pars["debug_spaxel"] == "1 2 3"
        assert pars["linear_wave"] is True

    def test_nonlinear_wave_passes_table(self, cubepar_file, fake_msacube):
        """With linear_wave=False the wavelength table for the grating is passed on."""
        _run_process(cubepar_file, linear_wave=False)
        pars = fake_msacube["pars"]
        assert pars["linear_wave"] is False
        np.testing.assert_allclose(
            pars["wavelength_table"], MULTICHAN_WAVELENGTHS["MULTICHAN_HIGH_DRIZZLE"], rtol=1e-6
        )

    def test_source_holds_all_slits(self, cubepar_file, fake_msacube):
        """The source dict holds every slit, in order, with units from the first slit."""
        model = _make_process_model(n_slits=3)
        _run_process(cubepar_file, model)
        source = fake_msacube["pars"]["source"]
        assert source["number_slits"] == 3
        assert [s.name for s in source["slit_models"]] == ["slit1", "slit2", "slit3"]
        assert source["bunit"] == "MJy/sr"

    def test_input_exposures_nan_and_flags_matched(self, cubepar_file, fake_msacube):
        """A NaN in one slit's err must become NaN data + DO_NOT_USE before drizzling.

        This is what ``match_nans_and_flags`` does for CubeBuildStep. Passing the
        whole MultiExposureModel does nothing, because it has no top-level
        data/err/dq arrays; each exposure has to be passed separately.
        """
        model = _make_process_model(n_slits=2)
        model.exposures[1].err[2, 3] = np.nan
        _run_process(cubepar_file, model)
        slit = fake_msacube["pars"]["source"]["slit_models"][1]
        assert np.isnan(slit.data[2, 3])
        assert slit.dq[2, 3] & DO_NOT_USE


# ---------------------------------------------------------------------------
# process — output model
# ---------------------------------------------------------------------------


class TestProcessOutput:
    """process returns a finished cube and leaves the caller's model alone."""

    def test_returns_cube_with_status(self, cubepar_file, fake_msacube):
        """process returns an IFUCubeModel with the slit_cube_build step marked COMPLETE."""
        _, result = _run_process(cubepar_file)
        assert isinstance(result, IFUCubeModel)
        assert fake_msacube["setup_called"] and fake_msacube["build_called"]
        assert result.meta.cal_step.slit_cube_build == "COMPLETE"

    def test_s_region_set(self, cubepar_file, fake_msacube):
        """The output cube has an S_REGION footprint."""
        _, result = _run_process(cubepar_file)
        assert result.meta.wcsinfo.s_region.startswith("POLYGON ICRS")

    def test_large_cube_warns_but_continues(self, cubepar_file, fake_msacube):
        """A cube over the size limit warns but is still built."""
        fake_msacube["naxis"] = (1001, 1001, 101)  # > 1e8 voxels
        with pytest.warns(RuntimeWarning, match="exceeds limit"):
            _, result = _run_process(cubepar_file)
        assert isinstance(result, IFUCubeModel)
