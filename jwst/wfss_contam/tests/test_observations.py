import copy
from pathlib import Path

import asdf
import numpy as np
import pytest
from astropy.stats import sigma_clipped_stats
from numpy.testing import assert_allclose

from jwst.wfss_contam.observations import (
    Observation,
    _aggregate_by_source,
    _select_ids,
    background_subtract,
)
from jwst.wfss_contam.transform_interp import get_grism_detector_transform, native_wavelength_grid


@pytest.fixture
def observation(direct_image_with_gradient, segmentation_map, grism_wcs):
    """
    set up observation object with mock data.
    direct_image_with_gradient still needs to be run to produce the file,
    even though it is not called directly
    """
    return Observation(
        direct_image_with_gradient.data,
        segmentation_map.data,
        grism_wcs,
        direct_image_with_gradient.meta.wcs,
    )


@pytest.mark.parametrize(
    "source_id, expected", [(None, [1, 2, 3]), (2, [2]), (np.array([1, 3]), [1, 3])]
)
def test_select_ids(source_id, expected):
    all_ids = [1, 2, 3]
    assert _select_ids(source_id, all_ids) == expected
    assert isinstance(_select_ids(source_id, all_ids), list)


def test_select_ids_expected_raises():
    with pytest.raises(ValueError):
        _select_ids("all", [1, 2, 3])


def test_background_subtract(direct_image_with_gradient):
    data = direct_image_with_gradient.data
    subtracted_data = background_subtract(data)
    mean, _median, stddev = sigma_clipped_stats(subtracted_data, sigma=3.0)
    assert_allclose(mean, 0.0, atol=0.2 * stddev)


def test_chunk_sources(observation, segmentation_map):
    obs = copy.deepcopy(observation)
    order = 1
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = np.min(sens_waves), np.max(sens_waves)
    sens_response = np.ones(100)

    imgxy_to_grismxy = get_grism_detector_transform(obs.grism_wcs)
    nx, ny = obs.naxis
    lambdas = native_wavelength_grid(
        imgxy_to_grismxy, order, wmin, wmax, (nx - 1) / 2.0, (ny - 1) / 2.0
    )

    seg = segmentation_map.data
    all_ids = np.array(list(set(np.ravel(seg))))
    source_ids = all_ids[50:60]

    # find largest source out of source_ids, then make max_pixels smaller than that
    source_ids_per_pixel = obs.source_ids_per_pixel[np.isin(obs.source_ids_per_pixel, source_ids)]
    ids, n_pix_per_sources = np.unique(source_ids_per_pixel, return_counts=True)
    max_pixels = np.max(n_pix_per_sources) - 1  # to trigger the warning

    disperse_args = obs.chunk_sources(
        order,
        lambdas,
        sens_waves,
        sens_response,
        selected_ids=source_ids,
        max_pixels=max_pixels,
    )

    assert all(0 < len(args[0]) <= max_pixels for args in disperse_args)
    for source_id, size in zip(ids, n_pix_per_sources, strict=True):
        appearances = sum(np.any(args[4] == source_id) for args in disperse_args)
        assert (appearances > 1) == (size > max_pixels)

    # Verify total number of pixels is preserved
    total_pixels_in_chunks = sum(len(args[0]) for args in disperse_args)
    total_expected_pixels = len(source_ids_per_pixel)
    assert total_pixels_in_chunks == total_expected_pixels


@pytest.mark.parametrize("chunk_size", [100, 1000, 1e5])
def test_disperse_order(observation, segmentation_map, chunk_size):
    obs = copy.deepcopy(observation)
    obs.max_pixels_per_chunk = chunk_size
    order = 1
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = np.min(sens_waves), np.max(sens_waves)
    sens_resp = np.ones_like(sens_waves)

    seg = segmentation_map.data
    all_ids = np.array(list(set(np.ravel(seg))))
    source_ids = all_ids[50:60]

    # shorten pixel list to make this test take less time
    obs.disperse_order(order, wmin, wmax, sens_waves, sens_resp, selected_ids=source_ids)

    # test simulated image. should be majority but not all zeros
    assert obs.simulated_image.shape == obs.dims
    assert not np.allclose(obs.simulated_image, 0.0)
    assert np.median(obs.simulated_image) == 0.0

    # test simulated cutouts and their associated metadata
    assert isinstance(obs.simulated_cutouts, list)
    # two of the cutouts fall off the detector and do not end up here
    assert len(obs.simulated_cutouts) == 8
    cutout = obs.simulated_cutouts[1]
    # check metadata
    assert cutout.name == "51"
    assert cutout.data.shape == (cutout.ysize, cutout.xsize)

    # Result should be close to the same for all chunk sizes
    # There are numerical differences due to arbitrary choice of reference
    # wavelength from which to compute the native spacing, but these are
    # understood and are inconsequential for science.
    assert np.isclose(cutout.data[5, 60], 0.09994397, rtol=0.005)


def test_disperse_order_with_transform_interp(observation, segmentation_map):
    """Using transform_interp should give results close to the exact per-pixel transform."""
    obs = copy.deepcopy(observation)
    order = 1
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = np.min(sens_waves), np.max(sens_waves)
    sens_resp = np.ones_like(sens_waves)

    seg = segmentation_map.data
    all_ids = np.array(list(set(np.ravel(seg))))
    source_ids = all_ids[50:60]

    obs.disperse_order(
        order, wmin, wmax, sens_waves, sens_resp, selected_ids=source_ids, interp_spacing=20
    )

    assert not np.allclose(obs.simulated_image, 0.0)
    assert len(obs.simulated_cutouts) == 8
    cutout = obs.simulated_cutouts[1]
    assert cutout.name == "51"
    assert np.isclose(cutout.data[5, 60], 0.09994397, rtol=0.005)


@pytest.mark.parametrize("target_exists", [False, True])
def test_pdt_directory_rejects_symlink(observation, tmp_path, target_exists):
    target = tmp_path / "target"
    if target_exists:
        target.mkdir()
        (target / "keep").touch()
    link = tmp_path / "pdt"
    link.symlink_to(target, target_is_directory=True)
    observation.pdt_directory = link

    with pytest.raises(ValueError, match="PDT directory must not be a symbolic link"):
        observation._make_pdt_directory(1)

    assert link.is_symlink()
    if target_exists:
        assert (target / "keep").exists()
    else:
        assert not target.exists()


@pytest.mark.parametrize("protected", ["home", "cwd", "parent"])
def test_pdt_directory_must_be_dedicated(observation, tmp_path, monkeypatch, protected):
    home = tmp_path / "home"
    home.mkdir()
    working = tmp_path / "parent" / "working"
    working.mkdir(parents=True)
    monkeypatch.chdir(working)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    protected_directory = {"home": home, "cwd": working, "parent": working.parent}[protected]
    sentinel = protected_directory / "keep"
    sentinel.touch()
    observation.pdt_directory = protected_directory

    def reject_removal(path):
        pytest.fail(f"Attempted to remove protected directory: {path}")

    monkeypatch.setattr("jwst.wfss_contam.observations.shutil.rmtree", reject_removal)
    with pytest.raises(ValueError, match="PDT directory must be a dedicated output directory"):
        observation._make_pdt_directory(1)

    assert sentinel.exists()


@pytest.mark.parametrize("target_exists", [False, True])
def test_pdt_order_directory_rejects_symlink(observation, tmp_path, target_exists):
    target = tmp_path / "target"
    if target_exists:
        target.mkdir()
        (target / "keep").touch()
    pdt_directory = tmp_path / "pdt"
    pdt_directory.mkdir()
    link = pdt_directory / "order_1"
    link.symlink_to(target, target_is_directory=True)
    observation.pdt_directory = pdt_directory
    observation.load_pdt = True

    with pytest.raises(ValueError, match="PDT order directory must not be a symbolic link"):
        observation._make_pdt_directory(1)

    assert link.is_symlink()
    if target_exists:
        assert (target / "keep").exists()
    else:
        assert not target.exists()


@pytest.mark.parametrize("load_pdt", [False, True])
def test_pdt_order_directory_rejects_existing_data(observation, tmp_path, load_pdt):
    observation.pdt_directory = tmp_path / "pdt"
    observation.load_pdt = load_pdt
    order_directory = observation._make_pdt_directory(1)
    sentinel = order_directory / ("manifest.json" if load_pdt else "keep")
    sentinel.touch()

    with pytest.raises(FileExistsError, match="PDT order directory is not empty"):
        observation._make_pdt_directory(1)

    assert sentinel.exists()


def test_pdt_directory_overwrites_existing_cache(observation, tmp_path):
    pdt_directory = tmp_path / "pdt"
    pdt_directory.mkdir()
    sentinel = pdt_directory / "old_cache"
    sentinel.touch()
    observation.pdt_directory = pdt_directory

    order_directory = observation._make_pdt_directory(1)

    assert order_directory == pdt_directory.resolve() / "order_1"
    assert order_directory.is_dir()
    assert not sentinel.exists()


@pytest.mark.parametrize("max_cpu", [1, 2])
def test_reuse_saved_pdt(observation, tmp_path, monkeypatch, caplog, max_cpu):
    """
    Writing a PDT cache and then reusing it should reproduce the original results.

    Also checks that stale/incomplete cache content is cleaned up, that unrelated
    cached orders are left alone, that loading from cache avoids redoing the
    expensive dispersion work, and that a corrupted cache raises an error.
    """
    # `fresh` disperses from scratch and saves a PDT cache; `cached` only ever reads it back.
    fresh = copy.deepcopy(observation)
    cached = copy.deepcopy(observation)
    fresh.save_pdt = True
    fresh.load_pdt = True
    cached.load_pdt = True
    fresh.pdt_directory = cached.pdt_directory = tmp_path / "pdt"

    # Simulate an incomplete order_1 directory from a previous interrupted run
    # (no manifest.json was ever written for it). `fresh` should detect and clear this out.
    incomplete_order = fresh.pdt_directory / "order_1"
    incomplete_order.mkdir(parents=True)
    stale_part = incomplete_order / "stale.asdf"
    stale_part.touch()

    # Simulate an order_2 cache already present alongside order_1.
    # Processing order_1 below should leave order_2 untouched
    sibling_order = fresh.pdt_directory / "order_2"
    sibling_order.mkdir()
    sibling_manifest = sibling_order / "manifest.json"
    sibling_manifest.touch()

    # Use different chunk sizes for the fresh and cached runs to confirm that the
    # result does not depend on how pixels happened to be chunked when writing.
    fresh.max_pixels_per_chunk = 100
    cached.max_pixels_per_chunk = 200
    fresh.max_cpu = cached.max_cpu = max_cpu
    selected_ids = np.arange(50, 60)
    args = (1, 1.708, 2.28, np.array([1.708, 2.28]), np.ones(2))

    # Call disperse
    fresh.disperse_order(*args, selected_ids=selected_ids, basis_models=[np.square])
    assert not stale_part.exists()  # incomplete order_1 cache was wiped and rewritten
    assert sibling_manifest.exists()  # sibling order_2 cache was left untouched
    assert fresh.simulated_cutouts
    assert list(fresh.pdt_directory.rglob("*part_0001.asdf"))  # PDT parts were actually written

    def unexpected_asdf_open(*args, **kwargs):
        """Override asdf.open to raise an error if called."""
        pytest.fail("Cache job preparation must not open individual source part ASDF files")

    # Preparing the load from cache should only read manifest.json, not the ASDF part files
    with monkeypatch.context() as patch:
        patch.setattr(asdf, "open", unexpected_asdf_open)
        assert cached._cached_part_args(1, selected_ids, *args[3:], [np.square])

    def unexpected_chunnk_sources(*args, **kwargs):
        pytest.fail("Running from cache must not build new dispersion batches")

    # Loading from cache should never call `chunk_sources`
    monkeypatch.setattr(cached, "chunk_sources", unexpected_chunnk_sources)
    with caplog.at_level("INFO", logger="jwst.wfss_contam.observations"):
        cached.disperse_order(*args, selected_ids=selected_ids, basis_models=[np.square])

    # The replayed-from-cache results should match the originally-computed ones closely.
    assert_allclose(cached.simulated_image, fresh.simulated_image, rtol=2e-6, atol=1e-8)
    for expected, actual in zip(fresh.simulated_cutouts, cached.simulated_cutouts, strict=True):
        assert actual.source_id == expected.source_id
        assert (actual.xstart, actual.ystart) == (expected.xstart, expected.ystart)
        assert_allclose(actual.data, expected.data, rtol=2e-6, atol=1e-8)
        assert_allclose(actual.fluxmodel_1, expected.fluxmodel_1, rtol=2e-6, atol=1e-8)

    # A cache missing one of its referenced part files should fail loudly
    next(fresh.pdt_directory.rglob("*.asdf")).unlink()
    with pytest.raises(FileNotFoundError):
        cached.disperse_order(*args, selected_ids=selected_ids)


def test_aggregate_by_source():
    """Chunks for same source covering different spatial regions are combined correctly."""
    # chunk A: x=[0,1], y=[0,1] is put into results
    img_a = np.full((2, 2), 1.0)
    bounds_a = [0, 1, 0, 1]
    results = {1: {"bounds": bounds_a, "image": img_a}}

    # chunk B: x=[2,3], y=[0,1]  (adjacent in x, same y range) is put into source_results
    img_b = np.full((2, 2), 2.0)
    bounds_b = [2, 3, 0, 1]
    source_results = {1: {"bounds": bounds_b, "image": img_b}}

    # add another source to results
    img = np.ones((3, 3))
    bounds = [5, 7, 5, 7]
    results[0] = {"bounds": bounds, "image": img}

    # aggregate both sources
    for sid in [0, 1]:
        _aggregate_by_source(results, sid, source_results)

    # check that source 0 is unchanged
    assert 0 in source_results
    assert source_results[0]["bounds"] == bounds
    assert_allclose(source_results[0]["image"], img)

    # check that source 1 is combined correctly
    assert 1 in source_results
    assert source_results[1]["bounds"] == [0, 3, 0, 1]
    combined = source_results[1]["image"]
    assert combined.shape == (2, 4)
    assert_allclose(combined[:, :2], 1.0)
    assert_allclose(combined[:, 2:], 2.0)
