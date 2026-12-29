import copy
from contextlib import nullcontext

import numpy as np
import pytest
import stdatamodels.jwst.datamodels as dm
from astropy.stats import sigma_clipped_stats
from numpy.testing import assert_allclose

from jwst.wfss_contam.observations import (
    Observation,
    _aggregate_by_source,
    _select_ids,
    background_subtract,
)
from jwst.wfss_contam.trace_pdt import (
    build_trace_pdt,
    get_grism_detector_transform,
    native_wavelength_grid,
)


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
    source_ids = all_ids[1:11]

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

    # ensure all chunks are exactly max_pixels in size except the last one
    for disp in disperse_args[:-1]:
        assert len(disp[0]) == max_pixels
    assert len(disperse_args[-1][0]) <= max_pixels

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
    source_ids = all_ids[1:11]

    # shorten pixel list to make this test take less time
    obs.disperse_order(order, wmin, wmax, sens_waves, sens_resp, selected_ids=source_ids)

    # test simulated image. should be majority but not all zeros
    assert obs.simulated_image.shape == obs.dims
    assert not np.allclose(obs.simulated_image, 0.0)
    assert np.median(obs.simulated_image) == 0.0

    # test simulated cutouts and their associated metadata
    assert isinstance(obs.simulated_cutouts, list)
    # four of the cutouts fall off the detector and do not end up here
    assert len(obs.simulated_cutouts) == 6
    cutout = obs.simulated_cutouts[1]
    # check metadata
    assert cutout.name == "2"
    assert cutout.data.shape == (cutout.ysize, cutout.xsize)

    # Result should be close to the same for all chunk sizes
    # There are numerical differences due to arbitrary choice of reference
    # wavelength from which to compute the native spacing, but these are
    # understood and are inconsequential for science.
    assert np.isclose(cutout.data[12, 60], 0.58521277, rtol=0.005)


def test_disperse_order_with_trace_pdt(observation, segmentation_map):
    """Using trace_pdt should give results close to the exact per-pixel transform."""
    obs = copy.deepcopy(observation)
    order = 1
    sens_waves = np.linspace(1.708, 2.28, 100)
    wmin, wmax = np.min(sens_waves), np.max(sens_waves)
    sens_resp = np.ones_like(sens_waves)

    seg = segmentation_map.data
    all_ids = np.array(list(set(np.ravel(seg))))
    source_ids = all_ids[1:11]

    obs.disperse_order(
        order, wmin, wmax, sens_waves, sens_resp, selected_ids=source_ids, pdt_spacing=20
    )

    assert not np.allclose(obs.simulated_image, 0.0)
    assert len(obs.simulated_cutouts) == 6
    cutout = obs.simulated_cutouts[1]
    assert cutout.name == "2"
    assert np.isclose(cutout.data[12, 60], 0.58521277, rtol=0.005)


def test_disperse_order_pdt_clipped_to_pom(observation, foreoptics_ref_model, monkeypatch):
    """The pixel dispersion table does not extend beyond the pickoff mirror."""
    xstart = foreoptics_ref_model.meta.xstart
    ystart = foreoptics_ref_model.meta.ystart
    foreoptics_ref_model.mask[:] = 0
    foreoptics_ref_model.mask[ystart + 20 : ystart + 101, xstart + 30 : xstart + 201] = 1

    limits = []

    def spy(grism_wcs, order, wmin, wmax, coord_limits, **kwargs):
        limits.append(coord_limits)
        return build_trace_pdt(grism_wcs, order, wmin, wmax, coord_limits, **kwargs)

    monkeypatch.setattr("jwst.wfss_contam.observations.build_trace_pdt", spy)
    sens_waves = np.linspace(1.708, 2.28, 100)
    obs = copy.deepcopy(observation)
    obs.disperse_order(
        1,
        sens_waves[0],
        sens_waves[-1],
        sens_waves,
        np.ones_like(sens_waves),
        selected_ids=obs.source_ids[:5],
        pdt_spacing=20,
        foreoptics_model=foreoptics_ref_model,
    )

    assert_allclose(limits[0], [29.5, 200.5, 19.5, 100.5])


@pytest.mark.parametrize("with_foreoptics", [False, True])
def test_disperse_order_parallel_foreoptics(
    observation, segmentation_map, foreoptics_ref_model, tmp_path, with_foreoptics
):
    """Parallel dispersion matches serial results with and without a file-backed FORE model."""
    if with_foreoptics:
        foreoptics_ref_model.mask[:] = 2
        path = tmp_path / "fore.fits"
        foreoptics_ref_model.save(path)
        fore_context = dm.WFSSForeModel(path)
    else:
        fore_context = nullcontext(None)

    sens_waves = np.linspace(1.708, 2.28, 100)
    source_ids = np.unique(segmentation_map.data)[50:60]
    images = []
    with fore_context as fore:
        for cores in (1, 2):
            obs = copy.deepcopy(observation)
            obs.max_cpu = cores
            obs.max_pixels_per_chunk = 100
            obs.disperse_order(
                1,
                sens_waves[0],
                sens_waves[-1],
                sens_waves,
                np.ones_like(sens_waves),
                selected_ids=source_ids,
                foreoptics_model=fore,
            )
            images.append(obs.simulated_image)
    assert np.any(images[0] != 0)
    assert_allclose(images[1], images[0], rtol=1e-7, atol=1e-12)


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
