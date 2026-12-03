Description
===========

:Class: `~jwst.wfss_contam.wfss_contam_step.WfssContamStep`
:Alias: wfss_contam

The Wide Field Slitless Spectroscopy (WFSS) contamination correction
(``wfss_contam``) step is applied to grism exposures in an
attempt to correct effects due to overlapping spectral traces, which often
happens in observations of crowded fields. It is to be applied to individual
grism exposures in the latter stages of the :ref:`calwebb_spec2 <calwebb_spec2>`
pipeline.

Briefly, source fluxes from a direct image of the field are used
to simulate grism spectra for each source. Each source spectrum is then
corrected for contamination by subtracting the simulated spectra of nearby
sources. Details of the procedures and all input/output products are given
in the following sections.

Inputs
------

The method utilized to perform the correction requires several input data
products, including:

1. The grism data to be corrected. The step is applied near the end of the
   :ref:`calwebb_spec2 <calwebb_spec2>` pipeline, after the application of
   the :ref:`extract_2d <extract_2d_step>` and :ref:`srctype <srctype_step>`
   steps, but before the :ref:`photom <photom_step>` step. Thus individual
   2D cutouts exist for each identified source in the grism image, and the
   data are still in units of countrate.
2. The resampled direct image (:ref:`i2d <i2d>` product) of the field,
   usually obtained from the same WFSS observation as the grism image. The
   name of the direct image to use is retrieved from the "DIRIMAGE" keyword
   in the input grism image, which should've been populated at the
   beginning of the :ref:`calwebb_spec2 <calwebb_spec2>` pipeline from an
   entry in the "spec2" input ASN file.
3. The segmentation map (:ref:`segm <segm>` product) created from the direct image
   during :ref:`calwebb_image3 <calwebb_image3>` processing. The name of
   the segmentation map to use is retrieved from the "SEGMFILE" keyword in
   the input grism image, which should've been populated at the beginning
   of the :ref:`calwebb_spec2 <calwebb_spec2>` pipeline from an entry in
   the "spec2" input ASN file.

The Method
----------

Here we describe the steps used to perform the contamination correction:

1. First, a full-frame intermediate image, matching the size and shape of the
   grism image to be corrected, is created and populated with simulated spectra of
   all known sources in the field. The simulated spectra are created as follows:

   a. The segmentation (:ref:`segm <segm>`) file is searched for pixels with
      non-zero values and lists of pixels belonging to each source are created.
   b. The fluxes of each pixel in the lists are loaded from the direct image
      (:ref:`i2d <i2d>`), creating a list of per-pixel flux values for each source.
   c. A list of wavelength values is created for each source, which will be used to
      create the simulated spectra. The wavelength values span the range given by
      minimum and maximum wavelengths read from the WAVELENGTHRANGE reference file
      and are order-dependent.
   d. The direct image pixel locations and wavelengths for each source are transformed
      into dispersed pixel locations within the grism image using the WCS transforms
      of the input grism image. If ``--save_pdt`` is True, a tabulated product of the
      results at this stage is created and saved.
   e. The flux of each direct image pixel belonging to each source is
      "dispersed" into the list of grism image pixel locations, thus creating a
      simulated spectrum.
   f. The initial simulated spectra are in flux-calibrated units, so each spectrum
      is divided by the sensitivity curve from the PHOTOM reference file, to convert
      the simulated spectra to units of countrates, thus matching the units of the
      observed grism data.
   g. The simulated spectrum for each source is stored in the full-frame image.
   h. Steps c-g are repeated for all spectral orders defined in the WAVELENGTHRANGE
      reference file.

2. 2D cutouts are created from the full-frame simulated grism image, matching the
   cutouts of each source in the input grism data.
3. For each source cutout, the simulated spectrum of the primary source is removed
   from the simulated cutout, leaving only the simulated spectra of any nearby
   contaminating sources.
4. The simulated contamination cutout is subtracted from the observed source cutout,
   thereby removing the signal from contaminating spectra. If polynomial fitting is 
   enabled, see the section on :ref:`polynomial_flux_modeling` below for details
   on how this modifies steps 3 & 4.

Outputs
-------

The primary output is the contamination-corrected grism data, which is saved as additional
extensions in the input `~stdatamodels.jwst.datamodels.MultiSlitModel` data model.
The contamination-corrected observed data is stored in the
CONTAMCORR_SCI extension (``.contamcorr_data`` attribute),
The simulation for a given source cutout is stored in the SIMUL extension (``.simul`` attribute),
and the contamination estimate is stored in the CONTAM extension (``.contam`` attribute).
The step does not modify the SCI extension (``.data`` attribute) of the input data.

If the step argument ``--save_simulated_image`` is set to `True` (the default), the full-frame image
containing a simulation of the entire field (the result of step 1 above) is saved to
a file with the extension ``_simul.fits``. See :ref:`wfss_contam_step_args`.

Pixel Dispersion Tables (PDTs)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If the step argument ``--save_pdt`` is set to `True`, a folder containing pixel dispersion tables (PDTs)
for each source will be saved.

In short, the PDT stores the solution to the dispersion computation for each input direct-image pixel
and wavelength. That is, for each input direct-image pixel and each wavelength, the PDT contains
the corresponding dispersed pixel coordinates and the fractional area contribution of each dispersed pixel.
These can be large on-disk, especially for NIRCam where the spectral resolution is R~1500: the total file size
for all dispersed sources for test dataset ``jw04043001001_02101_00001_nrcblong``, which is a fairly dense
field but not an outlier, takes up ~35 GB on disk.  Nevertheless, saving the PDT can be useful to speed up
runtime when either experimenting with multiple different flux models (requiring re-running the step
several times) or when implementing a custom or outside-pipeline flux modeling workflow.  The default
behavior of the step is not to save the PDT, but to look for a PDT if it exists, and if found,
use it to avoid recomputing the PDT from scratch.  To force recomputing the PDT
(for example, if the direct image, segmentation map, or wavelength sampling has been modified),
the parameter ``--force_recompute_pdt`` should be set to ``True``.

By default, the PDT folder is named with the same stem as the input rate file and the
suffix ``_pdt``, e.g., ``jw04043001001_02101_00001_nrcblong_pdt/``. The parameter ``--pdt_directory`` can
be used to specify a different directory. This folder will contain one subdirectory per spectral order
modeled, with each subdirectory containing the PDTs for the sources in that order as ASDF files,
as well as a ``manifest.json`` file.  If ``--pdt_directory`` is specified, it will ignore ``--output_dir``.
If ``--pdt_directory`` is left unspecified, the PDT will be saved at the default directory name
within the output directory, i.e. ``<output_dir>/<input root>_pdt``.

The ``manifest.json`` file is mainly used to figure out what PDTs to load for each source and direct-image
pixels. It has the following structure:

- ``wavelength`` : The list of wavelengths that were dispersed.  This is the same for all sources.
  The number of wavelengths will be approximately the instrument's spectral resolution R
  times the oversample factor (which is 2 by default).
- ``sources`` : A dictionary where each key is a source ID, and each value is a list of sub-dictionaries,
  one for each PDT filename that contains part of that source. For most small sources the list will have
  only one element, but large sources may be split across multiple files. Each subdictionary has
  the following keys:

  - ``filename`` : The filename that contains this piece of the source.
  - ``input_xy`` : A list of all the (x, y) coordinates of that piece in the input direct image.

The files for each source part are in ASDF format.  An example filename is
``source_000333_order_1_part_0000.asdf``; this is rather self-explanatory, indicating the source ID,
spectral order, and part number.  The part number is just a sequential index for large sources that
have been split across multiple files - most sources will just have part 0000. Each of these files
contains the following attributes, where ``n_dispersed`` indicates the total number of dispersed-frame
pixels, ``n_input`` indicates the number of input direct-image pixels (this is always smaller than or
equal to the ``--max_pixels_per_chunk`` step argument), and ``n_wave`` indicates the number
of unique wavelengths:

- ``source_id`` (int): The ID of the source.
- ``spectral_order`` (int): The spectral order.
- ``wavelength`` (float32) : The wavelengths that were modeled. These are identical to the wavelengths
  in the ``manifest.json`` file. Shape ``(n_wave,)``.
- ``input_xy`` (int64) : The (x, y) coordinates of each pixel in this piece of the source in the
  input direct image. These are identical to the coordinates in the ``manifest.json`` file. Shape ``(n_input, 2)``.
- ``grism_xy`` (uint16) : The (x, y) coordinates of each dispersed pixel in the grism image, ordered
  by direct-image pixel. Shape ``(n_dispersed, 2)``.
- ``fractional_area`` (float32) : The fractional area of each dispersed pixel that the input direct-image
  pixel covers at that wavelength index. Shape ``(n_dispersed,)``.
- ``pixel_idx_ptr`` (uint32) : Pointers into ``grism_xy`` indicating where the dispersed pixels corresponding
  to each each direct-image pixel in ``input_xy`` start. Shape ``(n_input+1,)``.
- ``wavelength_index`` (uint16) : Indices into ``wavelength`` at each pixel in ``grism_xy``.
  Shape ``(n_dispersed,)``.


.. _polynomial_flux_modeling:

Multi-Band Direct Imaging
-------------------------

By default, each source is simulated with a spectrally flat flux model - that is, the
flux at every wavelength is taken directly from the pixel values of a single input direct image.
If desired, e.g. if multiple direct images are available in different filters, one can specify
fluxes at multiple wavelengths in each direct-image pixel. This is done by replacing the direct
image (`_i2d`) file in the input association with a `~stdatamodels.jwst.datamodels.WFSSCubeModel`
file. This file contains a 3-D array in its ``model.data`` attribute, where the last two dimensions
are the spatial dimensions of the direct image, and the first dimension has the same length as the
number of direct images provided. The ``model.wavelength`` attribute is a 1-D array
that specifies the corresponding wavelengths.
See the `JWST pipeline notebooks <https://jwst-docs.stsci.edu/jwst-science-calibration-pipeline/jwst-pipeline-notebooks>`_
for examples of how to create a `~stdatamodels.jwst.datamodels.WFSSCubeModel` file from
multiple direct images, and how to run it through the pipeline.

When the step encounters a `~stdatamodels.jwst.datamodels.WFSSCubeModel` file in place of the direct image,
it performs a linear interpolation in wavelength for each pixel to determine the flux at the simulated
dispersed wavelengths. This allows the step to improve its simulation based on known spectral information.
The utility of this approach is not limited to the case of multiple direct images in a single observation;
arbitrarily complex spectral information can be encoded by hand-editing the model, e.g. to include stellar
simulations for certain sources. Any number of wavelengths can be included in the model.

If the dispersed wavelengths extend outside the wavelengths specified in the
``model.wavelength``, a flat extrapolation is used. If NaNs are encountered in a given pixel at some
wavelengths but not others, they are filled in as if those pixels did not exist: if the NaN is bounded
in the wavelength dimension by valid flux values, it is filled in with a linear interpolation in wavelength;
if the NaN is only bounded on one side by valid flux values, it is filled in with a flat extrapolation
of the nearest valid value. If the whole wavelength dimension is NaN, that pixel is not modeled at all.

Note that the last two dimensions of the data must match the shape of the segmentation map.
As normal, nonzero pixels in the segmentation map are the ones that get simulated.


Polynomial Flux Modeling
------------------------

By default, each source is simulated with a spectrally flat flux model - that is, the
flux at every wavelength is taken directly from the direct image pixel values. 
When the step argument ``--polyfit_degree`` is set to an integer ``N``, the step
fits a spectral model to each source, starting with the brightest sources first.
The procedure is:

1. In addition to the standard flat-spectrum simulation (the constant, degree-0 term),
   *N* additional grism-frame images are simulated for each source, where for the *i*\ th
   simulation from *i* = 1 to *i* = *N*, the spectral flux distribution is assumed to follow
   the *i*\ th order Legendre polynomial. Legendre polynomials were chosen because
   they form an orthogonal basis set, which makes the fitter prefer smaller coefficients
   instead of oscillating large positive and negative coefficients.
   Recall that each dispersed-image pixel represents
   a linear combination of the contribution of several direct-image pixels at different
   wavelengths. These basis functions therefore must be computed before the dispersed image
   is discretized onto a pixel grid, i.e., just after the dispersion calculation.

2. For each source, the observed 2D spectrum is fit as a linear combination of
   these :math:`N+1` basis images, i.e.

   .. math::

      \text{observed} \approx c_0 \cdot B_0 + c_1 \cdot P_1(\lambda) + \cdots + c_N \cdot P_N(\lambda)

   where :math:`B_0` is the flat-spectrum simulation and :math:`P_k(\lambda)` is the simulation
   driven by the :math:`k`-th order Legendre polynomial flux model.  The coefficients :math:`c_k` are
   determined using a linear least-squares fit with L2 regularization, the strength of 
   which is set by the step argument ``--l2_alpha``. The regularization helps to
   keep the coefficients small, guarding against physically implausible flux distributions.

3. The fitted coefficients are checked to see if the fitted constant term coefficient,
   :math:`c_0`, deviates from unity by more than a threshold set by the step argument
   ``--rejection_threshold``. If it does, the fit is rejected and the contamination estimate
   for that source is not updated on that iteration. This is used to avoid fits "blowing up"
   in cases where the polynomial fit has returned an unphysical total flux level,
   which typically occurs if background subtraction was imperfect or if the source sits
   in a highly contaminated region.

4. If a good solution was found, the best-fit linear combination replaces the original
   simulation for that source, and this spectrally corrected simulation is used in the
   contamination model. The contamination model is updated immediately after each source
   is fit, so fainter sources fit later in an iteration can benefit from the improved
   contamination correction from brighter sources fit earlier in the same iteration.
   If no good solution was found, the original flat-spectrum simulation is not modified.

The ``--n_iterations`` argument controls how many times the polynomial fit is repeated.
On the first iteration only the flat-spectrum simulated contamination has been subtracted from the
observed spectrum; on subsequent iterations it is replaced by the updated contamination correction
based on the spectra from the previous pass.
In practice, the polynomial fit typically converges for the majority of sources on the first
iteration, and the second iteration improves fits and allows more fits to be accepted in
highly-contaminated regions.  ``n_iterations > 2`` typically does not
provide much additional improvement.
Iteration has no effect when ``--polyfit_degree`` is not set.

Multiprocessing
---------------
The step can make use of multiple CPU cores to speed up the simulation of the
dispersed spectra. In short, the direct image pixels to be processed are divided into
chunks that are distributed to the available CPU cores. Each core processes its
assigned chunk of pixels, and the results are combined into the final full-frame
simulated grism image.
The number of cores to use can be set using the step argument ``--maximum_cores``,
and the maximum number of direct image pixels to be processed at once can be set using the
step argument ``--max_pixels_per_chunk``; see :ref:`wfss_contam_step_args`.
See :ref:`multiprocessing` for more details and examples of how to run a pipeline step
with multiprocessing enabled.