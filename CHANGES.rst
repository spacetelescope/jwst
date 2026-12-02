4.0.0 (2026-12-02)
==================

Breaking Changes
----------------

- Streamlined stage3 spectral processing inputs for WFSS mode
  by enabling the Spec3Pipeline to take 1-D extracted spectra (x1d)
  instead of cal files. As a result, any JSON association files that
  still attempt to feed cal into Spec3Pipeline for WFSS mode would
  now fail. Please update your association files to use x1d instead. (`#10600
  <https://github.com/spacetelescope/jwst/issues/10600>`_)
- Removed deprecated ``user_supplied_reffile`` from ``EmiCorrStep``; use
  ``override_emicorr`` instead. (`#10679
  <https://github.com/spacetelescope/jwst/issues/10679>`_)
- Removed deprecated ``save_bsub`` from ``calwebb_image2`` and
  ``calwebb_spec2``; use the background step's ``save_results`` parameter
  instead. (`#10680 <https://github.com/spacetelescope/jwst/issues/10680>`_)
- Removed deprecated code from Association loader, which include removing
  deprecated YAML format support for reading and writing association files (use
  JSON format), removing deprecated supported for loading JSON format from
  files without "json" suffix, and ending support for additional trailing
  commas in JSON association files because they are invalid according to the
  JSON specification (please manually fix the violations).

  Removed deprecated ``--no-merge`` option in ``asn_generate`` command-line
  interface.

  Removed internal ``Association.ioregistry`` class attribute without
  deprecation. (`#10684
  <https://github.com/spacetelescope/jwst/issues/10684>`_)
- Removed ``skip_dqflagging`` option from the ``cube_build`` step. The DQ plane
  of the IFUCube model is always updated. (`#10712
  <https://github.com/spacetelescope/jwst/issues/10712>`_)
- Deprecate the save_contam_images parameter to wfss_contam step (`#10761
  <https://github.com/spacetelescope/jwst/issues/10761>`_)


Data Models
-----------

- ``ModelContainer`` now accepts ``Association`` object directly in its
  constructor; previously it would throw an exception. (`#10716
  <https://github.com/spacetelescope/jwst/issues/10716>`_)


Associations
------------

- Removed deprecated code from Association loader, which include removing
  deprecated YAML format support for reading and writing association files (use
  JSON format), removing deprecated supported for loading JSON format from
  files without "json" suffix, and ending support for additional trailing
  commas in JSON association files because they are invalid according to the
  JSON specification (please manually fix the violations or use a JSON linter).

  Removed deprecated ``--no-merge`` option in ``asn_generate`` command-line
  interface.

  Removed internal ``Association.ioregistry`` class attribute without
  deprecation.

  Deprecated unused ``fmt`` keyword in ``load_asn()`` function, and
  ``Association.load()``, ``Association.dump()``, and
  ``AssociationRegistry.load()`` methods.

  Deprecated unused ``**kwargs`` in ``Association.load()`` and
  ``Association.dump()``.

  Deprecated ``--format`` option in ``asn_from_list`` and ``asn_generate``
  command-line interfaces. (`#10684
  <https://github.com/spacetelescope/jwst/issues/10684>`_)
- ``LoadAsAssociation.load()`` can now accept a dictionary; it is assumed to be
  standard compliant already to be ingested into Association data. (`#10779
  <https://github.com/spacetelescope/jwst/issues/10779>`_)
- ``Association.validate()`` and ``DMSBaseMixin.validate()`` now takes a new
  ``error_on_fail`` keyword to return ``False`` instead of raising exception
  (the default behavior) on validation failure. (`#10780
  <https://github.com/spacetelescope/jwst/issues/10780>`_)
- Move association types from outdated names to the pipelines used to process
  these data (e.g. ``tso-spec2`` and ``tso-image2`` to ``spec2`` and
  ``image2``). (`#10905
  <https://github.com/spacetelescope/jwst/issues/10905>`_)
- For NIRISS SOSS observations utilizing stripe subarrys, exclude
  single-integration exposures from level 3 association membership. (`#10994
  <https://github.com/spacetelescope/jwst/issues/10994>`_)
- Adding new constraint to level 2b and level 3 images for engineering imaging
  templated data. (`#11024
  <https://github.com/spacetelescope/jwst/issues/11024>`_)


``set_telescope_pointing``
--------------------------

- For clarity, remove all references to an unused "useafter" date. (`#10669
  <https://github.com/spacetelescope/jwst/issues/10669>`_)


Pipeline
--------

- Streamlined stage3 spectral processing inputs for WFSS mode
  by enabling the Spec3Pipeline to take 1-D extracted spectra (x1d)
  instead of cal files, bypassing identical calls to pixel_replace
  and extract_1d steps between the spec2 and spec3 pipelines for
  those data. As a result, the runtime could be improved by
  at least 2x (just a rough estimate as runtime is very machine-dependent).
  (`#10600 <https://github.com/spacetelescope/jwst/issues/10600>`_)
- Explicitly avoid the ``resample_spec`` step for MIRI-LRS_SLITLESS data in the
  spec3 pipeline, to match handling in the spec2 pipeline. (`#10670
  <https://github.com/spacetelescope/jwst/issues/10670>`_)
- Removed deprecated ``save_bsub`` from ``calwebb_image2`` and
  ``calwebb_spec2``; use the background step's ``save_results`` parameter
  instead. (`#10680 <https://github.com/spacetelescope/jwst/issues/10680>`_)
- Stage 2 and 3 ``calwebb`` pipelines now can take Association objects as
  inputs. Previously, an Association must be passed in as JSON file. (`#10716
  <https://github.com/spacetelescope/jwst/issues/10716>`_)
- Move photom step to take place after extract1d step in the spec2 pipeline for
  all WFSS modes. Output cal files will now be in count rate units. (`#10718
  <https://github.com/spacetelescope/jwst/issues/10718>`_)
- Combined x1d output from calwebb_spec3 for WFSS is now saved to output_dir,
  if specified, along with combined c1d output. Previously, it was saved to
  working directory regardless. (`#10743
  <https://github.com/spacetelescope/jwst/issues/10743>`_)
- Remove deprecated ``collect_pipeline_cfg`` script. For the command line
  interface, use pipeline aliases or ASDF parameter files instead. (`#10809
  <https://github.com/spacetelescope/jwst/issues/10809>`_)
- Set ``save_results`` to True by default for all stage 3 pipelines. (`#10894
  <https://github.com/spacetelescope/jwst/issues/10894>`_)
- Remove already-skipped straylight, fringe, pathloss, and barshadow from WFSS
  and TSGRISM spec2 processing flow, as these steps are not implemented for
  those modes and couldn't be meaningfully turned on anyway (`#10918
  <https://github.com/spacetelescope/jwst/issues/10918>`_)
- Fix prefetch behavior for tso3, allowing it to prefetch the reference files
  needed by its steps at the start of the pipeline. (`#10973
  <https://github.com/spacetelescope/jwst/issues/10973>`_)
- Populate S_REGION keyword in DHS mode cal and x1d files, as well as in
  non-DHS TSGRISM x1d files (`#11077
  <https://github.com/spacetelescope/jwst/issues/11077>`_)


adaptive_trace_model (spec2, spec3)
-----------------------------------

- Make sure intermediate files have unique output names in ``spec3``
  processing.
  Stop writing empty DQ extensions for intermediate files. (`#10638
  <https://github.com/spacetelescope/jwst/issues/10638>`_)


assign_wcs (image2, spec2)
--------------------------

- For WFSS data, use the tweak_table attribute of the direct image mosaic to
  update the grism exposure WCS. Find the WCS tweak generated and applied to
  the direct image counterpart, and apply it to the grism image to maintain
  relative alignment between the two frames. (`#10593
  <https://github.com/spacetelescope/jwst/issues/10593>`_)
- Remove a hard-coded check for NRS2 grating combinations that are not
  currently calibrated.
  Instead, check for valid bounding box intervals and raise a
  NoDataOnDetectorError if invalid. (`#10747
  <https://github.com/spacetelescope/jwst/issues/10747>`_)
- For NIRCam TSGRISM, correct SIAF reference position for 1-indexing and
  incorporate x and y offsets from TA to science into reference position.
  These changes improve accuracy in wavelength calibration and recorded source
  position, as well as addressing round trip errors in the WCS transforms.
  (`#10783 <https://github.com/spacetelescope/jwst/issues/10783>`_)
- For NIRCam DHS, incorporate x and y offsets from TA to science into reference
  position,
  update spectral trace calculations to match assumptions in the current
  ``specwcs`` reference files,
  and fix a couple bugs causing incorrect linkages between stripes and WCS
  transforms. (`#10831 <https://github.com/spacetelescope/jwst/issues/10831>`_)
- Fix an issue with WCS bounding box assignment for MIRI LRS SLITLESSPRISM_IP
  and SLITLESSPRISM_IPS subarray data. (`#10923
  <https://github.com/spacetelescope/jwst/issues/10923>`_)
- Gracefully handle NaN values coming out of WFSS backward transforms in some
  edge cases (`#10947 <https://github.com/spacetelescope/jwst/issues/10947>`_)
- Change wrap_ra function so that it wraps the astropy.coordinates.angle method
  wrap_at() (`#10998 <https://github.com/spacetelescope/jwst/issues/10998>`_)


background (image2, spec2)
--------------------------

- Fix a bug where order 0 flux was not masked when determining background for
  NIRISS WFSS data. (`#11061
  <https://github.com/spacetelescope/jwst/issues/11061>`_)


charge_migration (detector1 NIR)
--------------------------------

- Add an experimental correction for the brighter-fatter effect (BFE) alongside
  the existing charge migration flagging algorithm. (`#10982
  <https://github.com/spacetelescope/jwst/issues/10982>`_)


clean_flicker_noise (detector1)
-------------------------------

- Catch an edge case in the ``median_image`` algorithm where a normalized flux
  cannot be computed for each integration. This case could be triggered by
  repeated integration times in the input data, causing a crash in the step
  instead of a graceful exit. (`#10775
  <https://github.com/spacetelescope/jwst/issues/10775>`_)
- Fix a bug in the nsclean algorithm for clean_flicker_noise in which centroids
  were not being properly computed. (`#11055
  <https://github.com/spacetelescope/jwst/issues/11055>`_)
- Fix a bug in the calwebb_detector1 implementation of clean_flicker_noise,
  masking saturated pixels that should not be used in determining the 1/f
  signal. (`#11086 <https://github.com/spacetelescope/jwst/issues/11086>`_)


combine_1d (spec3)
------------------

- Add CONTAM_FLUX and CONTAM_SURF_BRIGHT columns to c1d products if the
  wfss_contam step was run (`#10841
  <https://github.com/spacetelescope/jwst/issues/10841>`_)
- Fix a crash related to setting a SKIPPED status for input model containers
  with no valid spectral data. (`#10896
  <https://github.com/spacetelescope/jwst/issues/10896>`_)
- TSO handling within Combine1dStep has been simplified to avoid unnecessary
  translation layers. (`#10898
  <https://github.com/spacetelescope/jwst/issues/10898>`_)
- WFSS handling within Combine1dStep has been simplified to avoid unnecessary
  translation layers. (`#10938
  <https://github.com/spacetelescope/jwst/issues/10938>`_)
- Handle new CONTAMCORR_FLUX and CONTAMCORR_SURF_BRIGHT columns for WFSS modes
  (`#11003 <https://github.com/spacetelescope/jwst/issues/11003>`_)


cube_build (spec2 IFU, spec3)
-----------------------------

- Pass saturated flags to ``cube_build`` C code and remove support for flagging
  holes in cube coverage. (`#10712
  <https://github.com/spacetelescope/jwst/issues/10712>`_)
- Add an experimental option to weight by readnoise for building cubes with the
  3D drizzle method. (`#10884
  <https://github.com/spacetelescope/jwst/issues/10884>`_)
- Fix ``CubeBuildStep.check_offset_file`` to catch any
  ``asdf.exceptions.ValidationError`` produced by invalid offset files and
  convert them to an expected ``ValueError``. (`#10915
  <https://github.com/spacetelescope/jwst/issues/10915>`_)
- Refactor general spectral cube build tools into a library module. Added a
  test in the cube build library to
  raise a ValueError when cube with an unreasonable number of elements is
  trying to be created (i.e. > 1.0e8 voxels). (`#10940
  <https://github.com/spacetelescope/jwst/issues/10940>`_)
- Fix a bug where values were cast from double-precision to single and then
  back, improving numerical accuracy. (`#11019
  <https://github.com/spacetelescope/jwst/issues/11019>`_)
- Changed cube_build to warn instead of error when cube size exceeds the limit.
  (`#11033 <https://github.com/spacetelescope/jwst/issues/11033>`_)


dark_current (detector1 NIR)
----------------------------

- Copy dark_current code from stcal into jwst. (`#11080
  <https://github.com/spacetelescope/jwst/issues/11080>`_)


emicorr (detector1 MIR)
-----------------------

- Removed deprecated ``user_supplied_reffile`` from ``EmiCorrStep``; use
  ``override_emicorr`` instead. (`#10679
  <https://github.com/spacetelescope/jwst/issues/10679>`_)


exp_to_source (spec3)
---------------------

- Remove an unused and unmaintained command-line interface to the
  ``exp_to_source`` functions. (`#10652
  <https://github.com/spacetelescope/jwst/issues/10652>`_)


extract_1d (spec2, spec3)
-------------------------

- Fix a bug where error columns (FLUX_ERROR, FLUX_VAR_RNOISE, etc) were
  zero-filled where their corresponding FLUX column was NaN-filled for WFSS x1d
  outputs (`#10718 <https://github.com/spacetelescope/jwst/issues/10718>`_)
- Migrate sparse matrix handling in the ATOCA algorithm from the now-deprecated
  spmatrix to sparray (`#10750
  <https://github.com/spacetelescope/jwst/issues/10750>`_)
- Add CONTAM_FLUX and CONTAM_SURF_BRIGHT columns to x1d products if the
  wfss_contam step was run (`#10841
  <https://github.com/spacetelescope/jwst/issues/10841>`_)
- Fix a crash for filename input for WFSS modes, when the step is called
  standalone. (`#10891 <https://github.com/spacetelescope/jwst/issues/10891>`_)
- Vectorize aperture correction application across spectral data tables,
  addressing a runtime bottleneck in extract1d mostly relevant to WFSS modes.
  For one NIRISS WFSS dataset tested with wfss_nbright=1000, step runtime went
  from 197s to 73s. (`#10955
  <https://github.com/spacetelescope/jwst/issues/10955>`_)
- Apply aperture correction to contam columns in extract1d for WFSS data,
  fixing a bug where adding the contam-corrected data to the contamination
  estimate did not equal the contam-uncorrected data. (`#10975
  <https://github.com/spacetelescope/jwst/issues/10975>`_)
- For WFSS modes, handle the optional contamcorr_data extension generated by
  the wfss_contam step, which is extracted into new columns CONTAMCORR_FLUX and
  CONTAMCORR_SURF_BRIGHT in an identical way as the input data is extracted
  into the FLUX column. (`#11003
  <https://github.com/spacetelescope/jwst/issues/11003>`_)
- Allow SOSS extraction to handle wavelength-dependent PSF tilt (`#11047
  <https://github.com/spacetelescope/jwst/issues/11047>`_)
- For SOSS data, if measured pwcpos is outside bounds, set it to nearest valid
  position with warning instead of raising an error. (`#11051
  <https://github.com/spacetelescope/jwst/issues/11051>`_)


extract_2d (spec2 MOS)
----------------------

- For WFSS extraction, bypass unnecessary model validation and vectorize WCS
  calls; improves step runtime by a factor of ~4 (`#10765
  <https://github.com/spacetelescope/jwst/issues/10765>`_)
- For WFSS modes, make the internal representation of slit WCS objects more
  efficient. This improves file I/O performance of cal files and other
  MultiSlitModel-type files, especially if wfss_nbright is set to a large
  value. (`#10781 <https://github.com/spacetelescope/jwst/issues/10781>`_)
- For NIRCam TSGRISM cutouts with ``tsgrism_extract_height`` less than the
  default of 64 pixels, center the cutout on the assumed source position in row
  34.
  Also, add ``source_ra`` and ``source_dec`` to the slit metadata for TSGRISM.
  (`#10783 <https://github.com/spacetelescope/jwst/issues/10783>`_)


flatfield (image2, spec2)
-------------------------

- For FGS guider data, fix a missing scale factor in the error propagation.
  Also, set science and error values to NaN where the DQ flag is DO_NOT_USE.
  (`#10647 <https://github.com/spacetelescope/jwst/issues/10647>`_)


guider_cds (FGS)
----------------

- Propagate int_times table from GuiderRawModel into GuiderCalModel (`#11071
  <https://github.com/spacetelescope/jwst/issues/11071>`_)


imprint (spec2 IFU, spec2 MOS)
------------------------------

- Update the class alias for ImprintStep to "imprint_subtract", to match the
  name of the step in the spec2 pipeline. (`#10676
  <https://github.com/spacetelescope/jwst/issues/10676>`_)


jump (detector1)
----------------

- Allow snowball flagging in the first group and the NIRCam zeroframe if
  present. (`#10838 <https://github.com/spacetelescope/jwst/issues/10838>`_)


outlier_detection (image3, tso3, spec3, coron3)
-----------------------------------------------

- Fix a KeyError crash encountered with the combination of input parameters
  ``resample_data = False`` and ``weight_type = exptime``. (`#10650
  <https://github.com/spacetelescope/jwst/issues/10650>`_)
- For imaging data, threshold outliers with a median error across exposures
  instead of input error from the exposure itself. (`#10753
  <https://github.com/spacetelescope/jwst/issues/10753>`_)


pathloss (spec2 IFU, spec2 MOS)
-------------------------------

- Added functionality for propagating cross-slit offsets to the source position
  used for pathloss correction. (`#10617
  <https://github.com/spacetelescope/jwst/issues/10617>`_)


pfpc (spec3)
------------

- Add a new ``pfpc`` step to the spec3 pipeline to apply a point fixed pattern
  correction (PFPC) to point source spectra.  Initial support includes MIRI MRS
  only. (`#10893 <https://github.com/spacetelescope/jwst/issues/10893>`_)


photom (image2, spec2)
----------------------

- DHS mode data are now handled identically to WFSS modes when the step is
  forced to run (it's skipped by default for DHS) (`#10718
  <https://github.com/spacetelescope/jwst/issues/10718>`_)
- For WFSS modes, the step now expects 1-d extracted spectra (datamodel type
  WFSSMultiSpecModel) as input (`#10718
  <https://github.com/spacetelescope/jwst/issues/10718>`_)
- Handle new CONTAMCORR_FLUX and CONTAMCORR_SURF_BRIGHT columns for WFSS modes.
  (`#11003 <https://github.com/spacetelescope/jwst/issues/11003>`_)


ramp_fitting (detector1)
------------------------

- Add a parameter to the ``ramp_fit`` step to allow additional jump detection
  in the likelihood algorithm to be skipped. (`#10990
  <https://github.com/spacetelescope/jwst/issues/10990>`_)


resample (image2, image3, coron3)
---------------------------------

- Store mosaic members' WCS tweakreg solutions in the output ImageModel
  tweak_table. (`#10593
  <https://github.com/spacetelescope/jwst/issues/10593>`_)
- Flip MIRI-LRS_SLITLESS images along the wavelength axis, so that the
  resampled image matches the orientation in the input image. (`#10670
  <https://github.com/spacetelescope/jwst/issues/10670>`_)
- Add a simple spatial-spectral FITS WCS for resampled spectral images. The
  spatial dimension encodes relative offsets from the planned source position
  in arcsec. (`#10740 <https://github.com/spacetelescope/jwst/issues/10740>`_)
- If DQ flags are propagated, set DQ to DO_NOT_USE for output pixels with NaN
  values. Also, do not propagate a variance array to the output if it was not
  present in the input. (`#10931
  <https://github.com/spacetelescope/jwst/issues/10931>`_)


source_catalog (image3)
-----------------------

- Always return orientation and sky_orientation values in the range (-90, 90]
  deg. (`#10710 <https://github.com/spacetelescope/jwst/issues/10710>`_)


straylight (spec2 IFU)
----------------------

- Run the pixel_replace algorithm internally to the straylight code to minimize
  impact of missing pixels on estimated straylight signal. (`#11035
  <https://github.com/spacetelescope/jwst/issues/11035>`_)


tso_photometry (tso3)
---------------------

- Use an integration start value of 1 if the keyword is not populated. (`#10689
  <https://github.com/spacetelescope/jwst/issues/10689>`_)


tweakreg (image3)
-----------------

- Group WCS tweaks by visit ID by default, so that relative alignment occurs
  only between visits, not between exposures. (`#11004
  <https://github.com/spacetelescope/jwst/issues/11004>`_)


wfss_contam (spec2 WFSS)
------------------------

- Allow passing in multi-wavelength information with the direct image, such
  that the simulated dispersed sources can have spectral shape. (`#10463
  <https://github.com/spacetelescope/jwst/issues/10463>`_)
- Pre-determine if source bounding boxes will fall on dispersed frame detector
  to avoid wasted computations. For one NIRCam dataset tested, this reduced the
  number of pixels dispersed (and correspondingly the runtime) by nearly a
  factor of 2 (`#10714 <https://github.com/spacetelescope/jwst/issues/10714>`_)
- Replace a single usage of the now-deprecated ``scipy.sparse.coo_matrix`` with
  numpy-only operations. This also avoids an unnecessary re-cast between types.
  (`#10746 <https://github.com/spacetelescope/jwst/issues/10746>`_)
- The save_contam_images parameter is now deprecated and has no effect.
  Intermediate files with extension _simul_slits and _contam are no longer
  generated. Instead, the same information is added to the default output
  MultiSlitModel as model.slits[i].simul and model.slits[i].contam, with
  associated FITS extensions SIMUL and CONTAM, respectively. (`#10761
  <https://github.com/spacetelescope/jwst/issues/10761>`_)
- Remove identical repeated calls to the sky-to-direct WCS transform in the
  disperse code. For one NIRCam dataset tested, runtime was reduced by 25
  percent (`#10826 <https://github.com/spacetelescope/jwst/issues/10826>`_)
- Add the option to use interpolation of exact direct-to-grism transform
  solutions to speed up forward modeling. Two new step-level parameters,
  pdt_spacing and pdt_wl_oversample, allow turning on/off the interpolation and
  tuning its accuracy-vs-speed tradeoff. This optimization is turned off by
  default. (`#10833 <https://github.com/spacetelescope/jwst/issues/10833>`_)
- Avoid schema overhead from repeated SlitModel init when constructing
  simulation cutouts. For one crowded NIRISS field with ~9000 cutouts, this
  reduced step runtime by about 60 seconds (`#10835
  <https://github.com/spacetelescope/jwst/issues/10835>`_)
- Apply various small runtime improvements related to collecting results of the
  dispersion calculation into source cutouts. Runtime on a single core was
  reduced by roughly 25 percent for both the NIRCam and NIRISS case tested.
  (`#10837 <https://github.com/spacetelescope/jwst/issues/10837>`_)
- Fix rare IndexError in dispersion calculation due to improper detector bounds
  check. (`#10906 <https://github.com/spacetelescope/jwst/issues/10906>`_)
- Enable MIRI WFSS exposures to pass through wfss_contam step (`#10918
  <https://github.com/spacetelescope/jwst/issues/10918>`_)
- Change the default of save_simulated_image from False to True (`#10921
  <https://github.com/spacetelescope/jwst/issues/10921>`_)
- Output contamination-corrected observed data now resides in a new attribute
  contamcorr_data (FITS extension CONTAMCORR_SCI) instead of directly modifying
  the input data. (`#11003
  <https://github.com/spacetelescope/jwst/issues/11003>`_)


Other Changes
-------------

- Deprecate the ``HlspStep``, which was originally intended for coronagraphy
  support, but is currently unused and unmaintained. (`#10648
  <https://github.com/spacetelescope/jwst/issues/10648>`_)
- Drop support for Python 3.11; bump minimum supported versions of scipy to
  1.18.0 and pyyaml to 6.0.1. (`#10734
  <https://github.com/spacetelescope/jwst/issues/10734>`_)
- fix hardcoded references to ``jwst-pipeline-results/`` in regression test
  code to point to ``jwst-pipeline-results/regression-tests/runs/`` (`#10830
  <https://github.com/spacetelescope/jwst/issues/10830>`_)
- Create a utility to check for point source targets
  (``jwst.lib.exposure_types.is_point_source``) and use it to standardize such
  checks in several pipeline steps. (`#10883
  <https://github.com/spacetelescope/jwst/issues/10883>`_)
- Removed support for unused NRC_FLAT exposure type. (`#10909
  <https://github.com/spacetelescope/jwst/issues/10909>`_)
- Remove dashes and underscores from subarray for stage3 output file names.
  (`#11025 <https://github.com/spacetelescope/jwst/issues/11025>`_)
- Migrate internal direct EngDB queries from MAST db to DAAPI endpoint.
  (`#11074 <https://github.com/spacetelescope/jwst/issues/11074>`_)
- Transition to new user-facing subarray names for NIRCam DHS data products.
  (`#11076 <https://github.com/spacetelescope/jwst/issues/11076>`_)


3.0.0 (2026-06-23)
==================

Breaking Changes
----------------

- Remove the "use_correction_pars" step parameter and the ``correction_pars``
  attribute from the
  ``barshadow``, ``flat_field``, ``master_background_mos``, ``pathloss``, and
  ``photom`` steps.
  These were intended for internal support for the ``master_background_mos``
  step in the ``calwebb_spec2``
  pipeline but are no longer needed. (`#10432
  <https://github.com/spacetelescope/jwst/issues/10432>`_)
- Removed the ``pipeline`` and ``single``  step parameters from the
  ``cube_build`` step. The ``single`` parameter was used in legacy code and is
  no longer used by the pipeline. The ``pipeline`` parameter was for internal
  use and no longer needed. (`#10433
  <https://github.com/spacetelescope/jwst/issues/10433>`_)


``stpipe``
----------

- Add an option (``open_as_ramp``) to ``Step.prepare_output`` to open the input
  as a ramp-type model appropriate to the data. (`#10446
  <https://github.com/spacetelescope/jwst/issues/10446>`_)
- Allow the ``cal_step`` status keyword to be set to FAILED (instead of
  SKIPPED) for steps that were attempted but did not succeed. (`#10497
  <https://github.com/spacetelescope/jwst/issues/10497>`_)
- Add "CRDS" to the loggers configured by stpipe. (`#10523
  <https://github.com/spacetelescope/jwst/issues/10523>`_)


Associations
------------

- Exclude DHS subarrays from TSO3 association rule. (`#10567
  <https://github.com/spacetelescope/jwst/issues/10567>`_)
- Enable creation of pure parallel associations for MIRI WFSS (`#10570
  <https://github.com/spacetelescope/jwst/issues/10570>`_)


Pipeline
--------

- Remove ``correction_pars`` handling from all steps in ``calwebb_spec2`` to
  avoid storing correction arrays longer than they are needed. (`#10432
  <https://github.com/spacetelescope/jwst/issues/10432>`_)
- Add S_REGION to output MultiSlitModel products in spec2pipeline for WFSS
  modes (`#10464 <https://github.com/spacetelescope/jwst/issues/10464>`_)
- Add the ``adaptive_trace_model`` step to ``calwebb_tso3`` and ensure
  intermediate file names include the ASN ID. (`#10596
  <https://github.com/spacetelescope/jwst/issues/10596>`_)
- For TSO spectroscopy, blend metadata from all input exposures for the output
  ``x1dints`` product instead of taking all metadata from the first exposure.
  (`#10616 <https://github.com/spacetelescope/jwst/issues/10616>`_)


adaptive_trace_model (spec2, spec3)
-----------------------------------

- Add support for NIRSpec MOS, FS, and BOTS modes and MIRI LRS slit and
  slitless modes. (`#10264
  <https://github.com/spacetelescope/jwst/issues/10264>`_)
- Add multiprocessing support to adaptive trace model step. Processing time
  reduced by a factor of 7 for one NIRSpec IFU test case, fitting all 30 slices
  with 10 cores. (`#10391
  <https://github.com/spacetelescope/jwst/issues/10391>`_)
- For oversampled data, interpolate variance arrays as errors for correct
  weighting then square them afterward, instead of directly interpolating the
  variances. (`#10590 <https://github.com/spacetelescope/jwst/issues/10590>`_)


ami_analyze / ami_normalize / ami_average (ami3)
------------------------------------------------

- Add U4COORD and V4COORD to the oifits q4 table (`#10434
  <https://github.com/spacetelescope/jwst/issues/10434>`_)


assign_wcs (image2, spec2)
--------------------------

- Add chromaticity correction for NIRSpec IFU data by adding support for new
  chromcorr reference file type (`#10556
  <https://github.com/spacetelescope/jwst/issues/10556>`_)
- Unset the S_REGION if the output WCS is not celestial (e.g., NIRSpec lamp
  exposures). (`#10586 <https://github.com/spacetelescope/jwst/issues/10586>`_)


background (image2, spec2)
--------------------------

- Fix a bug that included reference pixel values in the SOSS background
  threshold mask generation. (`#10490
  <https://github.com/spacetelescope/jwst/issues/10490>`_)


clean_flicker_noise (detector1)
-------------------------------

- Catch NIRSpec-specific WCS errors and exit the step gracefully. Set the
  cal_step status to FAILED in this case and others for which processing was
  attempted but did not complete. (`#10501
  <https://github.com/spacetelescope/jwst/issues/10501>`_)


cube_build (spec2 IFU, spec3)
-----------------------------

- Clean up cube build interface, removing the parameters ``pipeline`` and
  ``single``, which were intended for internal use only. We added
  a ``linear_wave`` parameter, which defines if the output cube has a linear
  wavelength sampling. The parameter has a default
  value of True. (`#10433
  <https://github.com/spacetelescope/jwst/issues/10433>`_)
- Wrap average RA values to the 0-360 degree range, to fix negative CRVAL1
  values in output cubes. (`#10457
  <https://github.com/spacetelescope/jwst/issues/10457>`_)
- Fix memory leak by adding missing reference decrements for x_det and y_det.
  (`#10474 <https://github.com/spacetelescope/jwst/issues/10474>`_)


dq_init (detector1)
-------------------

- Update handling for superstripe exposures to work with a new specialized ramp
  datamodel (``SuperstripeRampModel``). (`#10446
  <https://github.com/spacetelescope/jwst/issues/10446>`_)


exp_to_source (spec3)
---------------------

- Check for an empty string in the slit ``source_name`` attribute, to fix an
  edge case bug in reducing fixed slit regions from NRS_MSASPEC exposures.
  (`#10588 <https://github.com/spacetelescope/jwst/issues/10588>`_)


extract_1d (spec2, spec3)
-------------------------

- For superstripe exposures, propagate the ``int_times_stripe`` table to
  extracted spectra if present. (`#10491
  <https://github.com/spacetelescope/jwst/issues/10491>`_)
- Update optimal extraction handling for spectral PSF reference files, to match
  a new schema that allows multiple apertures in the same reference file.
  (`#10516 <https://github.com/spacetelescope/jwst/issues/10516>`_)
- Metadata improvements for FITS output for SOSS spectra: stop creating an
  empty SCI FITS extension containing only header values and stop adding an
  unnecessary INT_NUM value to EXTRACT1D extensions. (`#10616
  <https://github.com/spacetelescope/jwst/issues/10616>`_)


extract_2d (spec2 MOS)
----------------------

- Fix a bug that caused missing BUNIT header keywords for WFSS MultiSlitModels
  (`#10509 <https://github.com/spacetelescope/jwst/issues/10509>`_)


linearity (detector1)
---------------------

- Allow inverse linearity coefficients to be provided to the correction
  algorithm, if they are present in the reference file. (`#10582
  <https://github.com/spacetelescope/jwst/issues/10582>`_)


outlier_detection (image3, tso3, spec3, coron3)
-----------------------------------------------

- Reduce memory usage and improve runtime for rolling median used for tso data.
  For a MIRI dataset including 2 files each with 40 integrations the memory
  usage was reduced by a factor of 7 and runtime improved by a factor of 3.
  (`#10452 <https://github.com/spacetelescope/jwst/issues/10452>`_)


pathloss (spec2 IFU, spec2 MOS)
-------------------------------

- Set the step status to "SKIPPED" for multi-slit data if no slits were
  corrected. (`#10421 <https://github.com/spacetelescope/jwst/issues/10421>`_)


persistence (detector1 NIR)
---------------------------

- Refactor the persistence step to implement a flagging window based on prior
  saturation. (`#10091 <https://github.com/spacetelescope/jwst/issues/10091>`_)
- Improve support for batch processing by separating detector-level information
  and reusing the persistence array file. (`#10629
  <https://github.com/spacetelescope/jwst/issues/10629>`_)


picture_frame (detector1)
-------------------------

- If MSA metadata files are missing and mask_science_regions is True, set the
  step to FAILED status and return instead of raising an exception. (`#10635
  <https://github.com/spacetelescope/jwst/issues/10635>`_)


pixel_replace (spec2 MOS)
-------------------------

- Add a new algorithm option ("trace_model") to replace pixels from a spectral
  trace model, running the ``adaptive_trace_model`` step first if necessary,
  and replacing any remaining bad pixels with the ``mingrad`` algorithm if
  needed.
  Fix a bug in the "fit_profile" algorithm for IFU data that caused profiles to
  be fit to data across the whole image rather than just the current slice.
  (`#10590 <https://github.com/spacetelescope/jwst/issues/10590>`_)


ramp_fitting (detector1)
------------------------

- For exposures with uneven readout sampling, set the fitting algorithm to
  LIKELY. This applies to some multistripe modes with repeated in-frame
  samples. (`#10534 <https://github.com/spacetelescope/jwst/issues/10534>`_)
- Updating tests for new ramp fit slope computation in STCAL. (`#10598
  <https://github.com/spacetelescope/jwst/issues/10598>`_)


refpix (detector1)
------------------

- Added the capability to specify siglimit for the sigma clipping algorithm
  (`#10487 <https://github.com/spacetelescope/jwst/issues/10487>`_)
- Propagate a zeroframe array if present for superstripe modes. (`#10494
  <https://github.com/spacetelescope/jwst/issues/10494>`_)


resample (image2, image3, coron3)
---------------------------------

- Corrected the "level" and "subtracted" keys in the output resampled model to
  show correct values for the resampled image. (`#10525
  <https://github.com/spacetelescope/jwst/issues/10525>`_)
- Fix a bug where combine_input_sregions would crash if any input image
  contained a multi-polygon S_REGION (`#10532
  <https://github.com/spacetelescope/jwst/issues/10532>`_)


resample_spec (spec2 MOS, spec3)
--------------------------------

- Make sure no S_REGION is defined for resampled data that is not sky-like
  (e.g., NIRSpec lamp exposures). (`#10586
  <https://github.com/spacetelescope/jwst/issues/10586>`_)


source_catalog (image3)
-----------------------

- Change the default segmentation behavior to be deblend=True (`#10612
  <https://github.com/spacetelescope/jwst/issues/10612>`_)


superbias (detector1 NIR)
-------------------------

- Fix array indexing for zeroframe arrays with superstripe modes. (`#10494
  <https://github.com/spacetelescope/jwst/issues/10494>`_)


wfss_contam (spec2 WFSS)
------------------------

- Add optional polynomial fitting of simulated source SEDs (`#10458
  <https://github.com/spacetelescope/jwst/issues/10458>`_)
- Fix off-by-one bug in extraction region of simulated slits as compared with
  observed slits (`#10484
  <https://github.com/spacetelescope/jwst/issues/10484>`_)
- Update slit metadata in the contam and simul_slits intermediate products
  (`#10509 <https://github.com/spacetelescope/jwst/issues/10509>`_)
- Fix a bug where bad wavelength sampling was causing Order 0 simulations to
  return all zeros for some filters (`#10576
  <https://github.com/spacetelescope/jwst/issues/10576>`_)
- Process sources brightest first, and update contam estimate after every
  source, when polynomial fitting is requested (`#10584
  <https://github.com/spacetelescope/jwst/issues/10584>`_)
- Subtract the flat-spectrum simulated contam estimate before the first
  iteration of polynomial fitting (when requested), making successful fits more
  likely in that first iteration (`#10584
  <https://github.com/spacetelescope/jwst/issues/10584>`_)
- Remove empty ERR extensions from _contam and _simul_slits files (`#10611
  <https://github.com/spacetelescope/jwst/issues/10611>`_)


white_light
-----------

- Add units to the flux columns in the white light table output. (`#10616
  <https://github.com/spacetelescope/jwst/issues/10616>`_)


Other Changes
-------------

- Remove usages of the schema-undefined model.meta.wcsinfo for MultiSlitModel
  types and use wcsinfo from the model's member slits instead (`#10464
  <https://github.com/spacetelescope/jwst/issues/10464>`_)
- Numpy >= 2.0, Astropy >= 6.1.4, and Photutils >= 3.0 are now required.
  (`#10471 <https://github.com/spacetelescope/jwst/issues/10471>`_)
- Consolidate utilities for multistripe handling into
  ``jwst.lib.stripe_utils``. (`#10482
  <https://github.com/spacetelescope/jwst/issues/10482>`_)
- Expand stripe utilities to support pure superstripe modes with no reference
  pixels and stripe modes with repeated in-frame samples. (`#10534
  <https://github.com/spacetelescope/jwst/issues/10534>`_)
- Update stripe utilities to process superstripe data taken in non-TSO mode.
  (`#10569 <https://github.com/spacetelescope/jwst/issues/10569>`_)
- Bumped minimum supported versions for asdf to 5.1, astropy to 7.2, requests
  to 2.32, scipy to 1.15.3, and synphot to 1.6. (`#10620
  <https://github.com/spacetelescope/jwst/issues/10620>`_)


2.0.1 (2026-05-06)
==================

assign_wcs (image2, spec2)
--------------------------

- Fix a bug where attempting to generate transforms for stripes present in the
  specwcs file but not the regions file caused crashes for NIRCam DHS stripe1
  and stripe2 subarray data. (`#10453
  <https://github.com/spacetelescope/jwst/issues/10453>`_)


picture_frame (detector1)
-------------------------

- Fix array broadcasting error for input ramp exposures with more than one
  integration. (`#10470
  <https://github.com/spacetelescope/jwst/issues/10470>`_)


2.0.0 (2026-04-13)
==================

Breaking Changes
----------------

- Make wfss_contam expect the direct image to have a WCS object instead of the
  segmentation map (`#9935
  <https://github.com/spacetelescope/jwst/issues/9935>`_)
- Drop support for datamodels without int_times table (`#10042
  <https://github.com/spacetelescope/jwst/issues/10042>`_)
- Remove deprecated AmiAverageStep (deprecated since 1.18.1) (`#10057
  <https://github.com/spacetelescope/jwst/issues/10057>`_)
- Fix a bug where accessing array-like attributes that did not exist would set
  them to default values.
  For example, creating ``ImageModel((10,10))`` and then accessing
  ``model.err`` no longer sets ``model.err``
  to its default (in this case, a 10x10 array of zeros).
  ``model.get_default()`` must now be used instead.
  Setting the value must be done explicitly, e.g. ``model.err =
  model.get_default("err")``. (`#10267
  <https://github.com/spacetelescope/jwst/issues/10267>`_)
- Fix a bug where accessing metadata attributes that did not exist would set
  them to their
  schema-defined default, if one was defined.
  For example, creating an empty ``SlitModel()`` and then accessing
  ``model.source_id``
  no longer sets ``model.source_id`` to its default of 0. Instead, it remains
  empty
  until specifically set. Use ``model.source_id =
  model.get_default("source_id")``
  to set it to the default value if desired. (`#10344
  <https://github.com/spacetelescope/jwst/issues/10344>`_)


``stpipe``
----------

- Remove ``kwargs`` from the ``JwstStep.run`` signature to match the parent
  method (``Step.run``). (`#9878
  <https://github.com/spacetelescope/jwst/issues/9878>`_)
- Add an option to ``Step.prepare_output`` to open the input with a specific
  datamodel class. (`#9903
  <https://github.com/spacetelescope/jwst/issues/9903>`_)
- Add the ``add_asn_id_to_output_name`` method to ``JwstStep`` to allow an ASN
  ID to be automatically appended to output filenames. (`#10295
  <https://github.com/spacetelescope/jwst/issues/10295>`_)


Associations
------------

- Improved association diff error messages. (`#9914
  <https://github.com/spacetelescope/jwst/issues/9914>`_)
- Add TA verification images to spec2 associations for MIRI LRS fixed-slit and
  slitless data (`#10011
  <https://github.com/spacetelescope/jwst/issues/10011>`_)
- Added ``Asn_Lv2WFSSMIR`` and ``Asn_Lv3WFSSMIR`` rule classes for creating
  MIRI WFSS associations. (`#10094
  <https://github.com/spacetelescope/jwst/issues/10094>`_)
- Associations that used to produce ``asn_type`` of "wfs-image2" now produces
  "image2" instead. (`#10124
  <https://github.com/spacetelescope/jwst/issues/10124>`_)
- Deprecate YAML as a valid format for reading and writing association files
  (`#10294 <https://github.com/spacetelescope/jwst/issues/10294>`_)
- Bypass unnecessary compare_asns calls to improve generator runtime.
  Factor-of-3 runtime improvement is realized for one large NRC_WFSS pool
  tested (`#10384 <https://github.com/spacetelescope/jwst/issues/10384>`_)


``set_telescope_pointing``
--------------------------

- Removed deprecated lib.compute_va_effects and lib.compute_va_effects_vector
  functions; use the functions from stcal.velocity_aberration module instead.
  (`#10106 <https://github.com/spacetelescope/jwst/issues/10106>`_)


Pipeline
--------

- Added support of MIRI WFSS mode to calwebb_spec2 (`#9689
  <https://github.com/spacetelescope/jwst/issues/9689>`_)
- Use ``Step.prepare_output`` in pipeline steps to open input models and make
  copies only when necessary. (`#9903
  <https://github.com/spacetelescope/jwst/issues/9903>`_)
- Use polygon unions to make S_REGION keywords more accurately represent true
  combined footprint for WFSS spec3 products (`#9915
  <https://github.com/spacetelescope/jwst/issues/9915>`_)
- Replaced the spec2 pipeline call to ``nsclean`` with a call to
  ``clean_flicker_noise``. (`#9981
  <https://github.com/spacetelescope/jwst/issues/9981>`_)
- Add new step ``targ_centroid`` to spec2 pipeline for MIRI LRS fixed-slit and
  slitless data, off by default (`#10011
  <https://github.com/spacetelescope/jwst/issues/10011>`_)
- Fixed datamodel ``cal_logs`` not grouping log messages from steps into the
  pipeline category for some products. (`#10292
  <https://github.com/spacetelescope/jwst/issues/10292>`_)
- Added support for NIRISS SOSS superstripe mode to detector1, spec2, and tso3
  pipelines. (`#10317 <https://github.com/spacetelescope/jwst/issues/10317>`_)
- Added support for NIRCam DHS substripe mode to Spec2Pipeline steps. (`#10353
  <https://github.com/spacetelescope/jwst/issues/10353>`_)
- Processing of MIRI WFSS data added to calwebb_spec3 pipeline. (`#10357
  <https://github.com/spacetelescope/jwst/issues/10357>`_)


model_blender
-------------

- Add custom ModelBlender rule for wheelpos tolerance values (`#10412
  <https://github.com/spacetelescope/jwst/issues/10412>`_)


adaptive_trace_model (spec2, spec3)
-----------------------------------

- Add a new ``adaptive_trace_model`` step to the spec2 and spec3 pipelines to
  create a model of the spectral trace.
  Optionally, the trace model can be used to oversample the flux data, prior to
  resampling or cube building, to address undersampling effects.
  Only IFU data is supported in the initial implementation. (`#10066
  <https://github.com/spacetelescope/jwst/issues/10066>`_)
- Fix a couple minor bugs in intermediate products, edge clipping, and spline
  knots for the adaptive_trace_model step. (`#10299
  <https://github.com/spacetelescope/jwst/issues/10299>`_)
- Fix an out-of-bounds issue with the ``adaptive_trace_model`` step when
  scaling the spline model in some regions. (`#10393
  <https://github.com/spacetelescope/jwst/issues/10393>`_)


ami_analyze / ami_normalize / ami_average (ami3)
------------------------------------------------

- Remove deprecated AmiAverageStep (deprecated since 1.18.1) (`#10057
  <https://github.com/spacetelescope/jwst/issues/10057>`_)


assign_mtwcs (image3, spec3)
----------------------------

- Fix indexing bug for associations that have background exposures before
  science exposures (`#10050
  <https://github.com/spacetelescope/jwst/issues/10050>`_)


assign_wcs (image2, spec2)
--------------------------

- Added MIRI WFSS pipeline. (`#9689
  <https://github.com/spacetelescope/jwst/issues/9689>`_)
- Remove legacy support for the old-style NIRSpec WCS. All processed data
  should now have a full slit-based WCS implementation. (`#9879
  <https://github.com/spacetelescope/jwst/issues/9879>`_)
- Replace grating equation transforms from stdatamodels with their gwcs
  counterparts (`#9995 <https://github.com/spacetelescope/jwst/issues/9995>`_)
- Replace functions in ``util`` (``compute_scale``, ``wcs_bbox_from_shape``)
  with equivalent
  functions in ``stcal.alignment.util``. (`#10024
  <https://github.com/spacetelescope/jwst/issues/10024>`_)
- Add a non-empty frame for the "coordinates" transform in the NIRSpec IFU WCS.
  (`#10117 <https://github.com/spacetelescope/jwst/issues/10117>`_)


background (image2, spec2)
--------------------------

- Add a catch for missing bkg reference file in NIRISS SOSS processing.
  (`#10002 <https://github.com/spacetelescope/jwst/issues/10002>`_)
- Refactor to skip unnecessary data copies and remove the ``subtract_images``
  and ``asn_intake`` modules. (`#10131
  <https://github.com/spacetelescope/jwst/issues/10131>`_)
- Add wfss_mask parameter to allow user-supplied background mask for wfss data
  (`#10144 <https://github.com/spacetelescope/jwst/issues/10144>`_)
- Added MIRI WFSS background subtraction of a reference file. (`#10280
  <https://github.com/spacetelescope/jwst/issues/10280>`_)
- Bug fix for non-finite values causing the SOSS background subtraction to skip
  (`#10444 <https://github.com/spacetelescope/jwst/issues/10444>`_)


clean_flicker_noise (detector1)
-------------------------------

- Simplify WCS access for NIRSpec FS and MOS data processed with the
  ``mask_science_regions`` option. (`#9879
  <https://github.com/spacetelescope/jwst/issues/9879>`_)
- Add an option to correct 1/f noise in TSO data with reference to a median
  image (``background_method=median_image``).
  Add support for masking expected spectral traces for NIRISS SOSS data when
  ``mask_science_regions=True``. (`#10281
  <https://github.com/spacetelescope/jwst/issues/10281>`_)
- Interpret string values of "none" or "None" as Python None, for the user_mask
  parameter. (`#10389 <https://github.com/spacetelescope/jwst/issues/10389>`_)


combine_1d (spec3)
------------------

- Add a failsafe that skips processing an input spectrum if its wavelength
  array is not monotonic (`#10352
  <https://github.com/spacetelescope/jwst/issues/10352>`_)


cube_build (spec2 IFU, spec3)
-----------------------------

- Always create a wavetab extension and added ``linear_wave`` as option.
  (`#10345 <https://github.com/spacetelescope/jwst/issues/10345>`_)


dq_init (detector1)
-------------------

- New spec, ``--user_supplied_dqfile``, for user to pass in their own DQ array.
  See step documentation for more details. (`#10100
  <https://github.com/spacetelescope/jwst/issues/10100>`_)


emicorr (detector1 MIR)
-----------------------

- Deprecate the 'user_supplied_reffile' step parameter. The auto-generated
  parameter 'override_emicorr' should be used instead. (`#10222
  <https://github.com/spacetelescope/jwst/issues/10222>`_)


extract_1d (spec2, spec3)
-------------------------

- Refactor SOSS extraction to compute reference wavelength maps and spectral
  traces only once, instead of every integration. (`#9886
  <https://github.com/spacetelescope/jwst/issues/9886>`_)
- For SOSS ATOCA, reuse regularization factor integration-by-integration for
  well-separated blue part of order 2 and order 3, similar to what was already
  done for order 1 & 2 combined extraction.
  Improve runtime of SOSS ATOCA extraction; with default options, factor-of-5
  improvement for first integration and almost factor-of-2 improvement for
  subsequent integrations. (`#9900
  <https://github.com/spacetelescope/jwst/issues/9900>`_)
- Add PA_APER keyword to EXTRACT1D extension headers. (`#9925
  <https://github.com/spacetelescope/jwst/issues/9925>`_)
- Enabling sigma_clipping in the background annulus for IFU source_type POINT.
  (`#9953 <https://github.com/spacetelescope/jwst/issues/9953>`_)
- Allow multiprocessing by integration for SOSS. New step-level parameter
  soss_maximum_cores turns multiprocessing on (off by default). (`#9990
  <https://github.com/spacetelescope/jwst/issues/9990>`_)
- A number of changes to the SOSS ATOCA implementation to impute missing data,
  use the same uncertainty across integrations, and precompute quantities to
  improve runtime by a typical factor of 15-30.  Multiprocessing removed from
  SOSS. (`#10022 <https://github.com/spacetelescope/jwst/issues/10022>`_)
- Fix a bug where file written by soss_wave_grid_out did not ingest properly as
  soss_wave_grid_in (`#10105
  <https://github.com/spacetelescope/jwst/issues/10105>`_)
- Replace hard-coded pastasoss constants with pastasoss reference file metadata
  attributes (`#10240 <https://github.com/spacetelescope/jwst/issues/10240>`_)
- Remove padsize argument from
  ``jwst.extract_1d.soss_extract.pastasoss.get_soss_wavemaps`` (`#10322
  <https://github.com/spacetelescope/jwst/issues/10322>`_)


extract_2d (spec2 MOS)
----------------------

- Allow ``source_ids`` parameter to select from the input catalog for WFSS
  data.
  Add ``source_ra`` and ``source_dec`` parameters to select objects by sky
  position for WFSS data. (`#9973
  <https://github.com/spacetelescope/jwst/issues/9973>`_)
- Fix a bug where defining source_dec without source_ra did not raise an error.
  Add ``source_max_sep`` parameter to specify maximum distance in arcsec from
  user-input ra, dec pair
  that should be considered a match. (`#10078
  <https://github.com/spacetelescope/jwst/issues/10078>`_)


firstframe (detector1 MIR)
--------------------------

- Deprecate the FirstFrame step.  Use the RSCD step instead for
  first-integration flagging. (`#10085
  <https://github.com/spacetelescope/jwst/issues/10085>`_)


klip (coron3)
-------------

- Modified the ``jwst.coron.klip.klip`` function to update the target model in
  place and make the PSF output model optional. (`#10202
  <https://github.com/spacetelescope/jwst/issues/10202>`_)


msaflagopen (spec2 IFU, spec2 MOS)
----------------------------------

- Simplify WCS access for flagging open MSA shutters and remove unnecessary
  data copies. (`#9879 <https://github.com/spacetelescope/jwst/issues/9879>`_)


outlier_detection (image3, tso3, spec3, coron3)
-----------------------------------------------

- Add ``pixmap_stepsize`` and ``pixmap_order`` parameters to allow interpolated
  calculation of pixel map for imaging mosaics when resampling (`#10137
  <https://github.com/spacetelescope/jwst/issues/10137>`_)


pathloss (spec2 IFU, spec2 MOS)
-------------------------------

- Fixed bug in application of pixel scale to user-provided cross-slit source
  position (`#10305 <https://github.com/spacetelescope/jwst/issues/10305>`_)


photom (image2, spec2)
----------------------

- Update NIS_WFSS exptype to expect per-wavelength units in photom ref file
  (`#10199 <https://github.com/spacetelescope/jwst/issues/10199>`_)
- Added support for MIRI WFSS mode. (`#10280
  <https://github.com/spacetelescope/jwst/issues/10280>`_)
- For WFSS modes, get photom reference table units from the reference file
  metadata instead of hard-coding it (`#10307
  <https://github.com/spacetelescope/jwst/issues/10307>`_)


picture_frame (detector1)
-------------------------

- Add a new ``picture_frame`` step to the detector1 pipeline to address thermal
  artifacts in NIRSpec full frame exposures. (`#9976
  <https://github.com/spacetelescope/jwst/issues/9976>`_)


pixel_replace (spec2 MOS)
-------------------------

- Vectorize mingrad method and reduce unnecessary per-integration datamodel
  operations,
  reducing step runtime for some TSO datasets tested by a factor of roughly
  100. (`#10374 <https://github.com/spacetelescope/jwst/issues/10374>`_)
- Let uninitialized variance arrays pass through step without error or
  assignment. (`#10387 <https://github.com/spacetelescope/jwst/issues/10387>`_)


ramp_fitting (detector1)
------------------------

- Change ramp fitting to expect dictionaries as output from stcal routines as
  per stcal PR #496 (`#10153
  <https://github.com/spacetelescope/jwst/issues/10153>`_)
- Add the option to output the ``chisq`` array when using the ``LIKELY``
  algorithm. (`#10285 <https://github.com/spacetelescope/jwst/issues/10285>`_)


resample (image2, image3, coron3)
---------------------------------

- Use polygon unions to make S_REGION keywords more accurately represent true
  combined footprint for imaging mosaics (`#9916
  <https://github.com/spacetelescope/jwst/issues/9916>`_)
- Add ``pixmap_stepsize`` and ``pixmap_order`` parameters to allow interpolated
  calculation of pixel map for imaging mosaics; using stepsize=10 and order=3
  improves runtime of calwebb_image3 by 20 percent for a 30-image mosaic
  tested. (`#10137 <https://github.com/spacetelescope/jwst/issues/10137>`_)
- Added support for propagating DQ flags in resampling. DQ flags are propagated
  by bitwise OR of all input DQ flags that contribute to a given output pixel.
  (`#10234 <https://github.com/spacetelescope/jwst/issues/10234>`_)
- remove ``jwst.resample.compute_image_pixel_area()`` (use
  ``stcal.resample.compute_mean_pixel_area()`` instead) (`#10330
  <https://github.com/spacetelescope/jwst/issues/10330>`_)
- Fixed a bug in resample where updating ``wcsinfo`` may fail for custom
  reference WCS. (`#10379
  <https://github.com/spacetelescope/jwst/issues/10379>`_)


residual_fringe (spec2 IFU)
---------------------------

- Fixed a bug that introduced arbitrary values to the residual fringe
  subtraction under certain conditions. (`#9908
  <https://github.com/spacetelescope/jwst/issues/9908>`_)
- Catch and ignore a linear algebra error in poorly conditioned fringe fits.
  Improve emission line detection and masking. (`#10004
  <https://github.com/spacetelescope/jwst/issues/10004>`_)
- Fix a minor bug in which user-defined spectral lines masked in the MIRI MRS
  1d residual fringe correction were incorrectly having no RF correction
  applied at all, rather than simply being excluded when finding the fringe
  signal. (`#10141 <https://github.com/spacetelescope/jwst/issues/10141>`_)


rscd (detector1 MIR)
--------------------

- RSCD  updates to flag the first integration, replacing the first frame step.
  New dynamic RSCD flagging now adjusts group counts to maintain at least two
  valid groups, compensating for small integrations or saturation. (`#10085
  <https://github.com/spacetelescope/jwst/issues/10085>`_)


source_catalog (image3)
-----------------------

- Fix a bug where fluxes were not being converted from Mjy/sr to Jy.
  Fix a bug where fluxes included background flux when they shouldn't. (`#9939
  <https://github.com/spacetelescope/jwst/issues/9939>`_)
- Wrap ``sky_orientation`` angles into the range 0-360 degrees. (`#10380
  <https://github.com/spacetelescope/jwst/issues/10380>`_)


targ_centroid (spec2)
---------------------

- Initial implementation of the step. Finds x,y position of target on detector
  based on TA verification images (if available) for MIRI LRS fixed-slit and
  slitless data. (`#10011
  <https://github.com/spacetelescope/jwst/issues/10011>`_)


tso_photometry (tso3)
---------------------

- Add BJD_TDB to output catalog (`#9960
  <https://github.com/spacetelescope/jwst/issues/9960>`_)
- Fix a bug where NaN pixels were included in aperture areas when they
  shouldn't be (`#9967 <https://github.com/spacetelescope/jwst/issues/9967>`_)
- Drop support for datamodels without int_times table (`#10042
  <https://github.com/spacetelescope/jwst/issues/10042>`_)


tweakreg (image3)
-----------------

- Add GAIAREFCAT as a supported option for the abs_refcat parameter (`#10043
  <https://github.com/spacetelescope/jwst/issues/10043>`_)
- Update star finder keyword arguments for Photutils 3+ deprecations. (`#10308
  <https://github.com/spacetelescope/jwst/issues/10308>`_)


wfss_contam (spec2 WFSS)
------------------------

- Make wfss_contam expect the direct image to have a WCS object instead of the
  segmentation map (`#9935
  <https://github.com/spacetelescope/jwst/issues/9935>`_)
- Remove arrays after usage to reduce peak memory footprint. Peak memory was
  lowered by ~30% for a test NIRCam WFSS dataset. (`#9946
  <https://github.com/spacetelescope/jwst/issues/9946>`_)
- Allow large sources to be split across chunks (`#9956
  <https://github.com/spacetelescope/jwst/issues/9956>`_)
- Update NIS_WFSS exptype to expect per-wavelength units in photom ref file
  (`#10199 <https://github.com/spacetelescope/jwst/issues/10199>`_)
- Get photom reference table units from the reference file metadata instead of
  hard-coding it (`#10307
  <https://github.com/spacetelescope/jwst/issues/10307>`_)
- Fix a few runtime bottlenecks. Runtime gains depend a lot on input
  parameters, but for one NIRCam test case with multiprocessing disabled, step
  runtime decreased by a factor of 1.8 from 170s to 94s. (`#10315
  <https://github.com/spacetelescope/jwst/issues/10315>`_)
- Fix indexing bug in matching simulation with virtual slit cutouts (`#10402
  <https://github.com/spacetelescope/jwst/issues/10402>`_)


Other Changes
-------------

- Make version parsing regex more robust to custom versions. (`#10010
  <https://github.com/spacetelescope/jwst/issues/10010>`_)
- Add support for Python 3.14. (`#10028
  <https://github.com/spacetelescope/jwst/issues/10028>`_)
- Changes to st_fitsdiff, improving some of the reporting and fixing a bug.
  Added new unit tests. (`#10065
  <https://github.com/spacetelescope/jwst/issues/10065>`_)
- Bump GWCS min version to 1.0.3 to pick up bugfixes for non-coordinate input
  values. (`#10245 <https://github.com/spacetelescope/jwst/issues/10245>`_)
- Use new get_dtype and get_default methods of JwstDataModel to make explicit
  all instances where accessing an attribute was assumed to set that attribute.
  (`#10267 <https://github.com/spacetelescope/jwst/issues/10267>`_)
- remove direct dependency on ``spherical_geometry`` (offloaded to ``stcal``
  and ``tweakwcs``) (`#10330
  <https://github.com/spacetelescope/jwst/issues/10330>`_)


1.20.2 (2025-10-31)
===================

Pipeline
--------

- Add S_REGION to x1dints files generated by calwebb_tso3 (`#9927
  <https://github.com/spacetelescope/jwst/issues/9927>`_)


tso_photometry (tso3)
---------------------

- Add a check for centroid values outside of array dimensions. (`#9920
  <https://github.com/spacetelescope/jwst/issues/9920>`_)


1.20.1 (2025-10-20)
===================

source_catalog (image3)
-----------------------

- Fix a bug where fluxes were not being converted from Mjy/sr to Jy.
  Fix a bug where fluxes included background flux when they shouldn't. (`#9939
  <https://github.com/spacetelescope/jwst/issues/9939>`_)


1.20.0 (2025-09-23)
===================

General
-------

- Removed ``pytest_jwst`` plugin. Pytest header customization is now in
  ``jwst/conftest.py`` and CRDS context is always being reported. (`#9558
  <https://github.com/spacetelescope/jwst/issues/9558>`_)
- Remove import-level log configuration. (`#9644
  <https://github.com/spacetelescope/jwst/issues/9644>`_)
- Ensure that all steps do not modify input datamodels. (`#9725
  <https://github.com/spacetelescope/jwst/issues/9725>`_)
- Remove the direct dependency on opencv as this is unused within jwst code and
  only indirectly used via stcal (which has opencv as a dependency). (`#9803
  <https://github.com/spacetelescope/jwst/issues/9803>`_)
- Require python <3.14 to exclude the currently unreleased 3.14. Once all
  dependencies support 3.14 and the code and results are tested with 3.14 this
  pin will be updated to allow 3.14. (`#9840
  <https://github.com/spacetelescope/jwst/issues/9840>`_)


``stpipe``
----------

- Stop using ``self.log`` inside all Steps and Pipelines.  Log to local
  loggers, retrieved via ``logging.getLogger`` instead. (`#9657
  <https://github.com/spacetelescope/jwst/issues/9657>`_)
- Deprecate logging configuration files in ``logcfg`` arguments. Users should
  transition to using log configuration command line arguments or directly
  configuring logging in their Python code. (`#9670
  <https://github.com/spacetelescope/jwst/issues/9670>`_)
- New ``JwstStep.get_stpipe_loggers()`` method to specify loggers to configure.
  (`#9720 <https://github.com/spacetelescope/jwst/issues/9720>`_)
- Add a ``prepare_output`` method to the JwstStep class, to support input
  datamodel handling and conditional copies within processing steps. (`#9723
  <https://github.com/spacetelescope/jwst/issues/9723>`_)
- Update cal log scrubber to avoid removing reference file names (`#9798
  <https://github.com/spacetelescope/jwst/issues/9798>`_)


Data Models
-----------

- Expose kwargs to be passed to datamodels.open in ModelContainer (`#9590
  <https://github.com/spacetelescope/jwst/issues/9590>`_)
- Fix a bug where DQ table column was not padded properly where no valid data
  for multi-spec type tables (`#9602
  <https://github.com/spacetelescope/jwst/issues/9602>`_)


Associations
------------

- Fix an edge case in duplicate association checks affecting NIRCam
  coranagraphy associations, where a duplicate "rateints" association should be
  removed, but an equivalent "rate" association is present, and was
  accidentally removed instead. (`#9607
  <https://github.com/spacetelescope/jwst/issues/9607>`_)
- Restore ``asn_edit.writer`` to write associations to disk, removed in 1.19.0.
  (`#9869 <https://github.com/spacetelescope/jwst/issues/9869>`_)


Scripts
-------

- Removed schemadoc script that produces no output. (`#9703
  <https://github.com/spacetelescope/jwst/issues/9703>`_)


``set_telescope_pointing``
--------------------------

- Deprecate lib.compute_va_effects and lib.compute_va_effects_vector in favor
  of stcal versions (`#9741
  <https://github.com/spacetelescope/jwst/issues/9741>`_)


Pipeline
--------

- Use ``read_metadata`` where possible in calwebb_image3; result is a few
  percent runtime improvement if in_memory=False (`#9570
  <https://github.com/spacetelescope/jwst/issues/9570>`_)
- Populate S_REGION keyword in Level 3 WFSS x1d products using cumulative
  footprint of grism images supplied to Spec3Pipeline. (`#9621
  <https://github.com/spacetelescope/jwst/issues/9621>`_)
- Deprecate the ``save_bsub`` parameter in calwebb_image2 and calwebb_spec2.
  Use the background step ``save_results`` parameter instead. (`#9805
  <https://github.com/spacetelescope/jwst/issues/9805>`_)
- Fix a crash for NIRISS SOSS FULL frame TSO data by skipping the
  ``white_light`` step if 1D extraction does not complete successfully. (`#9821
  <https://github.com/spacetelescope/jwst/issues/9821>`_)


ami_analyze / ami_normalize / ami_average (ami3)
------------------------------------------------

- Populate AmiOiModels with quad observables in new q4 attribute (OI_Q4 FITS
  extension). Values and associated errors are now written out to ami-oi.fits
  and amimulti-oi.fits files by AmiAnalyze, and they are calibrated in
  AmiNormalize and written to the final aminorm-oi.fits products. (`#9812
  <https://github.com/spacetelescope/jwst/issues/9812>`_)


assign_wcs (image2, spec2)
--------------------------

- Fix a typo in NIRISS SOSS WCS calculations that confused order 2 and order 3
  wavelengths. (`#9747 <https://github.com/spacetelescope/jwst/issues/9747>`_)
- Add velocity correction to the inverse WCS transforms for NIRSpec
  spectroscopic modes to fix a round trip error. (`#9783
  <https://github.com/spacetelescope/jwst/issues/9783>`_)


background (image2, spec2)
--------------------------

- Change the background reference filetype for WFSS processing from ``wfssbkg``
  to ``bkg``. (`#9584 <https://github.com/spacetelescope/jwst/issues/9584>`_)
- Add support for processing WFSS subarray data (`#9603
  <https://github.com/spacetelescope/jwst/issues/9603>`_)
- Included background mask used for WFSS data as extension in output datamodel.
  (`#9698 <https://github.com/spacetelescope/jwst/issues/9698>`_)
- For WFSS, when the step exits early, the status will be set to FAILED instead
  of SKIPPED. In this case, the scaling factor is set to 0.0 and the background
  mask is saved to the output. (`#9772
  <https://github.com/spacetelescope/jwst/issues/9772>`_)


clean_flicker_noise (detector1)
-------------------------------

- Catch bad values in the computed weight matrix for the FFT method to avoid
  setting entire images to NaN. (`#9585
  <https://github.com/spacetelescope/jwst/issues/9585>`_)
- Add an ``autoparam`` parameter to determine appropriate cleaning parameters
  from the input data.
  Initial exposure types supported are NIS_IMAGE and NRC_IMAGE only. (`#9759
  <https://github.com/spacetelescope/jwst/issues/9759>`_)


combine_1d (spec3)
------------------

- Allow all-NaN spectra to be skipped instead of causing crashes (`#9625
  <https://github.com/spacetelescope/jwst/issues/9625>`_)
- Fixed a log message that caused a crashing error in the
  ``master_background_mos`` step,
  when attempting to combine one or more background spectra with no valid
  values. (`#9848 <https://github.com/spacetelescope/jwst/issues/9848>`_)


cube_build (spec2 IFU, spec3)
-----------------------------

- Fix slice width calculation for NIRSpec IFU with a new-style slice map WCS.
  (`#9606 <https://github.com/spacetelescope/jwst/issues/9606>`_)
- Allow NIRSpec prism IFU cubes to have non-linear wavelength range if
  output_type=multi. (`#9718
  <https://github.com/spacetelescope/jwst/issues/9718>`_)


extract_1d (spec2, spec3)
-------------------------

- Simplify API for get_soss_traces and get_soss_wavemaps; refmodel is no longer
  required and will be retrieved from CRDS if not set (`#9642
  <https://github.com/spacetelescope/jwst/issues/9642>`_)
- Enable order 3 extractions for NIRISS SOSS data (`#9747
  <https://github.com/spacetelescope/jwst/issues/9747>`_)
- Fixed an intermittent crash in a matrix solver in SOSS extractions. (`#9784
  <https://github.com/spacetelescope/jwst/issues/9784>`_)
- Extract single-integration cubes as TSO spectra, to fix a crash in the
  ``tso3`` pipeline when one spectrum has only one integration. (`#9834
  <https://github.com/spacetelescope/jwst/issues/9834>`_)


extract_2d (spec2 MOS)
----------------------

- Update handling of wavelengthrange reference files to handle new NIRCam
  delivery with fieldpoint column in table. (`#9609
  <https://github.com/spacetelescope/jwst/issues/9609>`_)
- If the ``slit_names`` or ``source_ids`` are specified, but none of the slits
  are valid, a ``NoDataOnDetectorError`` exception is raised. (`#9794
  <https://github.com/spacetelescope/jwst/issues/9794>`_)


firstframe (detector1 MIR)
--------------------------

- Set ``bright_use_group1`` to True by default. Flag any affected pixels with
  the FLUX_ESTIMATED flag in the pixeldq image. (`#9807
  <https://github.com/spacetelescope/jwst/issues/9807>`_)


group_scale (detector1 NIR)
---------------------------

- Remove cast (which consumed 3x the data array size) to improve memory usage.
  (`#9825 <https://github.com/spacetelescope/jwst/issues/9825>`_)


linearity (detector1)
---------------------

- Remove cast (which consumed 3x the data array size) to reduce memory usage.
  (`#9825 <https://github.com/spacetelescope/jwst/issues/9825>`_)


mrs_imatch (spec3)
------------------

- Removed the deprecated ``mrs_imatch`` module and its corresponding
  ``MRSIMatchStep`` step. (`#9486
  <https://github.com/spacetelescope/jwst/issues/9486>`_)


outlier_detection (image3, tso3, spec3, coron3)
-----------------------------------------------

- For cases where the input is not a ModelLibrary, copy the input data before
  processing to ensure input datamodels are not modified.
  This will increase peak memory usage for the spec3, tso3, and coron3
  pipelines, but performance for large imaging mosaics is not impacted.
  Fix a crash in intermediate file saving for IFU mode. (`#9709
  <https://github.com/spacetelescope/jwst/issues/9709>`_)


photom (image2, spec2)
----------------------

- Add support for time dependent photometry corrections for all instruments and
  modes.
  Corrections may have linear, exponential, or power law form, or any
  combination of these. (`#9736
  <https://github.com/spacetelescope/jwst/issues/9736>`_)


pixel_replace (spec2 MOS)
-------------------------

- Fixed a crash for an edge case in pixel replacement: a bad pixel with no
  valid adjacent data. (`#9754
  <https://github.com/spacetelescope/jwst/issues/9754>`_)


refpix (detector1)
------------------

- Replaced NIRDetector subclasses with a single set of NIRDetector methods
  (`#9716 <https://github.com/spacetelescope/jwst/issues/9716>`_)


resample (image2, image3, coron3)
---------------------------------

- Use ``gwcs.FITSImagingWCSTransform`` for resampled imaging WCS to provide a
  consistent serialization of the WCS of resampled products to enable parsing
  in other languages other than Python. (`#9601
  <https://github.com/spacetelescope/jwst/issues/9601>`_)


source_catalog (image3)
-----------------------

- Add DAO and IRAF starfinder options, and expose parameters to tune star
  finding (`#9462 <https://github.com/spacetelescope/jwst/issues/9462>`_)


superbias (detector1 NIR)
-------------------------

- Remove cast (which used 3x the data array size) to reduce memory usage.
  (`#9825 <https://github.com/spacetelescope/jwst/issues/9825>`_)


tso_photometry (tso3)
---------------------

- Move TSO photometry radii to step parameters instead of reference file.
  (`#9579 <https://github.com/spacetelescope/jwst/issues/9579>`_)
- Add auto-centroiding options. (`#9627
  <https://github.com/spacetelescope/jwst/issues/9627>`_)


wfs_combine
-----------

- Replace history messages with log messages so they show during standard
  pipeline runs. (`#9744
  <https://github.com/spacetelescope/jwst/issues/9744>`_)


wfss_contam (spec2 WFSS)
------------------------

- Vectorize computations to make step run faster. Runtime decreased from
  several hours to a few minutes for representative NIRCam and NIRISS datasets.
  Support multiprocessing; maximum_cores parameter existed but did not work
  before.
  Add new diagnostic simul_slits model, saved when save_simulated_image is
  True. (`#9220 <https://github.com/spacetelescope/jwst/issues/9220>`_)
- Replace brightest n objects source selection with source selection based on
  magnitude limit; brightest_n parameter removed, magnitude_limit parameter
  added.
  Add parameter "orders" to select specific spectral orders to disperse.
  (`#9713 <https://github.com/spacetelescope/jwst/issues/9713>`_)
- Fix a bug where incorrect pixel locations were fed into the detector-to-grism
  transform, leading to incorrectly-shaped model traces (`#9728
  <https://github.com/spacetelescope/jwst/issues/9728>`_)
- Fix flux scaling issue for NIRCam data (`#9731
  <https://github.com/spacetelescope/jwst/issues/9731>`_)


white_light
-----------

- Use order- and filter-specific default wavelength ranges for SOSS exposures
  (`#9650 <https://github.com/spacetelescope/jwst/issues/9650>`_)


1.19.2 (2025-09-11)
===================

Associations
------------

- Fix a bug where NIRCam WFSS level 3 associations lacked filter name (`#9816
  <https://github.com/spacetelescope/jwst/issues/9816>`_)


1.19.1 (2025-07-21)
===================

assign_wcs (image2, spec2)
--------------------------

- Catch an edge case where a NIRSpec imaging WCS is assigned, but a
  spectroscopic bounding box is attempted, causing a crash in assign_wcs for
  some calibration exposure types. (`#9659
  <https://github.com/spacetelescope/jwst/issues/9659>`_)


white_light
-----------

- Fix a crash caused by repeated time stamps in the spectral table. If found,
  warn and keep only the first one. (`#9672
  <https://github.com/spacetelescope/jwst/issues/9672>`_)


1.19.0 (2025-06-26)
===================

General
-------

- Bumped minversions of requests to 2.31, spherical-geometry to 1.3, synphot to
  1.3, and wiimatch to 0.3.2 to avoid using deprecated infrastructure from
  those packages. (`#9317
  <https://github.com/spacetelescope/jwst/issues/9317>`_)
- Implementing STFITSDiff for our regression tests instead of FITSDiff to
  improve reports. (`#9414
  <https://github.com/spacetelescope/jwst/issues/9414>`_)
- Remove unused cube_skymatch step (`#9426
  <https://github.com/spacetelescope/jwst/issues/9426>`_)
- Replaced relative imports with absolute imports (`#9540
  <https://github.com/spacetelescope/jwst/issues/9540>`_)
- Style updates completed for all modules. (`#9569
  <https://github.com/spacetelescope/jwst/issues/9569>`_)


Documentation
-------------

- Remove description of non-working step-specific log configuration. (`#9565
  <https://github.com/spacetelescope/jwst/issues/9565>`_)


``stpipe``
----------

- Read only metadata, not whole datamodel, when getting CRDS references (`#9429
  <https://github.com/spacetelescope/jwst/issues/9429>`_)
- Remove the deprecated ``Step.__call__`` method. (`#9548
  <https://github.com/spacetelescope/jwst/issues/9548>`_)


Associations
------------

- For nodded NIRSpec FS or MOS spec2 associations, exclude background
  candidates that do not match the science target ID.
  For NIRSpec FS spec3 associations, update the product name to include the
  target ID. (`#8943 <https://github.com/spacetelescope/jwst/issues/8943>`_)
- Provide subarray name to ``Lv2WFSSNIS`` association rule so that direct image
  association members have correct Level 3 product name. (`#9334
  <https://github.com/spacetelescope/jwst/issues/9334>`_)
- Update associations module for code style and docstrings; remove some unused
  functions and files. (`#9393
  <https://github.com/spacetelescope/jwst/issues/9393>`_)
- Revert #9098 and instead use duplication checking to weed out level 2
  observation-type associations that have duplicate product IDs with their
  background candidate association counterparts. (`#9501
  <https://github.com/spacetelescope/jwst/issues/9501>`_)


Scripts
-------

- Removed ``verify_install_requires`` command. This was a test script that
  should not have been installed. (`#9297
  <https://github.com/spacetelescope/jwst/issues/9297>`_)


Pipeline
--------

- Pipeline utility function ``match_nans_and_flags()`` now raises ``TypeError``
  instead of ``ValueError`` on invalid input model. (`#9283
  <https://github.com/spacetelescope/jwst/issues/9283>`_)
- In calwebb_ami3, revert change to strictness of zip function linking science
  exposures to psf exposures, to allow successful processing of associations
  with differing numbers of science and psf members. (`#9361
  <https://github.com/spacetelescope/jwst/issues/9361>`_)


ami_analyze / ami_normalize / ami_average (ami3)
------------------------------------------------

- Remove unused code and fix various small bugs found while adding test suite.

  Deprecate unused and out-of-date AmiAverageStep. (`#9263
  <https://github.com/spacetelescope/jwst/issues/9263>`_)
- Improve memory usage of AmiAnalyzeStep: for test dataset with 400
  integrations
  and default parameter settings, the memory usage is reduced from 12 GB to 0.5
  GB.
  (Note the scaling is not necessarily linear with the number of integrations.)
  (`#9442 <https://github.com/spacetelescope/jwst/issues/9442>`_)
- Move pointing information in AmiOIModel from model.meta.ami to
  model.meta.guidestar (FITS headers remain identical) (`#9560
  <https://github.com/spacetelescope/jwst/issues/9560>`_)


assign_mtwcs (image3, spec3)
----------------------------

- Fixed a bug where ``assign_moving_target_wcs`` could crash (instead of
  skipping the step) for some invalid RA or Dec values. (`#9552
  <https://github.com/spacetelescope/jwst/issues/9552>`_)


assign_wcs (image2, spec2)
--------------------------

- Expanded the hard-coded NIRSpec wavelength range to safer limits. (`#9314
  <https://github.com/spacetelescope/jwst/issues/9314>`_)
- Remove util.reproject function (deprecated since 1.18.0). Use
  ``stcal.alignment.util.reproject`` instead. (`#9322
  <https://github.com/spacetelescope/jwst/issues/9322>`_)
- Populate the wavelength array for MIRI LRS fixed slit data, for consistency
  with the MIRI LRS slitless mode. (`#9372
  <https://github.com/spacetelescope/jwst/issues/9372>`_)
- Rework the NIRSpec WCS to propagate the slit name through all transforms for
  all modes. (`#9404 <https://github.com/spacetelescope/jwst/issues/9404>`_)
- Attach a pixel-to-slice map to NIRSpec IFU images, in a ``regions``
  attribute.
  Optionally (but on by default), use the slice map to revise the WCS to be
  fully coordinate-based,
  so it does not require the slice number on input nor report it on output.
  (`#9452 <https://github.com/spacetelescope/jwst/issues/9452>`_)


background (image2, spec2)
--------------------------

- In WFSS background calculations, use higher precision for mean and sum
  calculations for better numerical consistency across build environments.
  (`#9376 <https://github.com/spacetelescope/jwst/issues/9376>`_)
- Implementing capability to be run as a standalone step with asn or fits
  files, and adding header keyword for step completed or skipped. (`#9451
  <https://github.com/spacetelescope/jwst/issues/9451>`_)
- Fix a bug where highly-masked input data for wfss modes were raising errors
  instead of skipping (`#9507
  <https://github.com/spacetelescope/jwst/issues/9507>`_)
- Implement background subtraction for NIRISS SOSS data, fitting reference
  background templates to background regions of the science data. (`#9523
  <https://github.com/spacetelescope/jwst/issues/9523>`_)
- Change background alias to "bkg_subtract" to fix conflicting aliases for the
  step. The new alias is the one currently used for running the step or
  changing parameters from the stage2 pipelines. (`#9533
  <https://github.com/spacetelescope/jwst/issues/9533>`_)


barshadow (spec2 MOS)
---------------------

- For NIRSpec multislit data, add a metadata keyword to each slit to record
  whether it has been barshadow corrected. (`#9254
  <https://github.com/spacetelescope/jwst/issues/9254>`_)


clean_flicker_noise (detector1)
-------------------------------

- Use higher precision for sigma clipping statistics for better numerical
  consistency across build environments. (`#9376
  <https://github.com/spacetelescope/jwst/issues/9376>`_)


combine_1d (spec3)
------------------

- For WFSS modes, reorganize output such that a single table extension holds
  the spectra
  from all the sources, with different extensions representing different
  spectral orders.
  The output datamodel type is now WFSSMultiCombinedSpecModel for those modes.
  (`#9402 <https://github.com/spacetelescope/jwst/issues/9402>`_)
- Allow spectra from TSOMultiSpecModel to be combined. (`#9430
  <https://github.com/spacetelescope/jwst/issues/9430>`_)


cube_build (spec2 IFU, spec3)
-----------------------------

- Updated cube_build function names to adhere to Python standards and updated
  some of the exception names. (`#9347
  <https://github.com/spacetelescope/jwst/issues/9347>`_)


dark_current (detector1 NIR)
----------------------------

- Remove mention and use of dark error array; document extrapolation of darks
  when science array has more frames than the dark. (`#9468
  <https://github.com/spacetelescope/jwst/issues/9468>`_)


emicorr (detector1 MIR)
-----------------------

- Change the default fitting algorithm for MIRI EMI correction to the 'joint'
  method to improve performance for low numbers of groups. (`#9510
  <https://github.com/spacetelescope/jwst/issues/9510>`_)


extract_1d (spec2, spec3)
-------------------------

- For WFSS modes, reorganize output such that a single table extension holds
  the spectra
  from all the sources for a given exposure and spectral order.
  The output datamodel type is now WFSSMultiSpecModel for those modes. (`#9402
  <https://github.com/spacetelescope/jwst/issues/9402>`_)
- Reorganize multi-integration spectra into a single table, in which each row
  is a 1D spectrum.
  The datamodel for TSO x1dints files is now TSOMultiSpecModel, instead of
  MultiSpecModel. (`#9430
  <https://github.com/spacetelescope/jwst/issues/9430>`_)
- Fix crashes in the SOSS ATOCA algorithm when adaptive refinement reaches max
  grid size (`#9491 <https://github.com/spacetelescope/jwst/issues/9491>`_)


flatfield (image2, spec2)
-------------------------

- Fixed error and variance propagation for inverse steps. (`#9356
  <https://github.com/spacetelescope/jwst/issues/9356>`_)
- Set pixels with negative flat fields to NaN and flag as them DNU for NIRSpec
  data. (`#9522 <https://github.com/spacetelescope/jwst/issues/9522>`_)


fringe (spec2 IFU)
------------------

- Apply fringe correction to VAR_POISSON, VAR_RNOISE, and VAR_FLAT also.
  (`#9320 <https://github.com/spacetelescope/jwst/issues/9320>`_)


msaflagopen (spec2 IFU, spec2 MOS)
----------------------------------

- Removed confusing log and warning messages in ``msa_flagging``. (`#9412
  <https://github.com/spacetelescope/jwst/issues/9412>`_)


pathloss (spec2 IFU, spec2 MOS)
-------------------------------

- For NIRSpec multislit data, add a metadata keyword to each slit to record the
  pathloss correction type applied (POINT or UNIFORM). (`#9254
  <https://github.com/spacetelescope/jwst/issues/9254>`_)


photom (image2, spec2)
----------------------

- Apply MRS IFU time-dependent correction to VAR_POISSON, VAR_RNOISE, and
  VAR_FLAT also. (`#9320
  <https://github.com/spacetelescope/jwst/issues/9320>`_)
- Fixed error and variance propagation for inverse steps. (`#9356
  <https://github.com/spacetelescope/jwst/issues/9356>`_)
- Update handling for NIRISS SOSS to expect multi-integration spectra in
  TSOMultiSpecModel datamodels. (`#9430
  <https://github.com/spacetelescope/jwst/issues/9430>`_)
- Allow NIRCam imaging to match calibration values by subarray, if the photom
  reference file contains subarray information. (`#9485
  <https://github.com/spacetelescope/jwst/issues/9485>`_)


ramp_fitting (detector1)
------------------------

- Removing OLS and GLS code and all related tests from ramp fitting. (`#9332
  <https://github.com/spacetelescope/jwst/issues/9332>`_)


refpix (detector1)
------------------

- Fixed malformed log messages for some off-nominal parameter settings. (`#9478
  <https://github.com/spacetelescope/jwst/issues/9478>`_)


resample (image2, image3, coron3)
---------------------------------

- Remove make_output_wcs function (deprecated since 1.18.0). Use
  ``resampled_wcs_from_models`` instead.

  Remove build_driz_weight function (deprecated since 1.18.0). Use
  ``stcal.resample.utils.build_driz_weight`` instead.

  Remove decode_context function (deprecated since 1.18.0). Use
  ``drizzle.utils.decode_context`` instead. (`#9322
  <https://github.com/spacetelescope/jwst/issues/9322>`_)
- Updated documentation to reflect correct definition of ``pixel_scale_ratio``
  for *imaging* data: ratio of output to input pixel scales. (`#9403
  <https://github.com/spacetelescope/jwst/issues/9403>`_)
- Add options to disable computation of context and variance arrays (`#9517
  <https://github.com/spacetelescope/jwst/issues/9517>`_)


saturation (detector1)
----------------------

- Account for non-zero bias in group 2 saturation flagging in frame-averaged
  groups. (`#9302 <https://github.com/spacetelescope/jwst/issues/9302>`_)


straylight (spec2 IFU)
----------------------

- Added option to save shower model when running straylight with clean_showers
  turned on (`#9378 <https://github.com/spacetelescope/jwst/issues/9378>`_)


tso_photometry (tso3)
---------------------

- In TSO photometry reductions, added support for processing data in units of
  DN/s by using the gain reference file to convert to flatfielded electrons.
  (`#9299 <https://github.com/spacetelescope/jwst/issues/9299>`_)


tweakreg (image3)
-----------------

- Update docs to clarify format of tweakreg catalogs (`#9301
  <https://github.com/spacetelescope/jwst/issues/9301>`_)
- Make segmentation algorithm respect kernel_fwhm parameter (`#9463
  <https://github.com/spacetelescope/jwst/issues/9463>`_)


wavecorr (spec2 MOS)
--------------------

- For NIRSpec multislit data, add a metadata keyword to each slit to record
  whether it has been wavelength corrected. (`#9254
  <https://github.com/spacetelescope/jwst/issues/9254>`_)


white_light
-----------

- Update handling to expect multi-integration spectra in TSOMultiSpecModel
  datamodels.
  Separate fluxes from different detectors into different output columns.
  (`#9430 <https://github.com/spacetelescope/jwst/issues/9430>`_)
- Update output table to show correct timestamps and spectral orders for NIRISS
  tsgrism observations. (`#9431
  <https://github.com/spacetelescope/jwst/issues/9431>`_)
- Add BJD_TDB times to output table (`#9445
  <https://github.com/spacetelescope/jwst/issues/9445>`_)


1.18.0 (2025-04-08)
===================

General
-------

- Relax upper pin on `numpy`, allowing installation with ``numpy>=2.0``. (`#8718
  <https://github.com/spacetelescope/jwst/issues/8718>`_)
- Added more code style rules (`#9076
  <https://github.com/spacetelescope/jwst/issues/9076>`_)
- Add code style rules, using AMI module as an example case (`#9081
  <https://github.com/spacetelescope/jwst/issues/9081>`_)
- Implement new STFITSDiff class based off of FITSDiff with STScI custom
  reporting for regression test support. (`#9082
  <https://github.com/spacetelescope/jwst/issues/9082>`_)
- Add codespell spell checker (`#9097
  <https://github.com/spacetelescope/jwst/issues/9097>`_)
- Allow python 3.13 (`#9105
  <https://github.com/spacetelescope/jwst/issues/9105>`_)
- Remove the fits_generator submodule from the repository (`#9111
  <https://github.com/spacetelescope/jwst/issues/9111>`_)
- Drop support for python 3.10 (`#9116
  <https://github.com/spacetelescope/jwst/issues/9116>`_)
- Increase minimum version of asdf-astropy to 0.6.0 (`#9177
  <https://github.com/spacetelescope/jwst/issues/9177>`_)
- test with latest supported version of Python (`#9217
  <https://github.com/spacetelescope/jwst/issues/9217>`_)
- Add reference file utility to ``lib`` which generates multistripe cutout
  model from full frame reference files; remove get_subarray_data function in
  favor of existing get_subarray_model. (`#9243
  <https://github.com/spacetelescope/jwst/issues/9243>`_)


Documentation
-------------

- Add cal_logs documentation. (`#9257
  <https://github.com/spacetelescope/jwst/issues/9257>`_)


``stpipe``
----------

- Store step/pipeline log messages in DataModels. (`#9211
  <https://github.com/spacetelescope/jwst/issues/9211>`_)


Data Models
-----------

- Removed the unused error array from 4D ramp models. (`#9109
  <https://github.com/spacetelescope/jwst/issues/9109>`_)


Associations
------------

- Prevent creation of observation candidate associations when science exposure
  is also part of background association candidate, but only when the DMS flag
  is enabled. (`#9098 <https://github.com/spacetelescope/jwst/issues/9098>`_)
- Remove strict constraint on dither position for imprint images in Level 2
  spectral associations.
  Instead, prune extra imprint images intended for other targets or dither
  positions when the association is finalized. (`#9190
  <https://github.com/spacetelescope/jwst/issues/9190>`_)
- Spec2 associations for NIRCam pure parallel WFSS observations now select the
  first long-wavelength image, if present, rather than the first image listed.
  (`#9277 <https://github.com/spacetelescope/jwst/issues/9277>`_)


Scripts
-------

- Implemented stfitsdiff from command line to use new STFITSDiff class. (`#9082
  <https://github.com/spacetelescope/jwst/issues/9082>`_)


Pipeline
--------

- Removed references to the unused error array in 4D ramp models in all
  detector1 pipeline steps. (`#9109
  <https://github.com/spacetelescope/jwst/issues/9109>`_)
- Make unique intermediate output filenames for imprint-subtracted background
  observations to stop overwriting the imprint-subtracted science observation.
  (`#9190 <https://github.com/spacetelescope/jwst/issues/9190>`_)
- Added an additional '_fs' suffix to the 'interpolatedflat' output from the
  ``flat_field`` step for NIRSpec fixed slits processed as part of a combined
  MOS/FS observation, to avoid overwriting the MOS flat output. (`#9209
  <https://github.com/spacetelescope/jwst/issues/9209>`_)
- Skip running photom and combine_1d in ``calwebb_spec3`` for incomplete
  spectral extractions in NIRISS SOSS mode. (`#9266
  <https://github.com/spacetelescope/jwst/issues/9266>`_)


align_refs (coron3)
-------------------

- Use astropy version of interpret_bit_flags. (`#9212
  <https://github.com/spacetelescope/jwst/issues/9212>`_)


assign_wcs (image2, spec2)
--------------------------

- Fix use of a string name for the WCS coordinate frame for nirspec ifu.
  (`#8965 <https://github.com/spacetelescope/jwst/issues/8965>`_)
- Calculate slit scaling factors for open area to full slit pitch for NIRSpec
  MOS data and store in the slit and spectral datamodels as slit_xscale and
  slit_yscale. (`#9085 <https://github.com/spacetelescope/jwst/issues/9085>`_)
- Fix crash in transform from MSA to detector coordinates for NIRSpec imaging
  WCS with filter=OPAQUE. (`#9102
  <https://github.com/spacetelescope/jwst/issues/9102>`_)
- Fix MIRI LRS s_region in assign_wcs (`#9193
  <https://github.com/spacetelescope/jwst/issues/9193>`_)
- Deprecate util.reproject and remove some private util functions (`#9221
  <https://github.com/spacetelescope/jwst/issues/9221>`_)


background (image2, spec2)
--------------------------

- Store background scaling factor for WFSS data (`#9204
  <https://github.com/spacetelescope/jwst/issues/9204>`_)


barshadow (spec2 MOS)
---------------------

- Update barshadow correction to scale correctly to NIRSpec MOS data in long
  slit mode. Also correct the scale factors for error propagation when the
  correction is inverted. (`#9085
  <https://github.com/spacetelescope/jwst/issues/9085>`_)
- Extrapolate barshadow corrections to cover wavelength gaps in reference
  files. (`#9326 <https://github.com/spacetelescope/jwst/issues/9326>`_)


clean_flicker_noise (detector1)
-------------------------------

- Add optional flat handling for the ``clean_flicker_noise`` step to avoid
  fitting and removing flat structure. (`#9064
  <https://github.com/spacetelescope/jwst/issues/9064>`_)


combine_1d (spec3)
------------------

- Gracefully skip processing when input data does not contain spectra. (`#9266
  <https://github.com/spacetelescope/jwst/issues/9266>`_)


emicorr (detector1 MIR)
-----------------------

- Make several very small changes to in emicorr to substantially improve
  memory consumption and runtime without affecting results. (`#9077
  <https://github.com/spacetelescope/jwst/issues/9077>`_)
- Implement a new EMIcorr algorithm that optimizes the phase and amplitude of
  a reference waveform of known frequency. The best phase and amplitude are the
  ones that, when applied to the waveform and subtracted from the data, produce
  ramps for the pixels that are as linear as possible. Also, fix a minor bug in
  the existing algorithm that prevented saving intermediate reference files.
  (`#9216 <https://github.com/spacetelescope/jwst/issues/9216>`_)


extract_1d (spec2, spec3)
-------------------------

- Add options for PSF-based optimal extraction for point sources in MIRI LRS
  fixed slit exposures. (`#8967
  <https://github.com/spacetelescope/jwst/issues/8967>`_)
- Removed many unused functions and methods from SOSS extraction suite that
  were inaccessible from the top-level pipeline
  Added guardrails for bad inputs to many SOSS ATOCA helper functions
  Added unit testing suite for SOSS ATOCA extraction (`#9000
  <https://github.com/spacetelescope/jwst/issues/9000>`_)
- Expanded the ``use_source_posn`` option to calculate a source trace from WCS
  and expected source positions for unresampled NIRSpec and MIRI LRS fixed slit
  data.
  Added the step parameter ``position_offset`` to allow an additional aperture
  offset in pixels. (`#9022
  <https://github.com/spacetelescope/jwst/issues/9022>`_)
- For MIRI MRS data added residual fringe corrected columns to extracted
  spectrum table (`#9073
  <https://github.com/spacetelescope/jwst/issues/9073>`_)
- For MIRI MRS data apply aperture correction to residual fringe corrected flux
  and surface brightness (`#9260
  <https://github.com/spacetelescope/jwst/issues/9260>`_)


extract_2d (spec2 MOS)
----------------------

- Add ability to select multiple slit names or source ids in extract_2d (`#9171
  <https://github.com/spacetelescope/jwst/issues/9171>`_)


flatfield (image2, spec2)
-------------------------

- Remove assignment of DO_NOT_USE to all NON_SCIENCE flagged pixels in the
  flatfield step for MIRI, NIRCam, and NIRISS. (`#9174
  <https://github.com/spacetelescope/jwst/issues/9174>`_)


guider_cds (FGS)
----------------

- Remove hard-wired reference file information from step and apply style
  updates for increased readability. (`#9141
  <https://github.com/spacetelescope/jwst/issues/9141>`_)


imprint (spec2 IFU, spec2 MOS)
------------------------------

- Handle imprint matching separately for science and dedicated background
  targets. (`#9190 <https://github.com/spacetelescope/jwst/issues/9190>`_)


jump (detector1)
----------------

- Refactor jump step for memory consumption, readability, and maintenance.
  (`#9039 <https://github.com/spacetelescope/jwst/issues/9039>`_)


msaflagopen (spec2 IFU, spec2 MOS)
----------------------------------

- Refactor functions for maintainability. Replace hard-coded WCS reference file
  names with a set retrieved from the AssignWCSStep definition. (`#9124
  <https://github.com/spacetelescope/jwst/issues/9124>`_)


outlier_detection (image3, tso3, spec3, coron3)
-----------------------------------------------

- Made in-memory processing the default for outlier detection imaging
  observations (`#9214 <https://github.com/spacetelescope/jwst/issues/9214>`_)
- Fix bad input type to median computation for coron data (`#9227
  <https://github.com/spacetelescope/jwst/issues/9227>`_)


pixel_replace (spec2 MOS)
-------------------------

- Change from the default BFGS algorithm to Nelder-Mead when calling
  scipy.minimize
  within the fit_profile approach to pixel replacement in order to fix numpy
  2.0
  compatibility issues.  Additionally, add safety catch to ensure that pixel
  replacement
  profile fitting doesn't attempt to scale based on noise. (`#9004
  <https://github.com/spacetelescope/jwst/issues/9004>`_)
- Base output filenames on input filenames when the step is called outside the
  pipeline, in order to create sensible names when the input is a list of
  models. (`#9019 <https://github.com/spacetelescope/jwst/issues/9019>`_)


ramp_fitting (detector1)
------------------------

- Add code to enable users to select firstgroup and lastgroup parameters when
  performing
  ramp fitting. It works by setting the DO_NOT_USE bit in the GROUPDQ extension
  for groups
  outside the selected range.  Added a unit test and updated the docs. (`#9095
  <https://github.com/spacetelescope/jwst/issues/9095>`_)
- Restore ``__all__`` definition that was removed in an earlier PR (`#9338
  <https://github.com/spacetelescope/jwst/issues/9338>`_)


refpix (detector1)
------------------

- Add basic reference pixel corrections for multistripe data. (`#9243
  <https://github.com/spacetelescope/jwst/issues/9243>`_)
- Add 'sirskernel' to the reference types for the step, so that
  'override_sirskernel' is available as a step parameter. (`#9261
  <https://github.com/spacetelescope/jwst/issues/9261>`_)
- Fix an indexing bug in the SIRS kernel convolution code. (`#9267
  <https://github.com/spacetelescope/jwst/issues/9267>`_)
- Fix bug in implementation of multistripe algorithm. (`#9304
  <https://github.com/spacetelescope/jwst/issues/9304>`_)


resample (image2, image3, coron3)
---------------------------------

- Moved common resample code to ``stcal`` (see
  https://github.com/spacetelescope/stcal/pull/320). Adjusted code in
  ``jwst.resample`` to depend on the common code from ``stcal.resample``.
  (`#8986 <https://github.com/spacetelescope/jwst/issues/8986>`_)
- Fix failure to correctly load single datamodels from file (`#9183
  <https://github.com/spacetelescope/jwst/issues/9183>`_)
- Fix a bug in ``resampled_wcs_from_models``. (`#9186
  <https://github.com/spacetelescope/jwst/issues/9186>`_)
- Fix MIRI LRS s_region and WCS in resample_spec (`#9193
  <https://github.com/spacetelescope/jwst/issues/9193>`_)
- Fixed bug in the resample_spec step, affecting flux conservation for MIRI
  LRS. (`#9337 <https://github.com/spacetelescope/jwst/issues/9337>`_)


residual_fringe (spec2 IFU)
---------------------------

- Refactor for maintainability, fix intermediate filenames when input datamodel
  is read from memory, and stop producing an unused intermediate output file.
  (`#9242 <https://github.com/spacetelescope/jwst/issues/9242>`_)


skymatch (image3)
-----------------

- Use the skymatch code in stcal instead of JWST having its own copy of it.
  (`#8901 <https://github.com/spacetelescope/jwst/issues/8901>`_)
- Add option to pass in user-defined sky levels (`#9053
  <https://github.com/spacetelescope/jwst/issues/9053>`_)


straylight (spec2 IFU)
----------------------

- Add an additional optional step to the MIRI MRS straylight correction code to
  measure and remove residual cosmic ray showers using information from the
  inter-slice pixels. (`#9126
  <https://github.com/spacetelescope/jwst/issues/9126>`_)


wavecorr (spec2 MOS)
--------------------

- Fixed recording cal_step status for wavecorr for NIRSpec BOTS mode. (`#9128
  <https://github.com/spacetelescope/jwst/issues/9128>`_)


1.17.1 (2025-01-02)
===================

refpix (detector1)
------------------

- Bugfix for the new SIRS reference pixel subtraction. (`#9037
  <https://github.com/spacetelescope/jwst/issues/9037>`_)


tweakreg (image3)
-----------------

- Changed the default values for ``sharplo``, ``sharphi``, ``roundlo``, and
  ``roundhi`` to the values appropriate for the current default algorith for
  source finding in the ``tweakreg`` step. (`#9036
  <https://github.com/spacetelescope/jwst/issues/9036>`_)


1.17.0 (2024-12-20)
===================

General
-------

- Rename default branch to main. (`#8210
  <https://github.com/spacetelescope/jwst/issues/8210>`_)
- Added mypy type checking to CI checks (`#8852
  <https://github.com/spacetelescope/jwst/issues/8852>`_)
- Give regtest okify results unique subdirectories. (`#8885
  <https://github.com/spacetelescope/jwst/issues/8885>`_)
- Include xml and db test data as package data for lib tests. (`#8935
  <https://github.com/spacetelescope/jwst/issues/8935>`_)
- Update minimum required version of crds to allow for "data release style"
  contexts. (`#8950 <https://github.com/spacetelescope/jwst/issues/8950>`_)
- remove ``okify_regtests`` script (move to ``ci_watson``) (`#8957
  <https://github.com/spacetelescope/jwst/issues/8957>`_)
- When blending metadata don't store columns containing all missing value
  (nans). (`#8958 <https://github.com/spacetelescope/jwst/issues/8958>`_)
- Increase asdf upper pin to 5 (`#8966
  <https://github.com/spacetelescope/jwst/issues/8966>`_)


Documentation
-------------

- use ``towncrier`` to handle change log entries (`#8671
  <https://github.com/spacetelescope/jwst/issues/8671>`_)
- Mention possible need to provide package name to strun when using aliases.
  (`#8926 <https://github.com/spacetelescope/jwst/issues/8926>`_)


``stpipe``
----------

- Add warning that ``Step.__call__`` is deprecated. (`#8761
  <https://github.com/spacetelescope/jwst/issues/8761>`_)
- Remove all uses of Step.__call__ to allow it's deprecation. (`#8945
  <https://github.com/spacetelescope/jwst/issues/8945>`_)


Data Models
-----------

- Remove memory-saving options from ModelContainer (`#8831
  <https://github.com/spacetelescope/jwst/issues/8831>`_)
- Update ModelLibrary to use meta.asn.exptype instead of meta.exptype. (`#8918
  <https://github.com/spacetelescope/jwst/issues/8918>`_)


Associations
------------

- Add mosaic association candidates to list of level three candidate types
  requiring members from more than one observation (`#8843
  <https://github.com/spacetelescope/jwst/issues/8843>`_)


Scripts
-------

- Remove the outdated schema_editor script. (`#8909
  <https://github.com/spacetelescope/jwst/issues/8909>`_)


Pipeline
--------

- Fixed a bug leading to incorrect area extensions, and sometimes crashes, in
  the coron3 pipeline (`#8907
  <https://github.com/spacetelescope/jwst/issues/8907>`_)
- Add 'mbsub' to the list of known suffixes, for ``master_background``
  correction in ``calwebb_spec3``. (`#8927
  <https://github.com/spacetelescope/jwst/issues/8927>`_)
- Transfer wcsinfo metadata to new MultiSlitModel created during
  ``calwebb_spec2`` processing of NIRSpec MSA data. (`#8947
  <https://github.com/spacetelescope/jwst/issues/8947>`_)


ami_analyze / ami_normalize / ami_average (ami3)
------------------------------------------------

- Change how AMI observables are averaged: average fringe quantities before
  calculating additional observables. Update their error calculation: use
  covariance of amplitudes/phases (and derived quantities) and standard error
  of the mean. Code now expects an ASDF filename string for user-supplied
  affine2d and bandpass input arguments. Example file creation in
  documentation. (`#8846
  <https://github.com/spacetelescope/jwst/issues/8846>`_)
- Use mask and pupil geometry constants from NRM reference file, and apply
  affine distortion from commissioning to LG model as default. (`#8974
  <https://github.com/spacetelescope/jwst/issues/8974>`_)


assign_wcs (image2, spec2)
--------------------------

- Use the range of points in the TabularModel to adjust the bounding_box in a
  MIRI LRS FIXEDSLIT observation.
  Ignore the bounding_box in running the inverse WCS transform when computing
  crpix. (`#8554 <https://github.com/spacetelescope/jwst/issues/8554>`_)
- Catch NaN values in msa tables for source positions in slit and replace with
  slit center. (`#8874 <https://github.com/spacetelescope/jwst/issues/8874>`_)
- Use pixel vertices to define s_region instead of pixel centers." (`#8897
  <https://github.com/spacetelescope/jwst/issues/8897>`_)
- Fix all bounding box assignments to wcs objects so that they are correctly
  and
  specifically assigned as order ``F`` boxes. This ensures consistency with the
  assumptions made by GWCS for bounding boxes. (`#8963
  <https://github.com/spacetelescope/jwst/issues/8963>`_)
- Fix negative SHUTTRID values under numpy 2 (`#8978
  <https://github.com/spacetelescope/jwst/issues/8978>`_)


background (image2, spec2)
--------------------------

- Fixed crash when combining full and subarray observations for background
  subtraction. (`#8787 <https://github.com/spacetelescope/jwst/issues/8787>`_)
- Apply bitwise operations in correct order when counting good pixels in the
  background mask during WFSS background subtraction. (`#8916
  <https://github.com/spacetelescope/jwst/issues/8916>`_)
- Compute scaling for WFSS background subtraction using error-weighted mean
  (`#8990 <https://github.com/spacetelescope/jwst/issues/8990>`_)


combine_1d (spec3)
------------------

- Fix wavelength sort order for single input spectrum. (`#8927
  <https://github.com/spacetelescope/jwst/issues/8927>`_)


cube_build (spec2 IFU, spec3)
-----------------------------

- For moving-target IFU data, set RA, Dec header information of s3d products
  according to the mean of input models instead of the first input model.
  (`#8911 <https://github.com/spacetelescope/jwst/issues/8911>`_)
- Tweak the cube_build spaxel debugging option to provide filename info and
  match outputs to the stated ordering. (`#8913
  <https://github.com/spacetelescope/jwst/issues/8913>`_)


emicorr (detector1 MIR)
-----------------------

- Removed the interleaved noise array and do interleaving of noise and
  subtraction in-place to avoid creating 2 arrays of equal dimensions to data.
  (`#8849 <https://github.com/spacetelescope/jwst/issues/8849>`_)


extract_1d (spec2, spec3)
-------------------------

- Refactor the core extraction algorithm and aperture definition modules for
  slit and slitless extractions, for greater efficiency and maintainability.
  Extraction reference files in FITS format are no longer supported. Current
  behavior for extractions proceeding from extract1d reference files in JSON
  format is preserved, with minor improvements: DQ arrays are populated and
  error propagation is improved for some aperture types. (`#8961
  <https://github.com/spacetelescope/jwst/issues/8961>`_)
- Set order 2 weights to 1.0 for NIRISS SOSS SUBSTRIP96 data to avoid a
  spurious flux drop in spectra around 1.5um. (`#8983
  <https://github.com/spacetelescope/jwst/issues/8983>`_)


firstframe (detector1 MIR)
--------------------------

- Update the firstframe step to optionally not flag when a ramp saturates in
  group 3 (`#8952 <https://github.com/spacetelescope/jwst/issues/8952>`_)


jump (detector1)
----------------

- Add maximum_shower_amplitude parameter to MIRI cosmic rays showers routine
  to fix accidental flagging of bright science pixels. (`#8890
  <https://github.com/spacetelescope/jwst/issues/8890>`_)


master_background (spec2 MOS, spec3)
------------------------------------

- Include resample, pixel_replace and extract_1d into MOS background pipeline
  (`#8847 <https://github.com/spacetelescope/jwst/issues/8847>`_)
- Fix ModelContainer handling for user background input. (`#8927
  <https://github.com/spacetelescope/jwst/issues/8927>`_)
- Added pixel-to-pixel sigma clipping on input backgrounds in the NIRSpec MOS
  master_background_mos step.  Added option to median filter master background
  spectrum in both the master_background and master_background_mos steps.
  (`#8932 <https://github.com/spacetelescope/jwst/issues/8932>`_)


outlier_detection (image3, tso3, spec3, coron3)
-----------------------------------------------

- Fix a bug that caused intermediate files to conflict for different slits when
  a MultiSlitModel was processed. (`#8782
  <https://github.com/spacetelescope/jwst/issues/8782>`_)
- Decrease the amount of file I/O required to compute the median when in_memory
  is set to False. (`#8782
  <https://github.com/spacetelescope/jwst/issues/8782>`_)
- For slit spectra, threshold outliers with a median error across exposures
  instead of input error from the exposure itself. (`#8828
  <https://github.com/spacetelescope/jwst/issues/8828>`_)
- Moved median computers out of the jwst repository and into stcal. (`#8840
  <https://github.com/spacetelescope/jwst/issues/8840>`_)
- Update documentation to clarify the interaction between pipeline-level and
  step-level ``--in_memory`` flags. (`#8851
  <https://github.com/spacetelescope/jwst/issues/8851>`_)
- Avoid modifying input and saving duplicate files when resample_data=False.
  (`#8853 <https://github.com/spacetelescope/jwst/issues/8853>`_)
- Remove deprecated nlow and nhigh parameters from outlier detection step.
  (`#8870 <https://github.com/spacetelescope/jwst/issues/8870>`_)
- reorganize outlier detection documentation (`#8880
  <https://github.com/spacetelescope/jwst/issues/8880>`_)


refpix (detector1)
------------------

- Implemented SIRS algorithm instead of running median for side pixels of NIR
  full-frame data. Running median is still default. (`#8726
  <https://github.com/spacetelescope/jwst/issues/8726>`_)


resample (image2, image3, coron3)
---------------------------------

- Ignore the bounding_box in the inverse WCS transform in reproject. (`#8554
  <https://github.com/spacetelescope/jwst/issues/8554>`_)
- Permit creating drizzled models one at a time in many-to-many mode. (`#8782
  <https://github.com/spacetelescope/jwst/issues/8782>`_)
- Updated resample code to support the new ``drizzle`` API, see
  https://github.com/spacetelescope/drizzle/pull/134 for more details. (`#8866
  <https://github.com/spacetelescope/jwst/issues/8866>`_)
- Use s_region list to calculate output footprint instead of re-computing via
  WCS transforms (`#8893
  <https://github.com/spacetelescope/jwst/issues/8893>`_)
- Removed allowed_memory parameter and DMODEL_ALLOWED_MEMORY environment
  variable (`#8975 <https://github.com/spacetelescope/jwst/issues/8975>`_)


resample_spec (spec2 MOS, spec3)
--------------------------------

- Update NIRSpec spectral resampling to add a missing correction factor in
  resampled WCS tangent plane transformation. (`#8908
  <https://github.com/spacetelescope/jwst/issues/8908>`_)


rscd (detector1 MIR)
--------------------

- Updated RSCD step to work on segmented data (`#8946
  <https://github.com/spacetelescope/jwst/issues/8946>`_)


skymatch (image3)
-----------------

- Ignore the bounding_box of an observation when computing sky statistics.
  (`#8554 <https://github.com/spacetelescope/jwst/issues/8554>`_)
- Resolve warnings emitted by NumPy 2 when running skymatch. (`#8892
  <https://github.com/spacetelescope/jwst/issues/8892>`_)


1.16.1 (2024-10-30)
===================

resample_spec
-------------

- Update NIRSpec spectral resampling to add a missing correction factor in resampled
  WCS tangent plane transformation. [#8908]

1.16.0 (2024-09-20)
===================

align_refs
----------

- Compute alignment shifts from the first integration of the science exposure only. [#8643]

- Fixed a bug where the aligned PSF was being saved as a 4-D array with the first axis being
  identical; now it is saved as a 3-D array. [#8747]

ami_average
-----------

- Fix error in step spec that prevents step creation. [#8677]

assign_mtwcs
------------

- Step now uses ``ModelLibrary`` to handle accessing models consistently
  whether they are in memory or on disk. [#8683]

assign_wcs
----------

- Moved ``update_s_region_imaging``, ``update_s_region_keyword``, and ``wcs_from_footprints``
  into stcal. [#8624]

- Add helper functions to copy only the necessary parts of the WCS so that
  these parts can be used within loops, avoiding copying the full WCS within
  a loop [#8793]

associations
------------

- Restored slit name to level 3 product names for NIRSpec BOTS and background
  fixed slit targets. [#8699]

- Update warning message about use of paths in associations. [#8752]

- Remove ``MultilineLogger`` and no longer set it as the default logger. [#8781]

- Excluded nearby background candidates from NIRSpec fixed slit associations
  for S1600A1 with 5 point dithers, to reduce overlap between background nods
  and science exposure. [#8744]

- Added association rule for level 3 image mosaic candidates. [#8798]

badpix_selfcal
--------------

- Subtract pedestal dark when constructing min array across selfcal exposures
  for MIRI MRS data. [#8771]

calwebb_coron3
--------------

- Tighten tolerance of psf alignment. [#8717]

calwebb_detector1
-----------------

- Added the optional ``clean_flicker_noise`` step between ``jump`` and
  ``ramp_fit``. [#8669]

change_migration
----------------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

clean_flicker_noise
-------------------

- Implemented this new optional step to clean transient flicker noise (e.g. 1/f noise)
  from group images in ramp data. [#8669]

cube_build
----------

- Removed direct setting of the ``self.skip`` attribute from within the step
  itself. [#8600]

- Fixed a bug when ``cube_build`` was called from the ``mrs_imatch`` step. [#8728]

- Ensure that NaNs and DO_NOT_USE flags match up in all input data before
  building a cube. [#8557]

- Replaced deep copies of NIRSpec WCS objects within most loops. [#8793]

- Allow the user to provide ra and dec shifts to apply for each file to fine
  tune the WCS. [#8720]

datamodels
----------

- Added ``ModelLibrary`` class to allow passing on-disk models between steps in the
  image3 pipeline. [#8683]

dark_current
------------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

documentation
-------------

- Add changelog to documentation. [#8716]

- Updated description of association keyword ``expname``: including path information
  in addition to the filename is discouraged, but allowed. [#8789]

dq_init
--------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

emicorr
-------

- Fixed a bug where MIRI EMI correction step would return NaNs when it was unable
  to compute a correction. [#8675]

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

extract_1d
----------

- Updated NIRISS SOSS extraction to utilize ``pastasoss``
  rotation solution. [#8763]

first_frame
-----------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

flat_field
----------

- Ensure that NaNs and DO_NOT_USE flags match up in all science, error,
  variance, and DQ extensions for all modes. [#8557]

- Replaced deep copies of NIRSpec WCS objects within most loops [#8793]

gain_scale
----------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

general
-------

- Remove the unused ``stsci.image`` dependency. [#8663]

- Update required stcal version to 1.8.0. [#8706]

- Increase minimum required stpipe. [#8713]

- Increase minimum required stdatamodels. [#8797]

- bump dependency to use ``stcal 1.9.0`` [#8808]

group_scale
-----------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

ipc
---

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

jump
----

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

klip
----

- Allowed klip to ingest a single shifted 3-D PSF model instead of a 4-D structure
  containing one shifted PSF per science integration. [#8747]

lastframe
---------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

linearity
---------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

master_background
-----------------

- Either of ``"background"`` or ``"bkg"`` in slit name now defines the slit
  as a background slit, instead of ``"bkg"`` only. [#8600]

- Replaced deep copies of NIRSpec WCS objects within most loops [#8793]

model_blender
-------------

- Allow incremental blending of models. [#8759]

mrs_imatch
----------

- Added a deprecation warning and set the default to skip=True for the step. [#8728]

msaflagopen
-----------

- Replaced deep copies of NIRSpec WCS objects within most loops. [#8793]

nsclean
-------

- Changed subarray mode from operating on the entire array at once to
  operating on sections of the array and smoothly combining these sections.
  Due to the computational costs of matrix operations, this is a large
  speedup that has little effect on the results. [#8745]

- Merged implementation with the new ``clean_flicker_noise`` step. This step
  can still be called from the ``calwebb_spec2`` pipeline on NIRSpec rate
  data, but it is now deprecated. [#8669]

- Replaced deep copies of NIRSpec WCS objects within most loops. [#8793]

outlier_detection
-----------------

- Fixed failures due to a missing ``wcs.array_shape`` attribute when the
  ``outlier_detection`` step was run standalone using e.g. ``strun`` [#8645]

- Refactored separate modes into submodules instead of inheriting from a base class.
  Moved non-JWST-specific code to stcal. [#8613]

- Fixed file names and output directory for intermediate resampled spectral
  images. Intermediate files now have suffix ``outlier_s2d`` and are saved to
  the output directory alongside final products. [#8735]

- For imaging modes, step now uses ``ModelLibrary`` to handle accessing models consistently
  whether they are in memory or on disk. [#8683]

- Ensure that NaNs and DO_NOT_USE flags match up in all output science, error,
  variance, and DQ extensions. [#8557]

pathloss
--------

- Ensure that NaNs and DO_NOT_USE flags match up in all output science, error,
  variance, and DQ extensions. [#8557]

- Replaced deep copies of NIRSpec WCS objects within most loops [#8793]

persistence
-----------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

photom
------

- Ensure that NaNs and DO_NOT_USE flags match up in all output science, error,
  variance, and DQ extensions. [#8557]

- Replaced deep copies of NIRSpec WCS objects within most loops. [#8793]

pipeline
--------

- Updated ``calwebb_image3`` to use ``ModelLibrary`` instead of ``ModelContainer``, added
  optional ``on_disk`` parameter to govern whether models in the library should be stored
  in memory or on disk. [#8683]

- Updated ``calwebb_spec2`` to run ``nsclean`` on NIRSpec imprint and background
  association members. [#8786, #8809]

- Updated ``calwebb_spec3`` to not save the ``pixel_replacement`` output by default.[#8765]

- Replaced deep copies of NIRSpec WCS objects within most loops. [#8793]

pixel_replace
-------------

- Replaced deep copies of NIRSpec WCS objects within most loops. [#8793]

ramp_fitting
------------

- Moved the read noise variance recalculation for CHARGELOSS flagging to the C
  implementation, when the algorithm is ``OLS_C``. [#8697, spacetelescope/stcal#278]

- Updated the flow of the detector 1 pipeline when selecting the ``LIKELY`` algorithm
  for ramp fitting.  The ramps must contain a minimum number of groups (4).[#8631]

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

refpix
------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

regtest
-------

- Added memory usage test for Detector1 pipeline. [#8676]

resample
--------

- Fixed a typo in ``load_custom_wcs`` from ``array_shape`` to ``pixel_shape`` and
  changed to use values in the top-level ASDF structure if the values in the WCS
  are ``None``. [#8698]

- Step now uses ``ModelLibrary`` to handle accessing models consistently
  whether they are in memory or on disk. [#8683]

- Ensure that NaNs and DO_NOT_USE flags match up in all input data before
  resampling. [#8557]

reset
-----

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

resample_spec
-------------

- Modified the output NIRSpec spectral WCS to sample the input data linearly in sky
  coordinates, rather than slit coordinates, in order to conserve spectral
  flux in default reductions. [#8596]

- Updated handling for the ``pixel_scale_ratio`` parameter to apply only to the
  spatial dimension, to match the sense of the parameter application to the
  documented intent, and to conserve spectral flux when applied. [#8596, #8727]

- Implemented handling for the ``pixel_scale`` parameter, which was previously
  ignored for spectral resampling. [#8596]

- Fixed a bug resulting in incorrect output slit coordinates for NIRSpec moving
  targets in the ``calwebb_spec3`` pipeline. [#8596]

- Separate ``resample_spec`` step parameters from ``resample`` step parameters
  so that the spectral resampling step only exposes parameters that are appropriate
  for spectral data. [#8622]

- Ensure that NaNs and DO_NOT_USE flags match up in all input data before
  resampling. [#8557]

rscd
----

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

saturation
----------

- Add option for using the readout pattern information to improve saturation flagging
  in grouped data. [#8731]

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

scripts
-------

- Removed many non-working and out-dated scripts. Including
  many scripts that were replaced by ``strun``. [#8619]

set_telescope_pointing
----------------------

- Replace usage of ``copy_arrays=True`` with ``memmap=False`` [#8660]

skymatch
--------

- Step now uses ``ModelLibrary`` to handle accessing models consistently
  whether they are in memory or on disk. [#8683]

stpipe
------

- Removed setting of the ``self.skip`` attribute in the ``record_step_status()`` function;
  added a ``query_step_status()`` function to use as an alternative to checking
  ``self.skip``. [#8600]

- Log jwst version at end of ``Step.run``. [#8769]

superbias
---------

- Removed unnecessary copies, and created a single copy at step.py level. [#8676]

tso_photometry
--------------

- Replaced photutils.aperture do_photometry with photutils.ApertureStats to remove NaNs
  when performing TSO photometry for non SUB64 WLP8 pupil data. For SUB64 WLP8 changed
  summing data in the aperture to use np.nansum to ignore NaNs. [#8672]

tweakreg
--------

- Updated requirement for ``tweakwcs`` to version ``0.8.8`` which fixes a crash
  in the ``tweakreg`` step due to a ``MalformedPolygonError`` exception being
  raised by the ``spherical_geometry`` package for some data
  sets. [#8657, spacetelescope/tweakwcs#205]

- Moved all realignment methods to stcal. [#8624]

- Removed direct setting of the ``self.skip`` attribute from within the step
  itself. [#8600]

- Step now uses ``ModelLibrary`` to handle accessing models consistently
  whether they are in memory or on disk. [#8683]

1.15.1 (2024-07-08)
===================

ramp_fitting
------------

- Fix bugs in the C algorithm Poisson variance calculation when provided with an average dark current. [stcal#269]

- Use the C extension with multiprocessing. [stcal#268]


1.15.0 (2024-06-26)
===================

ami
---

- Replaced deprecated ``np.mat()`` with ``np.asmatrix()``. [#8415]

- Allow ``ami_analyze`` to run on ``cal`` files. [#8451]

assign_wcs
----------

- Change MIRI LRS WCS code to handle the tilted trace via a centroid shift as a function
  of pixel row rather than a rotation of the pixel coordinates.  The practical impact is
  to ensure that iso-lambda is along pixel rows after this change. [#8411]

- Fixed test for NIRCam TSGRISM mode. [#8449]

- Move the assigned source position for dedicated NIRSpec MOS background slits from the
  lower left corner of the slit to the middle of the slit. [#8461]

- Updated the routines that load NIRSpec MOS slit and source data from the MSA meta
  data file to properly handle background and virtual slits, and assign appropriate
  meta data to them for use downstream. [#8442, #8533]

- Update default parameters to increase the accuracy of the SIP approximation
  in the output FITS WCS. [#8529]

- Update MIRI LRS WCS code to introduce an intermediate alpha-beta slit reference frame
  between pixel coordinates and the v2/v3 frame. [#8475]

- Added handling for fixed slit sources defined in a MSA metadata file, for combined
  NIRSpec MOS and fixed slit observations. Slits are now appended to the data
  product in the order they appear in the MSA file. [#8467]

associations
------------

- Ensure NRS IFU exposures don't make a spec2 association for grating/filter combinations
  where the nrs2 detector isn't illuminated.  Remove dupes in mkpool. [#8395]

- Match NIRSpec imprint observations to science exposures on mosaic tile location
  and dither pointing, ``MOSTILNO`` and ``DITHPTIN``. [#8410]

- Updated Level3 rules for new handling of NIRSpec MOS source_id formatting when
  constructing output file names. [#8442]

- Added default values for new non-header keywords (``MOSTILNO`` and ``DITHPTIN``)
  to the default values in the ``asn_make_pool`` script. [#8508]

- Create WFSS Pure-Parallel associations. [#8528]

- Add NIRSpec optical path constraints for TSO associations. [#8537]

- Exclude NIRISS SOSS data taken with uncalibrated filter F277W from spec2 and
  tso3 associations. [#8549]

background_subtraction
----------------------

- Clarified MIRI MRS default/optional background subtraction steps in the
  documentation pages.  [#8582]

badpix_selfcal
--------------

- Added new optional step ``badpix_selfcal`` to the spec2 pipeline to self-calibrate
  bad pixels in IFU data. [#8500]

combine_1d
----------

- Fix weights for combining errors from 1D spectra. [#8520]

dark_current
------------

- Add log info message when specifying an average_dark_current for noise calculations.
  [#8425]

documentation
-------------

- Added docs for the NIRSpec MSA metadata file to the data products area of RTD.
  [#8399]

- Added documentation for multiprocessing. [#8408]

- Added documentation for NIRCam GRISM time series pointing offsets. [#8449]

emicorr
--------

- Improved running time by introducing a new parameter, use_n_cycles, that can
  be modified by the user and has a default of 3. Now the user can either provide
  the number of integrations to phase or the number of cycles to calculate the
  number of integrations necessary to phase. Additionally fix a bug in applying
  emicorr to data with nints > 1, and improve runtime in the phase amplitude
  loop. [#8589]

exp_to_source
-------------

- Modified slit sorting to use ``source_name`` as the key, rather than ``source_id``,
  in order to support changes in ``source_id`` handling for NIRSpec MOS exposures
  that contain background and virtual slits. [#8442]

- Update the top-level model exposure type from the slit exposure type,
  to support processing for combined NIRSpec MOS and fixed slit
  observations. [#8467]

extract_1d
----------

- Added a hook to bypass the ``extract_1d`` step for NIRISS SOSS data in
  the F277W filter with warning. [#8275]

- Replaced deprecated ``np.trapz`` with ``np.trapezoid()``. [#8415]

- Fix a crash in ``extract_1d`` encountered when multiple background or source
  regions are specified and the lower and upper limits for one of them are
  outside the valid area for some data range. [#8433]

- Correct the output slit name for non-primary slit extractions in the
  spec3 pipeline, for NIRSpec fixed slit mode. [#8470]

- Add ``ifu_covar_scale`` parameter to help correct for IFU cube covariance. [#8457]

- Add propagation of uncertainty when annular backgrounds are subtracted
  from source spectra during IFU spectral extraction. [#8515]

- Add propagation of background uncertainty when background is subtracted from
  source spectra during non-IFU spectral extraction. [#8532]

- Fix error in application of aperture correction to variance arrays. [#8530]

- Fix error in ``_coalesce_bounds`` that returned incorrect spectral or background
  extraction region when one set of pixel limits is entirely contained within
  another [#8586]

- Removed a check for the primary slit for NIRSpec fixed slit mode:
  all slits containing point sources are now handled consistently,
  whether they are marked primary or not. [#8467]

- Added functionality to the phase-based aperture correction object to support
  reuse of aperture correction objects across multiple integrations. [#8609]

- Changed extract.py to attempt to tabulate and reuse an aperture correction
  object in integrations after the first one.  This can save a very large
  amount of time in BOTS reductions. [#8609]

extract_2d
----------

- Added handling for NIRCam GRISM time series pointing offsets. [#8449]

- Added support for slit names that have string values instead of integer
  values, necessary for processing combined NIRSpec MOS and fixed slit
  data products. [#8467]

- Assign slit ``source_xpos`` and ``source_ypos`` attributes here instead of
  in ``wavecorr`` for NIRSpec FS data. [#8569]

flat_field
----------

- Update the flatfield code for NIRSpec IFU data to ensure that SCI=ERR=NaN and
  DQ has the DO_NOT_USE flag set outside the footprint of the IFU slices [#8385]

- Update NIRSpec flatfield code for all modes to ensure SCI=ERR=NaN wherever the
  DO_NOT_USE flag is set in the DQ array. [#8463]

- Updated the NIRSpec flatfield code to use the new format of the ``wavecorr``
  wavelength zero-point corrections for point sources.  [#8376]

- Removed a check for the primary slit for NIRSpec fixed slit mode:
  all slits containing point sources are now handled consistently,
  whether they are marked primary or not. [#8467]

general
-------

- Require numpy<2.0. [#8565]

- Removed deprecated stdatamodels model types ``DrizProductModel``,
  ``MIRIRampModel``, and ``MultiProductModel``. [#8388]

- Increase minimum required scipy. [#8441]

- Increase minimum required stdatamodels and stpipe. [#8592]

- build with Numpy 2.0 release candidate to address ABI changes [#8527]

lib
---

- Updated the ``wcs_utils.get_wavelength`` to use the new format
  of the ``wavecorr`` wavelength zero-point corrections for point
  sources in NIRSpec slit data. [#8376]

master_background
-----------------

- Removed a check for the primary slit for NIRSpec fixed slit mode:
  all slits containing point sources are now handled consistently,
  whether they are marked primary or not. [#8467]

- Disabled support for master background correction for NIRSpec MOS
  slits in the ``master_background``, called in ``calwebb_spec3``.
  Master background correction for MOS mode should be performed
  via ``master_background_mos``, called in ``calwebb_spec2``. [#8467]

- Use zero values for master background outside the background
  wavelength range instead of NaN to avoid NaN-ing out entire
  sets of science data when backgrounds are missing. [#8597]


master_background_mos
---------------------

- Updated check for NIRSpec MOS background slits to use new naming convention:
  ``slit.source_name`` now contains the string "BKG" instead of
  "background". [#8533]

nsclean
-------

- Improved run time of NSClean.fit() by using a vector rather than a large,
  sparse matrix to perform linear algebra operations with a diagonal weight
  matrix. [#8547]

- Added a check for combined NIRSpec MOS and fixed slit products: if fixed
  slits are defined in a MOS product, the central fixed slit quadrant
  is not automatically masked. [#8467]

outlier_detection
-----------------

- Add association id to ``outlier_i2d`` intermediate filenames. [#8418]

- Pass the ``weight_type`` parameter to all resampling function calls so that
  the default weighting can be overridden by the input step parameter. [#8290]

- Remove unused ``OutlierDetectionScaledStep``,
  ``OutlierDetectionStackStep``, ``outlierpars`` reference file handling,
  and ``scale_detection`` (an unused argument). [#8438]

- Intermediate output files are now correctly removed after the step has
  finished, unless save_intermediate_results is True. This PR also addressed
  the _i2d files not being saved in the specified output directory. [#8464]

- Removed the setting of ``self.skip = True`` when the step gets skipped (due to
  inappropriate inputs), so that the step still executes when called again
  while processing a list of multiple sources. [#8442]

- Added tests for changes made in #8464. [#8481]

- Added the option to use a rolling median instead of a simple median
  to detect outliers in TSO data, with user-defined
  rolling window width via the ``rolling_window_width`` parameter. [#8473]

- Fixed a bug that led to small total flux offsets between input and blotted
  images if the nominal and actual wcs-computed pixel areas were different. [#8553]

- Deprecate ``nlow`` and ``nhigh`` parameters, which no longer have an effect. [#8603]

- Fix errors in documentation describing arguments. [#8603]

- Re-enabled saving of blot models when ``save_intermediate_results`` is True. [#8758]

- Fixed a bug that caused different results from the median calculation when the
  ``in_memory`` parameter was set to `True` vs `False`. [#8777]

pathloss
--------

- Updated pathloss calculations for NIRSpec fixed slit mode to use the appropriate
  wavelengths for point and uniform sources if the ``wavecorr`` wavelength
  zero-point corrections for point sources have been applied. [#8376]

photom
------

- Ensure that NaNs in MRS photom files are not replaced with ones by
  pipeline code for consistency with other modes [#8453]

- Removed a check for the primary slit for NIRSpec fixed slit mode:
  all slits containing point sources are now handled consistently,
  whether they are marked primary or not. [#8467]

- Added a hook to bypass the ``photom`` step when the ``extract_1d`` step
  was bypassed for non-TSO NIRISS SOSS exposures. [#8575]


pipeline
--------

- Fixed a bug in the ``calwebb_spec2`` and ``calwebb_image2`` pipelines
  that was causing them not to respect the ``output_file`` parameter. [#8368]

- Removed unused ``scale_detection`` argument from ``calwebb_tso3``
  pipeline. [#8438]

- Updated the ``calwebb_spec3`` pipeline handling of NIRSpec MOS inputs, to
  comply with the new scheme for source ("s"), background ("b"), and
  virtual ("v") slits and the construction of output file names for each
  type. [#8442]

- Added new optional step ``badpix_selfcal`` to the ``calwebb_spec2`` to self-calibrate
  bad pixels in IFU data. [#8500]

- Added ``calwebb_spec2`` pipeline handling for combined NIRSpec MOS and
  fixed slit observations. Steps that require different reference files
  for MOS and FS are run twice, first for all MOS slits, then for all
  FS slits. Final output products (``cal``, ``s2d``, ``x1d``) contain the
  combined products. [#8467]

- Added a hook to skip ``photom`` step when the ``extract_1d`` step was skipped
  for NIRISS SOSS data [#8575].

- Added hook to the ``calwebb_tso3`` pipeline to skip all subsequent steps
  if the ``extract_1d`` step is skipped. [#8583]

pixel_replace
-------------

- Moved pixel_replace in the calwebb_spec2 pipeline and added it to the calwebb_spec3
  pipeline. In both pipelines it is now executed immediately before resample_spec/cube_build. [#8409]

- Added estimated errors and variances for replaced pixels, following the
  interpolation scheme used for the data. [#8504]

ramp_fitting
------------

- Changed the data type for several variables in ramp_fitting
  to use uint16 instead of uint8, in order to avoid potential
  overflow/wraparound problems. [#8377]

- Changed the spec for ramp fitting that allows for selecting
  the algorithm "OLS" to use the python implementation of ramp
  fitting or "OLS_C" to use the C extension implementation of
  ramp fitting. [#8503]

- Made "OLS_C" the default algorithm for ramp fitting. [#8607]

refpix
------

- Use ``double`` for fft filter coefficients to improve compatibility
  across system. [#8512]

resample
--------

- Remove sleep in median combination added in 8305 as it did not address
  the issue in operation [#8419]

- Update variance handling to propagate resampled variance components with
  weights that match the science ``weight_type``. [#8437]

- Change ``fillval`` parameter default from INDEF to NaN [#8488]

- Removed the use of the ``drizpars`` reference file [#8546]

resample_spec
-------------

- Populate the wavelength array in resampled ``Slit`` and ``MultiSlit`` models. [#8374]

- Change ``fillval`` parameter default from INDEF to NaN [#8488]

- Fix a bug resulting in large WCS errors in the resampled image's WCS
  when the slit was closely aligned with the RA direction
  sky. [#8511]

- Removed the use of the ``drizpars`` reference file [#8546]

- Fix a bug resulting in incorrect output spectral WCS for NIRSpec data when
  the first input data set is filled with zero or NaN. [#8562]

residual_fringe
---------------

- Use DQ plane to exclude pixels marked as DO_NOT_USE in correction. [#8381]

srctype
-------

- Reset ``source_xpos`` and ``source_ypos`` values to zero for extended sources
  in NIRSpec FS data to enable assigning those attributes in ``extract_2d``. [#8569]

saturation
----------

- Adds a check for saturation bias in group 2 for IRS2 mode nframes > 1. [#8593]

tweakreg
--------

- Output source catalog file now respects ``output_dir`` parameter. [#8386]

- Improved how a image group name is determined. [#8426]

- Refactor step to work towards performance improvements. [#8424]

- Changed default settings for ``abs_separation`` parameter for the ``tweakreg``
  step to have a value compatible with the ``abs_tolerance`` parameter. [#8445]

- Improve error handling in the absolute alignment. [#8450, #8477]

- Change code default to use IRAF StarFinder instead of
  DAO StarFinder. [#8487]

- Add new step parameters to control SIP approximation in the output FITS WCS,
  matching the default values used in the ``assign_wcs`` step. [#8529]

- Added a check for ``(abs_)separation`` and ``(abs_)tolerance`` parameters
  that ``separation`` > ``sqrt(2) * tolerance`` that will now log an error
  message and skip ``tweakreg`` step when this condition is not satisfied and
  source confusion is possible during catalog matching. [#8476]

wavecorr
--------

- Changed the NIRSpec wavelength correction algorithm to include it in slit WCS
  models and resampling.  Fixed the sign of the wavelength corrections. [#8376]

- Added a check for fixed slits that already have source position information,
  assigned via a MSA metafile, for combined NIRSpec MOS and fixed slit processing.
  Point source position is calculated from dither offsets only for standard
  fixed slit processing. [#8467]

- Assign slit ``source_xpos`` and ``source_ypos`` attributes in ``extract_2d``
  instead of in ``wavecorr`` for NIRSpec FS data. [#8569]

wfss_contam
-----------

- Fixed flux scaling issue in model contamination image by adding background
  subtraction and re-scaling fluxes to respect wavelength oversampling. [#8416]


1.14.0 (2024-03-29)
===================

ami
---

- Replaced use of deprecated ``scipy.integrate.simps``
  with ``scipy.integrate.simpson``. [#8320]

- Overhaul of AMI processing. See documentation for full details. [#7862]

- Additional optional input arguments for greater user processing flexibility.
  See documentation for details. [#7862]

- Bad pixel correction applied to data using new NRM reference file to calculate
  complex visibility support (M. Ireland method implemented by J. Kammerer). [#7862]

- Make ``AmiAnalyze`` and ``AmiNormalize`` output conform to the OIFITS standard. [#7862]

- Disable ``AmiAverage`` step. [#7862]

associations
------------

- Updated the level-2 rules for handling NIRSpec MOS nods that include
  sub-pixel dithers, so that only exposures from other nod positions
  are used as background members in "spec2" associations. [#8184]

- Isolate candidate processing into their own pools [#8227]

- Update the level-3 rules for "tso3" associations so that NIRISS SOSS
  exposures with NINTS=1 are excluded. [#8359]

- Removed blanket warning ignore for duplicate level 2 associations. [#8320]

background
----------

- Updated to allow multi-integration (rateints) background exposures to have
  a different value of NINTS than the science exposure. [#8326]

charge_migration
----------------

- Updated the CHARGELOSS flagging.  In an integration ramp, the first group in
  the SCI data is found that is above the CHARGELOSS threshold and not flagged
  as DO_NOT_USE.  This group, and all subsequent groups, are then flagged as
  CHARGELOSS and DO_NOT_USE.  The four nearest pixel neighbor are then flagged
  in the same group. [#8336]

- Added warning handler for expected NaN and inf clipping in the
  ``sigma_clip`` function. [#8320]

cube_build
----------

- Add a warning message to log if no valid data is found on the detector. [#8220]

dark_current
------------

- Adds new parameter ``average_dark_current``, either from step params or
  pulled from dark reference file, and stores in RampModel for use downstream
  in ``RampFitStep``. [#8302]

datamodels
----------

- Fixed a bug in the ``ModelContainer`` data model, due to which the ``models_grouped``
  property would return opened data models instead of file names. [#8191]

- Removed ``test_all_datamodels_init`` test, which is a duplicate of a test in
  ``stdatamodels``. [#8320]

documentation
-------------

- Remove ``sphinx-asdf`` fix issue where menu does not scroll. [#8196]

- Fixed small typo in ``user_documentation`` docs. [#8178]

- Added additional information for the ``scale`` and ``snr`` parameters
  in the ``outlier_detection`` step docs. [#8177]

- Updated installation instructions to include a warning that Python<=3.11
  must be used. [#8200]

- Change docs theme to ``sphinx-rtd-theme`` [#8224]

- Reorganized ``jump`` and ``ramp_fitting`` step docs content that's split between
  the jwst and stcal repos. [#8253]

- Correct the names of parameter options ``usigma`` and ``lsigma`` for ``sky_match``. [#8356]

- Updated ``outlier_detection`` for IFU data to explain the method more clearly. [#8360]

- Adds documentation on the 1-D residual fringe correction for MIRI MRS data that is done in ``extract_1d``. [#8371]

emicorr
-------

- Set skip=True by default in the code, to be turned on later by a parameter
  reference file. [#8171]

- Step is skipped when no reference file is found and to add a parameter to
  allow the user to run the step for given frequencies with an on-the-fly
  generated reference file. [#8270]

- Fixed bug for finding correction data for subarray FULL. [#8375]

exp_to_source
-------------

- Fixed a bug for multislit data that bunit values, model_type and wcsinfo was
  was being overwritten with the top multispec model values. [#8294]

extract_1d
----------

- Fixed a bug in the calling of optional MIRI MRS 1d residual fringe
  correction that could cause defringing to fail in some cases. [#8180]

- Added a hook to bypass the ``extract_1d`` step for NIRISS SOSS data in
  the FULL subarray with warning. [#8225]

- Fixed a bug in the ATOCA matrix solve for NIRISS SOSS that would cause failures on
  good input data in some cases. [#8273]

- Added a trap in the NIRISS SOSS ATOCA algorithm for cases where nearly all
  pixels in the 2nd-order spectrum are flagged and would cause the step
  to fail. [#8265]

- Fixed ifu auto-centroiding to only use wavelengths shortward of 26 microns
  to avoid failures for moderate-brightness sources due to extremely low
  throughput at the long wavelength end of MRS band 4C. [#8199]

- Replaced instances of deprecated interp2d with
  RectBivariateSpline in ``apply_apcorr``. [#8291]

- Added saving the extraction aperture x/y limits for slit-like modes to
  keywords in the output header. [#8278]

- Fixed deprecated conversions of single-element numpy arrays to scalar
  in ``apply_apcorr``. [#8320]

- Increased specificity of warning filters in ``atoca`` and ``soss_centroids``. [#8320]

extract_2d
----------

- Fixed crash when user provides an integer value for the ``slit_name`` argument,
  by converting to a string. This change had been done in #8108, but it got undone
  by another PR. [#8272]

general
-------

- Update minimum required photutils version to 1.5.0 [#8211]

- Update minimum required stdatamodels version to include 1.10.0 [#8322]

- Update minimum required gwcs version to include 0.21.0 [#8337]

- Remove unused asdf-transform-schemas dependency [#8337]

- Replaced all instances of pytest ``tmpdir`` and ``tmpdir_factory``
  fixtures with ``tmp_path`` and ``tmp_path_factory``. [#8327]

- Replaced the ``_jail`` fixture from ``ci_watson`` with custom
  ``tmp_cwd`` to enforce ``no:legacypath`` in the CI tests. [#8327]

- Renamed the ``jail`` fixture with ``tmp_cwd_module``. [#8327]

- Replaced deprecated ``tool.ruff.ignore`` and ``tool.ruff.per-file-ignores``
  with ``tool.ruff.lint.ignore`` and ``tool.ruff.lint.per-file-ignores``. [#8320]

jump
----

- Add parameters that control the flagging of saturated cores of snowballs in
  the next integration. [#8303]

- Removed a unit test in ``jump`` that was moved to STCAL to decrease
  the coupling of the two repos. [#8319]

- To improve performance an additional parameter to the jump step was added
  that sets the threshold number of differences above which iterative flagging
  of one CR at a time is turned off. [#8304]

lib
---

- Updated ``set_velocity_aberration`` to use datamodels instead of `astropy.io.fits` for opening
  and manipulating input files. [#8285]

- Added new function set_nans_to_donotuse in ``lib.basic_utils`` to
  check the science data array for NaN values and check if they have
  a DQ flag of DO_NOT_USE, or set it if not. [#8292]

outlier_detection
-----------------

- Removed ``grow`` from the ``outlier_detection`` step parameters,
  because it's no longer used in the algorithms. [#8190]

- Fixed bug in removing intermediate files, so that the search for intermediate
  files does not rely on the input files having a "cal" suffix, which was causing
  original input files to accidentally get deleted instead of just the intermediate
  files. [#8263]

- Removed any reference to the "tophat" kernel for ``outlier_detection``
  step. [#8364]

pathloss
--------

- Added a check to find all NaN values in the data with a corresponding
  even value flag in the DQ array, and convert them to DO_NOT_USE. [#8292]

photom
------

- Set bunit_data and bunit_error to None in the top level meta data for
  ``MultiSlitModel`` data models, forcing information on units to only come
  from individual slit meta data. [#8189]

- Updated photom step to include spectral dispersion when applying NIRCam WFSS and TSGRISM
  flux calibration, because the dispersion varies with location in the field and wavelength.
  The PHOTOM reference files have the dispersion factored out, requiring that
  the pipeline put the (variable, calculated per pixel) dispersion back in.  Assumes that
  the dispersion needs to be in Angstroms/pixel to match the required factor of ~10. [#8207]

- Get the values of PIXAR_A2 and PIXAR_SR from AREA reference file
  instead of PHOTOM reference file to avoid missmatching values. [#8187]

- Added a hook to bypass the ``photom`` step when the ``extract_1d`` step
  was bypassed and came before the ``photom`` step, e.g. for NIRISS SOSS
  data in the FULL subarray. [#8225]

- Removed blanket warning ignore for ``find_row``. [#8320]

pipeline
--------

- Updated the ``calwebb_spec2`` pipeline to include NRS_BRIGHTOBJ in
  the list of modes for running the ``nsclean`` step. [#8256]

pixel_replace
-------------

- Fixed a bug that caused array size mismatches when the ``mingrad`` algorithm
  was applied to NIRSpec data. [#8312]

ramp_fitting
------------

- Modified one runtime warning filter. [#8320]

- Updated tests to properly handle the C extension (forcing arrays to be
  of an expected type.  Modified the CHARGELESS portion of the ramp fit
  step code to update read noise ramps only affected by CHARGELOSS. [#8355]

refpix
------

- Modify NIRSpec IRS2 bad reference pixel flagging to consider values from
  all groups in each integration and robustly replace bad values from their
  nearest neighbors. [#8197, #8214]

- Add option for NIRSpec IRS2 to preserve interleaved reference pixels in the
  output file, for calibration and diagnostic purposes. [#8255]

- Add option to correct for mean reference pixel offsets by amplifier and detector
  column in NIRSpec IRS2 mode. [#8143]

resample
--------

- Updated exposure time weighting to use the measurement time
  (TMEASURE) when available. [#8212]

- Removed product exposure time (``TEXPTIME``) from all computations
  in the resample step. [#8212]

- Use the same ``iscale`` value for resampling science data and variance arrays. [#8159]

- Changed to use the high-level APE 14 API (``pixel_to_world_values`` and
  ``world_to_pixel_values``) for reproject, which also fixed a bug, and
  removed support for astropy model [#8172]

- Added sleep + check of output files that are median combined to fix intermittent
  corruption of these files in operations [#8305]

- Replace use of ``check_memory_allocation``. [#8324]

- Removed any reference to the "tophat" kernel for resample step. [#8364]

- Removing unnecessary warning. Errors are propagated identically for
  the 'exptime' and 'ivm' weight options. [#8258]

- Increased specificity of several warning filters. [#8320]

- Changed deprecated ``stpipe.extern.configobj`` to ``astropy.extern.configobj``. [#8320]

residual_fringe
---------------

- Fix a bug with 1d residual fringe zeroing out negative fluxes instead of
  ignoring them. [#8261]

scripts
-------

- Updated ``set_velocity_aberration`` to have an optional ``--force-level1bmodel``
  flag. [#8285]

- Remove ``migrate_data`` and ``move_wcs`` scripts. [#8321]

stpipe
------

- Changed deprecated ``stpipe.extern.configobj`` to ``astropy.extern.configobj``. [#8320]

source_catalog
--------------

- Suppress warnings from ``photutils.background.Background2D`` regarding
  NaNs in the input data. [#8308]

tweakreg
--------

- Update ``sregion`` after WCS corrections are applied. [#8158]

- Add option to choose IRAFStarFinder and segmentation.SourceFinder
  instead of DAOStarFinder and exposed star finder parameters. [#8203]

- Suppress warnings from ``photutils.background.Background2D`` regarding
  NaNs in the input data. [#8308]

- Fixed a bug that caused failures instead of warnings when no GAIA sources
  were found within the bounding box of the input image. [#8334]

- Suppress AstropyUserWarnings regarding NaNs in the input data. [#8320]

wfs_combine
-----------

- Fixed deprecated conversions of single-element numpy arrays to scalar. [#8320]


1.13.4 (2024-01-25)
===================

emicorr
-------

- Set skip=True by default in the code, to be turned on later by a parameter
  reference file. [#8171]


1.13.3 (2024-01-05)
===================

documentation
-------------

- Updated many docs to change the use of unordered/bullet lists to
  numbered lists, to avoid formatting issues in html pages. [#8156]

- Added arguments docs for the ``assign_wcs`` step. [#8156]

- Added ``in_memory`` to the arguments lists in the ``outlier_detection``
  and ``resample`` steps. [#8156]

- Added instructions to the README for setting CRDS_CONTEXT to a specific
  value. [#8156]

- Removed unused ``grow`` parameter from ``outlier_detection`` docs. [#8156]

ramp_fitting
------------

- Updated the argument description and parameter definition for ``maximum_cores``
  to accept integer values to be passed to STCAL ramp_fit.py. [#8123]


1.13.2 (2023-12-21)
===================

emicorr
-------

- Fix another bug with subarray=Full. [#8151]
- Speeding up the code and fixing case of subarray not in ref file. [#8152]


1.13.1 (2023-12-19)
===================

emicorr
-------

- Fix emicorr crashing with readpatt values other than FASTR1 or SLOWR1. [#8147]
- Fix bug for subarray=Full unable to find configuration. [#8148]

other
-----

- Fix a typo in ``__version_commit__`` string. [#8145]


1.13.0 (2023-12-15)
===================

background
----------

- Ensure that WFSS background mask does not leave only
  pixels with DO_NOT_USE flagged. [#8070]

cube_build
----------

- Fix bug that was causing cube_build to crash when no valid data is found
  on the detector in the input image(s). [#8001]

documentation
-------------

- Remove the CRDS PUB notices througout the documentation [#8075]

- Improve Step.spec formatting [#8101]

- Added warnings about incompatibility of models modified with ``adjust_wcs``
  with ``tweakreg`` step and ``transfer_wcs_correction`` function. Fixed
  reported typos in ``tweakreg`` documentation. [#8084]

emicorr
-------

- Added new step for removing EMI from all MIRI data. [#7857]

extract_1d
----------

- Include zero values in dispersion direction check during
  SOSS ATOCA algorithm [#8038]

- Use masked median instead of nanmedian wavelength collapse during
  source finding for ifu_autocen [#8080]

extract_2d
----------

- Fixed crash with slit_name for MOS. Now the argument should
  be passed as a string, e.g. slit_name='67'. Included this
  in the corresponding documentation. [#8081]

general
-------

- Increase asdf maximum version to 4. [#8018]

- Remove upper version limit for scipy. [#8033]

- Remove the use of ``pkg_resources`` by ``jwst``. [#8095]

- Fix Python 3.12 support. [#8093]

- Moved build configuration from ``setup.cfg`` to ``pyproject.toml`` to support PEP621 [#6847]

imprint
-------

- Updated the logging to report which imprint image is being subtracted from the
  science image. [#8041]

nsclean
-------

- Implemented this new step, which is used to remove 1/f noise from NIRSpec
  images. [#8000]

outlier_detection
-----------------

- Remove use of ``scipy.signal.medfilt`` which is undefined for ``nan``
  inputs. [#8033]

- Replace uses of ``datetime.utcnow`` (deprecated in python 3.12) [#8051]

pathloss
--------

- Updated code to handle NIRSpec MOS slitlets that aren't 1X1 or 1X3. [#8106]

- Fixed an issue from #8106 where the 2-shutter algorithm for uniform sources was
  incorrectly being applied to larger slits with only 1 open shutter adjacent to
  the fiducial [#8126]

photom
------

- Added time-dependent correction for MIRI Imager data.
  [#8096, #8102, spacetelescope/stdatamodels#235]

pipeline
--------

- Updated the ``calwebb_spec2`` pipeline to add in calling the ``nsclean`` step
  for NIRSpec exposures. Also rearranged the order of the steps, so that
  ``msa_flagging`` immediately follows ``assign_wcs``, so that both steps have
  been applied before calling ``nsclean``. [#8000]

- Added emicorr step to calwebb_detector1 and calwebb_dark. [#7857]

pixel_replace
-------------

- Fixed a bug that included ``NON_SCIENCE`` flagged pixels while checking
  for science pixels to be replaced. [#8090]

- Fixed a bug where slices with only unflagged NaN values would cause an error
  to fit the profile [#8120]

ramp_fitting
------------

- Moving some ramp fitting CI tests from JWST to STCAL. [#8060]

resample
--------

- Recognize additional keys in ASDF files that provide ``output_wcs`` for the
  resample step. [#7894]

- Set output image size when ``output_wcs`` is provided based on the largest
  coordinates in the bounding box of the ``output_wcs``. [#7894]

- Completely re-designed computation of the pixel area keywords
  ``PIXAR_SR`` and ``PIXAR_A2`` for the resampled image. This change also
  results in modified values in the resampled images. New computations
  significantly reduce photometric errors. [#7894]

- Improved compatibility with upcoming ``numpy 2.0`` that was affecting
  decoding of context images and creation of masks. [#8059]

residual_fringe
---------------

- Zero out MRS 1d residual fringe weight function longward of 27.6 microns
  in channel 4C to improve performance below this wavelength. [#8119]

source_catalog
--------------

- Made meta data flexible for photutils changes. [#8066]

spectral_leak
-------------

- Added the MRS spectral leak correction to calspec3. [#8039]

tweakreg
--------

- Improved how a image group name is determined. [#8012]


1.12.5 (2023-10-19)
===================

datamodels
----------

- Added support for user-supplied ``group_id`` either via
  ``model.meta.group_id`` attribute or as a member of the ASN table. [#7997]

refpix
------

- Revert a change introduced in #7745, erroneously setting 2 detector columns near
  bad reference pixels to zero. [#8005]


1.12.4 (2023-10-12)
===================

cube_build
----------

- Keep data models opened by cube build open until the step completes. [#7998]

general
-------

- Fix numpy 2.0 deprecation warnings in cube_build, photom and wfs_combine. [#7999]

- Pinned dependencies for several in-development packages below their next versions
  to maintain compatibility. [#8003, #8006]


1.12.3 (2023-10-03)
===================

documentation
-------------

- Updated the ``calwebb_spec2`` pipeline docs to indicate that the ``pixel_replace`` step is
  applied to NIRSpec IFU data, and made minor wording updates to the ``pixel_replace`` step
  docs.  [#7990]

- Updated the ``FilterOffset`` reference file docs to indicate that this reference file
  type is also used for NIRISS and increase clarity on how the offsets are applied. [#7991]


1.12.2 (2023-10-02)
===================

assign_wcs
----------

- Increase margin at edges of NIRSpec MOS slits to reduce edge effects in resampling. [#7976]

associations
------------

- Prevent group candidates from generating level 3 TSO associations. [#7982]

charge_migration
----------------

- Added tests to see if the data array is changed after runnung the step and
  set the default signal_threshold to 25000. [#7895]

extract_1d
----------

- Move MIRI MRS residual fringe correction later in the code after normalization by
  pixel area of each wavelength plane, and apply residual fringe correction to surface
  brightness and background vectors as well as flux. [#7980]

flat_field
----------

- Update the ``combine_fast_slow`` function for NIRSpec spectroscopic flats
  to use 1D error values provided by F-flat reference files. [#7978]

- For NIRSpec modes, set all DO_NOT_USE pixels to NaN after flat
  correction. [#7979]

set_telescope_pointing
----------------------

- Ensure that CRPIX1/2 are set to default values for Guiding modes that fail pointing determination [#7983]

straylight
----------

- Adjust MIRI MRS straylight routine to ensure cross-artifact correction does not
  get applied to pedestal dark signal. [#7980]


1.12.1 (2023-09-26)
===================

extract_1d
----------

- For MIRS MRS IFU data allow the user to set the src_type and allow
  the user to scale the extraction radius between 0.5 to 3.0 FWHM. [#7883]

- Bug fix for #7883. The input model type is checked to see if the input is
  a single model or a model container. [#7965]

outlier_detection
-----------------

- Remove median file output from ``output_dir`` if ``save_intermediate_results``
  is set to False. [#7961]

set_telescope_pointing
----------------------

- Extend engineering coverage time for guiding modes. [#7966]

1.12.0 (2023-09-18)
===================

assign_wcs
----------

- Use isinstance instead of comparison with a type for lamp_mode inspection [#7801]

- Save bounding box to imaging WCS matching the shape of the data, for datamodels
  without a defined bounding box. [#7809]

- Update the assignment of "source_id" values for NIRSpec fixed-slit exposures, so
  that the slit containing the primary target always has source_id=1 and secondary
  slits use a two-digit source_id value that reflects both the primary target in
  use and the secondary slit from which the data are extracted. [#7879]

- Compute sky position of dithered slit center for MIRI LRS fixed slit data, and
  store in dither metadata under ``dithered_ra`` and ``dithered_dec``. [#7796]

associations
------------

- Update the Level 3 product name construction for NIRCam coronagraphic data that
  get processed through both coron3 and image3, to add the suffix "-image3" to the
  product name for the data processed as imaging, in order to prevent duplicate
  Level 3 file names from each pipeline. [#7826]

- Update the Level 2 spectroscopic ASN rules to exclude any NIRSpec IFU exposures that
  use filter/grating combinations known to produce no data on the NRS2 detector.
  [#7833]

- Remove order dependency on association diffing. [#7853]

- Update the Level 3 association rules for NIRSpec fixed-slit so that observations
  the put the primary target in both the S200A1 and S200A2 slits get the data from
  those two slits combined into a single final product. [#7879]

- Update the Level 3 product name construction for NIRSpec fixed-slit observations
  so that both the "source_id" and "slit_name" are left as variables for the
  "calwebb_spec3" to populate at execution time. This update required an update to
  the handling of the "opt_elem" attribute, so that it now only contains filter
  and pupil information, while slit information is contained in the separate
  attribute "fxd_slit". [#7879]

background
----------

- Allow background accumulation for combinations of full and subarray observations [#7827]

calwebb_spec2
-------------

- Run ``pixel_replace`` before setting metadata and suffix of datamodel
  that is returned by the pipeline to ensure a file is created with the
  expected ``_cal`` suffix. [#7772]

calwebb_spec3
-------------

- Updated to create output product names for NIRSpec fixed-slit data based on
  both the "source_id" and "slit_name" values for each set of slit data, so that
  the product name properly reflects the slit from which the data were taken.
  [#7879]

charge_migration
----------------

- Step was renamed from undersampling_migration. Changed default signal threshold,
  added efficient routine to flag neighborhood pixels, added new unit test,
  improved earlier unit tests, updated docs. [#7825]

cube_build
----------

- Replace scale1 and scale2 arguments with scalexy, add debug option debug_spaxel,
  and add more details to docs. [#7783]

- Correct slicer scale and orientation in output WCS for IFU cubes built in internal_cal
  coordinates, for NIRSpec calibration analysis. [#7811]

- Fix a bug with memory allocation in C extensions when weighting=emsm. [#7847]

- Add options to set ra,dec tangent projection center, position angle and size of cube
  in tangent plane. [#7882]

datamodels
----------

- Remove ``jwst.datamodels.schema`` in favor of ``stdatamodels.schema`` [#7660]

- updated ``stdatamodels`` pin to ``>=1.8.0`` [#7854]

documentation
-------------

- Fixed a reference to the ``ramp_fitting`` module in the user documentation. [#7898]

engdb_tools
-----------

- Check alternative host is alive before attempting to run test for
  access to avoid waiting the full timeout during test runs [#7780]

extract_1d
----------

- Use ``source_{x/y}pos`` metadata to center extraction region for NIRSpec
  (non-IFU) data; use dithered pointing info for MIRI LRS fixed slit data. [#7796]


extract_2d
----------

- Updated unit test truth values after NIRCam WFSS transform updates [#7851]

flat_field
----------

- Modify the test_flatfield_step_interface unit test to prevent it from causing
  other tests to fail. [#7752]

general
-------

- Require minimum asdf version 2.14.4 [#7801]

- Require minimum asdf version 2.15.1 and numpy 1.22 [#7861]

- fix various deprecated usages of Numpy 2.0 [#7856]

- Add required jsonschema as a dependency [#7880]

jump
____

- Updated documentation for the step parameters [#7778]

- Added argument description for three_group_rejection_threshold and
  four_group_rejection_threshold [#7839].

- Updated argument description and parameter definition to allow
  integer number of cores to be passed to STCAL jump.py.
  [#7871, spacetelescope/stcal#183]

- Enable the detection of snowballs that occur in frames that are
  within a group. [spacetelescope/stcal#207]

master_background
-----------------

- Allow the user to write the 2D expanded version of the user-provided 1D background for each
  file in the assocation. [#7714]

outlier_detection
-----------------

- Fix naming and logging of intermediate blot files written to disk for imaging modes. [#7784]

- Files outlier_i2d and blot files will only show up and remain on disk if
  save_intermediary_results=True. [#7845]

pathloss
--------

- Fix interpolation error for point source corrections. [#7799]

- Update the MIRI LRS fixed-slit correction to default to the center of the slit
  when the computed target location is outside the slit. Add the parameter
  "user_slit_loc" to allow specifying the source location to use. [#7806]

photom
------

- Adapt MRS time dependent correction so that it can run successfully on
  TSO mode data. [#7869]

- Issue a warning when the PIXAR_SR or PIXAR_A2 keywords are not found in the
  PHOTOM reference file. [#7905]

pixel_replace
-------------

- Add the minimum gradient method for the MIRI MRS. [#7823]

- Corrected ``fit_profile`` algorithm behavior when estimating
  flux of pixels centered in spectral trace, fitting normalization
  scale independent of flux. [#7886]

ramp_fitting
------------

- Removed unnecessary ramp fitting testing that duplicated testing already done
  in STCAL. [#7888]

- Added more allowable selections for the number of cores to use for
  multiprocessing. [spacetelescope/stcal#183]

- Updated variance computation for invalid integrations, as well as
  updating the median rate computation by excluding groups marked as
  DO_NOT_USE. [spacetelescope/stcal#208]

refpix
------

- Modified algorithm of intermittent bad pixels factor to be the number
  of sigmas away from mean for the corresponding array (either differences,
  means, or standard deviations arrays). [#7745]

resample
--------

- Use the same logic for computing input range for resample step from input
  image shape and the bounding box both for ``SCI`` image as well as for the
  ``ERR`` and ``VARIANCE_*`` images. [#7774]

- Update the following exposure time keywords: XPOSURE (EFFEXPTM),
  DURATION and TELAPSE. [#7793]

residual_fringe
---------------

- Use scipy.interpolate.BSpline instead of astropy.modeling.Spline1D in
  residual_fringe fitting utils [#7764]


set_telescope_pointing
----------------------

- Update the WCS calculations for GUIDING modes to match the actual operation
  of the different FGS guiding modes. Previously, the algorithm used was the
  same for all modes. [#7889]

source_catalog
--------------

- Issue a warning when the pixelarea meta value is not available for converting
  to and from flux density and surface brightness. [#7905]

undersampling_correction
------------------------

- Changed default signal threshold, added efficient routine to flag neighborhood
  pixels, added new unit test, improved earlier unit tests, updated docs. [#7740]

- Removed directories for undersampling_correction step, as the step has been
  renamed charge_migration. [#7850]


1.11.4 (2023-08-14)
===================

set_telescope_pointing
----------------------

- Fixes to account for the fact that the commanded Guide Star position is always
  relative to FGS1 even when guiding with FGS2. [#7804]

1.11.3 (2023-07-17)
===================

refpix
------

- Fixed potential crash due to empty list for NIRSpec IRS2 mode, and
  incorporated a factor to mitigate overcorrection. [#7731]


1.11.2 (2023-07-12)
===================

documentation
-------------

- Update references to datamodels in docs to point to stdatamodels which
  now provides datamodels for jwst. [#7672]

- Update the ``extract_2d`` step docs to give better descriptions of how to create
  and use object lists for WFSS grism image extractions. [#7684]

- Remove direct mistune dependency (and approximate pin) and increase minimum
  required sphinx-asdf version [#7696]

- Fix minor formatting typos in associations docs. [#7694]

- Add note to ``calwebb_spec2`` step table to clarify the swapped order of ``photom``
  and ``extract_1d`` for NIRISS SOSS data. [#7709]

jump
----

- Added a test to prevent a divide by zero when the numger of usable
  groups is less than one. [#7723]

refpix
------

- Replace intermittently bad pixels with nearest good reference pixel
  for NIRSpec IRS2 mode. [#7685]

tweakreg
--------

- Updated to enable proper motion corrections for GAIADR3 catalog positions, based on
  the epoch of the observation. [#7614]


1.11.1 (2023-06-30)
===================

datamodels
----------

- Added two new header keywords to track the rate of cosmic rays and snowball/showers
  [#7609, spacetelescope/stdatamodels [spacetelescope/stdatamodels#173]

jump
----

- Updated the code to handle the switch to sigma clipping for exposures with
  at least 101 integrations. Three new parameters were added to the jump step to
  control this process.
  Also, updated the code to enter the values for the cosmic ray rate and the
  snowball/shower rate into the FITS header.
  [#7609, spacetelescope/stcal#174]

pixel_replace
-------------

- Fixed bug in setting the step completion status at the end of processing. [#7619]

ramp_fitting
------------

- Updated the CI tests due to change in STCAL, which fixed bug for using the
  correct timing for slope computation.  Since there are now special cases that
  use ZEROFRAME data, as well as ramps that have only good data in the 0th
  group, the timing for these ramps is not group time.  These adjusted times
  are now used. [#7612, spacetelescope/stcal#173]

tweakreg
--------

- Fixed a bug in the ``adjust_wcs`` *script* that was preventing passing
  negative angular arguments in the engineering format. Exposed ``adjust_wcs``
  function's docstring to be used in building ``jwst`` documentation. [#7683]

- Added support for units for angular arguments to both ``adjust_wcs`` script
  and function. [#7683]


1.11.0 (2023-06-21)
===================

assign_wcs
----------

- Pass the dispersion relation to NIRCam row/column transforms, to interpolate
  against if analytic inverse does not exist [#7018]

associations
------------

- Updated level-2b and level-3 rules to properly handle NIRCam Coronagraphy
  observations that use all 4 short-wave detectors. Only treat the one detector that
  contains the target as coron, while treating the others as regular imaging. Also
  create an image3 ASN that contains data from all 4 detectors. [#7556]

background
----------

- Mask out NaN pixels in WFSS images before removing outlier values and calculating mean in
  ``robust_mean`` function. [#7587]

blendmeta
---------

- Use ``JwstDataModel`` instead of deprecated ``DataModel`` [#7607]

cube_build
----------

- Remove deleting the ``spaxel_dq`` array twice when using a weighting method of either msm or emsm. [#7586]

- Updated to read wavelength range for NIRSpec IFU cubes from the cubepars reference file,
  instead of setting it based on the data. This makes use of new NIRSpec IFU cubepars reference
  files with wavelength arrays for the drizzle method. [#7559]

datamodels
----------

- Removed use of deprecated ``stdatamodels.jwst.datamodels.DataModel`` class from
  all steps and replaced it with ``stdatamodels.jwst.datamodels.JwstDataModel``. [#7571]

- Dynamically inspect ``stdatamodels.jwst.datamodels`` and expose it as
  ``jwst.datamodels`` [#7605]

- Updated ``stdatamodels.jwst.datamodels.outlierpars`` schema to include two new parameters
  needed for outlier_detection_ifu. [#7590]

- Updated ``stdatamodels.jwst.datamodels.outlierpars`` schema to include three new parameters
  needed for outlier_detection_ifu. [spacetelescope/stdatamodels#164, spacetelescope/stdatamodels#167]

documentation
-------------

- Fix bugs in implementation of ``pixel_replace`` documentation. [#7565]

- Update tutorial usage of ``jump.threshold`` to ``jump.rejection_threshold``. [#7572]

- Update ``calwebb_spec2`` docs to reflect the fact that the MIRI MRS ``straylight``
  step now comes before the ``flatfield`` step. [#7593]

- Remove references to deprecated ``jwst.datamodels.DataModels`` [#7607]

- Added link to JWST help desk on the top documentation page. [#7610]

extract_1d
----------

- Changed the logic for handling NIRSpec IFU data, so that both point and extended sources
  are treated the same, i.e. assume the inputs are in units of surface brightness for all
  sources and convert extracted values to flux density. [#7569]

- Changed IFU source location to floating point from integer, added ifu_autocen option to
  automatically find point source centroids using DAOStarFinder. [#7594]

- Added ifu_rfcorr option to apply 1d residual fringe correction to extracted
  MIRI MRS spectra. [#7594]

flat_field
----------

- Added log messages for reporting flat reference file(s) used. [#7606]

other
-----

- Remove the use of ``stdatamodels.s3_utils`` from ``jwst``, and the ``aws`` install
  option. [#7542]

- Drop support for Python 3.8 [#7552]

- Override package dependencies with requirements file when requested [#7557]

- Close files left open in test suite [#7599]

outlier_detection
-----------------

- Updated the outlier_detection_ifu algorithm which also required an update to
  stdatamodels.jwst.datamodels.outlierpars [#7590, spacetelescope/stdatamodels#164,
  spacetelescope/stdatamodels#167]

pathloss
--------

- Bug fix for NIRSpec fixed-slit data to remove double application of correction
  factors. [#7566]

photom
------

- Updated to convert NIRSpec IFU point source data to units of surface brightness,
  for compatibility with the ``cube_build`` step. [#7569]

- Added time-dependent correction for MIRI MRS data [#7600, spacetelescope/stdatamodels#166]

pixel_replace
-------------

- Add ``pixel_replace`` step to ``Spec2Pipeline``, which uses a weighted interpolation
  to estimate flux values for pixels flagged as ``DO_NOT_USE``. [#7398]

ramp_fitting
------------

- Updated CI tests due to a change in STCAL, which fixed a bug in the way the number
  of groups in a segment are computed when applying optimal weighting to line
  fit segments. [#7560, spacetelescope/stcal#163]

residual_fringe
---------------

- Updated utilities code to add functions for MIRI MRS residual fringe correction to be applied
  to one-dimensional spectra. [#7594]

refpix
------

- Assign reference pixel flag to first and last four columns for
  NIRSpec subarrays that do not share an edge with full frame,
  so that corrections can be computed from those unilluminated pixels. [#7598]

regtest
-------

- Updated input filenames for NIRCam ``wfss_contam`` tests [#7595]

srctype
-------

- The SRCTYAPT takes precedence over PATTTYPE when setting the source type for
  MIR_LRS-FIXEDSLIT, MIR_LRS-SLITLESS, 'MIR_MRS', NRC_TSGRISM, NRS_FIXEDSLIT, NRS_BRIGHTOBJ, NRS_IFU. [#7583]

tweakreg
--------

- Fixed a bug in the ``tweakreg`` step that resulted in an exception when
  using custom catalogs with ASN file name input. [#7578]

- Added a tool ``transfer_wcs_correction`` to ``jwst.tweakreg.utils`` that
  allows transferring alignment corrections from one file/data model to
  another. It is an analog of the ``tweakback`` task in the
  ``drizzlepac``. [#7573, #7591]

- Added the 'GAIADR3' catalog to the available options for alignment;
  this has been enabled as the default option [#7611].


1.10.2 (2023-04-14)
===================

- pinned ``stdatamodels``, ``stcal``, and ``stpipe`` below API-breaking changes [#7555]


1.10.1 (2023-04-13)
===================

documentation
-------------

- Corrected information about the application of the ``srctype`` step to WFSS exposures.
  [#7536]

extract_1d
----------

- Update to be skipped for NIRSpec fixed slit modes with rateints input, because
  that mode is not allowed. [#7516]

flat_field
----------

- Updated to allow processing of NIRSpec fixed-slit 3D (rateints) files. [#7516]

jump
----

- Added a new parameter that limits maximum size of extension of jump. It exists
  in the STCAL jump code but not in JWST. This allows the parameter to be changed.
  Also, scaled two input parameters that are listed as radius to be a factor of two
  higher to match the opencv code that uses diameter. [#7545]

other
-----

- Remove use of deprecated ``pytest-openfiles`` plugin. This has been replaced by
  catching ``ResourceWarning``. [#7526]

- Remove use of ``codecov`` package. [#7543]

photom
------

- Label spectral data units for NIRISS SOSS as MJy, to be consistent with
  ``PHOTMJ`` scalar conversion factor and other point-source spectral data [#7538]

resample_spec
-------------

- Update ``resample_spec`` to be skipped for NIRSpec fixed slit MultiSlitModel
  rateints input, because that mode is not allowed. [#7516]

1.10.0 (2023-04-03)
===================

assign_wcs
----------

- Fix ``WCS.bounding_box`` computation for MIRI MRS TSO observations so that it
  properly accounts for the 3D shape of the data. [#7492]

associations
------------

- Remove extra reprocessing of existing associations. [#7506]

- Treat PSF exposures as science for Level 2 association processing, so that they
  too get linked background exposures associated with them, just like science
  target exposures. [#7508]

calwebb_detector1
-----------------

- Added the call to the undersampling_correction step to the ``calwebb_detector1``
  pipeline. [#7501]

- Added regression test for ``calwebb_detector1`` pipeline to include the new
  ``undersampling_correction`` step. [#7509]

cube_build
----------

- Windows: MSVC: Allocate ``wave_slice_dq`` array using ``mem_alloc_dq()`` [#7491]

- Memory improvements, do not allow MIRI and 'internal_cal', and allow user to
  set suffix for the output. [#7521]

datamodels
----------

- Move ``jwst.datamodels`` out of ``jwst`` into ``stdatamodels.jwst.datamodels``. [#7439]

documentation
-------------

- Fixed minor errors in the docs for EngDB, outlier_detection, and ramp fitting. [#7500]

- Update documentation for ``calwebb_detector1`` to include the undersampling_correction
  step. [#7510]

- Clarify ``jump`` arguments documentation, and correct typos. [#7518]

- Update description of ``undersampling`` step to improve readability. [#7589]

dq_init
-------

- Propagate ``DO_NOT_USE`` flags from MASK ref file to GROUPDQ array during
  dq initialization [#7447]

extract_1d
----------

- Fix the logic for handling the ``use_source_posn`` parameter, so that proper
  precedence is given for command line override, reference file settings, and
  internal decisions of the appropriate setting (in that order). [#7466]

- Edit surface brightness unit strings so that they can be properly parsed
  by ``astropy.units`` [#7511]

jump
----

- This has the changes in the JWST repo that allow new parameters to be passed to
  the STCAL code that made the following changes:
  Updated the code for both NIR Snowballs and MIRI Showers. The snowball
  flagging will now extend the saturated core of snowballs. Also,
  circles are no longer used for snowballs preventing the huge circles
  of flagged pixels from a glancing CR. Finally snowball flagging now has more stringent tests
  to prevent incorrect indentification of snowballs.
  Shower code is completely new and is now able to find extended
  emission far below the single pixel SNR. It also allows detected
  showers to flag groups after the detection. [#7478]

other
-----

- Update ``minimum_deps`` script to use ``importlib_metadata`` and ``packaging``
  instead of ``pkg_resources``. [#7457]

- Switch ``stcal.dqflags`` imports to ``stdatamodels.dqflags``. [#7475]

- Fix failing ``check-security`` job in CI. [#7496]

- Fix memory leaks in packages that use C code: ``cube_build``, ``wfss_contam``,
  and ``straylight``. [#7493]

- add ``opencv-python`` to hard dependencies for usage of snowball detection in the jump step in ``stcal`` [#7499]

outlier_detection
-----------------

- Update the documentation to give more details on the algorithm and the parameters
  used for controlling the step.  [#7481]

pathloss
--------

- Update to apply the correction array to all integrations when given a 3D
  rateints input for MIRI LRS fixed slit data [#7446]

photom
------

- Fix bug so that each slit of a NIRSpec fixed-slit dataset gets the proper flux
  calibration applied, based on the slit-dependent source type (POINT or EXTENDED).
  [#7451]

- Correct units of ``photom_uniform`` array to MJy/sr for NIRSpec fixed
  slit data, to allow for expected behavior in ``master_background`` processing. [#7464]

pipeline
--------

- Update the calwebb_spec2 pipeline to move the MIRI MRS straylight step to before
  the flat-fielding step. [#7486]

- Update the calwebb_spec2 pipeline to make a deep copy of the current results before
  calling the ``resample_spec`` and ``extract_1d`` steps, to avoid issues with the
  input data accidentally getting modified by those steps. [#7451]

ramp_fitting
------------

- Changed computations for ramps that have only one good group in the 0th
  group.  Ramps that have a non-zero groupgap should not use group_time, but
  (NFrames+1)*TFrame/2, instead.  [#7461, spacetelescope/stcal#142]

- Update ramp fitting to calculate separate readnoise variance for processing
  ``undersampling_correction`` output [#7484]

resample
--------

- Added support for custom reference WCS for the resample steps. [#7442]

- Require minimum version of ``drizzle`` to be at least 1.13.7, which fixes
  a bug due to which parts of input images may not be present in the output
  resampled image under certain circumstances. [#7460]

- Carry through good bits correctly for the variance array [#7515]

residual_fringe
---------------

- Updated to provide proper handling of NaNs in input [#7471]

scripts
-------

- Added a script ``adjust_wcs.py`` to apply additional user-provided rotations
  and scale corrections to an imaging WCS of a calibrated image. [#7430]

- Update ``minimum_deps`` script to use ``importlib_metadata`` and ``packaging``
  instead of ``pkg_resources``. [#7457]

- Offload ``minimum_deps`` script to ``minimum_dependencies`` package [#7463]

set_telescope_pointing
----------------------

- Correct WCS determination for aperture MIRIM_TAMRS [#7449]

- Fill values of ``TARG_RA`` and ``TARG_DEC`` with ``RA_REF`` and ``DEC_REF``
  if target location is not provided, e.g. for pure parallel observations [#7512]

straylight
----------

- Updated to provide proper handling of NaNs in the input images. [#7455]

transforms
----------

- Fix the NIRISS SOSS transform in the manifest and converter so the correct tag
  is used and no warnings are issued by ASDF. [#7456]

- Move ``jwst.transforms`` out of ``jwst`` into ``stdatamodels.jwst.transforms``. [#7441]

- Update NIRCam WFSS transforms to use version 6 of GRISMCONF fileset; interpolate
  to create inverse dispersion relation due to third-order polynomial in use [#7018]

tweakreg
--------

- Added a ``utils.py`` module and a function (``adjust_wcs()``) to apply
  additional user-provided rotations and scale corrections to an imaging
  WCS of a calibrated image. [#7430]

- Fixed a bug due to which alignment may be aborted due to corrections
  being "too large" yet compatible with step parameters. [#7494]

- Added a trap for failures in source catalog construction, which now returns
  an empty catalog for the image on which the error occurred. [#7507]

- Fixed a crash occuring when alignment of a single image to an absolute
  astrometric catalog (e.g. Gaia) fails due to not enough sources in the
  catalog. [#7513]

undersampling_correction
------------------------

- New step between jump and ramp_fitting in the ``Detector1Pipeline``. [#7479]


1.9.6 (2023-03-09)
==================

associations
------------

- Ensure matched exposures generated by list of candidates continue processing,
  in order to avoid linked exposures - like backgrounds - from getting dropped
  from associations. [#7485]

1.9.5 (2023-03-02)
==================

- add ``opencv-python`` to ``requirements-sdp.txt`` to support snowball correction

1.9.4 (2023-01-27)
==================

associations
------------

- Ensure all NIRSpec imprint exposures are included in associations [#7438]

calwebb_spec2
-------------

- Subtract leakcal/imprint image from science and backgrounds before background subtraction
  is applied. [#7426]

general
-------

- Pin ``BayesicFitting`` to < 3.1.0 to avoid an import error in that release. [#7435]

imprint
-------

- Match leakcal/imprint image and science/background image by using dither position number [#7426]

- Ensure that the observation number of the imprint image matches the observation number of the image
  from which the imprint is to be subtracted. This is necessary to properly pair up imprint images
  with their respective target and background images that are in different observations. [#7440]

ramp_fitting
------------

- Bug fix for corner case of 1 good group and 1 jump-flagged group, so that slope is set to
  NaN (instead of zero) and flagged as DO_NOT_USE. [spacetelescope/stcal#141]

regtest
-------

- Update MIRI calwebb_coron3 test to use in-flight data [#7431]

- Update NIRSpec fixed slit testing of spec2 and spec3 pipelines, and
  bright object time series testing of spec2, to use in-flight data [#7432]

- Update FGS testing of calwebb_image2 pipeline for FGS science-mode
  to use in-flight data [#7433]

- Update NIRISS calwebb_ami3 test to use in-flight data [#7434]

1.9.3 (2023-01-12)
==================

cube_build
----------

- Fix bug for NIRSpec data that did not allow the user to specify the min/max wavelengths for
  the cube [#7427]

wfss_contam
-----------

- Open image models in a "with" context to keep models open while accessing contents [#7425]


1.9.2 (2023-01-04)
==================

documentation
-------------

- Remove references to CRDS PUB server [#7421]


1.9.1 (2023-01-03)
==================

associations
------------

- Modify entrypoint functions to not return anything unless a failure occurs [#7418]


1.9.0 (2022-12-27)
==================

assign_wcs
----------

- Fix computation of bounding box corners for WFSS grism 2D cutouts. [#7312]

- Updated the loading of NIRSpec MSA configuration data to assign the source_id
  for each slitlet from the shutter entry that contains the primary/main source. [#7379]

- Added approximated imaging FITS WCS to WFSS grism image headers. [#7373, #7412]

associations
------------

- Moved text dump of associations to happen when using the '-D' option,
  rather than the '-v' option. [#7068]

- Added background association candidates to list of level 3 candidate
  types requiring members from more than one observation [#7329]

- Refactor item reprocessing for efficiency. Also refactor how background associations are configured [#7332]

- Suppress the use of association candidates for level 3 products marked with WFSC_LOS_JITTER. [#7339]

- Split NIRISS WFSS dual grism (gr150r+gr150c) associations into separate asn's for each grism. [#7351]

- Remove defaulting of the is_psf column [#7356]

- Fix association registry ListCategory enum bug under Python 3.11 [#7370]

- Fix NIRSpec IFU NOD background subtract and include leakcal in the Level2 associations. [#7405]

- Do not clobber reprocessing lists when Level 2 rules are operating on 'c' type candidates [#7410]

combine_1d
----------

- Sort combined wavelength array before building spectral wcs [#7374]

cube_build
----------

- Fix a bug in 3d drizzle code for NIRSpec IFU.  [#7306]

- Change fill value for regions of SCI and ERR extensions with no data
  from 0 to NaN. [#7337]

- Remove code trimming zero-valued planes from cubes, so that cubes of fixed length will always
  be produced. Move NaN-value setting to below spectral tear cleanup. [#7391]

- Fix several bugs in memory management in the C code for cube build, which
  would result in attempts to deallocate memory that was never allocated, thus
  resulting in a core dump. [#7408]

datamodels
----------

- Add subarray keywords in the ``filteroffset`` schema [#7317]

- Remove duplicate enum entries for PATTTYPE (dither pattern type) values [#7331]

- Added ``SUB400X256ALWB`` to subarray enum list of allowed NIRCam values. This
  replaces ``SUB320ALWB``, which is retained in the ``obsolete`` enum list.
  [#7361]

- Added var_flat to the initialization in slit.py [#7397]

documentation
-------------

- Update deprecation notice to name the CRDS_PATH variable appropriately. [#7392]

extract_1d
----------

- Fix IFU spectral extraction code to not fail on NaN fill values
  that now populate empty regions of the data cubes. [#7337]

- Re-organized the way extract1d reference files are read in based
  on type of file and added more checks when reading files. [#7369]

- Update ATOCA algorithm for NIRISS SOSS extraction to development version;
  includes increased robustness to various data issues, wavelength grid storage in
  a new datamodel, and increased parameter control of ATOCA behavior. [#6945]

- replace deprecated usages of ``np.int()`` to fix Numpy errors [#7403]

extract_2d
----------

- Fix slice limits used in extraction of WFSS 2D cutouts. [#7312]

- Add keywords for source RA and Dec for WFSS extractions [#7372]

flatfield
---------

- Update the flat-field ERR computation for FGS guider mode exposures to
  combine the input ERR and the flat field ERR in quadrature. [#7346]

general
-------

- Add requirement for asdf-transform-schemas >= 0.3.0 [#7352]

- Reorganize and expand user documentation, update docs landing page.
  Add install instructions, quickstart guide, and elaborate on running
  pipeline in Python and with strun. [#6919]

- Fixed wrong Python version expected in ``__init__.py`` [#7366]

- Replace ``flake8`` with ``ruff`` [#7054]

- Fix deprecation warnings introduced by ``pytest`` ``7.2`` ahead of ``8.0`` [#7325]

guider_cds
----------

- Calculate and output the ERR array based on the gain and readnoise
  variances, and force the stack mode to use the default gain and readnoise
  pixel values. [#7309]

lib
---

- Fix circular import in ``lib.wcs_utils``. [#7330]

outlier_detection
-----------------

- Fix deprecated calls to photutils.CircularAnnulus. [#7407]

photom
------

- Cutout pixel area array to match the subarray of the science data. [#7319]

- Remove duplicated division of pixel area during photometric calibration
  of NIRSpec IFU data with EXTENDED source type; correct units in pixel area
  division to sr from square arcseconds [#7336]

ramp_fitting
------------

- Change the propagation of the SATURATED flag to be done only for complete
  saturation. [#7363, spacetelescope/stcal#125]

- Set values to NaN, instead of zero, for pixels in rate and rateints products
  that have no useable data for a slope calculation. Update unit tests for this change.
  [#7389, spacetelescope/stcal#131]

resample
--------

- Enhanced spectral output WCS construction to guard against nearly identical
  points. [#7321]

- Added a utility function ``decode_context()`` to help identify all input
  images that have contributed flux to an output (resampled) pixel. [#7345]

- Fixed a bug in the definition of the output WCS for NIRSpec. [#7359]

set_telescope_pointing
----------------------

- Pin PRD versions for tests that are not testing changes in PRD. [#7380]

tweakreg
--------

- Do not skip tweakreg step in ``Image3Pipeline`` when ``ModelContainer``
  has only one group. This is a continuation of PR6938. [#7326]

- Fix a bug in the logic that handles inputs with a single image group when
  an absolute reference catalog is provided. [#7328]

- Pinned ``tweakwcs`` version to 0.8.1, which fixes a bug in how 2D histogram's
  bin size is computed. This affects pre-alignment performed before source
  matching. [#7417]

wfss_contam
-----------

- Pull 2D cutout offsets from SlitModel subarray metadata rather than
  grism WCS transform. [#7343]


1.8.5 (2022-12-12)
==================

documentation
-------------

- Update deprecation notice to name the CRDS_PATH variable appropriately. [#7392]

1.8.4 (2022-11-15)
==================


documentation
-------------

- Update deprecation notice with copyedit changes [#7348]

- Clarify how to manage a local CRDS cache [#7350]


1.8.3 (2022-11-11)
==================

documentation
-------------

- CRDS PUB deprecation notice and transition documentation [#7342]

1.8.2 (2022-10-20)
==================

set_telescope_pointing
----------------------

- Revert "JP-2940 Return non-zero status from the set_telescope_pointing" [#7301]

1.8.1 (2022-10-17)
==================

associations
------------

- Expand the sequence field in a file name for association files from
  3 characters to 5 characters. [#7061]

cube_build
----------

- Changed IFUALIGN convention for MIRI so that isobeta is along cube X instead of
  isoalpha along cube Y. [#7058]

datamodels
----------

- Update the definition of the NOUTPUTS keyword to include "5" as an allowed value.
  [#7062]

- Switch to using new ``asdf.resources`` entry-point mechanism for
  registering schemas. [#7057]

- Fix handling of ASN directory path by the ``ModelContainer``. [#7071]

resample
--------

- Make the GWCSDrizzle.outcon attribute a property with setter [#7295]

set_telescope_pointing
----------------------

- Allow XML_DATA usage to override PRD specification [#7063]

1.8.0 (2022-10-10)
==================

align_refs
----------

- Upgrade the median image replacement routine to also replace NaN pixels,
  in addition to pixels flagged as bad. [#7044]

associations
------------

- Enforce no path data in ``expname`` in association files by raising an
  exception if path data is found.  Also, expanded documentation to make this
  more clear to users. [#7008]

background
----------

- Update the background subtraction step to accept rateints (3D) input
  background exposures, and updated docs accordingly. [#7049, #7055]

combine_1d
----------

- Fixed a bug to properly exclude input spectra that have only 1
  wavelength bin. [#7053]

dark_current
------------

- Bug fix for computation of the total number of frames when science data use
  on-board frame averaging and/or group gaps. [spacetelescope/stcal#121]

datamodels
----------

- Add metadata to core schema to carry association exptype into datamodels
  loaded from associations into ModelContainer. Modify container method
  ``ind_asn_type`` to query this metadata. [#7046]

- Added S_RESFRI and R_FRIFRQ keywords for the residual fringe correction
  step and its reference file. [#7051]

jump
----

- First version of snowball/shower flagging for the jump step
  JP-2645. This code will not be actiavated without either a set of
  parameter reference files or a command line override. [#7039]

master_background
-----------------

- Remove loading of datamodels directly from expnames listed in
  ``asn_table``; instead sort input datamodels by new
  ``model.meta.asn.exptype`` metadata. [#7046]

pipeline
--------

- Added residual_fringe correction to the calspec2 pipeline. [#7051]

resample
--------

- Fix a bug that was causing a WCS misalignment between the 'single' mosaic
  image and the input CAL images. [#7042]

- Move update_fits_wcs out of ResampleData and into ResampleStep. [#7042]

- Fix calculation of 'pixel_scale_ratio' when 'pixel_scale' parameter is
  supplied, as well as fix a bug where this value was not being properly passed
  to ResampleStep, and another where photometry keywords weren't being updated
  correctly to reflect the correct pixel scale ratio. [#7033, #7048]

resample_spec
-------------

- Update computation of target RA/Dec for slit spectra to handle data
  containing negative spectral traces (due to nodded background subtraction)
  in a more robust way. [#7047]

- Move update_slit_metadata out of ResampleData and into ResampleSpecStep. [#7042]


residual_fringe
---------------

- Removed reading and saving data as a ModelContainer. Data now read in and saved
  as an IFUImageModel.  [#7051]


set_telescope_pointing
----------------------

- Migrate set_telescope_pointing to pysiaf-based exclusively [#6993]

- Return non-zero status from the set_telescope_pointing command-line when an error occurs [#7056]

tweakreg
--------

- Relaxed FITS WCS SIP fitting parameters for the tweakreg step to make the
  code more robust. [#7038]

- Added support for user-provided catalog files. [#7022]

1.7.2 (2022-09-12)
==================

assign_wcs
----------

- Fixed a bug in ``assign_wcs`` due to which the step could crash due to
  uncaught exception when SIP approximation fails to reach desired
  accuracy. [#7036]

- Adjust default parameters for FITS SIP approximation to make it more robust
  vis-a-vis MIRI imaging distortions. [#7037]


1.7.1 (2022-09-07)
==================

engdb_tools
-----------

- Update HTTP status list to include 4xx issues [#7026]

- Add retries and timeout parameters to engineering access calls [#7025]

photom
------

- Fix bug in handling of NIRSpec FS data, so that the wavelength-dependent
  flux conversion factors get computed correctly for both point-source and
  extended-source data. [#7019]

straylight
----------

- Fix a bug in calibrated MRS slopes from small pedestal rate offsets between
  exposures by reintroducing zeropoint subtraction using dark regions of MRS detectors. [#7013]

tweakreg
--------

- Renamed ``gaia`` suffix to ``abs`` for the absolute astrometry
  parameters. Specifically, ``gaia_catalog``->``abs_refcat``,
  ``save_gaia_catalog``->``save_abs_catalog``. [#7023]

- Removed ``align_to_gaia`` boolean step parameter since it now can be
  indicated via ``abs_refcat`` parameter. When ``abs_refcat`` is None or an
  empty string, alignment to an absolute astrometric catalog will be turned
  OFF. When ``abs_refcat`` is a non-empty string, alignment to an absolute
  astrometric reference catalog will be turned ON. [#7023, #7029]

- Bug fix: removed ``min_gaia`` which should have been removed in the
  PR 6987. [#7023]

wfss_contam
-----------

- Update WCS transform attribute names for 2D source cutout offsets,
  to stay in synch with newer wcs models. [#7028]

1.7.0 (2022-09-01)
==================

general
-------

- Made code style changes due to the new 5.0.3 version of flake8, which noted many
  missing white spaces after keywords. [#6958]

- pin ``asdf`` above ``2.12.1`` to fix issues encountered within ASDF due to ``jsonschema`` release ``4.10.0`` [#6986, #6991]

- remove the ``timeconversion`` package and associated scripts ``set_bary_helio_times``
  and ``utc_to_bary``, because they are now part of level-1b SDP code [#6996]

ami_analyze
-----------

- Revert Fourier Transform code to original standalone module rather than importing
  from the Poppy package, which was recently updated to use a different sign convention.
  [#6967]

assign_wcs
----------

- Added convenience function ``update_fits_wcsinfo()`` to ``assign_wcs.util``
  module to allow easy updating of FITS WCS stored in ``datamodel.meta.wcsinfo``
  from ``datamodel``'s GWCS. [#6935]

- Populate ``WAVELENGTH`` extension for MIRI LRS slitless data [#6964] [#7005]

associations
------------

- Refactor Asn_Lv2WFSS to better descriminate what direct images should be used [#7010]

cube_build
----------

- Remove trailing dash from IFU cube filenames built from all subchannels.
  Also sort subchannels present by inverse alphabetical order to ensure
  consistent filename creation across processing runs. [#6959]

- Re-wrote c code for NIRSpec dq flagging.[#6981]

- For moving target data removed using  s_region values in cal files to
  determine the size of the cube, instead all the pixels are mapped to
  the skip to determine the cube footprint. Also updated the drizzle
  code to use the  wcs of output frame to account for moving target. [#6981]

- Update the WCS ``naxis3`` value when wavelength planes are removed from the
  IFUCube due to no valid data. [#6976]

- Add a check in the process of building a cube to confirm that there is valid data on the detector. [#6998]

- Fix a bug when user changes the spatial scale [#7002]

datamodels
----------

- Updated keyword comments/titles in ``datamodels`` schemas to match those in keyword
  dictionary. [#6941]

- Add the ``P_SUBARR`` keyword to the ``DarkModel`` schema. [#6951]

- Add the ``P_READPA`` keyword to the ``ReadnoiseModel`` schema [#6973]

- Change name of ``P_READPA`` keyword in datamodel metadata to ``p_readpatt``
  to be consistent with other pattern keyword names [#7001]

- Add "BACKGROUND" to the list of allowed values for the ``PATTTYPE`` keyword
  for MIRI coronagraphic mode [#7009]

documentation
-------------

- Update the Error Propagation section to include info for the ``resample`` step
  [#6994]

- For the ``ModelContainer`` method ``ind_asn_type`` directory information
  is now properly handled if directory information is included as part
  of the filename for ``expname``. [#6985]

extract_1d
----------

- Update ``int_times`` keywords and copy the ``INT_TIMES`` table extension to SOSS
  spectral output (x1d) files [#6930]

jump
----

- Added flagging after detected ramp jumps based on two DN thresholds and
  two number of groups to flag [#6943]

master_background
-----------------

- Fix the use of MRS sigma-clipped background in cases where the ``SRCTYPE``
  keyword is not properly set. [#6960]

outlier_detection
-----------------

- Improved memory usage during ``outlier_detection`` by adding ability to work with
  input ``ImageModels`` that are saved to disk instead of keeping them in memory.
  New parameters were aded to the step to control this functionality. [#6904]

- Updated documentation of memory model and new parameters for memory use in
  outlier_detection and resample steps. [#6983]

- Fix reading of the source_type attribute for NIRSpec IFU data. [#6980]

ramp_fitting
------------

- Updating tests due to new behavior in STCAL (spacetelescope/stcal#112)
  removing NaNs from the rateints product and setting appropriate DQ
  flags. [#6949]

resample
--------

- Fix a bug in how variance arrays are resampled, due to which the resulting
  resampled error map contained an excessive number of zero-valued
  pixels. [#6954]

- Propagate ``asn.pool_name`` and ``asn.table_name`` through step ModelContainer
  for level 2 processing of single input datamodels [#6989]

skymatch
--------

- Fix a bug so that computed background values eare subtracted from the image
  data when ``subtract=True``. [#6934]

transforms
----------

- Updated the NIRISS WFSS transforms from direct to grism image to V4.[#6803]

tweakreg
--------

- The ``tweakreg`` step now updates FITS WCS stored in ``datamodel.meta.wcsinfo``
  from ``datamodel``'s tweaked GWCS. [#6936, #6947, #6955]

- The ``tweakreg`` step now masks both ``NON_SCIENCE`` and ``DO_NOT_USE``
  pixels when calculating the source detection theshold and finding
  sources. [#6940, #6974]

- Allow alignment of a single image (or group) to Gaia while skipping relative
  alignment (which needs 2 images) instead of skipping the entire
  step. [#6938]

- Added support for user-supplied reference catalog for stage 2 of alignment
  in the ``tweakreg`` step. This catalog, if provided, will be used instead
  of the 'GAIA' catalogs for aligning all input images together as one single
  group. [#6946]

- Exposed ``tweakreg_catalog`` parameters in ``tweakreg`` [#7003]

- exposed additional parameters for absolute astrometry:
  ``abs_minobj``, ``abs_searchrad``, ``abs_use2dhist``, ``abs_separation``,
  ``abs_tolerance``, ``abs_fitgeometry``, ``abs_nclip``,
  and ``abs_sigma``. [#6987]

- Refactored code to work with changes in ``tweakwcs`` version 0.8.0. [#7006]

source_catalog
--------------
- Reset input model (units, re-add backgroud) after source_catalog step. [#6942]

1.6.2 (2022-07-19)
==================

ramp_fitting
------------

- Added documentation for the calculation of the readnoise variance [#6924]

resample
--------

- Updated code to allow for drizpars reference file param values to be loaded
  when default values in the step are set to `None` [#6921]

residual_fringe
---------------

- Fixed the residual fringe code to run on the MIRI MRS LONG detector. [#6929]

skymatch
--------

- Fixed a bug in ``skymatch`` due to which subtracted values were not saved
  in the inputs when input was an association table. [#6922]

source_catalog
--------------

- Fixed the actual units of the error array used to calculate
  photometric errors. [#6928]


1.6.1 (2022-07-15)
==================

general
-------

- Update ``stpipe`` requirement to ``>=0.4.1`` [#6925]


1.6.0 (2022-07-11)
==================

associations
------------

- Add finalization for level 3 group association candidates to require
  more than one observation amongst member entries [#6886]

datamodels
----------

- Added new MIRI MRS dither pattern "SCAN-CALIBRATION" to list of allowed
  values for the "PATTTYPE" keyword. [#6908]

- Added MJD unit to keyword comment strings for barycentric and heliocentric
  start, mid, and end times. [#6910]

- Updated schemas to include new COMPRESS keyword, as well as allowed values
  for the LAMP and OPMODE keywords. [#6918]

extract_1d
----------

- Fix error in variance propagation calculation [#6899]

- Set DO_NOT_USE flag in extracted spectrum when the IFU extraction aperture
  has no valid data [#6909]

pipeline
--------

- Update the ``Coron3Pipeline`` to use the datamodels.open() method to
  open an ASN file, and improve the construction of lists of the ASN
  members [#6855]

- Fixed the logic used in the ``calwebb_tso3`` pipeline to check for null
  photometry results. [#6912]

- Check source_ids in ``calwebb_spec3`` and force into 5 digit positive number,
  if available [#6915]

- Only apply source_id fix from #6915 to models with multiple
  sources [#6917]

ramp_fitting
------------

- Fixed multiprocessing error by removing ``int_times`` entirely in step code.
  Also, in order to work better with multiprocessing changed the way one group
  suppression gets handled and changed the location ZEROFRAME gets handled. [#6880]

saturation
----------

- Updated to set the internal threshold for NO_SAT_CHECK and NaN pixels above the
  A-to-D limit, so that they never get flagged as saturated. [#6901]

skymatch
--------

- Fixed a couple errors in the step documentation. [#6891]

source_catalog
--------------

- Updated the default background box size and minimum number of pixels.
  [#6911]

tweakreg
--------

- Added check for multiple matches to a single reference source and skip
  ``tweakreg`` step when this happens. [#6896, #6898]

wiimatch
--------

- ``wiimatch`` subpackage has been removed from ``jwst`` in favor of the
  external ``wiimatch`` package:
  https://github.com/spacetelescope/wiimatch. [#6916]


1.5.3 (2022-06-20)
==================

ami_analyze
-----------

- Fixed the creation of the output product so that it no longer contains
  an empty "SCI" extension. [#6870]

- Updated the step docs to include information about all of the available
  step arguments. [#6884]

ami_average
-----------

- Updated the step to handle inputs with different sizes for ``fit_image`` and
  ``resid_image``. Larger inputs are trimmed to match the size of the smallest
  input. [#6870]

associations
------------

- Create level 3 association for background images, and allow background
  target observations into level 2 image associations for background
  subtraction [#6878]

cube_build
----------

- Fixed bug in selecting correct values to extract from the cube pars reference file. [#6885]

datamodels
----------

- Updated many reference file schemas to include current
  CRDS rmap selectors in schema structure [#6866]

documentation
-------------

- Updated the docs for ``calwebb_detector1`` pipeline, as well as the
  ``linearity``, ``refpix``, ``ramp_fit``, ``saturation``, and ``superbias``
  steps to include information on the handling of NIRCam "Frame 0" data.
  [#6868]

- Update refpix docs to clarify roles of odd_even_rows and odd_even_columns
  parameters [#6872]

extract_1d
----------

- Catch two more errors raised in the SOSS ATOCA algorithm; one, if an input
  ImageModel uses the F277W filter (similar to #6840, which only dealt with
  input CubeModels), and another for bad DataModel input type [#6877]

- Fix variance propagation for IFU cube extraction in calculations of surface
  brightness [#6892]

flatfield
---------

- Set DO_NOT_USE DQ bit in flatfield if NO_FLAT_FIELD DQ bit is set in flat
  reference file [#6882]

pipeline
--------

- Add check to ensure SOSS ``extract_1d`` return is not None, to
  avoid photom errors in ``Spec3Pipeline`` and ``Tso3Pipeline``. [#6863]

- Updated the ``calwebb_image3`` pipeline to only science members from the
  input ASN table. [#6875]

ramp_fitting
------------

- Properly handles the returning of ``None`` from ramp fitting for fully
  saturated exposures. [#6895]

refpix
------

- Add code to refpix step to specify which parameters are used and which are
  ignored, depending on data type [#6872]

resample
--------

- Speed up the algorithm for computing the sampling wavelengths for the output
  WCS in ``resample_spec``. [#6860]

set_telescope_pointing
----------------------

- Fix SIAF default handling for missing SIAF values using pysiaf [#6869]

skymatch
--------

- Reduced memory usage when input is an ASN. [#6874]

source_catalog
--------------

- Fix bug in passing filename rather than datamodel [#6889]

straylight
----------

- Add a check that input data is IFUImageModel [#6861]

- Update straylight algorithm to use cross-artifact model [#6873]

crds
----

- Explain about CRDS PUB. [#6862]

1.5.2 (2022-05-20)
==================

align_refs
----------

- Change median filter warning message to debug level [#6853]

extract_1d
----------

- In SOSS ATOCA, catch negative infinite values in centroid finder;
  catch spline-fit errors in first order flux estimate [#6854]

linearity
---------

- Correct bug when using ZEROFRAME data. [#6851]

ramp_fitting
------------

- Remove the logic that only copied the INT_TIMES table content when processing
  TSO exposures, so that it shows up in all ``rateints`` products [#6852]

- Updated the one good group ramp suppression handler. [spacetelescope/stcal#92]

1.5.1 (2022-05-17)
==================

cube_build
----------

- Fix for residual spectral tearing in MIRI MRS multiband cubes [#6786]

dark_current
------------

- Eliminated extra copying of input model when step gets skipped [#6841]

datamodels
----------

- Update keyword comments/titles for V2_REF, V3_REF, FITXOFFS, FITYOFFS [#6822]

extract_1d
----------

- Fix bug in SOSS algorithm for bad data by replacing source of possible
  infinite values with NaNs, caused by zero division [#6836]

- Exit gracefully if data is with F277W filter; avoid masking entire wavemap
  if subarray is SUBSTRIP96 [#6840]

jump
----

- Enable multiprocessing in jump detection [#6845]

lib
---

- Update ``test_siafdb`` unit test due to recent SIAF DB update [#6842]

linearity
---------

- Adding feature to process ZEROFRAME data with the linearity step. [#6782]

ramp_fitting
------------

- Adding feature to use ZEROFRAME for ramps that are fully saturated, but
  the ZEROFRAME data for that ramp is good. [#6782]

refpix
------

- Adding feature to process ZEROFRAME data with the refpix step. [#6782]

saturation
----------

- Adding feature to process ZEROFRAME data with the saturation step. [#6782]

stpipe
------

- Log the CRDS context for pipeline and standalone step processing [#6835]

superbias
---------

- Adding feature to process ZEROFRAME data with the superbias step. [#6782]

tweakreg
--------

- Changed default value of ``fitgeom`` from ``'general'`` to ``'rshift'``
  at the request of CalWG. [#6838]

1.5.0 (2022-05-05)
==================

associations
------------

- Implement PoolRow to avoid deep copy of the AssociationPool table [#6787]

- Added valid optical paths for NRS_LAMP observations to generate
  or exclude associations using lamp, disperser and detector [#6695]

- Include filename extension for ``asn_pool`` entry, to maintain consistency
  with ``asntable`` entry [#6699]

- Add constraint on NIRCam TSGRISM exposures, preventing level 2 and 3
  associations for detector NRCBLONG [#6709]

- Add fgsid option to set_telescope_pointing [#6717]

- Formalize the mkpool utility [#6746]

align_refs
----------

- Fixed behavior generating many unnecessary and slow logging warnings on
  MIRI coronagraphy data, due to large contiguous regions of NON_SCIENCE
  pixels [#6722]

ami
---

- Allow AmiAverageStep to be run on list in command line interface [#6797]

assign_wcs
----------

- Corrected computation of crpix by backward transform of fiducial, allow
  for reference outside of detector frame [#6789]

- Fixed parsing the ``filteroffset`` file which resulted in the offset
  not being used by the WCS. [#6831]

- Fixed assignment of ``wcs.bounding_box`` in MIRI, NIRISS and NIRCAM imaging mode. [#6831]

background
----------

- Added the step parameter ``wfss_mmag_extract`` to allow for setting the
  minimum magnitude of source catalog objects to be used in the WFSS
  background subtraction process [#6788]

- Added a check to make sure that a sufficient number of background
  (source-free) pixels are available in a WFSS image before attempting
  to compute statistics and scale the WFSS background reference image
  [#6788]

cube_build
----------

- Fixed a bug in how the DQ plane of NIRSpec data is set [#6718]

- Use drizzle weight function by default instead of EMSM. [#6820]

- Fix bug for internal_cal cubes produces by move to drizzle default. [#6826]

- Fix bug for Single type cubes called by mrs_imatch using drizzle. [#6827]

cube_skymatch
-------------

- Enabled support for mnemonic DQ codes in the ``cube_skymatch`` step.
  [#6733, #6736]

datamodels
----------

- Added the new keyword "BKGMETH" for use in the ``skymatch`` step.
  [#6736]

- Drop references to transform-1.2.0 from datamodel schemas to prevent
  issues with schema features not supported by stdatamodels. [#6752]

- Remove FILETYPE keyword from core schema, and all assignments to it [#6772]

- Update rscd model to increase the size of group_skip_table to allow FASTR1, SLOWR1, FASTR100 [#6776]

- Correcting the default ZEROFRAME allocation. [#6791]

- Add the new MIRI MRS point source correction reference file data model
  MirMrsPtCorrModel. [#6762]

- Add new datamodel and schema for MIRI MRS cross-artifact reference file
  MirMrsXArtCorrModel [#6800]

- Create MSA_TARG_ACQ table extension schema [#6757]

- Added selector keywords ``readpatt`` and ``preadpatt`` to MIRI flat schema. [#6825]

documentation
-------------

- Added documentation for processing NIRSpec lamp mode data in Spec2Pipeline
  description [#6812]

- Document parameter reference files in the same manor as other references [#6806]

extract_1d
----------

- Clean the logging statements made by ``extract_1d`` to make the log
  more useful [#6696]

- Check for non-zero array size before computing sigma-clipped
  statistics in IFU mode [#6728]

- Propagate non-differentiated errors for IFU mode observations [#6732]

- Remove temporary ``soss_atoca`` parameter and make ATOCA the default
  algorithm for SOSS data [#6734]

- Add separate behavior for 2D vs (3D data with only one image)
  by passing appropriate integ value [#6745]

- Allow reference files to specify extraction region for extended
  sources, modify ``bkg_fit`` default to None while retaining ``poly``
  as default mode [#6793]

flatfield
---------

- Change DQ flags for NIRSpec flatfield where one or more component flats
  (fflat, dflat, sflat) is bad (#6794)

general
-------

- Added aliases to all steps, following step_defs naming conventions [#6740]

- Require scikit-image as a dependency (for source catalog deblending).
  [#6816]

lib
---

- Updated default suffix names for RampFit and GuiderCDS steps to
  'ramp_fit' and 'guider_cds' to match alias convention [#6740]

mrs_imatch
----------

- Use drizzle weight function by default instead of EMSM. [#6820]

photom
------

- Allow SOSS input as MultiSpecModel, and do correction on extracted 1d
  spectra [#6734]

pipeline
--------

- Improve memory performance of ``calwebb_detector1`` pipeline [#6758]

- Update the ``calwebb_spec2`` pipeline to allow for the creation of an
  optional WFSS product that's in units of e-/sec [#6783]

- Updated ``calwebb_spec2``, ``calwebb_spec3``, and ``calwebb_tso3`` to reorder
  step processing for SOSS data - ``photom`` now comes after ``extract_1d`` [#6734]

- Added ResetStep back into ``calwebb_dark`` for MIRI exposures [#6798]

ramp_fitting
------------

- Updated step docs to clarify exactly what calculations are used for
  the various flavors of variance and ERR stored in the output
  products [#6715]

- Adding feature to turn off calculations of ramps with good 0th group,
  but all other groups are saturated. [#6737]

- Fix for handling jumps in the first good group following dropped groups.
  [spacetelescope/stcal#84]

regtest
-------

- Added a residual fringe correction test [#6771]

resample
--------

- Fixed ``resample_spec`` output spectrum centering issue for MIRI LRS
  fixed-slit. [#6777]

- Re-designed algorithm for computation of the output WCS for the
  ``resemple_spec`` step for ``NIRSpec`` data. [#6747, #6780]

- Fixed handling of user-supplied ``weight_type`` parameter value for
  ``resample_spec``. [#6796]

- Fixed an issue with axis number for the spectral axis in ``resample_spec``. [#6802]

reset
-----

- Fix bug in how segemented data is corrected [#6784]

residual_fringe
---------------

- Replaced fitting the background with an astropy fitting package [#6739]

saturation
----------

- Updated to allow the step to flag neighbors of saturated pixels, which is
  controlled by the new step param ``n_pix_grow_sat``, to account for charge
  migration. [spacetelescope/stcal#83] [#6818] [#6830]

skymatch
--------

- Updated the step docs to clarify the details of the various global,
  match, and global+match methods. [#6726]

- Enabled support for mnemonic DQ codes in the ``skymatch`` step. Also
  changed default value for ``dqbits`` from 0 (exclude ALL flagged in DQ
  pixels) to ``'~DO_NOT_USE+NON_SCIENCE'``. [#6733, #6736]

- Updated to populate the "BKGMETH" keyword in output files. [#6736]

- Increased tolerance value for considering two sky polygons identical. [#6805]

source_catalog
--------------

- Fixed the KDTree calculation to use only finite source positions to
  prevent memory issues on Linux systems. [#6765]

- Updated the roundness and sharpness properties to use the source
  centroid position instead of the peak position. [#6766]

- Updated the catalog metadata. [#6813]

srctype
-------

- Add command line option to override source type [#6720]

tweakreg
--------

- Make ``fit_quality_is_good()`` member private and rename it to
  ``_is_wcs_correction_small()``. [#6781]

- Change default settings for ``searchrad``, ``tolerance``, and ``separation``
  parameters for the ``tweakreg`` step. [#6809]

- Change default value of ``brightest`` parameter in the ``tweakreg`` step. [#6810]


1.4.6 (2022-03-25)
==================

set_telescope_pointing
----------------------

- Add option --force-level1bmodel. [#6778]

1.4.5 (2022-03-23)
==================

datamodels
----------

- Updated reset model to include NINTS, NGROUPS keywords and the subarray.schema [#6749]

- Update reset model to include keyword_preadpatt.schema [#6769]

- Update rscd model to increase the size of group_skip_table to allow FASTR1, SLOWR1, FASTR100 [#6776]

reset
-----

- Read NINTS and NGROUPS from model.meta for reset reference file and data instead of using the
  shape of the data to define these values [#6749]

1.4.4 (2022-03-16)
==================

set_telescope_pointing
----------------------
- Set CRVAL* from GS_* for guider exposures. [#6751]

- Add fgsid option to set_telescope_pointing [#6717]

- Further restrict default models that can be updated. [#6767]

- Update COARSE handling of FGS, pysiaf importing, model opening,
  and removal of stale code. [#6735]


1.4.3 (2022-02-03)
==================

set_telescope_pointing
----------------------

- JP-2509 Update COARSE algorithm to use FGS1 exclusively. [#6700]


1.4.2 (2022-01-20)
==================

assign_wcs
----------

- Modified requirements for grism bounding box location to have
  width greater than one pixel [#6579]

associations
------------

- Changed restriction on Level2b creation for ``NRC_TACQ`` exposures
  to ``NRC_IMAGE`` to allow asn creation for tacq but not science [#6681]

extract_1d
----------

- Removed unnecessary verbose parameter being passed amongst
  extract_1d functions, but not user-accessible [#6579]

outlier_detection
-----------------

- Added MIRI MRS cross bands to options for the type of IFU cubes being created [#6666]

skymatch
--------

- Changed default value of ``skymethod`` step parameter to 'match' [#6580]

1.4.1 (2022-01-15)
==================

dark_current
------------

- Added docs mention of external algorithm in ``stcal`` [#6566]

datamodels
----------

- Update names of MIRI coronagraphic flats dither patterns [#6573]

jump
----

- Added docs mention of external algorithm in ``stcal`` [#6566]

- Fix issue in jump detection that occurred when there were only 2 usable
  differences with no other groups flagged. This PR also added tests and
  fixed some of the logging statements in two-point difference. [spacetelescope/stcal#74]

linearity
---------

- Added docs mention of external algorithm in ``stcal`` [#6566]

ramp_fitting
------------

- Added docs mention of external algorithm in ``stcal`` [#6566]

saturation
----------

- Added docs mention of external algorithm in ``stcal`` [#6566]

1.4.0 (2022-01-10)
==================

ami_analyze
-----------

- Call ``img_median_replace`` to replace NaN's and pixels flagged with
  DO_NOT_USE in the input image. [#6334]

assign_wcs
----------

- Open the specwcs reference file for WFSS modes using the ``with`` context
  manager. [#6160]

- Fix bug in NIRspec where ``bounding_box`` can be oversized in height for
  some of the slits. [#6257]

- Updated ``create_grism_bbox`` to be more robust against failures caused by
  bad input data. [#6309]

- Added a function that, when given RA, Dec, lambda, computes which ones project
  into a given NIRSpec IFU slice. [#6316]

- Changed in_ifu_slice in util.py to return the indices of elements in slice.
  Also the x tolerance on finding slice elements was increased. [#6326]

- Fix a bug due to which, under certain circumstances, ``PC``-matrix and
  ``CDELT`` coefficients may be removed from FITS WCS of data products. [#6453]

- Fixed bug in NIRSpec MOS slitlet meta data calculations for background slits
  consisting of multiple shutters. [#6454]

- Enabled spectral order as input to WCS for NIRISS SOSS mode. [#6496]

associations
------------

- Remove MIR_FLATMRS from Asn_Lv3MIRMRS rule. [#6548]

- Fix bug causing ``pytest`` to encounter an error in test collection when
  running with recent commits to ``astropy`` main (``5.0.dev``). [#6176]

- Enhanced level-2b ASN rules for NIRSpec internal lamp exposures to
  handle certain opmode/grating/lamp combinations that result in no data
  on one of the detectors. [#6304]

- Removed Constraint_ExtCal from Asn_Lv2WFSC constraints, as it was
  redundant with Constraint_Image_Science present. [#6384]

- Added constraint to Asn_Lv2ImageNonScience to prevent creation of asns
  for NRC_TACQ exposures with WFSC_LOS_JITTER in the DMS_NOTE. Also added
  new reduce method, Constraint.notall [#6404]

barshadow
---------

- Modify computation of correction array to remove dependencies on the
  centering of the source within the slitlet, because for extended/uniform
  sources the centering is irrelevant. This fixes bugs encountered when
  computing the correction for background signal contained within slits with
  an off-center point source. [#6454, #6459]

cube_build
----------

- Fix bug when creating cubes using output_type=channel. [#6138]

- Move computationally intensive routines to C extensions and
  removed miri psf weight function. [#6093]

- Moved cube blotting to a C extension [#6256]

- Moved variable definitions to top of code in C extension to
  support changes in #6093. [#6255]
- Added weighting option driz (3D drizzling) [#6297]

- Using assign_wsc.utils.in_ifu_slice function to determine which NIRSpec
  sky values mapped to each detector slice. [#6326]

- Fixed error in final exposure times calculated by blend headers. Only the input models
  used in the IFU cube are passed to blend headers. [#6360]

- Update of documentation to explain 3d drizzling and remove miri psf weighting [#6371]

- Fix a bug when creating internal_cal type cubes [#6398]

- Fix incorrect spatial footprint for single band MRS IFU cubes [#6478]

dark_current
------------

- Refactored the code in preparation for moving the code to STCAL. [#6336]

- Moved dark current code from JWST to STCAL. [spacetelecope/stcal#63] [#6444]

- Updated step docs to explain unique form of MIRI dark reference data [#6529]

datamodels
----------

- Remove astropy.io registration of JwstDataModel. [#6179]

- Update VELOSYS keyword comment [#6298]

- Added new keywords FPE_SIDE and ICE_SIDE to core schema [#6314]

- Fix bug preventing extra arguments when calling ``datamodels.open``
  on an ASDF file. [#6327]

- Implement memmap argument when calling ``datamodels.open`` on an ASDF
  file. [#6327]

- Fix bug in schema that disallowed valid p_grating values. [#6333]

- Add ``NDArrayType`` to list of valid types for ``RegionsModel.regions``. [#6333]

- Fix a bug in wcs_ref_models where SpecwcsModel was failing the SimpleModel
  validation as it contains a list of models rather than one simple model.
  Also add some missing allowed BAND values for MIRI MRS distortion
  and regions files.  Fix an incorrect comment on
  FilteroffsetModel. [#6362]

- Changed reference file model name from ``ResidualFringeModel`` to
  ``FringeFreq`` [#6385]

- Updated data products documentation to indicate that variance and error arrays
  are now included in resampled products. [#6420]

- Added SOSS-specific extraction parameters to core schema; add new
  datamodel to store SOSS model traces and aperture weights [#6422]

- Added the ``MirLrsPathlossModel`` for use in the ``pathloss`` step. [#6435]

- Added new column 'reference_order' to 'planned_star_table' in
  guider_raw and guider_cal schemas [#6368]

- Moved new column 'reference_order' in guider schemas' planned
  star table to second in order, after 'guide_star_order' [#6465]

- Updated moving_target schema changing mt_detector_x/y to mt_sci_x/y [#6485]

- Fixed names of NIRISS SOSS extract_1d parameter keywords to be legal FITS [#6499]

- Update PATTTYPE enum values to match spellings used in keyword dictionary [#6501]

- Updated documentation to point to stdatamodels.util
  for calls to create_history_entry [#6537]

- Added keyword EXP_TYPE to PsfMaskModel schema [#6540]

- Updated FILTEROFFSET reference file docs to add NIRCam information. [#6541]

dark_current
------------

- Fixed bug during save of optional averaged darks output, bug with
  providing step a file instead of a datamodel, added regression test [#6450]

documentation
-------------

- Update text to point to the JWST CRDS website. [#6549]

- Update to calwebb_detector documentation to include the reset step as one of the steps applied
  to MIRI data [#6785]

extract_1d
----------

- Updated to propagate SRCTYPE keyword during extraction of MIRI LRS
  fixed-slit inputs that are in ``SlitModel`` form. [#6212]

- Assign 0-indexed integration number to INT_NUM if input
  INT_TIMES table is empty. [#6369]

- Change INT_NUM assignment to 1-indexed. [#6388]

- Added NRS_LAMP as an exp_type that has the extract1d ref file in asdf format [#6460]

- Added the ``center_xy`` step argument to allow user-specified x/y
  center of IFU extraction apertures [#6503]

- Delivery of new algorithm ``ATOCA`` for SOSS extraction, along with four new reference
  files: speckernel, specprofile, spectrace and wavemap. [#6467]

- Added step parameter ``soss_atoca`` to turn ATOCA algorithm on, with box extraction
  the default algorithm [#6551]

flatfield
---------

- Updated flatfield step docs to include complete details on how the
  variance and error arrays are updated. [#6245]

- Fixed a bug in flatfield for NIRSpec BrightObj mode where the S-flat cutout
  was calculated incorrectly by not accounting for the slit offset [#6332]

- Added check to NRS_LAMP exposures that routes imaging exposures to the imaging
  half of flatfield, where they will skip the step as expected [#6462]

jump
----

- Updated jump detection step to use common code moved to stcal [#6089]

- In stcal (pr #72), several changes were made to fix existing bugs in the
  twopoint difference routine for jump detection. Some of these issues
  resulted in jumps erroneously being flagged for pixels with only two
  usable groups (i.e one usable difference). This PR on the JWST side
  fixes one of the unit tests to account for this. [#6552]

lib
---

- Implement the MAST AUI interface to the Engineering Database. [#6288]

- Fix ROLL_REF and angle_to_vector calculations [#6452]

- Fix bad implementation of ``angle_to_vector`` in ``set_telescope_pointing``. [#6452]

- Use TRACK algorithms for moving target exposures. [#6452]

- Move setting of the default method to calc_transforms. [#6482]

linearity
---------

- Use the common code in STCAL for linearity correction. [#6386]

- Update of linearity test to support STCAL PR65 [#6509]

outlier_detection
-----------------

- Revert back to using 'linear' interpolation method as default for ``blot``.
  The bug in the implementation of the bilinear interpolator in the ``drizzle``
  package is now fixed. [#6146]

- Log number of flagged outliers in ``outlier_detection`` [#6260]

pathloss
--------

- Updated the ``pathloss`` step and documentation to include processing of
  MIRI LRS fixed-slit exposures. [#6435]

persistence
-----------

- Changed logger from root to ``__name__`` [#6389]

pipeline
--------

- Added wfss_contam step to ``calwebb_spec2`` pipeline flow for WFSS modes [#6207]

- Changed logger from root to ``__name__`` for Ami3, Detector1, Dark, and Guider
  Pipelines [#6389]

- Updated the ``calwebb_spec2`` pipeline to apply the ``pathloss`` step to
  MIRI LRS fixed-slit exposures. [#6435]

ramp_fitting
------------

- Fix special handling for 2 group ramp. [spacetelescope/stcal#70]

- Fix issue with inappropriately including a flagged group at the beginning
  of a ramp segment. [spacetelescope/stcal#68]

- Pixels with negative median rates will have VAR_POISSON set to zero.
  [spacetelescope/stcal#59]

- Update ``RampFitStep`` to pass DQ flags as a parameter to the ``ramp_fit``
  algorithm code in stcal.  Bump version requirement for stcal.  [#6072]

refpix
------

- Refactored the ``subtract_reference`` routine for NRS IRS2 data to reduce
  memory usage. [#6356]

- Updated bad link to JDox in the step documentation. [#6372]

regtest
-------

- Update okifying to handle full folder updates for associations [#6218]

- Remove default cfg usage from all relevant regtests; replaced with
  either pipeline alias or Step instance [#6391]

resample
--------

- Refactor ``resample_spec`` to use a separate function for computing the output
  rectified WCS for lamp data.  [#6296]

- Fix a crash in ``resample_spec`` due to undefined variance arrays. [#6305]

- Fix handling of ``weight_type`` parameter to allow for user override. [#6406]

- Add support for specifying custom output WCS parameters to the resample
  step. [#6364]

- Make ``output_shape`` to be in the "normal" (``nx, ny``) order. [#6417]

- Updated ``drizzle`` version to ``1.13.4`` which contains a fix for the
  bug due to which some 0-weight input pixels may contribute to the output
  image. [#6517]

- Updated step docs to indicate that the default weighting type is
  now "ivm" [#6529]

- Fixed a bug in the ``ResampleSpecData.build_interpolated_output_wcs()``
  due to which, under cerain circumstances, computed output image shape
  could be very large resulting in (very) large memory usage and/or
  incorrect output WCS. [#6533]

residual_fringe
---------------
 - Added documentation on step [#6387]
 - Fixed incorrect data model name [#6487]
 - Added user option to give wavelength range that no correction will be applied [#6545]

skymatch
--------

- Improved reliability when matching sky in images with very close sky
  footprints. [#6421]

- Updated code in ``skymatch.region.py`` with latest improvements and bug fixes
  from ``stsci.skypac.regions.py``. [#6451]

- Updated documentation to clarify details of flat-fielding versus distortion
  corrections [#6546]

source_catalog
--------------

- Fixed issue with non-finite positions for aperture photometry. [#6206]

- Fixed the documentation for ``bkg_boxsize`` to reflect that its data
  type should be integer. [#6300]

- Renamed ``filter_kernel`` to ``kernel`` in the call to ``detect_sources``
  to match the new name of the argument in photutils. [#6527]

wavecorr
--------

- Location of source in NIRSpec fixed slit updated
  (keywords ``SCRCXPOS``, ``SRCYPOS``). [#6243, #6261]

- Fixed the computation of ``model.slits[i].source_xpos``
  for Nirspec fixed slit data. [#6457]

wfs_combine
-----------

- Changed method of loading input association from datamodels.load() to
  Step.load_as_level3_asn() to prevent error when target acq exposure
  not present [#6464]

wfss_contam
-----------

- Updated to process all defined spectral orders for the grism mode [#6175]

- Added step documentation [#6210]

- Fixed handling of filter/pupil names for NIRISS WFSS mode [#6233]


1.3.3 (2021-10-05)
==================

- Avoid using photutils 1.2.0 [#6378]


1.3.2 (2021-09-03)
==================

associations
------------

- Enhanced level-2b ASN rules for NIRSpec internal lamp exposures to
  handle certain opmode/grating/lamp combinations that result in no data
  on one of the detectors. [#6304]

cube_build
----------

- Fix bug when creating cubes using output_type=channel. [#6138]

- Move computationally intensive routines to c extensions and
  removed miri psf weight function. [#6093]

- Moved variable definitions to top of code in c extension to
  support changes in #6093. [#6255]

- Moved cube blotting to a c extension [#6256]

pipeline
--------

- Updated calwebb_tso3 to be more robust in handling null results from
  the ``tso_photometry`` step. [#6265]


1.3.1 (2021-08-09)
==================

lib
---

- Fixed a bug in set_telescope_pointing that was setting wrong meta for the pointing quality [#6264]


1.3.0 (2021-07-31)
==================

associations
------------

- Ensure no Lv3_WFSC associations created on group candidates [#6131]

datamodels
----------

- Add new PATTTYPE values for MIRI Coronagraphic flats:
  4QPM_LFLAT, 4QPM_PFLAT, LYOT_LFLAT, LYOT_PFLAT. [#6232]

- Update ``DarkModel`` to use uint32 for DQ array. [#6228]

- Add NOUTPUTS keyword to the ``DarkModel`` schema. [#6213]

lib
---

- Add overriding of the matrix calculations to ``set_telescope_pointing.py`` [#5843]

- Add guide star-based pointing algorithm to ``set_telescope_pointing.py`` [#5843]

resample
--------

- Fix the extreme memory consumption seen in resampling of variance arrays. [#6251]

tweakreg
--------

- Add an upper tweak threshold of 10 arcsec to tweakreg [#6252]

wfs_combine
-----------

- Add option to flip the dither locations so that images with different
  filters will have the same pixel locations [#6101]

- Fixed the refine option to correctly use the cross correlation to align
  the images if the WCS is off [#6101]


1.2.3 (2021-06-08)
==================

datamodels
----------

- Add back and use "CALCULATED" for ENGQLPTG. [#6135]

- Convert incoming Path objects to strings in datamodels.open [#6130]


1.2.2 (2021-06-08)
==================

ami_analyze
-----------

- Fix to AMI pupil phases sign error [#6128]

datamodels
----------

- Update moving target schema to match b7.8 keyword schema. [#6129]


1.2.1 (2021-06-07)
==================

associations
------------

- Asn_Lv2WFSS: Add instrument constraint. [#6114]

- Asn_Lv2NRSLAMPSpectral: Allow msaspec only if msametfl is available. [#6085]

combine_1d
----------

- Added SRCTYPE to COMBINE1D output extension headers, propagated from
  EXTRACT1D inputs [#6079]

cube_build
----------

- Fix some typos in the the arguments documentation. [#6077]

datamodels
----------

- Updated enum lists for ENGQLPTG and PATTTYPE keywords [#6081]

- Removed obsolete keyword NDITHPTS and updated attributes for NRIMDTPT [#6083]

- Added units to CombinedSpecModel table output [#6082]

- Added keywords OSS_VER, DETMODE, CMD_TSEL, NOD_TYPE, and GS_V3_PA to
  the core schema [#6086]

- Remove ``ModelContainer`` schema and refactor use of association table
  metadata within. [#6094]

general
-------

- Make CRDS context reporting pytest plugin disabled by default. [#6070]

- Removed all usage of sys.path, in associations and jwst.stpipe [#6098]

lib
---

- Updated set_telescope_pointing to populate ENGQLPTG keyword with new
  allowed values [#6088]

outlier_detection
-----------------

- Avoid using 'linear' interpolation method as default for ``blot`` due to
  a bug in the implementation of the bilinear interpolator in the ``drizzle``
  package. Now the default value will be 'poly5'. [#6116]

ramp_fitting
------------

- Re-enable multiprocessing in ``RampFitStep`` by moving code back from
  stcal package. [#6119]

scripts
-------

- Add migrate_data command with support for migrating spec_table in
  x1d files produced with <= 1.1.0 of this package. [#6055]

tweakreg
--------

- Remove attached tweakreg catalog from datamodel before exiting step [#6102]


1.2.0 (2021-05-24)
==================

ami_analyze
-----------

- Create copy of input datamodel to avoid overwriting input. [#5828]

assign_wcs
----------
- Convert the ra values to array in util.wrap_ra, but if input is a list return
  a list [#6031]

- Moved the routine wrap_ra from cube_build to assign_wcs.util. The s_region is
  now correct for data that cross ra boundary. [#6026]

- Changed evaluation of grism bounding box center from averaged extrema of
  transformed bounding box to transformed centroid of source_cat object [#5809]

- Added pixel shift to MSA slits due to 0-indexing in NIRSpec slit validation
  code, fixing difference between bounding box locations during the separate
  halves of assign_wcs runs [#5927]

- Added logic to prevent the sending of an empty list of slits to the
  validate_open_slits function, so a proper error message is provided to
  the user [#5939]

- Added computed ``spectral_region`` to ``model.meta.wcsinfo``. [#5969]

associations
------------

- Add rule Asn_MIRMRSBackground to treat background as science. [#6046]

- Updated level2b WFSS rules to only consider exposures from the same
  instrument channel when matching direct images with grism images in
  NIRCam WFSS observations. [#5786]

- Removed PATTTYPE='None' constraint from Lv3MIRMRS association rule to
  generate spec3 associations for undithered MRS observations. [#5804]

- Updated level2b WFSS rules to only consider exposures using the same
  PUPIL value (cross filter) when matching direct images with grism images
  in NIRISS WFSS observations. [#5896]

- Updated level2b and level3 TSO rules to exclude exposures with
  EXP_TYPE=NRC_TSGRISM and PUPIL=CLEAR, which can result from NIRCam
  engineering template observations. [#5946]

- Updated level2b NIRSpec FS rules to exclude exposures sharing a primary
  dither location from the list of background exposures [#5994]

background
----------

- Remove unused ``SubtractImagesStep`` [#5919]

- Added new step parameter to optionally save the combined, average
  background image: ``save_combined_background``. [#5954]

calwebb_spec2
-------------

- Updated documentation to indicate that master_background is applied to
  NIRSpec MOS exposures in the calwebb_spec2 pipeline [#5913]

calwebb_spec3
-------------

- Updated documentation to indicate that master_background is applied to
  NIRSpec MOS exposures in the calwebb_spec2 pipeline [#5913]

csv_tools
---------

- The ``csv_tools`` subpackage was removed [#6006]

cube_build
----------

- Fixed typo in ``CubeBuildStep`` spec for grating [#5839]

- Update code to read in spectral and spatial size of exposure on the sky [#5991]

- For calspec2 pipeline skip determining the dq plane in ``cube_build`` [#5991]

- Remove certain WCS keywords that are irrelevant after ``cube_build``. [#6032]

datamodels
----------

- Added ``is_star`` to ``slitmeta`` [#5788]

- Update keyword comments for NIRSpec grating wheel (GWA) keywords [#5844]

- Moved functions in ``dqflags`` and ``dynamic_mask`` to ``stcal`` [#5898]

- API change - ``stcal.dqflags.interpret_bit_flags`` and ``stcal.dynamicdq.dynamic_mask``
  now require the ``mnemonic_map`` as input. [#5898, #5914]

- Implemented new data models ``SpecKernelModel``, ``SpecProfileModel``,
  ``SpecTraceModel``, and ``WaveMapModel`` for use by new NIRISS SOSS
  reference files in optimized 1D extraction [#5925]

- Added ``FULLP`` to SUBARRAY enum list in core, subarray,
  and keyword_psubarray schemas [#5947]

- Moved JWST_[XYZ] and JWST_[DXDYDZ] keywords from primary to SCI extension
  header and updated their comment fields to indicate they'll now be in the
  barycentric frame. Also added the new OBSGEO[XYZ] keywords to the SCI
  extension header, which are in the geocentric frame. [#6050]

- Added a new datamodel, ``SegmentationMapModel`` that has an uint32 data array
  for storing the segmentation map output from ``source_catalog``. [#6051]

documentation
-------------

- Update documentation, deprecating primary use of CFG files [#5901]

- Update pipeline introduction document to include segmentation map (``segm``)
  in list of data products [#5956]

- Update ``assign_mtwcs`` step docs and reference the ``assign_mtwcs`` step in the
  ``calwebb_image3`` and ``calwebb_spec3`` pipeline docs [#6024]

extract_1d
----------

- Implemented error and variance propagation for all modes but those
  utilizing IFU cubes [#6014]

extract_2d
----------

- For WFSS removed setting srctype to UNKNOWN; added setting ``is_star`` in slitmeta [#5788]

- In NRC_TSGRISM mode replaced FITS WCS keywords with JWST specific ones. [#6005]

- Added ``specsys`` to slits. [#6005]

- Added the step parameter ``wfss_nbright`` to allow for only the N brightest
  objects to be extracted from WFSS exposures. Also changed the name of the
  ``mmag_extract`` param to ``wfss_mmag_extract``, for consistency with other
  WFSS-specific params. [#6788]

general
-------

- Update file naming conventions documentation to clarify when optional components
  will be used. [#5796]

- Update DQFLAGS table in RTD docs with new definitions for persistence and
  ad_floor in bits five and six [#5815]

- Update data products, ``calwebb_image3``, and ``source_catalog`` docs to include
  information about the segmentation map product [#5949]

- Replace documentation references to ambiguous class names with full
  paths. [#6017]

jump
-----------------

- Update the step to detect jumps in three and four group integrations [#5915].

- Change the default S/N ratio for not flagging neighbors to be a higher value to
  better reflect the correct IPC.

lib
---

- Update ``update_mt_kwds`` function in ``set_telescope_pointing.py`` to  populate the TARG_RA/TARG_DEC [#5808]

- moved ``basic_utils.multiple_replace`` to stcal. [#5898]

- Implemented window clipping algorithm for WFSS contamination corrections. [#5978]

- Updated ``set_velocity_aberration`` and ``utc_to_tdb`` to access the JWST
  position and velocity keywords from the SCI extension header, rather than the
  primary header. [#6050]

master_background
-----------------

- Updated documentation to more fully describe the various ways in which the
  step is applied [#5913]

outlier_detection
-----------------

- Outlier detection on non-dithered images is implemented with a simple sigma
  clipping, dithered outlier detection cleaned up and HST specific steps removed
  and additional tests added. [#5822]

ramp_fitting
------------

- Refactoring OLS code for ramp fitting to improve readability and maintenance.
  Also, reference to ``nreads`` is being removed and replaced with ``ngroups``
  to remove and confusion on functionality. [#5872]

- Refactoring ramp fit code separating OLS and GLS code into their own file. [#5951]

- Refactoring ramp fit code in preparation for moving code to STCAL. [#6010]

- Moved ramp fit code to STCAL. [#6023]

- Now that ramp fitting has been moved to STCAL, for the JWST unit tests to
  pass need to use STCAL 0.2.1 or greater.  The bug fix for JP-1920 were made
  in STCAL, which affected JWST unit tests for ramp fitting. [#6038]

refpix
------

- Added code to handle NIR subarrays that use 4 readout amplifiers.  Uses and
  applies reference pixel signal from available amplifiers and side reference
  pixel regions, including odd-even column separation if requested [#5926]

- Fixed a bug introduced in #5926 that affected refpix calibration of 1-amp NIR
  subarrays [#5937]

- Added regression test and unit test for NIR 4-amp subarray correction [#5967]

resample
--------

- Fix ``resample_spec`` output size from input images crossing RA=0 [#5929]

- Propagate variance arrays into ``SlitModel`` used as input for ``ResampleSpecStep`` [#5941]

- Remove certain WCS keywords that are irrelevant after resampling. [#5971]

- Propagate error and variance arrays in ``ResampleStep`` for imaging data. [#6036]

- Propagate error and variance arrays in ``ResampleSpecStep`` for 2D spectral data [#6041]

- Record ``pixel_scale_ratio`` and ``pixfrac`` from ``ResampleStep`` in header
  keywords PXSCLRT and PIXFRAC, respectively, or ``meta.resample.pixel_scale_ratio``
  and ``meta.resample.pixfrac``. [#6044]

source_catalog
--------------

- Updated the concentration indices to be calculated as flux ratios
  instead of magnitude differences. The CI column names have also been
  renamed to list the larger EE first, e.g. ``CI_50_30``. [#5810]

- Aperture-corrected total fluxes and magnitudes are now computed for
  all sources. [#5996]

- Photometric errors are now computed using the new resampled total
  error array. [#5997]

- The ``nn_dist`` column was replaced by a ``nn_label`` column
  indicating the label number of the nearest neighbor. [#5998]

- The ``is_star`` column was replaced by a ``is_extended`` column with
  inverted boolean values. [#6018]

- Circular aperture sizes now scale in the case of non-native pixel
  scales in the resampled image. [#6045]

- Segmentation map output dtype is now ``uint32`` [#6051]

srctype
-------

- Added section for WFSS mode data to set srctype based on ``is_star`` value [#5788]

transforms
----------

- Added ``is_star`` to GrismObject [#5788]

tweakreg
--------

- Fix a bug due to ``models_grouped`` now returning ``odict_values`` instead
  of lists. [#6022]

- Updated documentation to include the new "rshift" option for fit geometry [#5899]

wfss_contam
-----------

- Implemented basic step structure to apply WFSS contamination corrections, along with
  the necessary grism library modules [#5508]


1.1.0 (2021-02-26)
==================

assign_wcs
----------

- Added spectral frames to the output WCS frame of TSO and WFSS observations. [#5771]

associations
------------

- Ignore duplicate product names while handling Level 2 associations [#5780]

- Constraint added to Asn_Lv3Coron to remove background exposures [#5781]

extract_1d
----------

- Determine the background using sigma clipping of entire extended region for
  extended source IFU data [#5743]

resample
--------

- Make inverse variance ``weight_type="ivm"`` the default weighting scheme for
  multiple exposures resampled into a single output. [#5738]


1.0.0 (2021-02-22)
==================

assign_mtwcs
------------

- Fixed a bug which caused the step to fail with ``MultiSlitModel`` input. [#5758]

assign_wcs
----------

- Added velocity aberration-corrected frame ``'v2v3vacorr'`` to the WCS
  pipeline which takes into account DVA effects. [#5602]

- Renamed MIRI frame ``'V2_V3_spatial'`` to ``'v2v3_spatial'`` and
  ``'V2_V3_vacorr_spatial'`` to ``'v2v3vacorr_spatial'``. Added axes names
  to the ``'v2v3'`` frame for ``nircam``, ``niriss``, ``miri``, and ``fgs``.
  Renamed axes for ``nirspec`` from ``V2`` and ``V3`` to
  ``v2`` and ``v3``. [#5765]

- Changed units of the ``'v2v3'`` frame for ``nircam`` from ``u.deg`` to
  ``u.arcsec`` [#5765]

associations
------------

- Warn about duplicate product names and do not write duplicate associations [#5721]

- Added new Lvl2 rule, Asn_Lv2NRSLAMPImage, to run Image2 pipeline for NRSLAMP
  exposures with OPMODE=image [#5740]


combine_1d
----------

- Pull source_id from input x1d headers (from source_catalog) to populate
  c1d output headers [#5759]

cube_build
----------

- Added support for cross-dichroic configurations [#5722]

- Added infrastructure to support NIRSpec opaque + grating options to build lamp mode data [#5757]

- When building MIRI internal_cal type cubes removed the requirement that cdelt1=cdelt2 [#5757]


datamodels
----------

- Updated keyword_readpatt, core, preadpatt schemas for new MIRI detector
  readout patterns 'FASTR1', 'FASTR100' and 'SLOWR1' [#5670]

- Added extr_x and extr_y to multispec datamodel. These values are center
  of extraction region for IFU data [#5685]

- Added segmentation map output file name to core schema keywords, under
  keyword 'SEGMFILE' [#5730]

- Added '1LOS' to PATTTYPE enum list in core.schema datamodel [#5728]

- Added 'IMAGE' to OPMODE enum list [#5745]

- Added source_id to combinedspec and multicombinedspec schemas to populate
  combine1d output headers [#5759]

extract_1d
----------

- Adding writing SRCTYPE, EXTR_X, and EXTR_Y to extracted spec for IFU data [#5685]

- Only update the output x1d data using the PRIMARY input data. Prevents SCI data in x1d data [#5694]

- Fixed bug in background region fitting for image columns/rows that have zero weight
  for all pixels [#5696]

group_scale
-----------

- Fix premature model closing in group_scale_step [#5692]


lib
---

- Make EngDB_Value public for JSDP use [#5669]

- Update code in ``set_velocity_aberration.py`` functions based on Colin Cox
  suggestions: simplify DVA scale computation and improve apparent ``RA`` and
  ``DEC`` aberrated position computation. Also, attributes ``ra_offset`` and
  ``dec_offset`` of ``datamodel.meta.velocity_aberration`` have been renamed to
  ``va_ra_ref`` and ``va_dec_ref`` and their corresponding FITS keywords
  have been renamed from ``DVA_RA`` and ``DVA_DEC`` to
  ``VA_RA`` and ``VA_DEC``. [#5666]

- Make get_wcs_values_from_siaf public for JSDP use [#5669]


outlier_detection
-----------------

- Remove hard-coded MRS outlier detection values now that a parameter reference
  file exists. [#5753]

photom
------

- Fixed handling of NIRSpec IFU extended source data, so that the flux
  calibration gets converted to surface brightness [#5761]


pipeline
--------

- Empty remaining cfg files of any content [#5766]

- Remove references to Numpy globals ``np.int``, ``np.float``, ``np.bool`` and
  ``np.str`` in the package. [#5769]


ramp_fitting
------------

- Fixed bug in handling NGROUPS=2 exposures for pixels that saturate in group 2.
  Proper slope, err, and other quantities are now computed from the good data
  in group 1. [#5700]

- Update documentation to define optimal weighting algorithm [#5682]

source_catalog
--------------

- Added the segmentation map as an output data file, with
  suffix "segm". [#5730]

srctype
-------

- Changed default SRCTYPE for non-primary NIRSpec slits in a FIXEDSLIT
  exposure to 'EXTENDED' rather than 'POINT' [#5671]

- Changed logic for handling NIRSpec MOS exposures to blank out the "global"
  value of SRCTYPE, to ensure that only the individual slit-specific values
  of SRCTYPE get used downstream. [#5754]

stpipe
------

- Make jwst.stpipe independent of the rest of the jwst package and move
  core code to spacetelescope/stpipe. [#5695, #5720, #5752]

0.18.3 (2021-01-25)
===================

- Update documentation introduction to include installation and CRDS setup
  instructions. [#5659]

combine1d
---------

- Fixed code error in combine1d, creating extensions per spectral order
  with the same input data [#5644]

ramp_fitting
------------

- Fix a bug in estimating the max number of segments that will be needed
  to fit any pixel [#5653]

set_telescope_pointing
----------------------

- Update the check in set_telescope_pointing that determines whether an
  exposure is TSO mode to always consider hardwired TSO EXP_TYPEs as TSO,
  regardless of TSOVISIT and NINTS settings. [#5657]

white_light
-----------

- Fixed error causing multi-segment data to reject int_times
  for MJDs [#5566]


0.18.2 (2021-01-19)
===================

associations
------------

- JWSTDMS-410 Asn_Lv2NRSLAMPSpectral: Break out the negative cases [#5635]

- Update MIRI LRS-Fixedslit ALONG-SLIT-NOD backgrounds strategies [#5620]

cube_build
----------

- Do not allow variables defined in spec (part of the cube_build_step class) to
  be changed, to allow calspec2 to loop over a list of files and run the
  pipeline. [#5603]

datamodels
----------

- Updated schemas for new keywords CROWDFLD, PRIDTYPE, PRIDTPTS, PATTNPTS, SMGRDPAT,
  changed name of SUBPXPNS to SUBPXPTS, and new allowed values for PATTTYPE. [#5618]

flat_field
----------

- Added DO_NOT_USE to pixels flagged as NON_SCIENCE for non-NIRSpec data [#5601]

outlier_detection
-----------------

- Account for the background subtracted data in the blot image for determining
  the noise image used in flagging outliers [#5601]

set_telescope_pointing
----------------------

- Updated to populate XREF_SCI, YREF_SCI keywords for all exposures with
  TSOVISIT=True, not just NRC_TSGRISM mode. [#5616]

0.18.1 (2021-01-08)
===================

combine1d
---------

- Output FITS now contains separate combine1d extensions for each spectral
  order present in the data [#5204]

cube_build
----------

- Tweaked pixel wavelength preselection range to avoid truncation at the ends
  of the cubes. [#5598]

datamodels
----------

- Fix missing CHANNEL entry in distortion reffile schema. [#5553]

extract_1d
----------

- For IFU data (NIRSpec and MIRI) the extraction radius is now a varying size
  based on wavelength. The apcorr correction is a function of wavelength and
  radius size. Fixes a bug in units conversion for applying the apcorr correction.
  The units are now correctly converted from arcseconds to pixels. Added an
  new method to apply the apcorr correction for IFU data. [#5506]

pipeline
--------

- Removed all unnecessary parameter settings from cfg files for all steps
  and pipelines, and removed references to step config files from most
  pipeline modules (only kept those that are necessary for intended
  functionality). [#5574]

skymatch
--------

- Fixed a bug due to which sky matching may fail under certain circumstances
  such as using 'mode' statistics on a single pixel (after sigma-clipping). [#5567]

stpipe
------

- Removed unused LinearPipeline class. [#5590]

wavecorr
--------
- Fixed bugs in wavecorr. [#5570]

0.18.0 (2020-12-21)
===================

ami
---
- Update code to use two new input parameters: psf_offset,rotation_search [#5548]

- Update code and unit tests to use new ami_analyze algorithms [#5390]

- Update ami_analyze to extract a SUB80 subarray from full-frame images [#5437]

assign_wcs
----------

- Add nrs_verify to the NIRSpec exposure list [#5403]

- Enable resample_spec for NIRSpec line lamp exposures [#5484]

- Added SIP approximation to WCS for imaging modes. FITS WCS keywords added to meta.wcsinfo. [#5507]

- Fix bug where subarray bounding boxes were 1 pixel too small. [#5543]

- Mark Nirspec slits which project on less than one pixel as invalid. [#5554]

associations
------------

- Asn_Lv2WFSS: Add segmentation map exposure to Level2 WFSS associations [#5532]

- Add new dither keyword subpxpts to constraints [#5525]

- Add further constraints to rule Asn_Lv2NRSLAMPSpectral such that associations
  are created only when LAMP is on and OPMODE indicates a valid optical path. [#5496]

- Restrict association creation based on optical path for NIRSpec Fixed-slit and IFU [#5504]

- Asn_Lv3SpecAux: Add optical element constraint [#5479]

- Add utility asn_gather [#5468]

- Do not allow target acqs to be considered TSO [#5385]

- Add NRS_VERIFY to the list of target acq/confirmation images [#5395]

cube_build
----------

- When making SINGLE type cubes for outlier detection or mrs_imatch data not in the
  appropriate channel/grating is skipped [#5347]

- If outlier detection has flagged all the data on a input file as DO_NOT_USE, then
  skip the file in creating an ifucube [#5347]

- Refactor DataTypes handling of ModelContainer. [#5409]

datamodels
----------

- Skip serializing `None` in datamodels to be compatible with ``asdf>=2.8`` [#5371]

- Implement full class deprecator decorator and use for MIRIRampModel [#5382]

- Add NRS_VERIFY to the core schema as an allowed EXP_TYPE [#5395]

- Remove logging from DataModel.close [#5413]

- Updated keyword schemas for EXP_TYPE and MODULE, to keep in sync with the
  JWST Keyword Dictionary [#5452]

- Added flatfield and photom correction arrays to slit data models [#5460]

- Move core ``jwst.datamodels`` code to ``stdatamodels`` package and add it as
  an install dependency [#5433]

- Update schemas to include new allowed SUBARRAY values for FGS ASIC tuning
  modes [#5531]

- Add meta.visit.pointing_engdb_quality entry to correspond to ENGQLPTG keyword [#5556]

- Update Moving Target CHEBY table extension schema for changes to column
  definitions in the JWSTKD and SDP [#5558]

- Update distortion reference file schema to have ``meta.instrument.channel``
  keyword [#5553]

extract_1d
----------

- Fixed bug involving the determination of source RA/Dec for resampled Slit
  data. [#5353]

- Updated to use an EXTRACT1D reference file for NIRCam TSGRISM exposures;
  added step param "bkg_fit" to allow for mean and median options in background
  computation, in addition to the existing polynomial fit; fixed bug in
  background computation that was preventing background subtraction from
  ever happening. [#5414]

- Fixed bug involving the processing of WFSS observations when there's only
  one spectrum instance for a given source. [#5439]

fits_generator
--------------

- Addressed deprecated get_children method of XML parser.  Changed type of PATTSIZE from
  float to string in templates. [#5536]

flatfield
---------

- Fixed bug in sending NIRSpec AUTOWAVE exposures to the spectroscopic
  processing branch. [#5356]

- Updated branch logic to handle NRS_LAMP exposures as spectroscopic. [#5370]

- Updated NIRSpec fixed-slit processing to compute and save correction
  values for both point and uniform sources in the primary slit when it
  contains a point source, in order to support master background corrections.
  [#5462]

jump
----

- Fixed bug in the minimum number of groups per integration for the jump
  detection step by changing it from 3 to 5. [#5376]

- Various rework to reduce memory usage and increase readability. [#5404]

master_background
-----------------

- Update the NIRSpec MOS master background logic to only proceed with processing
  after verifying that there are both background and source slits available in
  the input dataset. [#5370]

outlier_detection
-----------------

- Implement memory check in resample to prevent huge arrays [#5354]

photom
------

- Updated NIRSpec fixed-slit processing to compute and save correction
  values for both point and uniform sources in the primary slit when it
  contains a point source, in order to support master background corrections.
  [#5463]

pipeline
--------

- Update ``Image3Pipeline`` to allow sky subtraction when input contains
  only one image (group). [#5423]
- Enable resample_spec for NIRSpec line lamp exposures in Spec2Pipeline [#5484]

ramp_fitting
------------

- Update to store output as an ``IFUImageModel`` for NIRSpec AUTOWAVE exposures
  using the IFU mode. [#5356]

- Update to add 'DO_NOT_USE' DQ flag to pixels with all groups flagged as
  saturated. [#5367]

resample
--------

- Implement memory check in resample to prevent huge arrays [#5354]

- Add ``pixel_scale_ratio`` parameter to allow finer output grid. [#5389]
- Enable resample_spec for NIRSpec line lamp exposures [#5484]

reset
-----
- Turn the step back on for the calwebb_detector1 pipeline [#5485]

saturation
----------

- Set saturation threshold to A-to-D limit of 65535 for pixels flagged with
  NO_SAT_CHECK in the saturation reference file, instead of skipping any
  test of those pixels. [#5394]
- Flag groups values below A/D floor (0 DN) (#5422)

set_telescope_pointing
----------------------

- Add logging of the found quaternion information [#5495]
- Handle cases where engineering database's pointing mnemonics are all zero over the requested time range [#5540]
- Set value of keyword ENGQLPTG to CALCULATED or PLANNED depending on whether pointing telemetry was used to
  update the WCS [#5556]

skymatch
--------

- Fix a bug in ``skymatch`` that would result in a crash when ``skymethod``
  contains ``'global'`` and the *single image group*'s sky cannot be computed
  (e.g., because all pixels are flagged as "bad"). [#5440]

stpipe
------

- Implement utility function all_steps and fix crds reference file retrieval for non-datamodels [#5492]

tso_photometry
--------------

- Place aperture using header keywords XREF_SCI and YREF_SCI instead of
  CRPIX1 and CRPIX2 [#5533]

- Fixed the flux units in the output photometry catalog. [#5529]

tweakreg
--------

- Add support for the new ``fitgeom`` mode: ``'rshift'`` that can fit only
  for shifts and a rotation. [#5475]

wfs_combine
-----------

- Add checking for bad pixels by using DO_NOT_USE rather than DQ>0. [#5500, #5519]

white_light
-----------

- Add support for step parameters ``min_wavelength`` and ``max_wavelength`` to modify
  the wavelength region over which the flux integration is calculated. [#5501]

0.17.1 (2020-09-15)
===================

associations
------------

- Add product name override to the ``IFUGratingBkg`` class, to prevent the default
  "clear" suffix showing up in NIRSpec IFU product names. [#5326]

barshadow
---------

- Implement using a user-supplied correction which overrides all references. [#5302]

- Implement applying the inverse operation. [#5302]

blendmeta
---------

- Do not close files that were not opened by blendmodels [#5299]

cube_build
----------

- If every wavelength plane of the IFU cube contains 0 data, cube_build is skipped [#5294]

- Remove "clear" suffix from MIRI MRS product name templates [#5326]

flat_field
----------

- Update how the flat field reference dq mask is used for NIRSpec MOS data [#5284]

- Implement providing a user-supplied flat field which overrides all references. [#5302]

- Implement applying the inverse operation. [#5302]

master_background
-----------------

- Create new step ``MasterBackgroundNrsSlits`` step to handle NIRSpec MOS data in ``Spec2Pipeline`` [#5317]

- Implement option to save the 2d version of the calculated master background [#5317]

outlier_detection
-----------------

- Fix bug where background was being subtracted on the input data [#4858]

pathloss
--------

- Implement using a user-supplied correction which overrides all references. [#5302]

- Implement applying the inverse operation. [#5302]

photom
------

- Implement using a user-supplied correction which overrides all references. [#5302]

- Implement applying the inverse operation. [#5302]

pipeline
--------

- Spec3Pipeline check whether master background subtraction has already occurred. [#5308]

- Implement master background subtraction in Spec2Pipeline for NIRSpec MOS data. [#5302]

- Include the per-slit failure traceback in any RuntimeError raised in Spec2Pipeline. [#5315]

scripts
-------

- Add pointing analysis commands v1_calculate and pointing_summary. [#5311]

stpipe
------

- Do not attempt prefetch on pipelines that are set to not allow prefetch. [#5363]

ramp_fitting
------------

- Reinstate copying of INT_TIMES table to output rateints product for TSO exposures. [#5321]

tso_photometry
--------------

- Fix a bug in the computation of integration time stamps when the INT_TIMES
  table is not available. [#5318]

0.17.0 (2020-08-28)
===================

align_refs
----------

- Add bad pixel replacement for target and psf images [#4973]

assign_mtwcs
------------

- Skip the step if any input MT_RA/DEC keyword values are missing. [#5015]

assign_wcs
----------

- Enabled ``filteroffset`` correction for NIRISS and NIRCAM imaging modes. [#5018, #5027]

- Pass an optional ``input_frame`` parameter in ``assign_wcs.util.wcs_from_footprints``. [#5120]

- Improved calculation of bounding boxes in grism images. [#5122]

- Added two new optional parameters to ``utils.cerate_grism_bbox`` - ``wfss_extract_half_height``
  and ``wavelength_range``. [#5140]

- Shifted the bounding box of a resampled WCS by - 0.5 px to account for the
  center of the pixel. [#5241]

- Enable NIRSpec lamp processing in calspec2 pipeline. [#5267]

associations
------------

- Update diagrams in documentation to change sloper to detector1. [#4986]

- Update level-3 rules to exclude IFU exposures from ``calwebb_tso3`` associations. [#5202]

- Fix formatting error in Asn_IFUGrating product name construction. [#5231]

barshadow
---------

- Correct bar shadow parity bug for yslit. [#5095]

combine_1d
----------

- Skip spectra that are degenerate when combining [#5037]

cube_build
----------

- Changed default weighting to 'emsm'. [#5277]

- Fixed formatting of NIRSpec s3d output product names. [#5231]

- Modified NIRSpec blotting to the find min and max ra and dec for each slice and only
  invert those values on slice that fall in range [#5144]

- Changed default weighting back to 'msm' until NIRSPEC cube pars ref file contains emsm info [#5134]

- Added checks read from cube pars reference file that parameters have valid data [#5134]

- Change the name of default cube type from ``world`` to ``skyalign`` [#4974]

- Add ``ifualign`` cubes to be cubes rotated on sky to align with ifu instrument plane [#4974]

- Change the name of MIRI ``alpha-beta`` cube type to ``internal_cal`` [#4974]

- Add ability to make NIRSpec ``internal_cal`` ifu cubes aligned with slicer plane [#4974]

- Change default weighting from ``msm`` to ``emsm`` [#4974]

- NIRSpec IFU cubes built from all wavelengths rather than those defined in cube par ref file [#4974]

- Removed wavelength planes that contained only 0 data. These planes are edge cases [#4974]

datamodels
----------

- Add iscopy to ModelContainer init [#5256]

- Re-enable FITS-hash by default. [#5191]

- Add blend rule for keywords DETECTOR and MODULE. [#4998]

- Add methods ``Model.info`` and ``Model.search``. [#4660]

- Trim MT_RA, MT_DEC keyword comments to fit within FITS record. [#4994]

- Add enum list and default value of 'NONE' for ``meta.instrument.lamp_mode`` [#5022]

- Add TIMEUNIT keyword to schemas. [#5109]

- Split ``pathloss`` object into ``pathloss_ps`` and ``pathloss_un`` in schemas. [#5112]

- Add "PERSISTENCE" DQ flag definition. [#5137]

- Fix nonsensical premature closing of FITS file of a ``DataModel``. [#4930]

- Add a hash set/check to DataModel I/O to check whether schema traversal is necessary. [#5110]

- Update underlying MultiExposureModel from the SourceModelContainer models. [#5154]

- Add new MIRI LRS dither patterns to PATTTYPE enum list. [#5254]

extract_1d
----------

- Implement aperture corrections in the Extract1dStep. [#4902]

- Fix bug in creating a polynomial fit used in background extraction. [#4970]

- Recheck the input model container in run_extract1d to select the correct processing [#5076]

- Rework/refactor many functions for style and readability. [#5079]

- Checks subwcs and new_slit variables exist before trying to delete them. [#5093]

- Parameter ``mmag_extract`` is now propagated to the extraction routine. [#5122]

- Updated the logic for when and how to use the source position to offset the
  location of the extraction regions specified in the EXTRACT1D reference file. [#5157]

- Fixed the conversion of flux to surface brightness for IFU extended source case [#5201]

- Fixed bugs in aperture correction for NIRSpec multi-slit modes. [#5260]

extract_2d
----------

- Check that ``subwcs`` and ``new_slit`` variables exist before trying to delete them [#5093]

- Move NIRSpec wavecorr routines to the ``wavecorr`` step. [#5133]

- Added a new optional integer parameter to extract_2d (``wfss_extract_half_height``)
  which allows a user to specify the extraction height in the
  cross-dispersion direction for WFSS mode. [#5140]

flat_field
----------
- For NIRSpec BOTS and ALLSLITS add the slit start corner to the subarray start corner
  when determining what region of the flat_field reference files to extract. [#5269]

- Enable NIRSpec lamp processing in calspec2 pipeline. [#5267]

fringe
------

- Update the fringe step to handle 3D inputs for MIRI MRS TSO mode. [#5202]


master_background
-----------------

- Fix open files bug [#4995]

- Update to include pathloss corrections to NIRSpec IFU background [#5125]

mrs_imatch
----------

- MRSIMatchStep to create its ModelContainers with ``iscopy=True`` [#5256]

outlier_detection
-----------------

- Update median filter to use numpy's nanmedian. [#5114]

- Fix outlier_detection bug when saving intermediate results. [#5108]

- Update logic to correctly handle input ``CubeModel`` that have only
  1 integration. [#5211]

pathloss
--------

- Fix bug in NIRSpec IFU data that causes valid pixel dq flags to set to
  NON-SCIENCE in the region of an overlapping bounding box slice [#5047]

- Update to save both point source and uniform source 2D pathloss correction
  arrays to output. [#5112]

persistence
-----------

- Flag pixels with high persistence using "PERSISTENCE" DQ flag instead
  of "DO_NOT_USE". [#5137]

pipeline
--------

- Refactor the ``Image3Pipeline`` to use ``stpipe`` infrastructure. [#4990]

- Fix ``Coron3Pipeline`` to blend headers just from each input science model,
  not every integration. [#5007]

- Fix open files bug in ``get_config_from_reference`` class method, and in
  ``Spec2Pipeline``, ``Spec3Pipeline`` and ``tso3``. [#4995]

- Update ``calwebb_tso3`` to do more robust checking of input data type.
  [#5107]

- Update the ``Spec2Pipeline`` to include the new ``wavecorr`` step and put
  ``srctype`` before ``wavecorr``. [#5133]

- Update the ``Spec2Pipeline`` to skip ``extract_1d`` for IFU data that
  have not had a cube built (e.g. MIRI MRS TSO), and update the
  ``calwebb_tso-spec2.cfg`` configuration to turn on the ``fringe`` step
  and turn off ``cube_build`` for MIRI MRS TSO. [#5202]

- Update the ``Coron3Pipeline`` logic to correctly handle inputs that have
  only 1 integration. [#5211]

- Refactor Spec2Pipeline for execution logic and step flow isolation [#5214]

- Update ``Ami3Pipeline`` to only process psf and science members from the
  input ASN. [#5243]

- Enable NIRSpec lamp processing in calspec2 pipeline. [#5267]

photom
------

- Fix bug in NIRSpec IFU data that causes valid pixel dq flags to set to
  NON-SCIENCE in the region of an overlapping bounding box slice [#5047]

ramp_fitting
------------

- Add multi-processing capability. [#4815]

- Fix crash when DRPFRMS1 is not set [#5096]

- Update to always create the rateints product, even when NINTS=1. [#5211]

resample_spec
-------------

- Fix artifacts in resampled NIRSpec slit data caused by NaNs in the WCS [#5217]

source_catalog
--------------

- Use ``gwcs.WCS`` instead of FITS WCS. [#5120]

- Changed the type of column ``is_star`` from float to bool. [#5140]

- Implemented algorithm for determining whether a source is a star.
  [#5234]

stpipe
------

- Limit reference file prefetch to the first "science" exptype
  when a pipeline has an association as input. [#5031]

- Remove further sloper references. [#4989]

- Enable prefetch of pars reference files for associations. [#5249]

transforms
----------

- Wrap first spherical angle ("RA") at 360 degrees in the forward ``V23ToSky``
  transformation and to 180 degrees for the inverse transformation ("V2").
  This is now done using models defined in ``astropy`` and ``gwcs`` packages
  replacing ``V23ToSky`` model in JWST's WCS pipeline. [#5206]

wavecorr
--------

- Implemented the ``wavecorr`` step by pulling routines from the
  ``extract_2d`` step. [#5133]

0.16.2 (2020-06-10)
===================

- Fixed ``packaging`` dependency installation issue.  [#4977]


0.16.1 (2020-05-19)
===================

assign_wcs
----------

- Update keyword and attribute usage around SkyObject to reflect updated keywords. [#4943]

- Refactor PPS origin of NIRSpec MOS shutters from top left to bottom left. [#4959]

associations
------------

- Modify NIRSpec IFU level-3 ASN rules to include only one grating per association [#4926]

calwebb_coron3
--------------

- Update coron3 for new outlier detection application [#4968]

datamodels
----------

- Add ``to_container`` to ``CubeModel`` to convert a cube to a list of images [#4968]

- Add ``getarray_noinit`` to ``DataModel`` to access arrays without causing initialization [#4968]

- Limit looping over HDU's while resolving arrays in schema [#4951]

- Relax asdf requirement and use validator flag when asdf 2.6.x is installed [#4905]

- Updated core schema to include recent Keyword Dictionary changes
  (remove TIME-END; add TDB-BEG, TDB-MID, TDB-END, XPOSURE, TELAPSE)
  [#4925]

- Populate meta.asn.table_name when an association is loaded into a
  ``ModelContainer``. [#4873]

extract_1d
----------

- Add aperture correction in extract_1d processing. [#4902]

lib
---

- Update SkyObject keys. [#4943]

mrs_imatch
----------

- Fix ``mrs_imatch`` to avoid calls to ``sigma_clipped_stats`` with all-zero
  arrays. [#4944]

photom
------

- Fix flux units in photom for MultiSlit cases. [#4958]

pipeline
--------

- Updated calwebb_image3 pipeline to only load science and background member
  types from an input ASN. [#4937]

- Updated the calwebb_spec2 pipeline to only use the basename of the source
  catalog file when updating the source_catalogue keyword for WFSS inputs.
  [#4940]

rscd
----

- Fixed bug when the READPATT/SUBARRAY data is not found in RSCD reference file [#4934]

source_catalog
--------------

- Add more concentration indices and update step docs. [#4906, #4908]

- Added fallback background estimation method to make background
  estimation moare robust. [#4929]

- Fixed the nearest-neighbor code to handle the case of exactly one
  detected source. [#4929]

- Update abmag error calculation. [#4945]

- Exit gracefully if APCORR ref file is missing. [#4948]

tweakreg
--------

- Added align_to_gaia processing as an option [#4599]



0.16.0 (2020-05-04)
===================

ami
---

- Reorganized step documentation [#4697]

assign_wcs
----------

- Updated MIRI imaging distortion to use new filteroffset file format [#4776]

associations
------------

- Update asn_from_list to have default values in the asn header [#4720]

- Update rules so exclude dark files from associations [#4668]

- Update association rules so that nodded observations produce level 3 asn's [#4675]

cmdline
-------

- Re-enable exception tracebacks from strun for issues outside step processing [#4761]

coron
-----

- Reorganized step documentation [#4697]

datamodels
----------

- Update schemas to add moving_target_position and cheby tables to the level1b
  schema [#4760]

- Deprecate ``DrizProductModel`` and ``MultiProductModel`` and replace with
  updated versions of ``ImageModel`` and ``SlitModel`` that include "CON" and
  "WHT" arrays for resampled data. [#4552]

- Remove lev3_prod schema and move resample-related keywords to
  core schema. [#4552]

- Add data models for spectroscopic mode APCORR reference files. [#4770]

- Added ``pupil`` to the ``FilteroffsetModel`` to support NIRCAM and NIRISS WCS. [#4750]

- Removed old MIRI-specific filteroffset schema.  [#4776]

- Added FASTGRPAVG[8,16,32,64] to the READPATT keyword allowed values. [#4818]

- Added the SRCTYAPT keyword and moved SRCTYPE to the SCI extension header of
  all applicable data model schemas. [#4885]

exp_to_source
-------------

- Resulting MultiExposureModels are now updated with header information from the inputs. [#4771]

extract_1d
----------

- Updates for handling resampled input data as ``ImageModel``, ``SlitModel``,
  and ``MultiSlitModel``, instead of ``DrizProductModel`` and ``MultiProductModel``,
  which are deprecated. [#4552]

- Remove pixel-by-pixel calls to wcs; copy input keywords to output for
  more types of input data. [#4685]

- Updated to create a single ``x1d`` product per source for WFSS data, containing
  all extracted spectra for a given source, instead of multiple ``x1d`` files per
  source. [#4846]

extract_2d
----------

- Change the source type for NIRSpec MOS sources with stellarity = -1 from
  UNKNOWN to POINT. [#4686]

master_background
-----------------

- Updated step arguments in the documentation. [#4723]

- Fix issue with files left open at end of step [#4775]

mrs_imatch
----------

- Updated step to use EMSM cube weighting, and to perform iterative sigma
  rejection of sources prior to running the background solver.  [#4732]

outlier_detection
-----------------

- Updated step arguments in the documentation. [#4723]

- Change outlier and resample DQ bit usage.  [#4726]
  Default value of ``good_bits`` now includes all DQ flags except ``DO_NOT_USE``.
  Also, newly flagged outliers are flagged with ``DO_NOT_USE + OUTLIER``.

- Added a hardcoded declaration of a reasonable scale parameter for MIRI MRS as a stopgap
  measure until a parameter reference file can pass one more cleanly. [#4778]

pipeline
--------

- Update ``calwebb_detector1`` to reduce the memory used in processing. [#4643]

- Update ``calwebb_coron3`` to return ``ImageModel`` instead of ``DrizProductModel``,
  when necessary. [#4552]

- Fix issue with files left open at end of ``calwebb_spec2`` [#4775]

- Update ``calwebb_spec3`` to use suffix ``c1d`` for ``combine_1d`` products.
  [#4846]

- Update ``calwebb_spec3`` to update the ASNTABLE keyword in all output
  products, to reflect the name of the spec3 ASN used as input. [#4865]

resample
--------

- Update to return resampled data in an ``ImageModel``, instead of
  ``DrizProductModel``. [#4552]

- Updated documentation to include step arguments and reference file
  description. [#4723]

- Change outlier and resample DQ bit usage.  [#4726]
  The parameter ``good_bits`` has been removed in favor of allowing all
  DQ flags except for ``DO_NOT_USE``

- Updated to reject pixels with DQ flag NON_SCIENCE, in addition to
  DO_NOT_USE. [#4851]

resample_spec
-------------

- Update to return resampled data in a ``SlitModel`` or ``MultiSlitModel``,
  instead of ``DrizProductModel`` or ``MultiProductModel``. [#4552]

- Fix bug that was causing resampled MIRI LRS fixed-slit data to be all zero.
  [#4552]

- Enable model metadata blending [#4765]

rscd
----

- Added baseline algorithm that flags groups [#4669]

set_telescope_pointing
----------------------

- Update to add moving target coords to the header [#4760]

source_catalog
--------------

- Update to use ``ImageModel`` for resampled input data, instead of
  ``DrizProductModel``. [#4552]

- Updated step arguments in the documentation. [#4723]

- Updated to include aperture photometry and aperture corrections. [#4819]

- Rename AB-to-Vega reference file type to ABVEGAOFFSET. [#4872]

srctype
-------

- Change default source type for NRS_IFU from POINT to EXTENDED. Change the source
  type for NIRSpec MOS sources with stellarity = -1 from UNKNOWN to POINT. [#4686]

- Modified the step to use the SRCTYAPT keyword to get the user input value from
  the APT and store the derived source type in the SRCTYPE keyword. [#4885]

stpipe
------

- Unhide exceptions during CRDS steppars retrieval [#4691]

- Add command line and environmental options to not retrieve steppars references [#4676]

- Use only a single member of an association for CRDS STEPPARS checking [#4684]

- Fix handling of the boolean-like environmental variables PASS_INVALID_VALUES and STRICT_VALIDATION [#4842]

strun
-----

- Re-enable exception tracebacks from strun for issues outside step processing [#4761]

tweakreg
--------

- Updated step arguments in the documentation. [#4723]


wfs_combine
-----------

- Update the value of the ASNTABLE keyword in the output ``wfscmb`` product. [#4849]

0.15.1 (2020-03-10)
===================

assign_wcs
----------

- Fix NIRISS WFSS FWPOS angle bugs [#4653]

- Replaced FITS WCS transforms with GWCS transforms in computing bounding boxes of grisms slits. [#4665]

datamodels
----------

- Update schema-editor to match documentation and clarify execution [#4587]

- Remove the init file usage. Way too confusing [#4645]

mrs_imatch
----------

- If the background polynomial contains any Nan Values the mrs_imatch step is skipped [#4642]

stpipe
------

- Revert "JP-1090: Remove setLevel calls (#4621)" [#4667]


0.15.0 (2020-02-28)
===================

assign_wcs
----------

- A ``ValueError`` is now raised if input data is missing ``xref_sci`` or
  ``yref_sci`` keywords. [#4561]

associations
------------

- Cull Association tests [#4610]

- Correct PATTTYPE values in ASN level 3 rules [#4570]

- Update act_id format to allow base 36 values in product name [#4282]

- Refactor association logging configuration [#4510]

combine_1d
----------

- Check output pixel numbers for NaN [#4409]

datamodels
----------

- Update schema-editor to match documentation and clarify execution [#4578]

- Force data model type setting on save [#4318]

- Deprecate ``MIRIRampModel`` [#4328]

- Make ``memmap=False`` be the default in ``datamodels`` [#4445]

- Update schemas to add the ``id`` field and switch relative references
  from filesystem paths to URIs.  Make ``schema_url`` absolute to facilitate
  subclassing DataModel with schemas from other asdf extensions. [#4435]

- Update core.schema.yaml to include new allowed values for PATTTYPE
  [#4475, 4517, 4564]


- DataModel.update() now has ``extra_fits=False`` kwarg that controls whether
  an update happens from the ``extra_fits`` section of the datamodel.  Default
  is to stop doing this by default, i.e. ``False``. [#4593]

- Add units to filteroffset schema.  [#4595]

- Updated ``slitdata.schema.yaml`` to include ``SRCRA`` and ``SRCDEC`` for
  MOS slitlets to FITS SCI headers. These values are taken from the MOS
  metadata file. [#4613]

- Many keyword updates to bring us in-sync with KWD. [#4602, #4627]

- Update schemas to use transform-1.2.0. [#4604]

- Allow FileNotFoundError to be raised. [#4605]

extract_1d
----------

- Updated to work with the current output from photom [#4369]

- Fixed bug regarding background for NIRSpec or NIRISS (SOSS) point source
  spectra. [#4459]

extract_2d
----------

- For GRISM data, the variance arrays and INT_TIMES table are copied to output,
  and keywords SLTSTRT1 and SLTSTRT2 are set to the pixel location of the
  cutout in the input file. [#4504]

- A ``ValueError`` is now raised if the input data is missing ``xref_sci`` or
  ``yref_sci`` keywords. [#4561]

- Fix the WCS subarray offsets for NIRCam TSGRISM cutouts [#4573]

- Added ``source_ra`` and ``source_dec`` to MSA ``Slit`` with values
  from the MSA metadata file. [#4613]

master_background
-----------------

- Updated to fill the asn table and asn pool names. [#4240]

model_blender
-------------

- Do not overwrite rules with defaults. [#4521]

outlier_detection
-----------------

- Check for a zero array before sigma clipping [#4598]

- Fix bug and logic pertaining to detecting if the background has been
  subtracted or not. [#4523]

pipeline
--------

- Hardwire required pipeline outputs in the pipeline. [#4578]

- Added FGS_IMAGE to the exposure types to apply resampling in
  calwebb_image2.py [#4421]

- Make the naming and writing out of the resampled results to an ``i2d`` file
  in ``Image2Pipeline`` consistent between config and class invocations [#4333]

- Don't try to save the ``cube_build`` result if the step is skipped in the
  ``calwebb_spec2`` pipeline. [#4478]

- Use the ``overwrite`` option when saving the white-light photometry catalog in
  the ``calwebb_tso3`` pipeline. [#4493]

- Fixed error in formatting of example ASN file contents in the documents for
  the ``calwebb_coron3`` and ``calwebb_ami3`` pipelines. [#4496]

- Fixed the ``calwebb_tso3`` calculation of the number_of_integrations recorded
  in the photometric table product to avoid ``astropy.table`` merge conflicts.
  [#4502]

photom
------

- Added ``spectral_order`` to the fields matching the ``photom`` reference files
  for NIRCAM WFSS and TSGRISM modes. [#4538, 4558]

refpix
------

- Interchanged alpha and beta reference arrays; use the DQ extension [#4575]

- Fixed bugs in PR #4575; added unit tests [#4596]

- Changed the data type of columns OUTPUT and ODD_EVEN in the section of the
  schema for the DQ table in the NIRSpec IRS2 refpix reference file [#4618]

residual_fringe
---------------

- First implementation of step. Added third party package (BayesicFitting) to setup.cfg [#6211]

- Fixed suffix defined in spec [#6347]

- Fixed an error when a filename was give as the input to apply the residual fringe correction [#6349]

- Updated residual fringe reference data model to support new delivery of reference files [#6357]


set_telescope_pointing
----------------------

- Round S_REGION values in ``set_telescope_pointing`` [#4476]

source_catalog
--------------

- Remove directory path when populating SCATFILE keyword. [#4597]

srctype
-------

- Updated logic to populate SRCTYPE in all slit instances of slit-based
  data models. [#4541]

stpipe
------

- Fix sub-step nesting in parameter reference files [#4488]

transforms
----------

- Removed ``TPCorr`` WCS correction model as it is now defined in ``tweakwcs``
  as a compound model of elementary ``astropy`` and ``gwcs`` models. [#4790]

- Refactored the WFSS transforms to improve performance. [#4603]

- Added ``source_ra`` and ``source_dec`` to the ``Slit`` namedtuple
  with default values of 0.0. These are populated from the MSA metadata
  file. [#4613]

tweakreg
--------

- Improved code to be more resilient to the case when none of the
  image groups has valid sources that can be used for image alignment.
  Now the code will gracefully skip the ``tweakreg`` step altogether in such
  situations. [#4299]

wfs_combine
-----------

- Use float64 data types internally in ``wfs_combine`` so as not to cause an
  error in ``scipy.signal.convolve``. [#4432]

tso_photometry
--------------

- A ``ValueError`` is now raised if the input data for ``call`` is missing
  ``crpix1`` or ``crpix2`` keywords. [#4561]


0.14.2 (2019-11-18)
===================

associations
------------

- Refactor target acquisition handling [#4254]

emission
--------

- Removed the emission step, documentation, and tests from the jwst package.
  [#4253]

photom
------

- Fixed a bug so that the reference table column "PHOTMJ" is used for NIRSpec IFU
  exposures. [#4263]

- The pixel area is now gotten from the photom reference file. [#4270]

white_light
-----------

- Fixed bug which produces NaN results when only some input has NaN [#4256]


0.14.1 (2019-11-11)
===================

associations
------------

- Updated level 3 rules so that target acquisitions in the pool files are listed as
  exp_type = 'target_acquisition', not as science exposures. [#4223]

datamodels
----------

- Updated the list of allowed NIRCam CORONMSK values in model schemas. [#4234]

flat_field
----------
 - Updated handling of error arrays for FGS Guider data, which has not been run
   through ramp fitting [#4309]

lib
---

- Updated the EngDB web service url in ``engdb_tools``. [#4187]

photom
------

- Updated unit tests to use proper names for the MIRI LRS fixedslit
  subarray. [#4205]

pipeline
--------

- Updated ``calwebb_spec3`` to allow for processing of non-TSO
  NIRISS SOSS exposures. [#4194]

resample_spec
-------------

- Updated unit tests for new name of MIRI LRS slitless subarray
  ('SUBPRISM' -> 'SLITLESSPRISM'). [#4205]

rscd
----

- Updated to handle science data and reference files that use the old
  'SUBPRISM' name for the MIRI LRS slitless subarray and update the values
  to 'SLITLESSPRISM'. [#4205]

stpipe
------

- Only allow science members in step parameter reference call [#4236]

- get_pars returns all available parameters for a step and all sub-steps [#4215]

tests_nightly
-------------

- Added a ``set_telescope_pointing`` test for a NIRCam TSGRISM exposure.
  [#4187]

transforms
----------

- Updated all transforms to be consistent with astropy v 4.0.
  Transform classes define now two class variables - ``n_inputs``
  and ``n_outputs``. The variables ``inputs`` and ``outputs`` are
  now instance variables (previously they were class variables). [#4216]


0.14.0 (2019-10-25)
===================

- Remove references to deprecated collections.* ABCs that will be removed in
  Python 3.8. [#3732]

- Remove ``jwpsf`` module. [#3791]

- Update dependencies ``python>=3.6`` and ``numpy>=1.16``. [#4134]


ami
---

- Unit tests were added for the ami_analyze pipeline. [#4176]

assign_wcs
----------

- This step populates keyword DISPAXIS. [#3799]

- For NIRISS WFSS data, the wavelengths were incorrect because the function
  for horizontally oriented spectra was called for GR150R, and the function
  for vertically oriented spectra was called for GR150C. [#3891]


associations
------------
- Update level 3 rules to create image3 associations for FGS_IMAGE exposures [#3920]

- Add mir_taconfirm to the target acquisition exp_types [#4135]

- Exclude mir_lrs-slitless calibration data from level 3 processing [#3990]

- Fix in load_as_asn for UTF-8 errors [#3942]

- Update association rules so that MIMF exposures are processed as WFS observations [#4034]

- asn_from_list fills the level2  member exptype correctly if the input is a tuple [#2942]

- Update rules to make level 3 associations for slitless LRS mode [#3940]

- Update rules so that nOPS5 observations with "ALONG-SLIT-NOD" dither
   pattern generates level 3 associations [#3912]

- Update rules to have NRS_IFU backgrounds in science associations [#3824]

- Return filename with extensions based on file type [#2671]

- Ensured that all target acqs are processed by Level 2 [#3765]

- Add a check that backgrounds are included in level 3 associations [#3678]

- Will not constrain on uniqueness of the MSACONFIG keyword [#3770]

- Process non-science exposures taken during WFS&C observations [#3947]

barshadow
---------

- Update barshadow position [#3897]

- Unit tests were added. [#3930]

combine_1d
----------

- Fixed the number of inputs to the spectral WCS - one expected, two were passed. [#3827]

calwebb_tso3
-------------

- Update to exclude target_acquisitions from processing in the calwebb_tso3 pipeline [#3759]

cube_build
----------

- Schema for the ``WAVE-TAB`` WCS no longer requires fixed-length arrays for
  the wavelength "coordinates". The ``'nelem'`` field therefore is no longer
  necessary and has been removed. [#3976]

- To support outlier detection the blotting from the sky back to the detector was
  improved [#4301]

datamodels
----------

- Update to prevent target_acquisitions from processing in the spec3 pipeline [#3777]

- Use public API of jsonschema to ease upgrade to 3.x. [#3705]

- Fixed corruption of FITS tables with unsigned int columns. [#3736]

- Fixed missing TUNITn keywords caused by changes for unsigned int columns. [#3753]

- Write ``siaf_xref_sci`` and ``siaf_yref_sci`` to FITS keywords ``XREF_SCI``
  and ``YREF_SCI`` for ``NRC_TSGRISM`` exposures. [#3766]

- Updated multiexposure.schema to just import slitdata.schema instead of explicitly
  specifying all of its attributes. [#3809]

- Improved ``properties._cast()`` to be able to handle structured arrays
  schemas without a specified (in schema) shape. In addition, ``ndim``
  can be used to constrain the dimensionality of data in structured array
  fields. [#3976]

- Fixed an issue with the fix from [#3976] that was affecting "casting" to
  data types defined by schema of structured arrays when input values are not
  native Python types (tuples). [#3995]

- Fixed an issue with the fix from [#3995] that was affecting "casting" to
  data types defined by schema of structured arrays when input values are
  already structured arrays. [#4030]

- Added "MIR_TACONFIRM" to the list of allowed EXP_TYPE values in the
  keyword schemas. [#4039]

- Added new imaging-specific photom reference file data models ``FgsImgPhotomModel``,
  ``MirImgPhotomModel``, ``NrcImgPhotomModel``, and ``NisImgPhotomModel``. [#4052]

- Add EXP_TYPE and P_EXP_TY keywords to new imaging photom reference file
  data model schemas. [#4068]

- Introduced a flag ``ignore_missing_extensions=True`` to the ``DataModel`` initializer
  which is propagated to the ``asdf.open`` function. It allows control over a warning
  asdf issues when opening files written with an extension version older than the
  extension version the file was written with. An example message is

  ``asdf/asdf.py:202: UserWarning: File was created with extension
  'astropy.io.misc.asdf.extension.AstropyAsdfExtension' from package astropy-4.0.dev24515,
  but older version astropy-3.2.1 is installed``. [#4070]

- Added new spectroscopic mode photom reference file data models. [#4096]

- Added new imaging mode aperture correction (apcorr) reference file data
  models ``FgsImgApcorrModel``, ``MirImgApcorrModel``, ``NrcImgApcorrModel``,
  and ``NisImgApcorrModel``. [#4168]

- Removed old photom reference file data models. [#4173]

- Add support for streaming reference files directly from S3. [#4170]

exp_to_source
-------------

- Updated the documentation and added some logging to the step. [#3803]

- Close input files after creating the new outputs. [#3828]

extract_1d
----------

- Parameters were added to ``ExtractBase.__init__``, and most of the initialization
  is done there rather than in the subclasses. [#3714]

- This step uses keyword DISPAXIS. [#3799]

- Fixed a bug in ``pixel_area`` when the input is a ``CubeModel``. [#3827]

- Computing the solid angle of a pixel is only done for the first integration
  of a multi-integration exposure, and it's not done at all for WFSS data
  [#3863]

extract_2d
----------

- For grism data, this step copies keyword DISPAXIS from input to output. [#3799]

- For NIRCam TSO data, wavelengths are computed and assigned to the
  wavelength attribute. [#3863]

- Improved the computation of ``S_REGION`` of a slit. [#4111]

flat_field
----------

- For NIRSpec spectroscopic data, the flat_field step needs the dispersion
  direction.  The step now gets that information from keyword DISPAXIS.
  [#3799, #3807]

- The test_flatfield_step_interface unit test in test_flatfield.py has been
  temporarily disabled. [#3997]

gain_scale
----------

- Updated to apply gain factor to variance arrays. [#3794]

group_scale
-----------

- Updates to documentation and log messages. [#3738]

ipc
---

Function is_irs2 has been removed from x_irs2.py.  The version of this function
that is now in lib/pipe_utils.py is used instead. [#4054]

lib
---

- A function to determine the dispersion direction has been added. [#3756]

- Function is_irs2 has been added to pipe_utils.py, and unit tests were
  added to tests/test_pipe_utils.py. [#4054]

master_background
-----------------

- Updated the documentation to include more details. [#3776]

photom
------

- Add unit tests [#4022]

- The code was modified to work with the new photom reference files. [#4118]

- Two bugs were fixed.  For NIRSpec IFU data the code was trying to access
  an attribute of a "slit", but there were no slits for this type of data.
  For NIRISS extended-source data, the code tried to divide by the pixel
  area, but the pixel area was undefined.  [#4174]

- NRS_BRIGHTOBJ data were incorrectly treated the same as fixed-slit, but
  the data models are actually not the same.  Also, the logic for pixel area
  for fixed-slit data was incorrect. [#4179]

refpix
------

- Call is_irs2 from lib/pipe_utils.py instead of using PATTTYPE keyword to
  check for IRS2 readout mode. [#4054]

resample_spec
-------------

- This step uses keyword DISPAXIS and also copies it to output. [#3799]

saturation
----------

Function is_irs2 has been removed from x_irs2.py.  The version of this function
that is now in lib/pipe_utils.py is used instead. [#4054]

stpipe
------

- Fix ``Step.print_configspec()`` method.  Add test.  [#3768]

- Integrate retrieval of Step parameters from CRDS. [#4090]

- Change properties ``Step.pars`` and ``Step.pars_model`` to methods. [#4117]

- Fix bug in ``Step.call()`` where a config file referencing another config
  file was not merged into the final spec properly. [#4161]

- Set ``Step.skip = True`` in ``Step.record_step_status()`` if
  ``success == False``. [#4165]

tests_nightly
-------------

- Some tests in general/nirspec/ were marked as "expected to fail" because
  the new reference files are not being selected. [#4180]

tso_photometry
--------------

- Unit tests were added to tso_photometry. [#3909]

tweakreg
--------

- Fixed a bug in a ``try-except`` block in the ``tweakreg`` step. [#4133]

- removed original ``jwst.tweakreg`` alignment code and changed step's code
  to call similar functionality from ``tweakwcs`` package. [#3689]

- Fix deprecated call to photutils.detect_threshold [#3982]


0.13.7 (2019-06-21)
===================

datamodels
----------

- Reverted #3680 and #3709. [#3717, #3718]

flatfield
---------

- Three new unit tests were added.  Two existing files were modified to
  split the tests into separate functions. [#3704]

0.13.6 (2019-06-20)
===================

associations
------------

- Fixed constraints on WFSC processing. [#3710]

datamodels
----------

- Fixed corruption of FITS tables with unsigned int columns. [#3680]


0.13.5 (2019-06-19)
===================

associations
------------

- Reverted over-restrictive constraints on WFSC processing. [#3691]

- Removed the rule creating associations for NIRSpec LAMP exposures in image modes. [#3693]


0.13.4 (2019-06-17)
===================

assign_wcs
----------

- A unique integer ``source_id`` is now assigned to all MOS background slitlets
  and NRS Fixed Slits. [#3584]

associations
------------

- MIRI MRS dedicated background exposures are now listed as science observations in
  a new association. [#3542]

- Generate will no longer merge Level2 associations by default [#3631]

- Prevent inclusion of data files with exp_type="NIS_EXTCAL" in the association files [#3611]

- Implemented Level 2 re-sequencing to prevent overwriting of associations [#3674]

- Implemented Level 2 background exposure reprocessing [#3675]

combine_1d
----------

The input DQ column is temporarily replaced by a zero-filled array of
the right data type. [#3666]

datamodels
----------

- Changed PATTSIZE keyword data type from float to string. [#3606]

- Added enumeration of allowed values of ``FXD_SLIT`` to the core schema. [#3584]

- Changed ``WHT_TYPE`` keyword to ``RESWHT``. [#3653]

- Add missing pattern/enum values to keyword_pband, keyword_pfilter, keyword_channel [#3653]

- New keywords [#3653]
   - ``DSETSTRT``
   - ``NUMDSETS``
   - ``DITHDIRC``
   - ``DITHOPFR``
   - ``DITHPNTS``
   - ``MRSPRCHN``
   - ``NDITHPTS``
   - ``DWTSCL``
   - ``DOUTUN``
   - ``RESBITS``
   - ``DFVAL``
   - ``DPIXFR``
   - ``DKERN``
   - ``SCIEXT``
   - ``CONEXT``
   - ``WHTEXT``

extract_1d
----------

- Checks for input from a SourceModelContainer. [#3649]

exp_to_source
-------------

- Changed ``exp_to_source`` to use ``source_id`` to group exposures. [#3584]

- Removed the enum list for the SUBPXPAT keyword to allow validation of any value. [#3616]

extract_1d
----------

- Checks for input from a SourceModelContainer. [#3649]

extract_2d
----------

- Nircam ``TSGRISM`` extraction uses now ``wcsinfo.siaf_x(y)ref_sci`` as the source position
  on the detector. [#3646]

- For grism data, a wavelength array is computed and saved, and the variance
  arrays are extracted and copied to output. [#3664]

lib
---

- ``set_telescope_pointing`` now retrieves CRPIX1/2 from the SIAF for Nircam TSGRISM
  observations and saves the values as ``meta.wcsinfo.siaf_x(y)ref_sci``. These are used
  by ``extract_2d`` as the source position on the detector. [#3646]

outlier_detection
-----------------

- Changed default value of good_pixel from 4 to 6 [#3638]

- Don't use NaNs or masked values in weight image for blotting. [#3651]

- When calling cube_build for IFU data fixed selecting correct channels (MIRI) or
  correct grating (NIRSPEC) [#4301]

pipeline
--------

- ``calwebb_spec2`` was changed to allow processing of exposures
  with ``EXP_TYPE=NRS_LAMP.`` [#3603]

- ``calwebb_tso3`` was changed to allow processing of exposures
  with ``EXP_TYPE=MIR_IMAGE.`` [#3633]

- ``calwebb_tso3`` was changed to allow tso photometry processing of exposures
  with (``EXP_TYPE=MIR_IMAGE`` and tsovisit = True) or  with (``EXP_TYPE=MIR_IMAGE``) [#3650]

- Changed the default value of good_pixel from 4 to 6 for all outlier
  detection steps and both resample steps [#3638]

resample
--------

- Changed default value of good_pixel from 4 to 6 [#3638]

wfs_combine
-----------

- Allow handling of non-science members in input associations [#3947]


0.13.3 (2019-06-04)
===================

ami
---

- Fixed indentation bug in ami_analyze, so now all results are sufficiently
  close to the results of the stand-alone prototype. Other modifications include
  minor tweaks to more closely match those in the prototype code: changed some of
  initial values of the estimation parameters, and the filtering routine
  arguments.  [#3487]

- Updated ami_analyze.cfg to use default value of zero for rotation. [#3520]

- ``ami_analyze`` now emits a RuntimeError if the input is _calints or if a
  throughput reference file cannot be found.  [#3567]

- Remove change to filtering routine arguments of #3487.  [#3612]

assign_wcs
----------

- Fix a one pixel off problem with the NIRSpec NRS2 WCS transforms. [#3473]

- Raise a ``ValueError`` if the FWCPOS keyword isn't found in input NIRISS
  WFSS images. [#3574]

associations
------------

- Added the fxd_slit keyword as the third optical component [#3607]

- Orders the elements in Level3 naming in alphabetical order [#3614]

- Ensured that higher-order candidates only exist for Level2 associations [#3629]

- Improve member checking and removed duplicate product names [#3647]

combine_1d
----------

- Unit tests were added to combine_1d.  [#3490]

datamodels
----------

- Datamodels schemas should now be referenced with
  ``http://stsci.edu/schemas/jwst_datamodel/image.schema`` instead of
  ``http://jwst.stsci.edu/schemas/image.schema.yaml``.  The datamodels
  ``BaseExtension`` is renamed internally to ``DataModelExtension``. [#3437]

- Added the new column "relresperror" to the "MiriImgPhotomModel" data
  model schema. [#3512]

- Added all ``SlitModel`` data arrays to ``MultiExposureModel``, so that all input
  arrays appear in the output of ``exp_to_source``. [#3572]

extract_1d
----------

- An indexing bug was fixed. [#3497]

- Pixels with wavelength = NaN are no longer used. [#3539]

flatfield
---------

- Remove flatfield step parameter ``flat_suffix``.  Add boolean step parameter
  ``save_interpolated_flat``.  Refactor flatfield internals. [#3493]

- Propagate uncertainty from FFLAT, SFLAT and DFLAT flat fields into science
  ERR array and VAR_FLAT array for NIRSpec spectroscopic modes.  [#3538]

jump
----

- Add multiprocessing capability to JumpStep [#3440]

extract_2d
----------

- Replaced a white space in the names of grism objects with an underscore. [#3517]

- Update WFSS slit names to use simple integer value, and add accompanying unit
  test for NIRCAM grism extract_2d [#3632].

master_background
-----------------

- Fix bug in master_background where the flux from the input x1d files
  was being combined instead of the background columns.  [#3468]

- Use the surf_bright column instead of flux in master_background.  [#3476]

model_blender
-------------

- Allow blendmodels to ignore attributes in asdf tree not in schema [#3480]
- Add new rules for dates and times [#3554]

photom
------

- Updated to zero-out pixels outside the wavelength range of flux calibration
  and set DQ=DO_NOT_USE. [#3475, #3489]

pipeline
--------

- ``calwebb_spec3`` was changed to allow processing of WFSS modes. [#3517]

- ``calwebb_image2`` was changed to prevent 3D data from being sent to
  ``resample``. [#3544]

- ``calwebb_spec2`` was changed to check for an error in ``assign_wcs`` processing
  before executing the ``background`` step. [#3574]

refpix
------

- Fixed a bug where pixeldq arrays were being transformed from DMS to detector
  coordinates for every group instead of just once

skymatch
--------

- Improved reliability when matching sky in images with very close sky
  footprints. [#3557]

stpipe
------

- Capability to define reference overrides using a ``DataModel`` instead of
  a file path was added.  [#3514]

tweakreg
--------

- Mask and do not use NON-SCIENCE regions in tweakreg source detection. [#3461]


0.13.2 (2019-05-14)
===================

assign_wcs
----------

- The MIRI LRS WCS was updated to include an nverse transform. [#3106, #3360]

- The MIRI LRS spectral distortion is implemented now using a spline model. [#3106]

- Both ``dither_point_index`` and ``metadata_id`` are used now to match rows
  into the MSA meta file. [#3448]

- ``MissingMSAFileError`` was renamed to ``MSAFileError`` [#3448]

- Added two parameters to ``assign_wcs``, ``slit_y_low`` and ``slit_y_high``,
  to allow changing the lower and upper limit of a Nirspec slit in the instrument
  model. [#2819]

background
----------

- Verify the exposures to be used as background have the same NIRSpec GWA
  tilt values as the science exposures. If the background and science
  exposures do not have matching GWA tilt values, then skip the background
  subtraction step in calspec2. [#3252]

barshadow
---------

- Updated to apply the correction to the science data arrays, in addition
  to attaching as an extension. [#3319]

- Updated to apply the square of the correction to VAR_FLAT [#3427]

calwebb_spec3
-------------

- Add the ``master_background`` subtraction step to the pipeline. [#3296]

combine_1d
----------

- Fix call to wcs.invert, and don't weight flux by sensitivity if the net
  column is all zeros. [#3274]

- Modified to use the same columns as now written by extract_1d.
  The background parameter has been removed, since dividing by npixels
  is now done in extract_1d. [#3412]

datamodels
----------

- Fix ``url_mapper`` for fits-schema to allow URLs with of the format
  http://stsci.edu/schemas/fits-schema/ to map to the correct location
  in the ``jwst`` package. [#3239]

- Change ``ModelContainer`` to load and instantiate datamodels from an
  association on init.  This reverts #1027. [#3264]

- Keyword updates to data model schemas, including OBSFOLDR, MIRNGRPS,
  MIRNFRMS, and new PATTTYPE values. [#3266]

- Keyword updates to remove GS_STATE and change GUIDESTA to string
  type. [#3314]

- Added BUNIT keyword to gain and readnoise reference file schemas.
  [#3322]

- Update ``dq_def.schema``, ``group.schema`` and ``int_times.schema`` to comply
  with ASDF standard.  Remove unused ``extract1d.schema``.  [#3386]

- Update schemas to add new READPATT and BAND allowed values. [#3463]

extract_1d
----------

- This step can now use a reference image for IFU data.  The reference
  image (for IFU) may be either 2-D or 3-D.  When using a reference image
  for non-IFU data, background smoothing is now done after scaling the
  background count rate. [#3258]

- Unit tests were added for IFU data. [#3285]

- The target coordinates are used (for some modes) to determine the
  extraction location, i.e. correcting for nod/dither offset.  For IFU,
  the areas of the source aperture and background annulus are computed
  differently. [#3362

- For IFU data for an extended source, the extraction parameters are
  assigned values so that the entire image will be extracted, with no
  background subtraction.  For non-IFU data, a try/except block was added
  to check for a WCS that does not have an inverse.  Some code (but not
  all) for the now-obsolete RELSENS extension has been deleted. [#3390]

- This now writes columns SURF_BRIGHT and SB_ERROR instead of NET and
  NERROR.  The BACKGROUND column is divided by NPIXELS, so the units will
  be surface brightness.  This step no longer looks for a RELSENS
  extension. [#3412]

- The keywords that describe the units for the FLUX and ERROR columns
  have been corrected; the units are now specified as "Jy". [#3447]

extract_2d
----------

- An attribute ``dither_point`` was added to each slit in a ``MultiSlitModel``
  for MOS observations. [#3448]

flatfield
---------

- Propagate uncertainty from flat field into science ERR array and new
  VAR_FLAT array which holds the variance due to the flat field.  [#3384]

master_background
-----------------

- Modified the unit tests for ``expand_to_2d``. [#3242]

- Modified ``MasterBackgroundStep`` to be skipped if ``BackgroundStep``
  was already run on the data.  A new ``force_subtract`` parameter is
  added to override this logic.  [#3263]

- ``MasterBackgroundStep`` now can handle BACKGROUND association members
  that come from nodded exposures of the source. [#3311]

- Updated the DQFlags of the background subtracted data to be DO_NOT_USE
  for the pixels that have wavelengths outside the master background [#3326]

- Modified ``expand_to_2d`` to loop over pixels for WFSS data. [#3408]

outlier_detection
-----------------

- Fixed a bug that was causing the step to crash when calling the
  ``cube_build`` step for MIRI MRS data. [#3296]

pathloss
--------

- Updated to apply the correction to the science data and err arrays. [#3323]

- Updated to apply the square of the correction to VAR_FLAT [#3427]

photom
------

- Updated to apply the flux calibration to the science data and err arrays.
  [#3359]

- Updated to compute a wavelength array for NIRISS SOSS exposures using
  spectral order 1. [#3387]

- Updated to apply the square of the correction to VAR_FLAT [#3427]

reffile_utils
-------------

- Improved error messages when problems are encountered in extracting
  subarrays from reference files. [#3268]

resample_spec
-------------

- Fixed an issue with the spatial component of the WCS where the inverse
  transform gave different results for negative ``RA`` and ``360 + RA``. [#3404]


set_telescope_pointing
----------------------

- Fix ``populate_model_from_siaf`` to convert SIAF pixel scale from
  arcsec to degrees for CDELTn keywords. [#3248]

- Updates to prevent crashes when SIAF values needed for crpix or
  cdelt keywords are missing. [#3316]

- Convert FSM correction values from arcsec to radians. [#3367]

srctype
-------

- Updated logic for background targets and nodded exposures. [#3310]


transforms
----------

- A field ``dither_point`` was added to the ``Slit`` structure. [#3448]


tweakreg
--------

- Bug fix: Improved 2D Histogram (pre-match shift) algorithm in Python. [#3281]

- Fixed a bug in handling situations when no useable sources are
  detected in any of the input images. [#3286]

- Enhanced source catalog extraction algorithm to filter out sources outside
  the WCS domain of definition (when available). [#3292]

- Changed the type of exception raised when input has incorrect type. [#3297]

0.13.1 (2019-03-07)
===================

combine_1d
----------

- Added parameter ``background``; for background data, scale the flux,
  error, and net by 1 / NPIXELS, and include NPIXELS in the weight;
  changed the default for ``exptime_key`` to "exposure_time". [#3180]

- There is now a direct interface for calling the step.  This function,
  ``combine_1d_spectra``, may be passed either a ModelContainer or a
  MultiSpecModel object.  Previously this function expected the name of
  an association file. [#3220]

datamodels
----------

- Add back BaseExtension class so url-to-schema mapping works again [#3227]

extract_1d
----------

- If flux conversion is done, the FLUX is now set to zero (instead of
  copying the NET) if the wavelength of a pixel is outside the range of
  the RELSENS array. [#3190]

- Added a parameter ``subtract_background`` to ``extract_1d`` indicating
  whether the local background should be subtracted. If None, the value
  in the extract_1d reference file is used. [#3157, #3186]

- ``extract_1d`` can be run by calling ``extract.do_extract1d`` and
  passing a dictionary of reference file information. [#3202]

- ``ref_dict`` was None in ``run_extract1d``, and a check for that was
  missing. [#3233]

master_background
-----------------

- Added unit tests for expand_to_2d.  Support CombinedSpecModel data
  for the 1-D user-supplied background spectrum. [#3188]

set_bary_helio_times
--------------------

- Raise an exception when unable to compute converted times. [#3197]

set_telescope_pointing
----------------------

- Added population of CDELTn keywords based on SIAF values and fixed bug in calculation
  of S_REGION corners. [#3184]

0.13.0 (2019-02-15)
===================

ami
---

assign_wcs
----------

- Removed ``transform_bbox_from_datamodels`` in favor of
  ``transform_bbox_from_shape`` which now works by using last two dimensions
  in the ``shape``. [#3040]

- Added velocity correction model to the WFSS and TSGRISM wcs pipelines. [#2801]

- Refactored how the pipeline handles subarrays in the WCS. Fixed a bug
  where the bounding box was overwritten in full frame mode. [#2980]

- Rename several functions dealing with calculating bounding boxes for clarity. [#3014]

- The bounding box of the MIRI LRS WCS is now in "image" coordinates, not full frame. [#3063]

- FITS WCS keywords are written out only if the observation is one of the IMAGING_MODES. [#3066]

associations
------------

- Updated docstrings and written documentation. [#2856, #2862]

- Fixed NIRISS WFSS catalog naming and implement NIRCam WFSS [#3515]

- Fixed treating non-science as TSO [#3601]

background
----------

barshadow
---------

combine_1d
----------

coron
-----

- Updated the ``stack_refs`` routine to update the output data model with metadata
  from the first input model. [#3111]

csv_tools
---------

cube_build
----------

- Added dq flagging [#3804]

cube_skymatch
-------------

dark_current
------------

datamodels
----------

dq_init
-------

emission
--------

engdblog
--------

exp_to_source
-------------

- Updated SourceContainer to wrap each exposure of a MultiExposure in a
  SlitModel, allowing pipeline code to simply treat each as DataModel.
  [#3438]

extract_1d
----------
- Updated to recognize NRC_TSGRISM as WFSS data.  SlitDataModel schema now
  specifies that the wavelength attribute should be 2-D, with a default
  value of 0. [#2911]

- Reverse order of RELSENS wavelength and response if the wavelengths are
  not increasing. [#3005]

- Add a test for constant wavelengths (or constant slope). [#3032]

- Fix issue regarding mixing of the syntax for Boolean arrays and for
  integer index arrays. [#3045]

- Changed the names of time-related keywords for extracted spectra. [#3058]

- A new NPIXELS column has been added to the output table. [#3108]

extract_2d
----------
- Moved the update of meta information to the MultiSlitModel instead of the
  SlitModels that compose it. [#2988]

firstframe
----------

fits_generator
--------------

flatfield
---------
- Updated to not extrapolate for wavelengths that are out of bounds,
  either due to the WCS, or the wavelengths for a flat-field image cube,
  or the wavelengths for the fast-variation component. [#2775]

fringe
------

gain_scale
----------

group_scale
-----------

guider_cds
----------

imprint
-------

ipc
---

- Updated the docstrings [#2822]

jump
----

 - Updated twopoint_difference.py to not use groups with groupdq set to DO_NOT_USE [#3495]

jwpsf
-----

lastframe
---------

lib
---

- ``set_telescope_pointing`` now populates WCS keywords from the SIAF file. [#3066]

linearity
---------

master_background
-----------------

- Implement the basic step scaffolding for ``MasterBackgroundStep``. [#3090]

- Record user-supplied master background in MSTRBKGD keyword [#3101]

- Add step documentation for master background subtraction [#3102]

- Make master background step actually work [#3110]

model_blender
-------------

msaflagopen
-----------

outlier_detection
-----------------

pathloss
--------

persistence
-----------

photom
------

pipeline
--------

ramp_fitting
------------
- Ramp-fitting returning zero for all background pixels; Issue #2848, JP-453.

- MIRI ramps with jumps flagged at group 2 result in slopes of 0 in the rate
  image; Issue #2233,

- Processing pixels in ramp fitting in which all groups are saturated; Issue
  #2885.

- Ramp Fit fails when only two groups are in a segment after cosmic ray hits.;
  Issue #2832, JP-450.

- Fixed a bug in which the keywords from the input were not included in the OPT
  output header.

- Simplified and clarified classification of segment types based on DQ flags.

- Added handling of ramps ending in 2 saturated groups.

- Fix units for Read Noise Variance in ramp_fit (PR #2767). This may needed to
  revised based on Mike Regan's comment when he closed this PR.

- Added check to handle integration-specific variances for too short segments.

- More robust handling of ramps flagged as DO_NOT_USE (PR #3016)

refpix
------

- Added a description of processing for IRS2 readout mode data. [#2889]
- Fixed a mistake in the time to read one pixel. [#2923]

resample
--------

reset
-----

rscd
----

saturation
----------

skymatch
--------

source_catalog
--------------

srctype
-------

scripts
-------

stpipe
------

- Add ``Step.record_step_status()`` method for use by this step (and any other
  pipeline or pipeline step) [#3110]

straylight
----------

superbias
---------

timeconversion
--------------
- Updated the docstrings [#3020]

transforms
----------

- The ``LRSWavelength`` model was removed as obsolete.
  Instead a spline is used for the wavelength solution. [#3106]

tso_photometry
--------------

tweakreg
--------

- Use a more numerically stable ``numpy.linalg.inv`` instead of own matrix
  inversion. [#3033]

- Bug fix: Use integer division in Python 3. [#3072]


wfs_combine
-----------

white_light
-----------

wiimatch
--------

0.12.3 (2019-01-10)
===================

scripts
-------

- ``set_telescope_pointing.py``: Update method of choosing pointing parameters. [#2900, #3008, #3022]

- ``set_telescope_pointing.py``: Allow undefined SIAF. [#3002, #3006]

0.12.2 (2018-11-15)
===================

associations
------------

- Updated rules based on actual OTB phasing data. [#2831]

wfs_combine
-----------

- Renamed the configuration from ``wfs_combine`` to ``calwebb_wfs-image3``. [#2831]


0.12.1 (2018-10-30)
===================

The 0.12.0 release is highlighted by the completion of updates for level-2b WFSS
processing, support for non-linear wavelength sampling in IFU cubes, and several
Associations updates to support WFS&C observations and background nodding.
This release had 53 issues closed and a number of pull requests to improve PEP8
compliance, improve performance, enhance the testing, and remove all python2
dependencies.  The release also included updated documentation of CRDS reference files.

ami
---

assign_wcs
----------

- The bounding box for NIRSpec WCS objects was modified to include the
  edges of the pixels. [#2491]

- Updated assign_wcs to compute the sky footprint of MIRI MRS and NIRSpec
  IFU observations. [#2474]

- Fixed minor bug in catalog.utl.get_object_info [#2550]

- Fixed bug in bounding_box_from_shape function [#2558]

- Make GrismObject.partial_order a lookup dict on order and fix partial_order logic [#2643]

- Added unit tests for grism modes [#2649]

- Augmented the logic for choosing a Nirspec WCS mode to include a check for the value
  of ``GRATING``. If ``GRATING=MIRROR`` imaging mode is chosen regardless of ``EXP_TYPE``. [#2761]

- Added new NIRSpec target acq exposure types NRS_WATA and NRS_MSATA to be
  assigned an imaging WCS. Removed NRS_BOTA. [#2781]

associations
------------

- Updated Level2 product naming to use pipeline's remove_suffix. [#2481]

- Added rule Asn_Lv2NRSIFUNod to handle nod backgrounds for NIRSpec IFU [#2532]

- Changed deprecated logger.warn to logger.warning. [#2519]

- Made NIRISS WFSS Level2 associations exclusive. [#2555]

- Added new rule Asn_Lv2WFSC and new association type wfs-image2, including a new
  configuration file "calwebb_wfs-image2.cfg" [#2599]

- Added new rule Asn_Lv2MIRLRSFixedSlitNod to handle LRS Fixed-slit nodding. [#2663]

- Updated MIRI Dark and Flat exposure keywords. [#2698, #2710]

- Updated coronagraphy associations to be integrations-based. [#2773]

- Updated NIRSpec Lamp calibrations to be grating-specific. [#2780]

- Added new NIRSpec target acq exposure types NRS_WATA and NRS_MSATA. [#2780]

background
----------

barshadow
---------


combine_1d
----------

coron
-----

csv_tools
---------

cube_build
----------

- Added support for creating IFU Cubes with non-linear wavelength sampling,
  including use of FITS WCS "WAVE-TAB" standard. [#2598]
- Correctly writing TDIM2 to WCS-TABLE extension [#2719]
- Fixed error when making IFUCubes with weighting='miripsf' [#2719]

cube_skymatch
-------------

dark_current
------------

datamodels
----------

- Initialize arrays and tables from function args in model_base [#2502]

- Updated guidestar centroid table column data type [#2526]

- Updated BAND keyword allowed values to include cross-dichroic combinations [#2530]

- Truncate long schema validation error messages to 2000 characters [#2657]

- Various keyword changes, including new EXP_ONLY keyword [#2414]

- Added validate_required_fields to datamodels base, so that "fits_required" is
  checked when writing a model to a file [#2589]

- Added new keywords PWFSEET, NWFSEST, DATE-BEG and made updates to conform to
  FITS convention for units included in keyword comments [#2595]

- Updated allowed SUBARRAY names for FGS and NIRCam [#2667]

- Fixed bug in default value when schema contains combiner [#2668]

- Updates for python 2 to 3 conversion [#2678]

- Updated EXP_TYPE allowed values to include "MIR_DARKALL", "MIR_DARKIMG",
  "MIR_DARKMRS", "MIR_FLATALL", "MIR_FLATIMAGE-EXT", and "MIR_FLATMRS-EXT" [#2709]

- Updated the MiriResolutionModel schema to have column names match the actual
  reference files [#2757]

- Updated EXP_TYPE allowed values to remove NRS_BOTA and replace with NRS_MSATA
  and NRS_WATA [#2772]

documentation
-------------

- Clarifications of input and output file naming. [#2727]


dq_init
-------

- Added ValueError check when loading the input into a data model [#2543]

emission
--------

engdblog
--------

exp_to_source
-------------

extract_1d
----------

- Added or modified docstrings [#2769]

extract_2d
----------

- WFSS modes updated to only extract specific orders, including delivery of updated
  wavelengthrange reference file [#1801]

- Fixed NIRSpec cutout size bug related to FITS 1-indexing [#2541]

- Added bounding box to WFSS output SlitModel [#2643]

- Added unit tests for grism modes [#2649]

- Bounding box sizes in extracted WFSS exposures now correctly cover entire extraction [#2799]

firstframe
----------


fits_generator
--------------

- NIRSpec data now automatically sanitizes the GWA_TILT keyword. [#2494]


flatfield
---------

- Modified the code to find the dispersion direction. [#2492]

- Changed the handling of zero wavelengths for NIRSpec data. [#2659]

fringe
------

gain_scale
----------

group_scale
-----------

guider_cds
----------

imprint
-------

ipc
---

jump
----

- Updated step docs, as well as gain and readnoise reference file docs [#2689]

jwpsf
-----

lastframe
---------

lib
---

- Updated reffiles_utils to no longer issue warnings about mismatch in
  data array size params for NIRSpec IRS2 readouts. [#2664]

- Updated reffiles_utils to regard IRS2 science exposures as a match with normal
  sized reference files. [#2755]

linearity
---------

model_blender
-------------


mrs_imatch
----------

msaflagopen
-----------


outlier_detection
-----------------

pathloss
--------

persistence
-----------

photom
------

pipeline
--------

- Added new Image2Pipeline configuration calwebb_wfs-image2.cfg for WFS&C processing [#2599]

- Renamed calwebb_tso_image2, calwebb_tso_spec2, and calwebb_nrslamp_spec2 configuration files to
  calwebb_tso-image2.cfg, calwebb_tso-spec2.cfg, and calwebb_nrslamp-spec2.cfg [#2639]

- Updated the order of MIRI steps in calwebb_detector1 and calwebb_dark. [#2669]

- Updated Image2Pipeline and Spec2Pipeline to properly return "cal" results. [#2676]


ramp_fitting
------------

- Improved memory management; Corrected handling of groups in which all pixels have
  insufficient data for a first difference; Corrected handling of ramps whose initial group
  is saturated; Corrected handling of ramps whose single good segment is a single group. [#2464]

- Updated gain and readnoise reference file docs [#2689]

- Fixed bug so that an integration-specific (_rateints) product is only created when
  NINTS>1; Skip MIRI first and/or last groups when flagged as DO_NOT_USE. [#2760]

- Fixed bug in which the number of segments returned exceeds the number
  of groups, which had occurred for a MIRI dataset in which the first or last
  group was flagged as DO_NOT_USE and also flagged as a jump. [#2834]

refpix
------

resample
--------

- Made finding the dispersion axis more robust [#2644]

reset
-----

rscd
----

saturation
----------

- Updated step docs, as well as saturation reference file docs [#2689]

skymatch
--------

- Made skymatch to not fail in 'match' mode when images do not overlap [#2803]

source_catalog
--------------

srctype
-------

scripts
-------

- Fixed bug in logging configuration for ``set_telescope_pointing.py``. [#2521]

stpipe
------

straylight
----------

superbias
---------

timeconversion
--------------


transforms
----------

- NIRISS models updated to allow for negative filter wheel rotations [#1801]

- Made partial_order attribute of GrismObject as lookup dict on order [#2643]

tso_photometry
--------------

tweakreg
--------

- Modified default configuration settings: increased "kernel_fwhm" from 2.0
  to 2.5, increased "snr_threshold" from 3 to 10,
  and changed "enforce_user_order" from True to False. [#2510]

- Updated tweakreg to use ``wcs.available_frames`` to get the names of the
  frames in a WCS pipeline. [#2590, #2594, #2629]

- Made the code more robust with images without sources [#2796]

- Made the logic for computations of footprints more reliable for the
  case of 1 or 2 sources in a catalog. [#2797]


- Added two new parameters: ``brightest`` to keep the top ``brightest``
  (based on the flux) objects in the object catalog *after all other
  filtering has been applied* and ``peakmax`` to exclude sources with
  peak pixel values larger or equal to ``peakmax``. ``brightest`` can be used
  to eliminate false detections and ``peakmax`` can be used to filter out
  saturated sources (instrument-specific value).[#2706]

wfs_combine
-----------

wiimatch
--------

0.11.0 (2018-09-10)
===================

The 0.11.0 release is highlighted by the inclusion of steps for resampling
spectral images and time series grism observations.   In addition, this
release had 39 issues closed and a number of pull requests to improve PEP8
compliance, improve performance, and enhance the testing.  The release also
included updated documentation for accessing CRDS when running the JWST
pipeline and updates to the reference file documentation.

ami
---

assign_wcs
----------

- Fixed a bug in ``get_msa_open_slits`` which prevented the code
  from finding the msa metafile.                                 [#2322]

- Fixed a bug in computing the slit_y locations for Nirspec MSA
  slitlets with more than one shutter.                           [#2325]

- Added a wavelength correction for the effective velocity of JWST
  relative to the barycenter.                                  [#2359, #2406]

- Updated NRC_TSGRISM to assign source location to set pixel [#2286]

- Fixed bug in assign_wcs for ordering of slits for NIRSPEC MSA data [#2366]

- Implemented support for reading and writing WCS information in the
  WAVE-TAB format [#2350]

- Fixed bug in the ordering of cube footprint [#2371]

associations
------------

- Implemented Rule for Level 2 Nirspec Fixed Slit background. [#2307]

- Included Handling of both numeric and named slits for Level3 products. [#2330]

- Removed MIR_LRS-SLITLESS and NIS_SOSS from the permanent TSO list. [#2330]

- Implemented new Level2a rule ``Asn_Lv2NRSLAMP``. [#2177]

- Allowed "N/A" as a valid, but False, value in association pools. [#2334]

- Implemented new association types tso_image2 and tso_spec2. [#2431]

- Synced code version with jwst package version. [#2458]

- Implemented source naming for NIRISS WFSS Level3 associations [#2443]

background
----------

barshadow
---------

- Fixed a bug in ``bar_shadow.py`` interpolate() that caused
  array index to be nan                                        [#2384]

combine_1d
----------

coron
-----

csv_tools
---------

cube_build
----------
- Removed spaxel.py and replace class with set of arrays [#2472]

- reworked in mapping of the detector pixel to the sky spaxel so that consistent
  code can be used for both MIRI and NIRSPEC data [#2472]

- Removed some loops in cube_cloud.py for finding which pixels fall in roi
  of spaxels [#2472]

- In a test with MIRI data there was a 13% improvement in the speed of making IFUcubes. In the
  NIRSPEC case there was a 40% improvement in the speed of creating IFUCubes.

- Fixed bug in cube_build.blot_images that was failing for  NIRSPEC IFU images
  with the slide position defined in the WCS [#2345]

- Updated the construction of cube footprint [#2371, #2364, #2327]

cube_skymatch
-------------

dark_current
------------

datamodels
----------

- Initialize arrays and tables from function args in model_base [#2351]

- Added a new info method, similar to the method in astropy fits [#2268]

- The ``DataModel`` ``__hasattr__`` method has been replaced by ``hasattr``.
  The former created the attribute when it was accessed. [#2275]

- Improved error messaging when loading fits files into data models. [#2298]

- New warning message when opening a file without DATAMODL keyword. [#2248]

- Included the ability to handle 'allOf' when reading in  schemas [#2407]

- Removed BaseExtension class, it was not being used [#2430]

dq_init
-------

emission
--------

engdblog
--------

exp_to_source
-------------

extract_1d
----------

extract_2d
----------

- NRC_TSGRISM implemented with set source location and extraction options [#1710, #1235]

- Fixed step calling error for unreferenced attribute [#2463]

- Fixed type specification for optional grism mode inputs [#2467]

- NRC_TSGRISM extract_height honored, bounding box fixed [#2643]

firstframe
----------

- Unit tests added to the first frame step [#2365]

fits_generator
--------------

- Updated pyparsing to v 2.2.0 [#2382]

- Updated fits_generator to ignore files beginning with '.' [#2333]

flatfield
---------

fringe
------

gain_scale
----------

group_scale
-----------

guider_cds
----------

imprint
-------

ipc
---

jump
----

jwpsf
-----

lastframe
---------

- Unit tests added for lastframe [#2412]

lib
---

linearity
---------

model_blender
-------------

mrs_imatch
----------

msaflagopen
-----------

outlier_detection
-----------------

pathloss
--------

- Added support for correcting NIRISS SOSS mode exposures [#2588]

persistence
-----------

photom
------

pipeline
--------

- Fixed a typo in calspec2 which prevented the srctype
  step from running. [#2318]

- Enabled resample_spec to run on MIRI fixed slit data in calspec2 [#2424]

- Implemented new ``Spec2Pipeline`` configuration for NIRSpec LAMP exposures [#2174]

- Implemented specific exit status for "no science on detector" [#2336]

- Enabled ``extract_2d`` for NRC_TSGRISM [#2460]

- Turn off ``resample`` in ``Spec2Pipeline`` for multi-integration cube data [#2456]

ramp_fitting
------------

refpix
------

- The memory performance of refpix was improved [#2315]

resample
--------

- Fixed spectral resampling so the 2D output for MIRI LRS and NIRSpec MSA
  has the correct orientation and a dispersion that matches the input, i.e.
  non-linear if a prism is in the optical path. [#2348]

- Fixed bug in spectral resampling of MIRI LRS where the interpolation of the
  dispersion was failing. [#2422]

reset
-----

rscd
----

saturation
----------

skymatch
--------

source_catalog
--------------


srctype
-------

scripts
-------

- Added a new script for adding or removing files from an association [#2468]

stpipe
------

- Fixed bug to allow not being able to find a default input file name [#2461]

- Removed python2-3 dependency in crds_client [#2593]

straylight
----------

superbias
---------

timeconversion
--------------

- Updated the utc_to_tdb module to compute the radial velocity (m / s) of JWST with respect to the solar-system barycenter, and to assign that value to keyword VELOSYS in the SCI header of the specified FITS file. [#2359]

transforms
----------

tso_photometry
--------------

- Updated tso_photometry step for SUB64P/WLP8 mode #2358


tweakreg
--------

- Fixed the coordinate frames in the output of tweakreg. [#2404]

- Updated TPCorr to work with V2, V3 in arcseconds instead of degrees [#2342]

wfs_combine
-----------

white_light
-----------

wiimatch
--------

0.10.0 (2018-07-30)
===================

The 0.10.0 release is a snapshot release for DMS testing.   The release
is highlighted by the inclusion of steps for time series observations.
This release had 39 closed issues included a number of improvements
to the wavelength calibration for NIRSPEC observations.


ami
---

assign_wcs
----------

- Improved the error handling for missing entries in the wavelengthrange reference file [#2213]

- Fix to correctly calculate the wavelength for NIRSPEC Prism observations [#2163]

- process NRS_AUTOFLAT as a MOS observation [#2166]

- fix wavelength units of inverse transform [#2158]

- fix input units to meters when filter=OPAQUE [#2134]


associations
------------

- Implement NIRSpec MSA Background Nod rules #2249


background
----------

barshadow
---------


combine_1d
----------

coron
-----

csv_tools
---------

cube_build
----------


cube_skymatch
-------------

dark_current
------------

datamodels
----------

- When reference files are validated, they can either throw a warning or an
  error if strict validation is set. [#2210]

- Update schema enum lists for keywords FILTER, PUPIL, READPATT, and EXP_TYPE [#2226]

- Enable and improved tests for datamodel schemas using the ASDF schema checker [#2240, #2241]

- Update IRS2 data model and add regression tests [#2295]


dq_init
-------

emission
--------

engdblog
--------

exp_to_source
-------------

extract_1d
----------

extract_2d
----------

firstframe
----------


fits_generator
--------------


flatfield
---------

fringe
------

gain_scale
----------

group_scale
-----------

guider_cds
----------

imprint
-------

ipc
---

jump
----

jwpsf
-----

lastframe
---------


lib
---

linearity
---------

model_blender
-------------

- An example has been added to the model_blender documentation for how to blend meta information [#2206]

mrs_imatch
----------

msaflagopen
-----------

- Added documentation for the msaflagopen step [#2283]

outlier_detection
-----------------

pathloss
--------

persistence
-----------

photom
------

pipeline
--------

- Update the calwebb_tso1 cfg file to skip the firstframe step and save the corrected ramp product. [#2280]

- Implement TSO-specific Level2 configurations [#2297]

ramp_fitting
------------

- Corrected handling of ramps whose first differences are all NaNs (such as ramps with all groups saturated) [#2289]

refpix
------

- Refpix has been updated to handle subarray exposures [#2207]

resample
--------
- Fixed update_fits_wcs() to work on DrizProductModels [#2222]

- A major re-factoring of the resampling code to allow for spectroscopic resampling [#2245]

reset
-----

rscd
----

- The performance of the RSCD step was improved by a factor of 20 [#2247]

- Update to the RSCD documentation [#2211]

saturation
----------

skymatch
--------

source_catalog
--------------

srctype
-------

scripts
-------


stpipe
------


straylight
----------

superbias
---------

timeconversion
--------------

- A script was written to read the UTC columns (at the start, middle, and end of each integration) from the INT_TIMES table, call the timeconversion module to compute the corresponding times at the solar-system barycenter (TDB), and update the columns in the INT_TIMES table.  [#2285]

- Fix the problem in timeconversion that was caused by a recent addition of a new field to the ephemeris by retrieving only the fields needed. [#2296]

transforms
----------

tso_photometry
--------------

- MIRI aperture photometry was added to the TSO photometry [#2215]

- Added a new model for setting parameters for TSO photometry [#2239]

- Add a  reference file for use with tso_photometry [#2254, #2264]

tweakreg
--------


white_light
-----------

wiimatch
--------
