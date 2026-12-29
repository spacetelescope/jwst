.. _bkg_step_args:

Step Arguments
==============
The background image subtraction step has the following optional arguments.

``--bkg_list`` (list, default=None)
  Provides a list of background files to combine and use for subtraction. It can
  have one or more files separated by a comma with no spaces. This argument will
  be ignored for WFSS or if an association file is provided as input for the
  step.

``--save_combined_background`` (boolean, default=False)
  Saves the combined background image used for background subtraction.

``--sigma`` (float, default=3.0)
  When combining multiple background images to create an average background image,
  the number of standard deviations to use for :func:`astropy.stats.sigma_clip`.
  This option only applies to non-WFSS exposures.

``--maxiters`` (integer, default=None)
  When combining multiple background images to create an average background image,
  the number of :func:`astropy.stats.sigma_clip` iterations to perform, or ``None``,
  to clip until convergence is achieved.
  This option only applies to non-WFSS exposures.

``--soss_source_percentile`` (float, default=35.0)
  The threshold flux percentile, above which values are deemed to be source or contaminated.
  Pixels with flux below this percentile will be added to the background mask.

``--soss_bkg_percentile`` (list, default=[25.0, 50.0])
  This pair of percentile values describes the range of flux percentiles in the
  background mask to use for reference template scaling.

``--wfss_mmag_extract`` (float, default=None)
  Only applies to Wide Field Slitless Spectroscopy (WFSS) exposures.
  Sets the minimum (faintest) magnitude limit to use when selecting sources
  from the WFSS source catalog, based on the value of ``isophotal_abmag`` in the
  source catalog.

``--wfss_mask`` (string, default=None)
  Only applies to Wide Field Slitless Spectroscopy (WFSS) exposures.
  Provides a custom user mask to use for background scaling, overriding
  the source-catalog-derived mask. The argument should point to
  a FITS or ASDF file openable as `~stdatamodels.jwst.datamodels.ImageModel`
  containing a 2D array of integers in its ``.mask`` attribute (FITS ``MASK`` extension)
  with pixels to be used as background set to 1 and other pixels set to 0.
  To use the mask as-is without any additional outlier rejection,
  the ``wfss_maxiter`` argument should be set to 0.
  The ``.data`` attribute is not used.

``--wfss_maxiter`` (integer, default=5)
  Only applies to Wide Field Slitless Spectroscopy (WFSS) exposures.
  Sets the maximum number of iterations allowed for iterative outlier rejection
  during determination of the reference background scaling factor. If set to 0,
  no outlier rejection will be applied.

``--wfss_rms_stop`` (float, default=0)
  Only applies to Wide Field Slitless Spectroscopy (WFSS) exposures.
  If the percentage difference in the RMS of the background-subtracted image
  between iterations is smaller than this value, stop the iterative outlier
  rejection process. Default is to do all iterations up to ``wfss_maxiter``.

``--wfss_outlier_percent`` (float, default=1)
  Only applies to Wide Field Slitless Spectroscopy (WFSS) exposures.
  Sets the percentile of outliers in the data to reject on both the low and high end
  per iteration during determination of the reference background scaling factor
  Default is to keep the middle 98 percent of the data each iteration.
