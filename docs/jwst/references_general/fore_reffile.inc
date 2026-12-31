FORE Reference File
-------------------

The FORE reference file type is used to encode aspects of the optical
path through the fore-optics of the instrument. Its definition is different
for different instruments as follows:

FORE Reference File for NIRSpec
+++++++++++++++++++++++++++++++

:REFTYPE: FORE
:Data model: `~stdatamodels.jwst.datamodels.FOREModel`

Reference Selection Keywords for FORE
:::::::::::::::::::::::::::::::::::::
CRDS selects appropriate FORE references based on the following keywords.
FORE is not applicable for instruments not in the table.
All keywords used for file selection are *required*.

========== ==============================================
Instrument Keywords
========== ==============================================
NIRSpec    INSTRUME, EXP_TYPE, FILTER, DATE-OBS, TIME-OBS
========== ==============================================

.. include:: ../includes/standard_keywords.inc

Reference File Format
:::::::::::::::::::::
The FORE reference file stores the transform through the Filter Wheel Assembly (FWA).
It has two fields - “filter” and “model”. The transform through the FWA is chromatic.
It is represented as a Polynomial of two variables whose coefficients are wavelength dependent.
The compound model takes three inputs - x, y positions and wavelength.

:filter: Filter name.
:model: Transform through the Filter Wheel Assembly (FWA).

FORE Reference File for WFSS Modes
++++++++++++++++++++++++++++++++++

:REFTYPE: FORE
:Data model: ``stdatamodels.jwst.datamodels.WFSSForeModel``

Reference File Format
:::::::::::::::::::::
The FORE reference file stores information about the throughput of the fore-optics in WFSS modes.
For NIRCam, for example, this includes a binary mask of the pickoff mirror (POM) and coronagraph
as well as wavelength-dependent throughputs for the partially-transparent occulter substrate and
neutral density filters. This information is needed in particular for WFSS modes to understand
which sources/pixels in the companion direct image observations contribute to the dispersed spectra.

The file itself has the following extensions:

* MASK: Wavelength-independent throughput mask. Fully opaque regions are indicated by zeros,
  fully transparent regions are indicated by ones, and intermediate values indicate wavelength-independent
  partial transparency. Wavelength-dependent regions are indicated by special values, which are outside
  the range of 0 and 1, typically small negative integers.
* THROUGHPUT: Transmission-versus-wavelength tables for the wavelength-dependent special regions as
  indicated in the MASK extension. There can be an arbitrary number of these extensions, each corresponding
  to a different special value.  The special value is indicated by the extension's MASKINDX metadata keyword.
