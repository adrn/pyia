2.0.0 (unreleased)
==================

Breaking changes
----------------

- The default data release is now DR4. ``GaiaData.get_skycoord()`` now assumes a
  reference epoch of J2017.5 (was J2016.0) for tables without a ``ref_epoch``
  column, and ``GaiaData.from_source_id()`` queries DR4 by default. Pass
  ``ref_epoch``, ``source_id_dr``, or ``data_dr`` explicitly to keep the old
  behavior.

- Python 3.12 or later is now required. Python 3.12 to 3.15 are tested.

- ``pyarrow`` and ``specutils`` are now required dependencies.

- ``astropy_healpix`` is now a required dependency, for ``pyia.io.cone_search()``.

- ``GaiaData`` opens parquet files, directories, and DR4 tables lazily: ``.data`` is a
  ``pyarrow.dataset.Dataset`` (not an astropy ``Table``) until the first time values
  are needed, which loads the selected rows and columns once, in place. Call
  ``GaiaData.load()`` first if you use ``.data`` directly. ``len()`` of lazy data counts
  rows without loading them. Reads with ``source_id=`` are not lazy.

- The ``pyia[optional]`` extra was removed. Install ``astroquery`` or ``dustmaps``
  directly if you need them.

New features
------------

- Added support for Gaia DR4: ``GaiaData`` and the new ``pyia.read_parquet()`` read
  parquet files and Hive-partitioned DR4 table directories (with ``columns``,
  ``filters``, and region-pruned ``source_id`` selection), and ``from_source_id()``
  supports DR3 to DR4.

- ``GaiaData`` accepts a ``pyarrow.Table`` or ``pyarrow.dataset.Dataset``, and has new
  ``load()``, ``colnames``, and ``is_lazy`` members. ``pyia.io.open_dataset()`` opens a
  parquet file, directory, or DR4 table as a lazy ``Dataset``.

- ``GaiaData.filter()`` also takes ``pyarrow.compute`` expressions or DNF lists of
  ``(column, op, value)`` tuples, for in-memory and lazy data. On lazy data, filtering
  doesn't read anything.

- DR4 tables are opened from their ``_MD5SUM.txt`` file lists instead of a listing of
  the whole table, and filtering on ``region`` only reads that region's files.

- The documentation is split into pages, with a new guide to reading *Gaia* DR4
  parquet tables, and the API pages list each class's methods in the sidebar.

- Added ``GaiaData.get_time_since_ref_epoch()``: the time of each observation in an
  epoch table relative to the reference epoch, as an astropy ``TimeDelta``, and
  ``GaiaData.get_obs_time()`` for the observation times as an astropy ``Time``.

- ``pyia.gaia_time()`` accepts quantities and table columns in any time unit (e.g.,
  ``obs_time_tcb`` in ns), ``TimeDelta`` objects, and ``Time`` objects.

- Added ``GaiaData.get_timeseries()`` (epoch photometry or radial velocities as
  astropy ``TimeSeries``) and ``GaiaData.get_rvs_spectra()`` (RVS spectra as a
  specutils ``Spectrum``), plus ``pyia.gaia_time()`` and ``pyia.RVS_WAVELENGTH``.

- Added ``GaiaData.average_transits()``, which combines the per-CCD epoch astrometry of
  each transit into one along-scan measurement: an inverse-variance weighted mean,
  with optional sigma clipping, a custom CCD mask, and options to drop the Sky Mapper
  CCD and gross outliers (#60).

- The ``pyia.io`` functions that look up a root directory or a source's region take a
  ``release`` keyword argument (default ``"DR4"``). New ``pyia.io.set_root()`` and
  ``pyia.io.get_root()`` set and get the root of each release, with the
  ``PYIA_<RELEASE>_ROOT`` environment variable (e.g., ``PYIA_DR4_ROOT``) as fallback;
  ``set_dr4_root()`` and ``get_dr4_root()`` remain as aliases.

- Added ``pyia.ids`` to decode ``source_id`` values (HEALPix index and id string, DPC
  code, component number, and the pipeline that created the source with
  ``pipeline_of()``) and ``transit_id`` values (time, field of view, CCD row, and
  across-scan pixel).

- Added ``pyia.linalg`` to unpack *Gaia* correlation vectors (e.g. NSS and XP
  correlations) into correlation or covariance matrices, for one or many sources at
  once.

- Added ``pyia.flags.flag_digits()`` to split digit-chain flag strings (e.g.
  ``flags_gspspec``) into integer arrays for quality cuts.

- Added ``pyia.rv`` for epoch radial velocities: ``epoch_rvs()`` cleans and sorts rows
  of ``rvs_epoch_parameters_single``, and ``select_rv_epochs()`` selects epochs from
  the ``rv_invalid_reason`` bitmask with a "hard" (broken epochs only, optionally
  without outliers) or "dpac_valid" policy. The bits are defined per data release.

- ``GaiaData.average_transits()`` has new options: ``min_ccd`` (drop transits with too
  few CCDs after clipping, e.g. 5 for the NSS preprocessing), ``add_transit_info``
  (``fov``, ``ccd_row``, and ``n_ccd`` columns), and ``parallax_bias``, which corrects
  each CCD for the parallax bias (DR4 ``tentative_parallax_bias``) before averaging.

- Added ``pyia.epoch`` for CCD-level epoch astrometry: per-CCD columns as 2-D arrays
  (``ccd_arrays()``, ``list_to_2d()``), within-transit residuals
  (``within_transit_residuals()``, ``transit_reference()``), rectangular per-transit
  arrays (``transit_matrix()``), and one row per CCD (``explode_ccd()``).

- Added ``pyia.nss`` for non-single-star solutions: the parameter order of every DR4
  ``solution_type`` (``NSS_PARAMETERS``, keyed by release), ``nss_parameter_names()``,
  covariance matrices from ``correlations`` for one solution (``nss_covariance()``) or
  many (``nss_covariances()``), ``is_astrometric_solution()``, and
  ``nss_ccd_mask()``, which aligns ``nss_epoch_flags`` with epoch astrometry transits
  for ``GaiaData.average_transits(ccd_mask=...)``.

- Added ``pyia.io.cone_search()``, which reads the rows of a source-level table within
  a radius of a sky position, opening only the regions that the cone touches.

- Added ``pyia.io.match_ids()``, which matches DR3 source IDs to DR4 with the local
  ``dr3_neighbourhood`` table: one row per input ID with the chosen match, its
  separation and magnitude difference, and the number of candidates.

- Added ``pyia.io.take_rows()``, which reads the rows of a source-level table aligned
  with a list of source IDs (masked where an ID is null or missing), and
  ``pyia.io.align_by_id()``, which aligns any astropy or pyarrow table to a list of IDs.

- ``pyia.io.arrow_to_astropy()`` converts a pyarrow table to an astropy table without
  pandas, with null values masked.

Bug fixes
---------

- ``GaiaData.get_skycoord()`` sets ``obstime`` in TCB, the time scale of the *Gaia*
  reference epochs (it used TT, about 20 s off). The reference epochs of each data
  release are now available as ``pyia.REF_EPOCH``, also in TCB.

- Null (masked) values in ``GaiaData`` columns are now filled by type: booleans became
  ``True`` and 64-bit integers ``999999`` before.

- ``GaiaData.filter()`` on in-memory data drops rows with null values in the compared
  columns, as it does for lazy data.


1.4.1 (2024-02-13)
==================

- ``dustmaps`` is now an optional dependency.


1.4 (2023-12-31)
================

- Added a new ``GaiaData.filter()`` method to enable filtering based on column
  names and value ranges.


1.3 (2021-07-01)
================

- Added a new ``GaiaData.from_source_id()`` classmethod to enable retrieving
  Gaia data from some data release, given a source_id from another data release.

- Allow ``GaiaData`` instances to be created from a ``pathlib.Path`` object


1.2 (2020-12-01)
================

- Added support for EDR3.


1.1 (2020-07-13)
================

- Fix packaging error.

1.0 (2020-07-11)
================

- Added ``get_uwe`` and ``get_ruwe`` methods to compute the unit weight error
  and renormalized unit weight error (using code from Anthony Brown).

0.4 (2019-03-24)
================

- Added ``get_distance`` and ``get_radial_velocity`` methods for filling
  unmeasured or invalid values.
- Added support for computing extinction values and extinction-corrected
  photometry for the Gaia DR2 bandpasses.
- Added a method for generating random samples from the Gaia astrometric error
  distribution for each source (``get_error_samples()``).
- Output ``SkyCoord`` objects now contain an ``obstime`` corresponding to the
  reference epoch of the data.

0.3 (2018-06-04)
================

- Changed underlying data structure to be an Astropy Table instead of a Pandas
  DataFrame.
- Fixed handling columns that have units or unrecognized units.

0.2 (2018-04-24)
================

- More efficient loading of FITS files
- Added all units for all expected columns

0.1 (2018-04-22)
================

- First release
