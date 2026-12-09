.. _dr4:

Gaia DR4 parquet data
=====================

The *Gaia* DR4 bulk download is a set of parquet tables. :mod:`pyia` reads them from a
local copy of the download (or a mirror of it), using the way the tables are laid out on
disk to read only the files it needs. Column units are read from the metadata stored in
each parquet file.

The examples on this page use the DR4 table and column names. They aren't run when the
documentation is built, since the data aren't available there. They assume::

    import astropy.units as u
    import numpy as np
    import pyia


Setting up
----------

Each DR4 table is a directory of parquet files, split into the same 1788 sky regions
(``region=<cell>``) for all source-level tables::

    <root>/<Group>/<Table>/data/region=<cell>/sector_<NNN>/<Table>_<cell>_<NNN>_<NNN>.parquet
    <root>/<Group>/<Table>/_MD5SUM.txt

Tell :mod:`pyia` where the root of the download is, either with the ``PYIA_DR4_ROOT``
environment variable or in Python:

.. code-block:: python

    pyia.io.set_root("/path/to/gaia/dr4")  # or set_root(..., release="DR4")

Roots are set per data release: the environment variable is ``PYIA_<RELEASE>_ROOT``,
and :func:`pyia.io.set_root` and :func:`pyia.io.get_root` take a ``release`` argument,
which defaults to the latest release (DR4). So do the functions below that look up a
table by name or a source's region. ``set_dr4_root()`` and ``get_dr4_root()`` are
aliases for the DR4 root.

You can then refer to tables by their archive names, which are the snake_case versions
of the directory names. :func:`pyia.io.list_tables` lists them:

.. code-block:: python

    tables = pyia.io.list_tables()
    tables["epoch_photometry"]  # PosixPath('/path/to/gaia/dr4/Photometry/EpochPhotometry')

Anywhere a table is expected, you can also pass the path to a table directory, a path
relative to the root (``"Photometry/EpochPhotometry"``), or a single parquet file.

The regions are nested HEALPix tiles (levels 2 to 6), and the region that holds a source
can be computed from its ``source_id``:

.. code-block:: python

    pyia.io.region_of(5821466159821506816)  # 'A0121'
    pyia.io.region_names(source_ids)  # the sorted, unique regions that hold these sources
    pyia.io.regions()  # all 1788 region names


Looking up sources by ``source_id``
-----------------------------------

The fastest way to get data for a list of sources is to pass their ``source_id`` values.
This gives an in-memory :class:`~pyia.GaiaData` with all of the ``gaia_source`` columns:

.. code-block:: python

    source_ids = [5821466159821506816, 4295806720, 38655544960]
    g = pyia.GaiaData("gaia_source", source_id=source_ids)
    g.parallax, g.pmra  # Quantity arrays
    c = g.get_skycoord()

Rows from any table keyed by ``source_id`` can be read with :func:`pyia.io.read_table`
(also available as ``pyia.read_table``). It returns an :class:`~astropy.table.Table` with
units, with null values masked, and with the ``source_id`` column always included. Use
``columns`` to read only what you need:

.. code-block:: python

    phot = pyia.io.read_table(
        "epoch_photometry",
        source_id=source_ids,
        columns=["transit_id", "g_obs_time", "g_flux", "g_flux_error"],
    )
    flags = pyia.io.read_table(
        "all_source_flags",
        source_id=source_ids,
        columns=["has_epoch_photometry", "has_epoch_rvs", "has_epoch_astrometry"],
    )

Pass ``filters`` to also select rows (see :ref:`dr4-filters`), or ``as_arrow=True`` to get
a :class:`pyarrow.Table` without the conversion to an Astropy table.

This is fast because :mod:`pyia` computes the region of each source from its
``source_id`` and opens only those regions' directories. The files within a region are
sorted by ``source_id``, so the files that hold the sources are found by bisecting on the
``source_id`` ranges stored in the file metadata, and each is read with a short
``source_id`` filter. Up to ``workers`` regions (8 by default) are read at once.


Cone searches
-------------

:func:`pyia.io.cone_search` reads the rows of a source-level table within a radius of a
sky position. Positions and the radius can be numbers in degrees or angular quantities:

.. code-block:: python

    tbl = pyia.io.cone_search(
        "gaia_source",
        ra=246.082 * u.deg,
        dec=-67.857 * u.deg,
        radius=30 * u.arcsec,
        columns=["source_id", "parallax", "phot_g_mean_mag"],
    )

Only the regions that the cone touches are read: :mod:`pyia` finds the level-12 HEALPix
pixels that overlap the cone (with ``astropy_healpix``), and maps them to regions with
:func:`pyia.io.region_of`. Within those regions, a box in RA and Dec around the cone is
used as a row filter, and the rows are then cut on their exact angular separation from
the center. The ``ra`` and ``dec`` columns are always read; use ``ra_col`` and
``dec_col`` for tables that name them differently. The positions are compared as they
are in the table, at its reference epoch (J2017.5 for DR4), without applying proper
motions. If no rows are in the cone, the result is an empty table. ``filters`` and
``as_arrow`` work as for :func:`pyia.io.read_table`.


Matching DR3 sources to DR4
---------------------------

DR4 sources have new ``source_id`` values. The DR4 table ``dr3_neighbourhood`` lists DR4
candidates for each DR3 source, and :func:`pyia.io.match_ids` reads it from the bulk
download to choose at most one match for each DR3 ``source_id``. The result has one row
per input ID, in the input order, so it lines up with the catalog the IDs came from:

.. code-block:: python

    dr3_ids = catalog["source_id"]  # e.g., a FITS table of DR3 sources
    m = pyia.io.match_ids(dr3_ids)  # from_release="DR3", to_release="DR4"
    m["source_id"]  # DR4 source IDs, masked where there is no match

Only candidates flagged ``probable_match`` (a separation of less than 60 mas and a G
magnitude difference between −0.25 and 0.35 mag) are used by default. Among them, the
closest one wins, then the one with the smallest absolute ``magnitude_difference`` (DR4
minus DR3 G). Pass ``probable_only=False`` to keep the best candidate even when it isn't
a probable match. The result also has the ``angular_distance`` (mas),
``magnitude_difference`` and ``proper_motion_propagation`` of the chosen match, the
number of candidates (``n_candidates``) and of probable ones (``n_probable``) for each
DR3 source, and ``n_dr3_per_dr4``: the number of input sources with the same DR4 match
(more than 1 means DR4 merged them).

Some DR3 sources have no match even though DR4 detected them:

* ``dr3_neighbourhood`` only links to sources in DR4 ``gaia_source``. A source that DR4
  has only in the ``all_source_*`` tables has no candidates.
* The table is split into regions by DR4 ``source_id``, but the regions to read are
  chosen from the DR3 IDs. A DR3 source near the edge of a region whose DR4 counterpart
  is in the neighbouring region comes back unmatched.

:func:`pyia.io.take_rows` then reads the DR4 rows of any table with one row per source,
aligned with the same rows (masked where there is no match or no row). Combined with
:func:`astropy.table.hstack`, this puts DR4 columns next to a DR3 catalog:

.. code-block:: python

    from astropy.table import hstack

    dr4 = pyia.io.take_rows(
        "gaia_source",
        m["source_id"],
        columns=["parallax", "parallax_error", "pmra", "pmdec"],
        prefix="dr4_",
    )
    combined = hstack([catalog, dr4])

:func:`pyia.io.align_by_id` does the alignment step for any table you already have,
either an astropy or a pyarrow table. :func:`pyia.io.arrow_to_astropy` converts a
pyarrow table to an astropy table, with null values masked.


Selecting sources from a large table
------------------------------------

Without ``source_id``, :class:`~pyia.GaiaData` opens a table *lazily*: nothing is read
until values are needed, and :meth:`~pyia.GaiaData.filter` only narrows down the rows to
read. ``g.data`` is then a :class:`pyarrow.dataset.Dataset`. DR4 tables are wide, so use
``columns`` to read only the columns you need:

.. code-block:: python

    import pyarrow.compute as pc

    g = pyia.GaiaData(
        "gaia_source",
        columns=[
            "source_id",
            "ra",
            "dec",
            "parallax",
            "parallax_error",
            "pmra",
            "pmdec",
            "phot_g_mean_mag",
            "astrometric_gof_al",
        ],
    )
    g.is_lazy  # True

    nearby = g.filter(
        pc.field("astrometric_gof_al") < 3,  # values in the units the column is stored in
        parallax=(10 * u.mas, None),  # (min, max) ranges, with units
    )
    len(nearby)  # counts the selected rows without loading them
    c = nearby.skycoord  # the first access to values loads the selected rows, once

:meth:`~pyia.GaiaData.load` loads the selected rows explicitly. After loading,
``nearby.data`` is an :class:`~astropy.table.Table`, and ``nearby`` works like any other
:class:`~pyia.GaiaData`.

A filter on any column other than ``region`` reads that column from every file of the
table, which is a full pass over a table with billions of rows. To work on part of the
sky, filter on ``region`` first: only those regions' files are read.

.. code-block:: python

    g = pyia.GaiaData(
        "gaia_source",
        columns=["source_id", "ra", "dec", "parallax", "pmra", "pmdec"],
        filters=[("region", "in", ["021", "022"])],
    )

.. _dr4-filters:

Filters
^^^^^^^

``filters`` (when creating a :class:`~pyia.GaiaData` or reading a table) and the
positional arguments of :meth:`~pyia.GaiaData.filter` accept either a
:mod:`pyarrow.compute` expression or a list of ``(column, operator, value)`` tuples,
which are combined with "and":

.. code-block:: python

    filters = [("phot_g_mean_mag", "<", 15), ("unreliable_astrometry", "==", False)]
    filters = (pc.field("phot_g_mean_mag") < 15) & ~pc.field("unreliable_astrometry")

Comparisons drop rows where the column is null. For example, rows from non-single-star
solutions can have a null ``unreliable_astrometry`` flag. To keep those rows, say so
explicitly:

.. code-block:: python

    flag = pc.field("unreliable_astrometry")
    good = g.filter(flag.is_null() | ~flag)


Light curves from epoch photometry
----------------------------------

:meth:`~pyia.GaiaData.get_timeseries` reads the epoch table rows for the sources in a
:class:`~pyia.GaiaData` (using the fast ``source_id`` lookup) and returns a dictionary
of :class:`~astropy.timeseries.TimeSeries` objects, keyed by ``source_id`` and sorted by
time. Times are converted from *Gaia*'s barycentric JD (TCB) − 2455197.5 days with
:func:`pyia.gaia_time`:

.. code-block:: python

    import matplotlib.pyplot as plt

    g = pyia.GaiaData("gaia_source", source_id=source_ids)
    lcs = g.get_timeseries(
        "epoch_photometry", columns=["g_obs_time", "g_flux", "g_flux_error"]
    )
    ts = lcs[source_ids[0]]

    fig, ax = plt.subplots()
    ax.errorbar(
        ts.time.jd, ts["g_flux"].value, ts["g_flux_error"].value, ls="none", marker="o"
    )
    ax.set(xlabel="BJD (TCB) [day]", ylabel=f"G flux [{ts['g_flux'].unit}]")

Rows with a null time are dropped. For BP or RP light curves, pass
``time_colname="bp_obs_time"`` (or ``"rp_obs_time"``) and the corresponding flux columns.
DR4 gives no magnitude uncertainties, so work with fluxes where you need errors.

To convert a time column yourself, e.g. from a table read with
:func:`pyia.io.read_table`, use ``pyia.gaia_time(phot["g_obs_time"])``:
:func:`pyia.gaia_time` takes a column or :class:`~astropy.units.Quantity` in any time
unit, a :class:`~astropy.time.TimeDelta`, or numbers in days, all counted from J2010.0
(TCB). For a :class:`~pyia.GaiaData` made from an epoch table,
:meth:`~pyia.GaiaData.get_obs_time` does this for its time column.


Epoch radial velocities
-----------------------

Epoch radial velocities are also returned as time series. Their time column is
``obs_time_rv``:

.. code-block:: python

    rvs = g.get_timeseries(
        "rvs_epoch_parameters_single",
        time_colname="obs_time_rv",
        columns=["obs_time_rv", "radial_velocity", "radial_velocity_error"],
    )
    ts = rvs[source_ids[0]]
    ts["radial_velocity"]  # Quantity, km / s

Only sources with G_RVS,ext ≤ 14 have epoch radial velocities: check
``has_epoch_rvs`` (a class from 0 to 3) in ``all_source_flags``, not ``has_epoch_rv``,
which is broken in DR4. Epoch radial velocities were computed for classes 2 and 3.

Selecting epochs
^^^^^^^^^^^^^^^^

:mod:`pyia.rv` cleans and selects epoch radial velocities.
:func:`~pyia.rv.epoch_rvs` takes rows of ``rvs_epoch_parameters_single`` (an astropy
or pyarrow table, or a :class:`~pyia.GaiaData`) and returns an astropy table of the
transits with a finite RV, error and time, sorted by source and time.
:func:`~pyia.rv.select_rv_epochs` returns a boolean mask from the ``rv_invalid_reason``
bitmask:

.. code-block:: python

    from pyia import rv

    raw = pyia.read_table("rvs_epoch_parameters_single", source_id=source_ids)
    tbl = rv.epoch_rvs(raw, valid_only=False)
    tbl = tbl[rv.select_rv_epochs(tbl["radial_velocity"], tbl["rv_invalid_reason"])]

Most invalidations were set after the epochs were combined (in DR4, only bits 8, 15
and 62 removed a transit from the combined RV), so ``rv_validity_flag`` is often too
strict for one star. The default ``policy="hard"`` drops only broken epochs
(``rv.RV_HARD_BITS``) and keeps the post-processing outliers (bit 9). Keep them for
binaries with K ≳ tens of km/s, and pass ``drop_outliers=True`` for sources with
K ≪ σ_RV, such as planet hosts. ``policy="dpac_valid"`` keeps only epochs with
``rv_invalid_reason == 0``. Pass it the source-level ``all_source_rvs.rv_invalid_reason``
as ``source_invalid_reason``: bits 1, 13 and 62 were not propagated to the epochs of
~36.7k potential SB2s.


RVS spectra
-----------

:meth:`~pyia.GaiaData.get_rvs_spectra` returns RVS spectra as one ``specutils``
``Spectrum`` with one spectrum per row, sampled on the fixed DR4 wavelength grid
``pyia.RVS_WAVELENGTH`` (846 to 870 nm, 961 pixels). The other columns of the table
are in ``meta["table"]``, in the same order as the spectra:

.. code-block:: python

    spec = g.get_rvs_spectra("rvs_mean_spectrum")
    spec.flux.shape  # (number of spectra, 961)
    ids = spec.meta["table"]["source_id"]

    fig, ax = plt.subplots()
    ax.plot(spec.spectral_axis.to_value(u.nm), spec.flux[0])
    ax.set(xlabel="wavelength [nm]", ylabel="normalized flux", title=str(ids[0]))

The mean spectra are normalized, so their flux is dimensionless.


Epoch astrometry
----------------

``epoch_astrometry`` has one row per field-of-view transit, and several columns are
arrays with one value per CCD (10 per transit). These are read as 2D columns:

.. code-block:: python

    ep = pyia.io.read_table(
        "epoch_astrometry",
        source_id=source_ids,
        columns=[
            "transit_id",
            "obs_time_tcb",
            "scan_pos_angle",
            "parallax_factor_al",
            "centroid_pos_al",
            "centroid_pos_error_al",
        ],
    )
    ep["centroid_pos_al"].shape  # (number of transits, 10)

``obs_time_tcb`` is the time of each CCD observation at *Gaia* (not barycentric), as an
integer number of nanoseconds since J2010.0 (TCB). J2010.0 is the same zero point as the
other epoch times, and :func:`pyia.gaia_time` uses the column's unit, so either of these
gives an astropy :class:`~astropy.time.Time`:

.. code-block:: python

    t = pyia.gaia_time(ep["obs_time_tcb"])  # shape (number of transits, 10)
    t = pyia.GaiaData(ep).get_obs_time("obs_time_tcb")

For fitting the astrometry, you usually want the time relative to the reference epoch
of the astrometric solution (J2017.5 TCB for DR4, see ``pyia.REF_EPOCH``).
:meth:`~pyia.GaiaData.get_time_since_ref_epoch` returns it as a
:class:`~astropy.time.TimeDelta`, for any of the epoch time columns:

.. code-block:: python

    dt = pyia.GaiaData(ep).get_time_since_ref_epoch("obs_time_tcb")
    dt.to(u.yr)  # shape (number of transits, 10)

``obs_time_bary_corr`` holds the barycentric correction (in nanoseconds) for each
transit. The table is very large (about 30 KB per source), so select the columns you
need.

To fit the astrometry you usually want one along-scan measurement per transit.
:meth:`~pyia.GaiaData.average_transits` averages the CCDs that AGIS used (from
``used_by_agis_al``) in each transit. ``centroid_pos_al`` becomes their
inverse-variance weighted mean with its error, and ``obs_time_tcb`` and
``scan_pos_angle`` become mean values. Within each transit, CCDs can be sigma-clipped
around the median, using the median absolute deviation (MAD):

.. code-block:: python

    import numpy as np

    ep = pyia.io.read_table(
        "epoch_astrometry",
        source_id=source_ids,
        columns=[
            "source_id",
            "transit_id",
            "obs_time_tcb",
            "scan_pos_angle",
            "parallax_factor_al",
            "centroid_pos_al",
            "centroid_pos_error_al",
            "used_by_agis_al",
        ],
    )
    tr = pyia.GaiaData(ep).average_transits(clip_sigma=3, drop_sm=True)
    tr.centroid_pos_al  # shape (number of transits,)
    tr.ccd_mask  # shape (number of transits, 10): the CCDs that were averaged

To use other CCDs, pass a boolean ``(number of transits, 10)`` array as ``ccd_mask``. To
drop whole transits, filter the rows first, e.g.
``ep[~np.isin(ep["transit_id"], bad_transit_ids)]``.

``min_ccd`` drops transits with fewer usable CCDs, counted after all the other cuts and
the clipping, and ``add_transit_info=True`` adds the field of view (``fov``) and CCD row
(``ccd_row``), decoded from ``transit_id``, and the number of CCDs averaged
(``n_ccd``).

.. note::

    For binaries and other sources with poor single-star fits, ``used_by_agis_al`` keeps
    some gross CCD outliers, so ``clip_sigma=3`` is recommended. For one source (BH15),
    a single AF CCD off by +2.4 mas shifted the fitted parallax by about 1.5σ.

The preprocessing of the DR4 non-single-star (NSS) pipeline is: drop the SM; keep the
CCDs with ``ccd_proc_flags`` 0 or 8192; clip each transit at 3σ (from the MAD); require
at least 5 CCDs; and average per field-of-view transit. With ``average_transits``:

.. code-block:: python

    ep = pyia.io.read_table(
        "epoch_astrometry",
        source_id=source_ids,
        columns=[
            "source_id",
            "transit_id",
            "obs_time_tcb",
            "scan_pos_angle",
            "parallax_factor_al",
            "centroid_pos_al",
            "centroid_pos_error_al",
            "used_by_agis_al",
            "ccd_proc_flags",
        ],
    )
    nss_mask = np.isin(ep["ccd_proc_flags"], [0, 8192])
    tr = pyia.GaiaData(ep).average_transits(
        ccd_mask=nss_mask, clip_sigma=3, min_ccd=5, drop_sm=True, add_transit_info=True
    )

Parallax bias
^^^^^^^^^^^^^

The DR4 parallaxes have a bias (zero point), ``tentative_parallax_bias``, to be
*subtracted* from ``parallax``. It is a column of ``gaia_source`` and
``all_source_astrometry``, not of the epoch tables. For a single-star model, where the
along-scan positions are linear in the parallax, you can subtract it from the fitted
parallax. Whenever the parallax enters the model nonlinearly (e.g., the orbit of an
astrometric binary, or a distance prior), DPAC recommends correcting each epoch before
fitting (DPACP-226): ``centroid_pos_al - parallax_factor_al * tentative_parallax_bias``.
``average_transits`` does this with ``parallax_bias``, which takes the source rows
(matched on ``source_id``), the name of a column, or a value or array per row:

.. code-block:: python

    gs = pyia.io.read_table(
        "gaia_source",
        source_id=source_ids,
        columns=["source_id", "tentative_parallax_bias"],
    )
    tr = pyia.GaiaData(ep).average_transits(drop_sm=True, parallax_bias=gs)

The bias column of each data release is in ``pyia.epoch.PARALLAX_BIAS_COLUMN``.

CCD-level tools
^^^^^^^^^^^^^^^

:mod:`pyia.epoch` works on the individual CCDs of ``epoch_astrometry`` rows (a
``pyarrow.Table``, an astropy ``Table`` from :func:`~pyia.io.read_table`, or a
`~pyia.GaiaData`). The number of CCDs is taken from the data:

.. code-block:: python

    from pyia import epoch

    arr = epoch.ccd_arrays(ep, ["centroid_pos_al", "ccd_proc_flags"])  # (n, 10) arrays
    r = epoch.within_transit_residuals(ep)  # AF CCDs minus the transit's weighted mean
    r["z"]  # normalized residuals, N(0, 1) if the errors are right
    m = epoch.transit_matrix(ep)  # (n, 10) residuals from a reference, for stacking
    long = epoch.explode_ccd(ep, drop_sm=True)  # one row per CCD, as a dict of arrays

:func:`~pyia.epoch.transit_reference` computes the per-transit reference position
from ``(n, 10)`` arrays, and :func:`~pyia.epoch.list_to_2d` pads a pyarrow list column
into a 2-D array.


Non-single-star solutions
-------------------------

:mod:`pyia.nss` knows the parameter order of each NSS ``solution_type``
(``pyia.nss.NSS_PARAMETERS``, keyed by release), so it can turn the ``correlations``
column of the NSS tables into covariance matrices:

.. code-block:: python

    from pyia import nss

    orb = pyia.io.read_table("nss_two_body_orbit", source_id=source_ids)
    names, fitted, values, errors, cov = nss.nss_covariance(orb[0])
    # or, for many rows of the same solution_type, arrays with a leading row axis:
    res = nss.nss_covariances(orb[orb["solution_type"] == "Orbital"])

Rows and columns of parameters that were not fitted (from ``bit_index``) are NaN. The
``OrbitalAlternative*`` types list both the Thiele-Innes and the Campbell elements, so
their covariance matrices are singular. ``solution_id`` is a processing-version id, not
a key: identify a solution by its ``source_id``, ``solution_type`` and table (main or
``_supp``).

``nss_epoch_flags`` says which transits and CCDs the NSS processing used.
:func:`pyia.nss.nss_ccd_mask` aligns them with the ``epoch_astrometry`` rows, so the
transits can be averaged over the same CCDs:

.. code-block:: python

    flags = pyia.io.read_table("nss_epoch_flags", source_id=[source_id])
    flags = flags[flags["solution_type"] == "Orbital"]  # one solution
    ep = pyia.io.read_table("epoch_astrometry", source_id=[source_id], columns=[...])

    mask = nss.nss_ccd_mask(flags, ep["transit_id"])  # (number of transits, 10)
    tr = pyia.GaiaData(ep).average_transits(ccd_mask=mask)

Transits that NSS didn't use have all-``False`` mask rows, so they are dropped.
:func:`~pyia.nss.nss_ccd_mask` returns `None` for solutions whose model doesn't use the
astrometry (``SB*``, ``Trend*``, ``Pulsation*``, ``Eclipsing*``): for these,
``nss_epoch_flags`` only has rows with ``al_used = False`` (for SB1 and SB2, for the RVS
transits), which doesn't mean that NSS rejected the astrometry. Solutions in the
``_supp`` tables have no rows in ``nss_epoch_flags``.


Decoding ids, correlation vectors and flags
-------------------------------------------

Three small modules work on plain arrays of column values, for any data release.

:mod:`pyia.ids` decodes the bit fields of ``source_id`` and ``transit_id`` values:

.. code-block:: python

    from pyia import ids

    ids.healpix_id_string(5821466159821506816)  # 'A012110000110', in region A0121
    ids.pipeline_of(source_ids)  # "IDU", "SEAPipe" or "SIF-CF" for each source
    t = ids.decode_transit_id(ep["transit_id"])
    t["fov"], t["ccd_row"]

Locate files with the HEALPix index encoded in ``source_id``, not with the
gaia_source ``healpix_id`` column, which differs for about 0.5% of rows.

:mod:`pyia.linalg` unpacks correlation vectors (stored as the strict upper triangle in
column-major order) into matrices, for one source or a stack of them:

.. code-block:: python

    from pyia.linalg import cov_from_corr_vector

    cov = cov_from_corr_vector(errors, corr)  # (N, n) and (N, n(n-1)/2) -> (N, n, n)

:func:`pyia.flags.flag_digits` splits digit-chain flag strings into an integer array,
so quality cuts are array comparisons, e.g. "the first 12 characters of
``flags_gspspec`` are all 0":

.. code-block:: python

    from pyia.flags import flag_digits

    good = (flag_digits(g.flags_gspspec, 12) == 0).all(axis=1)


Passes over whole tables
------------------------

All source-level tables share the same regions, so a pass over a whole table, or a join
of two tables on ``source_id``, can be done one region at a time with
:func:`pyia.io.read_region`. For example, to find the bright sources that have epoch
radial velocities:

.. code-block:: python

    import pyarrow as pa

    parts = []
    for region in pyia.io.regions():
        src = pyia.io.read_region(
            "gaia_source",
            region,
            columns=["source_id", "phot_g_mean_mag"],
            filters=[("phot_g_mean_mag", "<", 12)],
            as_arrow=True,
        )
        flags = pyia.io.read_region(
            "all_source_flags",
            region,
            columns=["source_id", "has_epoch_rvs"],
            filters=[("has_epoch_rvs", ">=", 2)],
            as_arrow=True,
        )
        parts.append(src.join(flags, "source_id", join_type="inner"))
    bright_with_rvs = pa.concat_tables(parts)

:func:`pyia.io.read_region` raises a :class:`FileNotFoundError` if a table has no files
in a region. Each region is independent, so a pass like this can also be split over
processes or jobs, for example with :mod:`concurrent.futures`.


Using pyarrow (or other tools) directly
---------------------------------------

:func:`pyia.io.open_dataset` opens a table as a :class:`pyarrow.dataset.Dataset`, with the
files listed from the table's ``_MD5SUM.txt`` (it never lists the whole directory tree)
and ``region`` as a string column. You can then use the pyarrow dataset API, for example
to stream through a table in batches without loading it all at once:

.. code-block:: python

    dset = pyia.io.open_dataset("epoch_photometry", filters=[("region", "==", "021")])
    dset.count_rows()
    for batch in dset.to_batches(columns=["source_id", "g_obs_time", "g_flux"]):
        ...  # a pyarrow.RecordBatch

Other tools that read pyarrow datasets can use ``dset`` too, and
``pyia.GaiaData(dset)`` wraps it as a lazy :class:`~pyia.GaiaData`.


Performance tips
----------------

* Selecting by ``source_id`` (``GaiaData(..., source_id=...)``,
  :func:`pyia.io.read_table`, :meth:`~pyia.GaiaData.get_timeseries`,
  :meth:`~pyia.GaiaData.get_rvs_spectra`) only opens the files that hold those sources.
  Don't filter a whole table on ``source_id`` instead (e.g.,
  ``g.filter(pc.field("source_id").isin(ids))``): that opens every file of the table.
* A filter on ``region`` only reads that region's files. Any other filter on a whole
  table reads its columns from every file.
* Pass ``columns``: DR4 tables are wide, and the epoch tables have array columns.
* Use ``as_arrow=True`` with :func:`pyia.io.read_table` and :func:`pyia.io.read_region`
  when you don't need units or an Astropy table.
* In a :class:`~pyia.GaiaData`, null values are filled when you access a column (NaN
  for floats, -1 for signed and 0 for unsigned integers, ``False`` for booleans, and
  empty strings). Tables from :func:`pyia.io.read_table` keep them masked.
