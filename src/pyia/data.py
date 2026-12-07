"""Data structures."""

# Standard library
import functools
import logging
import operator
import pathlib
import warnings
from typing import Any, Union

# Third-party
import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import numpy.typing as npt
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
from astropy.nddata import StdDevUncertainty
from astropy.table import Column, Table
from astropy.time import Time, TimeDelta
from astropy.timeseries import TimeSeries

from pyia._releases import LATEST_RELEASE, _check_release
from pyia.epoch import PARALLAX_BIAS_COLUMN
from pyia.extinction import get_ext_dr2_Babusiaux
from pyia.ids import decode_transit_id
from pyia.io import _as_expression, _finalize, _footer_units, open_dataset, read_parquet

__all__ = ["LATEST_RELEASE", "REF_EPOCH", "RVS_WAVELENGTH", "GaiaData", "gaia_time"]

length = u.get_physical_type("length")
angle = u.get_physical_type("angle")
ang_vel = u.get_physical_type("angular velocity")
time = u.get_physical_type("time")
vel = u.get_physical_type("speed")

# This is from reading the data model
gaia_unit_map = {
    "ra": u.degree,
    "dec": u.degree,
    "parallax": u.milliarcsecond,
    "pmra": u.milliarcsecond / u.year,
    "pmdec": u.milliarcsecond / u.year,
    "radial_velocity": u.km / u.s,
    "ra_error": u.milliarcsecond,
    "dec_error": u.milliarcsecond,
    "parallax_error": u.milliarcsecond,
    "pmra_error": u.milliarcsecond / u.year,
    "pmdec_error": u.milliarcsecond / u.year,
    "radial_velocity_error": u.km / u.s,
    "astrometric_excess_noise": u.mas,
    "astrometric_weight_al": 1 / u.mas**2,
    "astrometric_pseudo_colour": 1 / u.micrometer,
    "astrometric_pseudo_colour_error": 1 / u.micrometer,
    "astrometric_sigma5d_max": u.mas,
    "phot_g_mean_flux": u.photon / u.s,
    "phot_g_mean_flux_error": u.photon / u.s,
    "phot_g_mean_mag": u.mag,
    "phot_bp_mean_flux": u.photon / u.s,
    "phot_bp_mean_flux_error": u.photon / u.s,
    "phot_bp_mean_mag": u.mag,
    "phot_rp_mean_flux": u.photon / u.s,
    "phot_rp_mean_flux_error": u.photon / u.s,
    "phot_rp_mean_mag": u.mag,
    "bp_rp": u.mag,
    "bp_g": u.mag,
    "g_rp": u.mag,
    "rv_template_teff": u.K,
    "l": u.degree,
    "b": u.degree,
    "ecl_lon": u.degree,
    "ecl_lat": u.degree,
    "teff_val": u.K,
    "teff_percentile_lower": u.K,
    "teff_percentile_upper": u.K,
    "a_g_val": u.mag,
    "a_g_percentile_lower": u.mag,
    "a_g_percentile_upper": u.mag,
    "e_bp_min_rp_val": u.mag,
    "e_bp_min_rp_percentile_lower": u.mag,
    "e_bp_min_rp_percentile_upper": u.mag,
    "radius_val": u.Rsun,
    "radius_percentile_lower": u.Rsun,
    "radius_percentile_upper": u.Rsun,
    "lum_val": u.Lsun,
    "lum_percentile_lower": u.Lsun,
    "lum_percentile_upper": u.Lsun,
    "ref_epoch": u.year,
}

# Reference epochs of the astrometry: Julian years in TCB
REF_EPOCH = {
    "DR2": Time(2015.5, format="jyear", scale="tcb"),
    "EDR3": Time(2016.0, format="jyear", scale="tcb"),
    "DR3": Time(2016.0, format="jyear", scale="tcb"),
    "DR4": Time(2017.5, format="jyear", scale="tcb"),
}

# The zero point of Gaia epoch times
_J2010_TCB = Time(2455197.5, format="jd", scale="tcb")

# Time columns of the epoch tables, keyed by release, in the order
# get_time_since_ref_epoch() looks for them. For DR4, all count from J2010.0 (TCB):
# obs_time_tcb in ns, the others in days.
_EPOCH_TIME_COLNAMES = {
    "DR4": (
        "g_obs_time",
        "bp_obs_time",
        "rp_obs_time",
        "obs_time_rv",
        "obs_time_tcb",
    ),
}

# DR4 RVS spectra (mean and epoch) are sampled on this fixed wavelength grid
RVS_WAVELENGTH = (846.0 + 0.025 * np.arange(961)) * u.nm


def gaia_time(t: Any) -> Time:
    """Convert Gaia epoch times to an astropy :class:`~astropy.time.Time` in TCB.

    Gaia epoch times count from J2010.0 (TCB), i.e. JD 2455197.5: e.g., ``g_obs_time``
    and ``obs_time_rv`` are BJD (TCB) - 2455197.5 in days, and ``obs_time_tcb`` is in
    nanoseconds.

    Parameters
    ----------
    t
        The times since J2010.0 (TCB), as a :class:`~astropy.units.Quantity` or a table
        column with a time unit (e.g., from :func:`pyia.io.read_table`), a
        :class:`~astropy.time.TimeDelta`, or numbers in days. A
        :class:`~astropy.time.Time` is returned in TCB.
    """
    if isinstance(t, TimeDelta):
        return _J2010_TCB + t
    if isinstance(t, Time):
        return t.tcb
    unit = getattr(t, "unit", None)
    # Units that didn't parse from a parquet footer are treated as days
    if unit is not None and not isinstance(unit, u.UnrecognizedUnit):
        t = u.Quantity(t).to_value(u.day)
    return Time(2455197.5, np.asarray(t, dtype=float), format="jd", scale="tcb")


# Fill values for masked (null) entries, keyed by numpy dtype kind
# https://numpy.org/doc/stable/reference/generated/numpy.dtype.kind.html
_fill_values = {"i": -1, "u": 0, "f": np.nan, "b": False, "U": "", "S": ""}


class GaiaData:
    """The main class for loading and interacting with data from the Gaia mission. This
    should work with Gaia catalog data from any data release, i.e., DR1 gaia_source or
    TGAS, or DR2, EDR3, DR3, DR4 gaia_source tables.

    The data are held in ``.data``, either in memory as an :class:`astropy.table.Table`,
    or lazily, on disk, as a :class:`pyarrow.dataset.Dataset` (see ``is_lazy``). Parquet
    input is lazy: ``filter()`` and ``colnames`` don't read anything, and the first
    access to values (e.g., ``.ra`` or ``get_skycoord()``) loads the selected rows and
    columns into memory once (or call ``load()``).

    Parameters
    ----------
    data
        The input Gaia data set, either as a pre-loaded table, data frame, or dictionary
        of columns, a :class:`pyarrow.Table`, a :class:`pyarrow.dataset.Dataset`, or a
        filename to load. The filename can point to any file format that can be read
        by :class:`astropy.table.Table`, or to a parquet file, directory of parquet
        files, or Gaia DR4 table, which is opened lazily with
        :func:`pyia.io.open_dataset` (or read right away with
        :func:`pyia.io.read_parquet` if ``source_id`` is given).
    distance_colname
        The name of the column to use for distance. Defaults to ``parallax``. This is
        useful if you use a non-Gaia column for distance.
    distance_error_colname
        The name of the column to use for distance error. Defaults to
        ``parallax_error``.
    distance_unit
        The Astropy unit of the distance column. Defaults to ``u.mas``. For example, if
        you use the Bailer-Jones distances, you should set this to ``u.pc``.
    radial_velocity_colname
        The name of the column to use for radial velocity. Defaults to
        ``radial_velocity``. This is useful if you use a non-Gaia column for radial
        velocity, such as from a spectroscopic survey that is cross-matched to Gaia.
    radial_velocity_error_colname
        The name of the column to use for radial velocity error. Defaults to
        ``radial_velocity_error``.
    radial_velocity_unit
        The Astropy unit of the radial velocity column. Defaults to ``u.km/u.s``.
    **kwargs
        Any additional keyword arguments are passed to :class:`astropy.table.Table`
        ``read()``, or to :func:`pyia.io.read_parquet` for parquet input with
        ``source_id``. For lazy (parquet or Dataset) input, ``columns=`` selects the
        columns to load and ``filters=`` (as for :meth:`filter`) the rows.
    """

    def __init__(
        self,
        data: Table
        | str
        | pathlib.Path
        | dict[str, npt.ArrayLike]
        | pa.Table
        | ds.Dataset,
        distance_colname: str = "parallax",
        distance_error_colname: str = "parallax_error",
        distance_unit: u.Unit | str | None = None,
        radial_velocity_colname: str = "radial_velocity",
        radial_velocity_error_colname: str = "radial_velocity_error",
        radial_velocity_unit: u.Unit | str | None = None,
        **kwargs: Any,
    ) -> None:
        if isinstance(data, (str, pathlib.Path)):
            path = pathlib.Path(data)
            # directories, parquet files, and DR4 table names
            if not (path.is_dir() or path.suffix in (".parquet", "")):
                if any("fits" in x for x in path.suffixes):
                    kwargs.setdefault("unit_parse_strict", "silent")
                data = Table.read(path, **kwargs)
            elif "source_id" in kwargs:  # a small selection: read it now, quickly
                data = read_parquet(path, **kwargs)
            else:
                data = open_dataset(path)

        # Columns to load, for lazy data. Set before anything that uses colnames.
        self._columns: list[str] | None = None
        if isinstance(data, ds.Dataset):
            self._columns = kwargs.pop("columns", None)
            if (filters := kwargs.pop("filters", None)) is not None:
                data = data.filter(_as_expression(filters))
            if kwargs:
                msg = f"Unexpected keyword arguments for lazy data: {sorted(kwargs)}"
                raise TypeError(msg)
        elif isinstance(data, pa.Table):
            data = _finalize(data, data.schema, as_arrow=False)
        elif not isinstance(data, Table):
            # the dict-like object might have Quantity's, so we want to
            # preserve any units
            data = Table(data, **kwargs)

        # Create a copy of the default unit map
        self.units = gaia_unit_map.copy()

        # Store the source table or dataset
        self.data = data

        self.radial_velocity_colname = str(radial_velocity_colname)
        self.radial_velocity_error_colname = str(radial_velocity_error_colname)
        self.distance_colname = str(distance_colname)
        self.distance_error_colname = str(distance_error_colname)
        self._extra_kw: dict[str, str | u.Unit] = {
            "distance_colname": self.distance_colname,
            "distance_error_colname": self.distance_error_colname,
            "distance_unit": distance_unit,
            "radial_velocity_colname": self.radial_velocity_colname,
            "radial_velocity_error_colname": self.radial_velocity_error_colname,
            "radial_velocity_unit": radial_velocity_unit,
        }

        if isinstance(data, ds.Dataset):
            self._set_dataset(data)
        else:
            self._set_table(data)

    def _set_table(self, data: Table) -> None:
        """Hold an in-memory table: units, custom column checks, and caches."""
        # HACK: make sure table isn't masked, until astropy fully supports masked
        # quantities
        if data.masked:
            cols = []
            for c in data.colnames:
                col = data[c]
                col.mask = None
                cols.append(Column(col))
            data = Table(cols, copy=False)

        self.data = data

        # Update the unit map with the table units
        self._invalid_units: dict[str, Any] = {}
        for c in data.colnames:
            if data[c].unit is not None:
                self._add_unit(c, data[c].unit)

        self._check_custom_columns(
            {c: getattr(data[c], "unit", None) for c in data.colnames}
        )
        self._has_rv = self.radial_velocity_colname in self.colnames

        # For caching later
        self._cache: dict[Any, Any] = {}

    def _set_dataset(self, data: ds.Dataset) -> None:
        """Hold a lazy dataset: units from its parquet footer metadata, without reading
        any data."""
        self.data = data
        self._invalid_units = {}
        col_units = {}
        for c, unit_str in _footer_units(data.schema).items():
            if c in self.colnames:
                col_units[c] = u.Unit(unit_str, format="vounit", parse_strict="silent")
                self._add_unit(c, col_units[c])

        self._check_custom_columns(col_units)
        self._has_rv = self.radial_velocity_colname in self.colnames
        self._cache = {}

    def _add_unit(self, name: str, unit: Any) -> None:
        try:
            self.units[name] = u.Unit(str(unit))
        except ValueError:
            self._invalid_units[name] = unit

    def _check_custom_columns(self, col_units: dict[str, Any]) -> None:
        """Check the custom distance and radial velocity columns, given the units of
        the columns as stored (``None`` if a column has none)."""
        for colname, default, unit in zip(
            [
                self.radial_velocity_colname,
                self.radial_velocity_error_colname,
                self.distance_colname,
                self.distance_error_colname,
            ],
            ["radial_velocity", "radial_velocity_error", "parallax", "parallax_error"],
            [self._extra_kw["radial_velocity_unit"]] * 2
            + [self._extra_kw["distance_unit"]] * 2,
            strict=True,
        ):
            if colname == default:
                continue

            if colname not in self.colnames:
                msg = f"Column '{colname}' not found in data table."
                raise ValueError(msg)

            col_unit = col_units.get(colname)
            if col_unit is None or col_unit == u.one:
                if unit is None:
                    msg = (
                        "If you use a custom column for radial velocity or "
                        "distance, and/or their respective errors, that column "
                        "must have an associated astropy unit, or you must specify "
                        f"the corresponding ..._unit keyword argument. {colname} "
                        "does not have a unit."
                    )
                    raise ValueError(msg)
                self.units[colname] = unit

            elif unit is not None and not self.is_lazy:  # lazy: converted on load
                self.data[colname] = u.Quantity(self.data[colname]).to_value(unit)
                self.units[colname] = unit

    @property
    def is_lazy(self) -> bool:
        """``True`` if the data are a lazy :class:`pyarrow.dataset.Dataset` that hasn't
        been loaded yet."""
        return isinstance(self.data, ds.Dataset)

    @property
    def colnames(self) -> list[str]:
        """The column names, without loading lazy data."""
        if self.is_lazy:
            return list(self._columns or self.data.schema.names)
        return list(self.data.colnames)

    def load(self) -> "GaiaData":
        """Load lazy data into memory (in place) and return this object.

        This reads the selected rows and columns in one scan. It happens on its own the
        first time values are needed, so calling it is only needed to control when.
        """
        if self.is_lazy:
            dset = self.data
            pa_tbl = dset.to_table(columns=self._columns)
            self._set_table(_finalize(pa_tbl, dset.schema, as_arrow=False))
            self._columns = None
        return self

    @classmethod
    def from_query(
        cls,
        query_str: str,
        login_info: dict[str, str] | None = None,
        verbose: bool = False,
    ) -> "GaiaData":
        """
        Run the specified query and return a ``GaiaData`` instance with the returned
        data.

        This is meant only to be used for quick queries to the main Gaia science
        archive. For longer queries and more customized usage, use TAP access to
        any of the Gaia mirrors with, e.g., astroquery or pyvo.

        This requires ``astroquery`` to be installed.

        Parameters
        ----------
        query_str
            The string ADQL query to execute.
        login_info
            Username and password for the Gaia science archive as keys "user"
            and "password". If not specified, will use anonymous access, subject
            to the query limits.

        Returns
        -------
        GaiaData
            An instance of this object.

        """
        try:
            from astroquery import log
            from astroquery.gaia import Gaia
        except ImportError as err:
            msg = (
                "Failed to import astroquery. To use the from_query() classmethod, you "
                "must first install astroquery, e.g., with pip: \n\tpip install "
                "astroquery"
            )
            raise ImportError(msg) from err

        if login_info is not None:
            Gaia.login(**login_info)

        level = logging.DEBUG if verbose else logging.WARNING
        log.setLevel(level)

        job = Gaia.launch_job_async(query_str, verbose=verbose)
        tbl = job.get_results()

        return cls(tbl)

    @classmethod
    def from_source_id(
        cls,
        source_id: int,
        source_id_dr: str | None = None,
        data_dr: str | None = None,
        **kwargs: Any,
    ) -> "GaiaData":
        """Retrieve data from a DR for a given Gaia source_id in a DR.

        Useful if you have, e.g., a DR2 source_id and want EDR3 data.

        Parameters
        ----------
        source_id
            The Gaia source_id
        source_id_dr
            The data release slug (e.g., 'dr2' or 'edr3') for the input
            source_id. Defaults to the latest data release.
        data_dr
            The data release slug (e.g., 'dr2' or 'edr3') to retrieve data from.
            Defaults to the latest data release.
        **kwargs
            Passed to ``from_query()``

        Returns
        -------
        GaiaData
            An instance of this object.
        """

        join_tables = {
            "dr1": {"dr2": "gaiadr2.dr1_neighbourhood"},
            "dr2": {
                "edr3": "gaiaedr3.dr2_neighbourhood",
                "dr3": "gaiadr3.dr2_neighbourhood",
            },
            "dr3": {"dr4": "gaiadr4.dr3_neighbourhood"},
        }
        source_id_prefixes = {"edr3": "dr3"}

        if source_id_dr is None:
            source_id_dr = LATEST_RELEASE.lower()

        if data_dr is None:
            data_dr = LATEST_RELEASE.lower()

        if source_id_dr == data_dr:
            query_str = f"""
                SELECT * FROM gaia{data_dr}.gaia_source AS gaia
                WHERE gaia.source_id = {source_id}
            """
            return cls.from_query(query_str, **kwargs)

        dr_a, dr_b = sorted([source_id_dr, data_dr])

        try:
            join_table = join_tables[dr_a][dr_b]
        except KeyError as err:
            msg = f"Failed to find join table for {source_id_dr} to {data_dr}"
            raise KeyError(msg) from err

        def join_col(dr: str) -> str:
            # gaiadr4.dr3_neighbourhood names its DR4 column just "source_id"
            if dr == "dr4":
                return "source_id"
            return f"{source_id_prefixes.get(dr, dr)}_source_id"

        query_str = f"""
            SELECT * FROM gaia{data_dr}.gaia_source AS gaia
            JOIN {join_table} AS old_gaia
                ON gaia.source_id = old_gaia.{join_col(data_dr)}
            WHERE old_gaia.{join_col(source_id_dr)} = {source_id}
        """
        return cls.from_query(query_str, **kwargs)

    ##########################################################################
    # Python internal
    #
    def __getattr__(self, name: Any) -> npt.NDArray | u.Quantity:
        # to prevent recursion errors:
        # nedbatchelder.com/blog/201010/surprising_getattr_recursion.html
        # Private names are never columns: don't load lazy data for probes like
        # _repr_html_ or __array__
        if name in ["data", "units"] or name.startswith("_"):
            raise AttributeError(name)

        if name == "designation" and "DESIGNATION" in self.colnames:
            # TODO: workaround for issue reported to astroquery
            # https://github.com/astropy/astroquery/issues/2911
            return self.load().data["DESIGNATION"]

        if name not in self.colnames:
            msg = f"'{type(self).__name__}' object has no attribute or column '{name}'"
            raise AttributeError(msg)

        self.load()
        try:
            coldata = self.data[name]
            if hasattr(coldata, "mask") and coldata.mask is not None:
                arr = coldata.filled(_fill_values.get(coldata.dtype.kind))
            else:
                arr = coldata
            arr = np.asarray(arr)

            if name in self.units:
                return arr * self.units[name]
        except Exception as err:
            msg = "Failed to get attribute."
            raise AttributeError(msg) from err

        return arr

    def __setattr__(self, name: Any, val: Any) -> None:
        if name in ["data", "units"] or name.startswith("_"):
            # needs to be here to catch the first time we enter this func.
            super().__setattr__(name, val)

        elif name in self.units:
            if not hasattr(val, "unit"):
                msg = (
                    f"To set data for column '{name}', you must provide a Quantity-like"
                    " object (with units)."
                )
                raise ValueError(msg)
            self.load()
            self.data[name] = val
            self.units[name] = val.unit

        elif name in self.colnames:
            self.load()
            self.data[name] = val

        else:
            super().__setattr__(name, val)

    def __dir__(self) -> list[str]:
        return list(super().__dir__()) + self.colnames

    def __getitem__(
        self, slc: int | slice | npt.NDArray | str
    ) -> Union["GaiaData", Any]:
        if isinstance(slc, str):
            return self.__getattr__(slc)
        if isinstance(slc, int):
            slc = slice(slc, slc + 1)
        return self.__class__(self.load().data[slc], **self._extra_kw)

    def __setitem__(self, name: Any, val: Any) -> None:
        self.load()
        if hasattr(val, "unit"):
            self.data[name] = val.value
            self.units[name] = val.unit
        else:
            self.data[name] = val

    def __len__(self) -> int:
        if self.is_lazy:
            return int(self.data.count_rows())
        return len(self.data)

    def __str__(self) -> str:
        names = ["ra", "dec", "parallax", "pmra", "pmdec"]
        if self._has_rv:
            names.append("radial_velocity")
        if self.is_lazy:  # a preview of the first rows
            names = [n for n in names if n in self.colnames]
            head = self.data.head(5, columns=names)
            return str(_finalize(head, self.data.schema, as_arrow=False))
        return str(self.data[names])

    def __repr__(self) -> str:
        if self.is_lazy:
            return f"<GaiaData: lazy, {len(self.colnames)} columns>"
        return f"<GaiaData: {len(self):d} rows>"

    ##########################################################################
    # Computed and convenience quantities
    #
    def get_pm(
        self, frame: str | coord.BaseCoordinateFrame = "icrs"
    ) -> u.Quantity[u.mas / u.yr]:
        """Get the 2D proper motion array in the specified frame

        Parameters
        ----------
        frame
            The coordinate frame to return the proper motion vector in. Has shape `(nrows, 2)`

        Returns
        -------
        :class:`~astropy.units.Quantity`
            A 2D array of proper motion values in the specified frame.
        """
        if frame == "icrs" or isinstance(frame, coord.ICRS):
            _u = self.pmra.unit
            pm = np.vstack((self.pmra.value, self.pmdec.to(_u).value)).T * _u
        else:
            c = self.get_skycoord(distance=False, radial_velocity=False)
            fr = c.to_frame(frame)
            diff = fr.data.differentials["s"]
            _u = diff.d_lon_coslat.unit
            pm = (
                np.vstack((diff.d_lon_coslat.to_value(_u), diff.d_lat.to_value(_u))).T
                * _u
            )
        return pm

    @u.quantity_input  # (equivalencies=u.parallax())
    def get_distance(
        self,
        min_parallax: u.Quantity[angle] | None = None,
        fill_value: float = np.nan,
        allow_negative: bool = False,
    ) -> u.Quantity:
        """Compute distance from parallax (by inverting the parallax) using
        :class:`~astropy.coordinates.Distance`.

        Parameters
        ----------
        min_parallax
            If ``min_parallax`` specified, the parallaxes are clipped to this
            values (and it is also used to replace NaNs).
        fill_value
        allow_negative
            This is passed through to :class:`~astropy.coordinates.Distance`.

        Returns
        -------
        :class:`~astropy.coordinates.Distance`
            A ``Distance`` object with the data.
        """

        if self.distance_colname != "parallax":
            return coord.Distance(
                getattr(self, self.distance_colname), allow_negative=allow_negative
            )

        plx = self.parallax.copy()

        if np.isnan(fill_value) and not hasattr(fill_value, "unit"):
            fill_value = fill_value * u.pc

        dist = coord.Distance(parallax=plx, allow_negative=allow_negative)
        mask = np.isnan(dist)
        if min_parallax is not None:
            mask |= plx < min_parallax

        dist[mask] = fill_value
        return dist

    @property
    def distance(self) -> u.Quantity:
        """Assumes 1/parallax. Has shape `(nrows,)`.

        This attribute will raise an error when there are negative or zero
        parallax values. For more flexible retrieval of distance values and
        auto-filling bad values, use the .get_distance() method."""
        return self.get_distance(allow_negative=True)

    @property
    def distmod(self) -> u.Quantity:
        """Distance modulus"""
        return self.distance.distmod

    def get_radial_velocity(
        self, fill_value: float | None = None
    ) -> u.Quantity[u.km / u.s]:
        """Return radial velocity but with invalid values filled with the
        specified fill value.

        Parameters
        ----------
        fill_value
            If not ``None``, fill any invalid values with the specified value.

        Returns
        -------
        :class:`~astropy.units.Quantity` [velocity]
            The radial velocity values.
        """
        if self.radial_velocity_colname != "radial_velocity":
            rv = getattr(self, self.radial_velocity_colname)
        else:
            rv = self.radial_velocity.copy()

        if fill_value is not None:
            if not hasattr(fill_value, "unit"):
                fill_value = fill_value * rv.unit
            rv[~np.isfinite(rv)] = fill_value

        return rv

    @property
    def vtan(self) -> u.Quantity[u.km / u.s]:
        """Tangential velocity computed using the proper motion and inverse parallax as
        the distance. Has shape `(nrows, 2)`
        """
        d = self.distance
        with u.set_enabled_equivalencies(u.dimensionless_angles()):
            vra = (self.pmra * d).to_value(u.km / u.s)
            vdec = (self.pmdec * d).to_value(u.km / u.s)
        return np.vstack((vra, vdec)).T * u.km / u.s

    def get_cov(
        self,
        RAM_threshold: u.Quantity = 1 * u.gigabyte,
        coords: list[str] | None = None,
        units: dict[str, u.Unit] | None = None,
        warn_missing_corr: bool = False,
    ) -> tuple[npt.NDArray, dict[str, u.Unit]]:
        """The Gaia data tables contain correlation coefficients and standard
        deviations for (ra, dec, parallax, pm_ra, pm_dec), but for most analyses we need
        covariance matrices. This converts the data provided by Gaia into covariance
        matrices.

        If a radial velocity exists, this also contains the radial velocity variance. If
        radial velocity doesn't exist, that diagonal element is set to inf.

        The default units of the covariance matrix are [degree, degree, mas, mas/yr,
        mas/yr, km/s], but this can be modified by passing in a dictionary with new
        units. For example, to change just the default ra, dec units for the covariance
        matrix, you can pass in::

            units=dict(ra=u.radian, dec=u.radian)

        Parameters
        ----------
        RAM_threshold
            Raise an error if the expected covariance array is larger than the specified
            threshold. Set to ``None`` to disable this checking.

        Returns
        -------
        :class:`~numpy.ndarray`
            The covariance matrix with shape `(nrows, 6, 6)`.
        dict
            A dictionary of the units of the covariance matrix rows/columns.
        """

        self.load()
        if RAM_threshold is not None:
            # Raise error if the user is going to blow up their RAM
            estimated_RAM = 6 * 6 * len(self) * 8 * u.bit
            if estimated_RAM > RAM_threshold:
                msg = (
                    "Estimated RAM usage for generating covariance matrices is larger "
                    "than the specified threshold. Use the argument: "
                    "`RAM_threshold=None` to disable this check"
                )
                raise RuntimeError(msg)

        if coords is None:
            coords = [
                "ra",
                "dec",
                self.distance_colname,
                "pmra",
                "pmdec",
                self.radial_velocity_colname,
            ]

        if units is None:
            units = {}

        for name in coords:
            units.setdefault(name, self.units[name])

        # The full returned matrix
        C = np.zeros((len(self), len(coords), len(coords)))

        # pre-load the diagonal
        for i, name in enumerate(coords):
            if name == self.distance_colname:
                err = getattr(self, self.distance_error_colname)
            elif name == self.radial_velocity_colname:
                err = getattr(self, self.radial_velocity_error_colname)
            elif name + "_error" in self.colnames:
                err = getattr(self, name + "_error")
            else:
                err = 0.0 * units[name]
            C[:, i, i] = err.to_value(units[name]) ** 2

        for i, name1 in enumerate(coords):
            for j, name2 in enumerate(coords):
                if j <= i:
                    continue

                if f"{name1}_{name2}_corr" in self.colnames:
                    corr = getattr(self, f"{name1}_{name2}_corr")
                else:
                    corr = 0.0

                    if warn_missing_corr:
                        warnings.warn(
                            f"Missing correlation coefficient for {name1} and {name2}. "
                            "Setting to zero.",
                            RuntimeWarning,
                            stacklevel=1,
                        )

                # We don't need to worry about units here because the diagonal
                # values have already been converted
                C[:, i, j] = corr * np.sqrt(C[:, i, i] * C[:, j, j])
                C[:, j, i] = C[:, i, j]

        return C, units

    def get_ebv(self, dustmaps_cls: Any | None = None) -> npt.NDArray:
        """Compute the E(B-V) reddening at this location

        This requires the `dustmaps <http://dustmaps.readthedocs.io>`_ package
        to run!

        Parameters
        ----------
        dustmaps_cls
            By default, ``SFDQuery``.

        Returns
        -------
        :class:`numpy.ndarray`
             The E(B-V) reddening values.
        """
        if dustmaps_cls is None:
            from dustmaps.sfd import SFDQuery  # pylint: disable=import-error

            dustmaps_cls = SFDQuery

        c = self.get_skycoord(distance=False)
        return np.array(dustmaps_cls().query(c))

    def get_ext(
        self, ebv: npt.ArrayLike | None = None, dustmaps_cls: Any | None = None
    ) -> tuple[u.Quantity[u.mag], u.Quantity[u.mag], u.Quantity[u.mag]]:
        """Compute the E(B-V) reddening at this location

        This requires the `dustmaps <http://dustmaps.readthedocs.io>`_ package
        to run!

        Parameters
        ----------
        dustmaps_cls
            By default, ``SFDQuery``.

        Returns
        -------
        :class:`~numpy.ndarray`
            The A_G values
        :class:`~numpy.ndarray`
            The A_BP values
        :class:`~numpy.ndarray`
            The A_RP values
        """
        if "ebv" not in self._cache:
            if ebv is None:
                self._cache["ebv"] = self.get_ebv(dustmaps_cls=dustmaps_cls)
            else:
                self._cache["ebv"] = ebv

        if "A_G" not in self._cache:
            A_G, A_B, A_R = get_ext_dr2_Babusiaux(
                self.phot_g_mean_mag.value,
                self.phot_bp_mean_mag.value,
                self.phot_rp_mean_mag.value,
                self._cache["ebv"],
            )

            self._cache["A_G"] = A_G * u.mag
            self._cache["A_B"] = A_B * u.mag
            self._cache["A_R"] = A_R * u.mag

        return (self._cache["A_G"], self._cache["A_B"], self._cache["A_R"])

    def get_abs_mag(self, mag_name: str = "phot_g_mean_mag") -> u.Quantity:
        """Return the absolute magnitude."""
        return getattr(self, mag_name) - self.distmod

    def get_G0(self, **kwargs: Any) -> u.Quantity:
        """Return the extinction-corrected G-band magnitude. Any arguments are
        passed to ``get_ext()``.
        """
        A, _, _ = self.get_ext(**kwargs)
        return self.phot_g_mean_mag - A

    def get_BP0(self, **kwargs: Any) -> u.Quantity:
        """Return the extinction-corrected G_BP magnitude. Any arguments are
        passed to ``get_ext()``."""
        _, A, _ = self.get_ext(**kwargs)
        return self.phot_bp_mean_mag - A

    def get_RP0(self, **kwargs: Any) -> u.Quantity:
        """Return the extinction-corrected G_RP magnitude. Any arguments are
        passed to ``get_ext()``."""
        _, _, A = self.get_ext(**kwargs)
        return self.phot_rp_mean_mag - A

    def get_uwe(self) -> u.Quantity:
        """Compute and return the unit-weight error."""
        return np.sqrt(self.astrometric_chi2_al / (self.astrometric_n_good_obs_al - 5))

    def get_ruwe(self) -> None:
        msg = (
            "Use the Gaia DR3 RUWE value instead. This can be accessed with the `.ruwe`"
            " attribute if it is present in the data table."
        )
        raise NotImplementedError(msg)

    ##########################################################################
    # Astropy connections
    #
    @property
    def skycoord(self) -> coord.SkyCoord:
        """
        Return an :class:`~astropy.coordinates.SkyCoord` object to represent all
        coordinates. Note: this requires Astropy v3.0 or higher!

        Use the ``get_skycoord()`` method for more flexible access.
        """
        return self.get_skycoord()

    def get_skycoord(
        self,
        distance: u.Quantity[length] | None = None,
        radial_velocity: u.Quantity[vel] | None = None,
        ref_epoch: float | Time = REF_EPOCH[LATEST_RELEASE],
    ) -> coord.SkyCoord:
        """
        Return an :class:`~astropy.coordinates.SkyCoord` object to represent
        all coordinates. Note: this requires Astropy v3.0 or higher!

        `ref_epoch` is used to set the `obstime` attribute on the coordinate
        objects.  This is often included in the data release tables, but
        `ref_epoch` here is used if it's not.

        Parameters
        ----------
        distance
            If ``None``, this inverts the parallax to get the distance from the
            Gaia data. If ``False``, distance information is ignored. If an
            astropy ``Quantity`` or ``Distance`` object, it sets the distance
            values of the output ``SkyCoord`` to whatever is passed in.
        radial_velocity
            If ``None``, this uses radial velocity data from the input Gaia
            table. If an astropy ``Quantity`` object, it sets the radial
            velocity values of the output ``SkyCoord`` to whatever is passed in.
        ref_epoch
            The reference epoch of the data, as a Julian year in TCB or a
            :class:`~astropy.time.Time`. This is only used if the table has no
            ``ref_epoch`` column. It defaults to the reference epoch of the most
            recent data release (see ``pyia.REF_EPOCH``), so, **beware**!

        Returns
        -------
        :class:`~astropy.coordinates.SkyCoord`
            The coordinate object constructed from the input Gaia data.
        """
        _coord_opts = (distance, radial_velocity)
        if "coord" in self._cache:
            try:
                _check = self._cache["coord_opts"] == _coord_opts
            except ValueError:  # array passed for distance or radial_velocity
                _check = False

            if _check:
                return self._cache["coord"]

        kw = {}
        if self._has_rv:
            kw["radial_velocity"] = self.get_radial_velocity()

        kw["obstime"] = self._ref_epoch_time(ref_epoch)

        if radial_velocity is not False and radial_velocity is not None:
            if isinstance(radial_velocity, str):
                kw["radial_velocity"] = self[radial_velocity]
            else:
                kw["radial_velocity"] = radial_velocity
        elif radial_velocity is False and "radial_velocity" in kw:
            kw.pop("radial_velocity")

        if distance is None:
            kw["distance"] = self.get_distance(allow_negative=True)
        elif distance is not False and distance is not None:
            if isinstance(distance, str):
                kw["distance"] = self[distance]
            else:
                kw["distance"] = distance

        self._cache["coord"] = coord.SkyCoord(
            ra=self.ra, dec=self.dec, pm_ra_cosdec=self.pmra, pm_dec=self.pmdec, **kw
        )
        self._cache["coord_opts"] = _coord_opts

        return self._cache["coord"]

    def _ref_epoch_time(self, ref_epoch: float | Time) -> Time:
        """The table's ref_epoch column, or else ref_epoch, as a TCB Time (Gaia's
        reference epochs are Julian years in TCB)."""
        if "ref_epoch" in self.colnames:
            return Time(self.ref_epoch.value, format="jyear", scale="tcb")
        return Time(ref_epoch, format="jyear", scale="tcb")

    def get_obs_time(self, time_colname: str | None = None) -> Time:
        """Get the observation times of epoch data (e.g., rows of a DR4 epoch table) as
        a :class:`~astropy.time.Time` in TCB (see :func:`pyia.gaia_time`).

        Parameters
        ----------
        time_colname
            The time column, in time since J2010.0 (TCB) as in the DR4 epoch tables
            (e.g., ``g_obs_time`` or ``obs_time_rv`` in days, or ``obs_time_tcb`` in
            nanoseconds). The column's unit is used if it has one. Defaults to the first
            of ``g_obs_time``, ``bp_obs_time``, ``rp_obs_time``, ``obs_time_rv``, and
            ``obs_time_tcb`` in the table.

        Returns
        -------
        :class:`~astropy.time.Time`
            With the shape of the time column (e.g., ``(n_transits, 10)`` for
            ``obs_time_tcb``).
        """
        if time_colname is None:
            colnames = _EPOCH_TIME_COLNAMES[LATEST_RELEASE]
            time_colname = next((c for c in colnames if c in self.colnames), None)
            if time_colname is None:
                msg = (
                    "No time column found: pass time_colname (one of "
                    f"{', '.join(colnames)} is used by default)"
                )
                raise ValueError(msg)

        t = getattr(self, time_colname)
        if getattr(t, "unit", None) in (None, u.one):
            # DR4 conventions for columns without a time unit
            t = np.asarray(t, dtype=float) * (
                u.ns if time_colname == "obs_time_tcb" else u.day
            )
        return gaia_time(t)

    def get_time_since_ref_epoch(
        self,
        time_colname: str | None = None,
        ref_epoch: float | Time = REF_EPOCH[LATEST_RELEASE],
    ) -> TimeDelta:
        """Get the time of each observation relative to the reference epoch of the
        astrometry, for epoch data (e.g., rows of a DR4 epoch table).

        Parameters
        ----------
        time_colname
            The time column, as for :meth:`get_obs_time`.
        ref_epoch
            The reference epoch, as for :meth:`get_skycoord`: only used if the table
            has no ``ref_epoch`` column. Defaults to the reference epoch of the most
            recent data release (see ``pyia.REF_EPOCH``).

        Returns
        -------
        :class:`~astropy.time.TimeDelta`
            The time of each observation minus the reference epoch, with the shape of
            the time column (e.g., ``(n_transits, 10)`` for ``obs_time_tcb``).
        """
        return self.get_obs_time(time_colname) - self._ref_epoch_time(ref_epoch)

    def get_error_samples(
        self,
        size: int = 1,
        rng: int | np.random.Generator | None = None,
        **get_cov_kwargs: Any,
    ) -> "GaiaData":
        """Generate a sampling from the Gaia error distribution for each source.

        This function constructs the astrometric covariance matrix for each source and
        generates a specified number of random samples from the error distribution for
        each source. This does not handle spatially-dependent correlations. Samplings
        generated with this method can be used to, e.g., propagate the Gaia errors
        through coordinate transformations or analyses.

        Parameters
        ----------
        size
            The number of random samples per source to generate.
        rng
            The random number generator or an integer seed.

        Returns
        -------
        `GaiaData`
            The same data table, but now each Gaia coordinate entry contains
            samples from the error distribution.

        """
        # TODO: add option to only sample in some columns - need to add names as option
        # here and in get_cov()
        if rng is None:
            rng = np.random.default_rng()
        rng_: np.random.Generator = np.random.default_rng(rng)

        C, C_units = self.get_cov(**get_cov_kwargs)
        K = C.shape[1]

        # Turn missing values into 0 - but if diagonal is missing, keep note:
        nan_diag = np.where(np.isnan(C[:, np.arange(K), np.arange(K)]))
        C[np.isnan(C)] = 0.0

        arrs = []
        for k, unit in C_units.items():
            arrs.append(getattr(self, k).to_value(unit))
        y = np.stack(arrs).T

        y_samples = np.array(
            [rng_.multivariate_normal(y[i], C[i], size=size) for i in range(len(y))]
        )
        y_samples[nan_diag[0], :, nan_diag[1]] = np.nan

        d = self.data.copy()
        for i, (k, unit) in enumerate(C_units.items()):
            d[k] = y_samples[..., i] * unit

        return self.__class__(d, **self._extra_kw)

    def filter(self, *expressions: Any, **ranges: Any) -> "GaiaData":
        """
        Filter the data based on columns and data ranges, or pyarrow expressions.

        For lazy data, this only records the filter (with
        :meth:`pyarrow.dataset.Dataset.filter`) and returns a new lazy object: nothing
        is read. In-memory data are filtered right away. All the conditions are
        combined with "and".

        Parameters
        ----------
        *expressions
            Row filters, each either a :class:`pyarrow.dataset.Expression`, e.g.,
            ``pyarrow.compute.field("ruwe") < 1.4``, or a list of tuples in the DNF
            format accepted by :func:`pyarrow.parquet.read_table`, e.g.,
            ``[("ruwe", "<", 1.4)]``. Values are in the units the columns are stored in.
        **ranges
            Keys should be column names, values should be tuples representing
            ranges to select the column values withing. For example, to select
            parallaxes between 0.5 and 5, pass ``parallax=(0.5, 5)*u.mas``.
            Pass `None` to skip a filter, for example ``parallax=(None,
            5*u.mas)`` would select all parallax values < 5 mas.

        Returns
        -------
        `GaiaData`
            The same data table, but filtered.
        """
        exprs = [_as_expression(e) for e in expressions]
        for k, (x1, x2) in ranges.items():
            if x1 is None and x2 is None:
                msg = f"Both range values are None for key {k}!"
                raise ValueError(msg)

            def value(x: Any, k: str = k) -> Any:
                # Quantity bounds in the column's units; a missing unit raises
                if k in self.units or hasattr(x, "unit"):
                    return u.Quantity(x).to_value(self.units.get(k, u.one))
                return x

            if x1 is not None:
                exprs.append(pc.field(k) >= value(x1))
            if x2 is not None:
                exprs.append(pc.field(k) < value(x2))

        expr = functools.reduce(operator.and_, exprs) if exprs else None

        if self.is_lazy:
            data = self.data if expr is None else self.data.filter(expr)
            return self.__class__(data, columns=self._columns, **self._extra_kw)

        if expr is None:
            return self[:]

        # In memory: evaluate the expression with pyarrow on the plain columns, keeping
        # masked entries null (as in lazy data). pyarrow needs native byte order (FITS
        # data are big-endian).
        cols = {
            c: pa.array(
                np.asarray(col, dtype=col.dtype.newbyteorder("=")),
                mask=np.ma.getmaskarray(col),
            )
            for c in self.colnames
            if isinstance(col := self.data[c], Column)
            and col.ndim == 1
            and col.dtype.kind != "O"
        }
        cols["__row"] = np.arange(len(self))
        rows = pa.table(cols).filter(expr)["__row"].to_numpy()
        return self[rows]

    ##########################################################################
    # Epoch data and spectra
    #
    def _read_matched(self, data: Table | str | pathlib.Path, **kwargs: Any) -> Table:
        """Rows of a source_id-keyed table that match the sources in this object."""
        source_id = np.asarray(self.source_id)
        if not isinstance(data, Table):
            data = read_parquet(data, source_id=source_id, **kwargs)
        return data[np.isin(data["source_id"], source_id)]

    def get_timeseries(
        self,
        data: Table | str | pathlib.Path,
        time_colname: str = "g_obs_time",
        **kwargs: Any,
    ) -> dict[int, TimeSeries]:
        """Get per-source time series from an epoch table, e.g., DR4 epoch photometry
        or epoch radial velocities.

        Parameters
        ----------
        data
            A loaded table, or the path to a parquet file or (DR4) table directory.
            Only rows for the sources in this object are used.
        time_colname
            The time column, in Gaia's convention of BJD in TCB - 2455197.5 days. For
            epoch radial velocities, use ``"obs_time_rv"``.
        **kwargs
            Passed to :func:`pyia.io.read_parquet` when ``data`` is a path.

        Returns
        -------
        dict
            Keys are source IDs and values are :class:`~astropy.timeseries.TimeSeries`
            objects sorted by time.
        """
        tbl = self._read_matched(data, **kwargs)
        tbl = tbl[np.isfinite(np.asarray(tbl[time_colname], dtype=float))]

        out = {}
        for group in tbl.group_by("source_id").groups:
            ts = TimeSeries(time=gaia_time(group[time_colname]), data=group)
            ts.sort("time")
            out[int(group["source_id"][0])] = ts
        return out

    def get_rvs_spectra(self, data: Table | str | pathlib.Path, **kwargs: Any) -> Any:
        """Get RVS spectra (mean or epoch) for the sources in this object.

        Parameters
        ----------
        data
            A loaded table, or the path to a parquet file or (DR4) table directory,
            with ``flux`` and ``flux_error`` array columns sampled on
            ``RVS_WAVELENGTH`` (e.g., DR4 ``rvs_mean_spectrum``).
        **kwargs
            Passed to :func:`pyia.io.read_parquet` when ``data`` is a path.

        Returns
        -------
        :class:`specutils.Spectrum`
            One spectrum per row of the input table. The other (non-flux) columns
            of each row are in ``meta["table"]``.
        """
        from specutils import Spectrum  # imported here to keep `import pyia` fast

        tbl = self._read_matched(data, **kwargs)
        flux = np.asarray(tbl["flux"], dtype=float)
        flux_err = np.asarray(tbl["flux_error"], dtype=float)
        tbl.remove_columns(["flux", "flux_error"])
        return Spectrum(
            flux=flux * u.one,
            spectral_axis=RVS_WAVELENGTH,
            uncertainty=StdDevUncertainty(flux_err),
            meta={"table": tbl},
        )

    def average_transits(
        self,
        ccd_mask: str | npt.ArrayLike = "used_by_agis_al",
        clip_sigma: float | None = None,
        drop_sm: bool = False,
        max_abs_al: float = 1e6,
        min_ccd: int = 1,
        add_transit_info: bool = False,
        parallax_bias: Any = None,
        release: str = LATEST_RELEASE,
    ) -> "GaiaData":
        """Average per-CCD epoch astrometry (e.g., rows of DR4 ``epoch_astrometry``) to
        one along-scan measurement per transit.

        For each transit (row), the selected CCDs are combined:
        ``centroid_pos_al`` becomes their inverse-variance weighted mean (weights
        ``1 / centroid_pos_error_al**2``, without excess noise), and
        ``centroid_pos_error_al`` the error of that mean (not inflated).
        ``obs_time_tcb`` becomes the mean CCD time (in ns, at *Gaia*: add
        ``obs_time_bary_corr`` for barycentric time), and ``scan_pos_angle`` the
        circular mean angle. Other columns, including other per-CCD columns, are kept
        as they are. The number of CCDs per transit (10 in DR4: SM, AF1--AF9) is taken
        from the shape of the per-CCD columns.

        Parameters
        ----------
        ccd_mask
            The CCDs to use: the name of a boolean ``(n_transits, n_ccd)`` column, or
            such an array aligned with the rows. CCDs with non-finite values are never
            used. To use a per-transit selection (e.g., from the NSS preprocessing),
            build the array by matching on ``transit_id``. To drop whole transits,
            filter the rows first or set their mask rows to all ``False``.
        clip_sigma
            If given, CCDs further than ``clip_sigma`` times the normalized median
            absolute deviation (1.4826 MAD) from the median of their transit are
            clipped (in one pass, and only in transits with at least 3 CCDs).
        drop_sm
            Never use the Sky Mapper CCD (index 0).
        max_abs_al
            Don't use CCDs with ``|centroid_pos_al|`` at or above this, in the units of
            ``centroid_pos_al`` (mas in DR4). The default only removes gross outliers
            (DR4 has some above 1e9 mas).
        min_ccd
            Drop transits with fewer than this many usable CCDs, counted after all the
            other cuts and the clipping. The default keeps every transit with at least
            one CCD; the DR4 NSS preprocessing uses 5.
        add_transit_info
            Add the columns ``fov`` (field of view: 1 preceding, 2 following) and
            ``ccd_row`` (1--7), decoded from ``transit_id`` with
            :func:`pyia.ids.decode_transit_id`, and ``n_ccd``, the number of CCDs
            averaged.
        parallax_bias
            If given, correct each CCD centroid for a parallax bias (zero point)
            before averaging: ``centroid_pos_al - parallax_factor_al * bias``. The
            bias is the amount to *subtract* from ``parallax`` (the DR4 convention
            for ``tentative_parallax_bias``), in the units of ``centroid_pos_al``
            (mas). It can be:

            * `True`: the release's bias column (see
              ``pyia.epoch.PARALLAX_BIAS_COLUMN``; ``tentative_parallax_bias`` for
              DR4), which must be in this table;
            * the name of a column of this table;
            * a scalar or an array with one value per row (a
              :class:`~astropy.units.Quantity` is converted to the unit of
              ``centroid_pos_al``);
            * a table (astropy, pyarrow, or `GaiaData`) with ``source_id`` and the
              release's bias column, e.g., rows of DR4 ``gaia_source`` or
              ``all_source_astrometry``, matched to the rows on ``source_id``.

            In DR4, ``tentative_parallax_bias`` is in ``gaia_source`` and
            ``all_source_astrometry``, not in ``epoch_astrometry``. Rows with a NaN
            bias get no usable CCDs and are dropped. See the notes.
        release
            The data release, for the name of the bias column.

        Returns
        -------
        `GaiaData`
            One row per transit with at least ``max(min_ccd, 1)`` usable CCDs, with a
            new ``ccd_mask`` column holding the ``(n_transits, n_ccd)`` boolean mask of
            the CCDs that were averaged (and the ``add_transit_info`` columns). With
            ``parallax_bias``, ``centroid_pos_al`` is the corrected mean.

        Notes
        -----
        The DR4 parallaxes have a bias (``tentative_parallax_bias``) that depends on
        magnitude, colour, and position. For a single-star model, where the
        along-scan position is linear in the parallax, subtracting the bias from the
        fitted parallax is equivalent to correcting each epoch. Whenever the parallax
        enters a model nonlinearly (e.g., the orbit of an astrometric binary, or a
        prior on the distance), apply the bias per epoch, before fitting, with
        ``parallax_bias`` (as recommended for DR4 in DPACP-226).
        """
        tbl = self.load().data
        pos = np.asarray(tbl["centroid_pos_al"], dtype=float)
        err = np.asarray(tbl["centroid_pos_error_al"], dtype=float)
        t = np.asarray(tbl["obs_time_tcb"], dtype=float)
        psi = np.deg2rad(np.asarray(tbl["scan_pos_angle"], dtype=float))

        if parallax_bias is not None and parallax_bias is not False:
            bias = _parallax_bias(tbl, parallax_bias, release)
            pf = np.asarray(tbl["parallax_factor_al"], dtype=float)
            if pf.ndim == 1:  # one value per transit, as in DR4
                pf = pf[:, None]
            pos = pos - pf * bias[:, None]

        # A copy, so a mask column of the input is not changed. Nulls become False.
        m = np.array(
            tbl[ccd_mask] if isinstance(ccd_mask, str) else ccd_mask, dtype=bool
        )
        with np.errstate(invalid="ignore"):
            m &= np.isfinite(pos) & (np.abs(pos) < max_abs_al)
            m &= np.isfinite(err) & (err > 0) & np.isfinite(t) & np.isfinite(psi)
        if drop_sm:
            m[:, 0] = False

        if clip_sigma is not None:
            # Only transits with >= 3 CCDs: also keeps all-NaN rows out of nanmedian
            rows = m.sum(axis=1) >= 3
            x = np.where(m[rows], pos[rows], np.nan)
            med = np.nanmedian(x, axis=1, keepdims=True)
            mad = 1.4826 * np.nanmedian(np.abs(x - med), axis=1, keepdims=True)
            m[rows] &= np.abs(pos[rows] - med) <= clip_sigma * mad

        keep = m.sum(axis=1) >= max(min_ccd, 1)
        out = tbl[keep]
        m, pos, err, t, psi = (a[keep] for a in (m, pos, err, t, psi))

        w = np.where(m, err, np.inf) ** -2  # zero for unused CCDs
        pos = np.where(m, pos, 0.0)  # keep NaN/inf of unused CCDs out of w * pos
        wsum = w.sum(axis=1)

        def total(x: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
            return np.where(m, x, 0.0).sum(axis=1)

        new = {
            "centroid_pos_al": total(w * pos) / wsum,
            "centroid_pos_error_al": wsum**-0.5,
            "obs_time_tcb": total(t) / m.sum(axis=1),
            "scan_pos_angle": np.rad2deg(
                np.arctan2(total(np.sin(psi)), total(np.cos(psi)))
            ),
        }
        for c, val in new.items():
            out[c] = Column(val, unit=out[c].unit)
        out["ccd_mask"] = m

        if add_transit_info:
            fields = decode_transit_id(np.asarray(out["transit_id"]))
            out["fov"] = np.asarray(fields["fov"]).astype(np.int8)
            out["ccd_row"] = np.asarray(fields["ccd_row"]).astype(np.int8)
            out["n_ccd"] = m.sum(axis=1)

        return self.__class__(out, **self._extra_kw)


def _parallax_bias(tbl: Table, bias: Any, release: str) -> npt.NDArray[np.float64]:
    """The parallax bias for each row of an epoch table, in the units of its
    ``centroid_pos_al`` column (see ``GaiaData.average_transits``)."""
    unit = tbl["centroid_pos_al"].unit
    release = _check_release(release)
    needs_column = bias is True or isinstance(bias, Table | pa.Table | GaiaData)
    if needs_column and release not in PARALLAX_BIAS_COLUMN:
        msg = (
            f"No parallax bias column is known for {release}: pass the bias as an "
            "array or a column name"
        )
        raise ValueError(msg)
    colname = PARALLAX_BIAS_COLUMN.get(release, "tentative_parallax_bias")
    if bias is True:
        bias = colname

    val: Any
    if isinstance(bias, str):
        if bias not in tbl.colnames:
            msg = (
                f"No column {bias!r} for the parallax bias. In DR4, "
                f"{colname!r} is in gaia_source and all_source_astrometry, not in the "
                "epoch tables: pass those rows, or an array, as parallax_bias"
            )
            raise ValueError(msg)
        val = tbl[bias]
    elif isinstance(bias, Table | pa.Table | GaiaData):
        other = bias.load().data if isinstance(bias, GaiaData) else bias
        if isinstance(other, pa.Table):
            other = _finalize(other, other.schema, as_arrow=False)
        ids = np.asarray(other["source_id"]).astype(np.int64)
        sid = np.asarray(tbl["source_id"]).astype(np.int64)
        order = np.argsort(ids)
        i = np.searchsorted(ids, sid, sorter=order)
        idx = order[np.clip(i, 0, max(len(ids) - 1, 0))] if len(ids) else i
        if len(ids) == 0 or not np.array_equal(ids[idx], sid):
            msg = "Some source_id values of the epoch table are not in parallax_bias"
            raise ValueError(msg)
        val = other[colname][idx]
    else:
        val = bias

    if getattr(val, "unit", None) is not None:
        q = u.Quantity(val)
        val = q.to_value(unit) if unit is not None else q.value
    val = np.ma.filled(np.ma.asarray(val, dtype=float), np.nan)
    return np.broadcast_to(val, (len(tbl),)).astype(float)
