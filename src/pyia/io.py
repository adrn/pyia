"""Reading Gaia (DR4-style) parquet tables, including Hive-partitioned directories.

Most tables in the Gaia DR4 bulk download are stored as::

    <root>/<Group>/<Table>/data/region=<cell>/sector_<NNN>/<Table>_<cell>_<NNN>_<NNN>.parquet

All source-level tables share the same 1788 ``region=`` cells: adaptive nested-HEALPix
tiles of level 2 to 6, named by a hex base pixel (0-B) followed by one base-4 digit per
level (``000``, ``0010``, ...). The region of a source is one ``searchsorted`` of its
level-8 HEALPix index (``source_id >> 43``) against the regions' first pixels
(:func:`region_of`), so a list of sources maps straight to the ``region=<r>/``
directories to open. Within a region, files are sorted by ``source_id``.

Set the root of the bulk download with the ``PYIA_<RELEASE>_ROOT`` environment variable
(e.g., ``PYIA_DR4_ROOT``) or :func:`set_root` to refer to tables by their archive names,
e.g., ``read_table("epoch_astrometry", source_id=...)``.

Functions that look up a root directory or the region metadata take a ``release``
keyword argument, which defaults to the latest data release (DR4). Only DR4 has region
metadata so far.
"""

# Standard library
import contextlib
import functools
import os
import pathlib
import re
from concurrent.futures import ThreadPoolExecutor
from typing import Any

# Third-party
import astropy.units as u
import numpy as np
import numpy.typing as npt
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq
from astropy.table import MaskedColumn, Table
from astropy.utils.data import get_pkg_data_filename

from pyia._releases import LATEST_RELEASE, _check_release

__all__ = [
    "get_dr4_root",
    "get_root",
    "list_tables",
    "open_dataset",
    "read_parquet",
    "read_region",
    "read_table",
    "region_names",
    "region_of",
    "regions",
    "set_dr4_root",
    "set_root",
    "table_dir",
    "table_files",
]

# Force region names to stay strings: inference would turn "021" into 21
_REGION_PARTITIONING = ds.partitioning(
    pa.schema([("region", pa.string())]), flavor="hive"
)

# Fill values for null entries, keyed by numpy dtype kind
_NULL_FILL = {"i": -1, "u": 0, "f": np.nan, "b": False}

# Top-level directories of the bulk download that don't hold DR4 tables
_SKIP_DIRS = {"subsets", "value_added_catalogs", "metadata"}

# Root directories set with set_root(), keyed by release
_roots: dict[str, pathlib.Path] = {}

# Bundled region metadata, keyed by release
_REGION_FILES = {"DR4": "data/regions_DR4.csv"}

PathLike = str | pathlib.Path


# ---- root of the bulk download ------------------------------------------------------


def _root_env(release: str) -> str:
    """The name of the environment variable with the root directory of a release."""
    return f"PYIA_{_check_release(release)}_ROOT"


def set_root(path: PathLike | None, release: str = LATEST_RELEASE) -> None:
    """Set the root directory of a local copy of a *Gaia* bulk download.

    This takes precedence over the ``PYIA_<RELEASE>_ROOT`` environment variable (e.g.,
    ``PYIA_DR4_ROOT``).

    Parameters
    ----------
    path
        The root directory of the bulk download. Pass ``None`` to go back to using the
        environment variable.
    release
        The data release, e.g., ``"DR4"`` (the default).
    """
    release = _check_release(release)
    if path is None:
        _roots.pop(release, None)
    else:
        _roots[release] = pathlib.Path(path).expanduser()


def get_root(
    root: PathLike | None = None, release: str = LATEST_RELEASE
) -> pathlib.Path:
    """The root directory of a *Gaia* bulk download.

    In order of precedence: ``root``, the value set with :func:`set_root`, or the
    ``PYIA_<RELEASE>_ROOT`` environment variable (e.g., ``PYIA_DR4_ROOT``).

    Parameters
    ----------
    root
        If given, this is returned as a path.
    release
        The data release, e.g., ``"DR4"`` (the default).

    Raises
    ------
    RuntimeError
        If no root directory is set for this release.
    """
    release = _check_release(release)
    if root is not None:
        return pathlib.Path(root).expanduser()
    if release in _roots:
        return _roots[release]
    env_var = _root_env(release)
    if env := os.environ.get(env_var):
        return pathlib.Path(env).expanduser()
    msg = (
        f"The Gaia {release} root directory is not set: set the {env_var} environment "
        f"variable, call pyia.io.set_root(path, release={release!r}), or pass a table "
        "directory path."
    )
    raise RuntimeError(msg)


def set_dr4_root(path: PathLike | None) -> None:
    """Set the root directory of a local copy of the Gaia DR4 bulk download.

    An alias of ``set_root(path, release="DR4")``: see :func:`set_root`.
    """
    set_root(path, release="DR4")


def get_dr4_root(root: PathLike | None = None) -> pathlib.Path:
    """The root directory of the Gaia DR4 bulk download.

    An alias of ``get_root(root, release="DR4")``: see :func:`get_root`.
    """
    return get_root(root, release="DR4")


# ---- regions ------------------------------------------------------------------------


@functools.cache
def _load_region_table(
    release: str,
) -> tuple[npt.NDArray[np.str_], npt.NDArray[np.int64]]:
    if release not in _REGION_FILES:
        msg = (
            f"No region metadata for Gaia {release}: regions are only available for "
            f"{', '.join(_REGION_FILES)}"
        )
        raise ValueError(msg)
    names, first, _ = np.loadtxt(
        get_pkg_data_filename(_REGION_FILES[release], package="pyia"),
        delimiter=",",
        dtype=str,
        unpack=True,
    )
    first = first.astype(np.int64)
    order = np.argsort(first)
    return names[order], first[order]


def _region_table(
    release: str = LATEST_RELEASE,
) -> tuple[npt.NDArray[np.str_], npt.NDArray[np.int64]]:
    """Region names and their first level-8 HEALPix pixel, sorted by first pixel.

    For DR4, from the file ``metadata/healpix_distribution_dr4_hexEncoded_3500000obj.csv``
    (``name,first,last``, no header), which is bundled with pyia as
    ``data/regions_DR4.csv``. Only DR4 has region metadata so far: other releases raise
    a ValueError. The tables are cached.
    """
    return _load_region_table(_check_release(release))


def regions(*, release: str = LATEST_RELEASE) -> tuple[str, ...]:
    """The region names of a data release, in ``source_id`` order (1788 for DR4).

    Parameters
    ----------
    release
        The data release, e.g., ``"DR4"`` (the default).
    """
    return tuple(_region_table(release)[0].tolist())


def region_of(source_id: npt.ArrayLike, *, release: str = LATEST_RELEASE) -> Any:
    """The region name(s) containing the given source ID(s).

    This is one ``searchsorted`` of the level-8 HEALPix index (``source_id >> 43``)
    against the first pixel of each region. Invalid IDs are not rejected; they land in
    some region. Returns a string for scalar input and an array of strings otherwise.

    Parameters
    ----------
    source_id
        One or more source IDs.
    release
        The data release whose regions to use, e.g., ``"DR4"`` (the default).
    """
    names, first = _region_table(release)
    hpx8 = np.atleast_1d(np.asarray(source_id, dtype=np.int64)) >> 43
    out = names[np.searchsorted(first, hpx8, side="right") - 1]
    return str(out[0]) if np.ndim(source_id) == 0 else out


def region_names(
    source_id: npt.ArrayLike, *, release: str = LATEST_RELEASE
) -> list[str]:
    """The sorted, unique region names that contain the input source IDs.

    Parameters
    ----------
    source_id
        One or more source IDs.
    release
        The data release whose regions to use, e.g., ``"DR4"`` (the default).
    """
    sid = np.unique(np.asarray(source_id, dtype=np.int64))
    if not sid.size:
        return []
    return sorted(np.unique(region_of(sid, release=release)).tolist())


# ---- locating tables and files ------------------------------------------------------


def _ls(path: PathLike) -> list[os.DirEntry[str]]:
    """Entries of one directory (not recursive), sorted by name."""
    with os.scandir(path) as it:
        return sorted(it, key=lambda e: e.name)


def _camel_to_snake(name: str) -> str:
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


@functools.cache
def _list_tables(root: pathlib.Path) -> dict[str, pathlib.Path]:
    out = {}
    for group in _ls(root):
        if (
            not group.is_dir()
            or group.name.startswith((".", "_"))
            or group.name in _SKIP_DIRS
        ):
            continue
        gpath = pathlib.Path(group.path)
        if (gpath / "_MD5SUM.txt").exists() or (gpath / "data").is_dir():
            out[_camel_to_snake(group.name)] = gpath  # e.g., GaiaSource/
            continue
        for tbl in _ls(gpath):
            if tbl.is_dir() and not tbl.name.startswith((".", "_")):
                out.setdefault(_camel_to_snake(tbl.name), pathlib.Path(tbl.path))
    return out


def list_tables(
    root: PathLike | None = None, *, release: str = LATEST_RELEASE
) -> dict[str, pathlib.Path]:
    """``{archive_table_name: directory}`` for the tables in a bulk download.

    Names are snake_case archive names, e.g., ``gaia_source``, ``epoch_astrometry``,
    ``nss_two_body_orbit_supp``. Only the top two directory levels are listed.

    Parameters
    ----------
    root
        The root directory, overriding :func:`set_root` and the
        ``PYIA_<RELEASE>_ROOT`` environment variable.
    release
        The data release, e.g., ``"DR4"`` (the default).
    """
    return dict(_list_tables(get_root(root, release=release)))


def table_dir(
    table: PathLike, root: PathLike | None = None, *, release: str = LATEST_RELEASE
) -> pathlib.Path:
    """The directory (or file) of a table.

    Parameters
    ----------
    table
        An existing path (a table directory or parquet file), an archive table name
        (``"epoch_astrometry"``), or a path relative to the root of the release
        (``"Astrometry/EpochAstrometry"``).
    root
        The root directory, overriding :func:`set_root` and the
        ``PYIA_<RELEASE>_ROOT`` environment variable.
    release
        The data release, e.g., ``"DR4"`` (the default).
    """
    p = pathlib.Path(table).expanduser()
    if p.exists():
        return p
    release = _check_release(release)
    try:
        rel_root = get_root(root, release=release)
    except RuntimeError as err:
        msg = f"{table} does not exist. To read {release} tables by name, {err}"
        raise FileNotFoundError(msg) from None
    if (rel_root / p).exists():
        return rel_root / p
    tables = _list_tables(rel_root)
    if str(table) in tables:
        return tables[str(table)]
    msg = f"Unknown {release} table {table!r}: see pyia.io.list_tables()"
    raise FileNotFoundError(msg)


def _data_dir(tdir: pathlib.Path) -> pathlib.Path:
    return tdir / "data" if (tdir / "data").is_dir() else tdir


@functools.cache
def _is_partitioned(tdir: pathlib.Path) -> bool:
    return any(e.name.startswith("region=") for e in _ls(_data_dir(tdir)))


@functools.lru_cache(maxsize=4096)
def _region_files(tdir: pathlib.Path, region: str) -> tuple[pathlib.Path, ...]:
    """Sorted parquet files of one region (lists ``region=<r>/`` and its sectors)."""
    rdir = _data_dir(tdir) / f"region={region}"
    if not rdir.is_dir():
        return ()
    return tuple(
        sorted(
            pathlib.Path(f.path)
            for sub in _ls(rdir)
            for f in (_ls(sub.path) if sub.is_dir() else [sub])
            if f.name.endswith(".parquet")
        )
    )


def _md5_files(tdir: pathlib.Path) -> list[pathlib.Path] | None:
    md5 = tdir / "_MD5SUM.txt"
    if not md5.exists():
        return None
    files = []
    with md5.open() as fh:
        for line in fh:
            parts = line.split(maxsplit=1)
            if len(parts) == 2 and parts[1].strip().endswith(".parquet"):
                files.append(tdir / parts[1].strip().removeprefix("./"))
    return files


def table_files(
    table: PathLike,
    regions: list[str] | None = None,
    root: PathLike | None = None,
    *,
    release: str = LATEST_RELEASE,
) -> list[pathlib.Path]:
    """Sorted parquet files of a table, optionally only those in the given regions.

    With ``regions``, only those regions' directories are listed. Otherwise, the files
    are read from the table's ``_MD5SUM.txt`` if it has one, or else every region of
    ``release`` is listed. The directory tree is never crawled recursively.

    Parameters
    ----------
    table
        A table name or path, see :func:`table_dir`.
    regions
        Only list the files in these regions.
    root
        The root directory, overriding :func:`set_root` and the
        ``PYIA_<RELEASE>_ROOT`` environment variable.
    release
        The data release, e.g., ``"DR4"`` (the default).
    """
    tdir = table_dir(table, root, release=release)
    if tdir.is_file():
        return [tdir]
    if regions is not None:
        return sorted(f for r in regions for f in _region_files(tdir, r))
    files = _md5_files(tdir)
    if files is not None:
        return sorted(files)
    if not _is_partitioned(tdir):
        return sorted(
            pathlib.Path(e.path)
            for e in _ls(_data_dir(tdir))
            if e.name.endswith(".parquet")
        )
    return sorted(
        f for r in _region_table(release)[0] for f in _region_files(tdir, str(r))
    )


# ---- reading ------------------------------------------------------------------------


def _footer_units(src: PathLike | pa.Schema) -> dict[str, str]:
    """Column units from the VOTable XML stored in a parquet footer, given a parquet
    file or a schema read from one.

    Some DR4 footers are malformed XML, so this reads them as plain text.
    """
    schema = src if isinstance(src, pa.Schema) else pq.read_schema(src)
    md = schema.metadata or {}
    text = " ".join(v.decode(errors="ignore") for v in md.values())
    units: dict[str, str] = {}
    for attrs in re.findall(r"<FIELD\s([^>]*)>", text):
        a = dict(re.findall(r'(\w+)="([^"]*)"', attrs))
        if a.get("name") and a.get("unit"):
            units[a["name"]] = a["unit"]
    return units


def _to_astropy(pa_tbl: pa.Table) -> Table:
    tbl = Table()
    for name, pa_col in zip(pa_tbl.column_names, pa_tbl.columns, strict=True):
        col = pa_col
        t = col.type
        if pa.types.is_dictionary(t):
            col = col.cast(t.value_type)
            t = col.type

        if (
            pa.types.is_list(t)
            or pa.types.is_large_list(t)
            or pa.types.is_fixed_size_list(t)
        ):
            arr = col.to_numpy()
            # equal-length arrays (e.g., spectra) -> 2D; ragged/null/empty stay object
            with contextlib.suppress(ValueError, TypeError):
                arr = np.stack(arr)
            tbl[name] = arr
            continue

        if pa.types.is_string(t) or pa.types.is_large_string(t):
            arr = col.fill_null("").to_numpy().astype(str)
        else:
            kind = np.dtype(t.to_pandas_dtype()).kind
            arr = col.fill_null(_NULL_FILL[kind]) if kind in _NULL_FILL else col
            arr = arr.to_numpy()

        if col.null_count:
            tbl[name] = MaskedColumn(arr, mask=col.is_null().to_numpy())
        else:
            tbl[name] = arr

    return tbl


def _finalize(
    pa_tbl: pa.Table, unit_source: PathLike | pa.Schema | None, as_arrow: bool
) -> Table | pa.Table:
    """Convert to an astropy Table with units from a parquet footer (a file or its
    schema), unless as_arrow."""
    if as_arrow:
        return pa_tbl
    tbl = _to_astropy(pa_tbl)
    if unit_source is not None:
        for name, unit in _footer_units(unit_source).items():
            if name in tbl.colnames:
                tbl[name].unit = u.Unit(unit, format="vounit", parse_strict="silent")
    return tbl


def _as_expression(filters: Any) -> ds.Expression | None:
    if isinstance(filters, list):
        return pq.filters_to_expression(filters)
    return filters


def _dataset(files: list[pathlib.Path] | tuple[pathlib.Path, ...]) -> ds.Dataset:
    # No Hive partitioning: the region column would be inferred as an integer
    return ds.dataset([str(f) for f in files], format="parquet")


def _id_range(path: pathlib.Path, id_column: str) -> tuple[int, int]:
    """(min, max) of ``id_column`` in a parquet file, from its footer statistics."""
    md = pq.ParquetFile(path).metadata
    j = md.schema.to_arrow_schema().get_field_index(id_column)
    lo, hi = np.iinfo(np.int64).max, np.iinfo(np.int64).min
    if j < 0:
        return lo, hi  # column missing: no rows can match
    for k in range(md.num_row_groups):
        st = md.row_group(k).column(j).statistics
        if st is None or not st.has_min_max:
            return np.iinfo(np.int64).min, np.iinfo(np.int64).max
        lo, hi = min(lo, st.min), max(hi, st.max)
    return lo, hi


def _bisect_files(
    files: tuple[pathlib.Path, ...] | list[pathlib.Path],
    ids: npt.NDArray[np.int64],
    id_column: str = "source_id",
) -> dict[pathlib.Path, npt.NDArray[np.int64]]:
    """``{file: ids within its range}`` for files sorted by, and not overlapping in,
    ``id_column``.

    Files in a DR4 region are sorted by ``source_id`` in name order, so bisecting on
    the footer statistics finds the files that hold k IDs by opening ~k log2(n/k) of
    the n footers. This matters for tables with hundreds of files per region (e.g.,
    epoch astrometry), where opening each footer on a network filesystem is slow.
    """
    hits = {}

    def rec(lo: int, hi: int, sub: npt.NDArray[np.int64]) -> None:
        if lo >= hi or sub.size == 0:
            return
        mid = (lo + hi) // 2
        fmin, fmax = _id_range(files[mid], id_column)
        inside = sub[(sub >= fmin) & (sub <= fmax)]
        if inside.size:
            hits[files[mid]] = inside
        rec(lo, mid, sub[sub < fmin])
        rec(mid + 1, hi, sub[sub > fmax])

    rec(0, len(files), ids)
    return hits


def _read_ids(
    tdir: pathlib.Path,
    ids: npt.NDArray[np.int64],
    columns: list[str] | None,
    filters: ds.Expression | None,
    id_column: str = "source_id",
    workers: int = 8,
    release: str = LATEST_RELEASE,
) -> tuple[pa.Table, pathlib.Path | None]:
    """Rows of a table whose ``id_column`` is in ``ids`` (sorted, unique int64).

    Returns the table and the path of one file that was opened (for units), or None.
    """
    if columns is not None and id_column not in columns:
        columns = [id_column, *columns]

    def scan(files: Any, sub: npt.NDArray[np.int64]) -> pa.Table:
        # A short isin per file: pyarrow stops pruning row groups for long lists
        expr = pc.field(id_column).isin(pa.array(sub, type=pa.int64()))
        expr = expr if filters is None else expr & filters
        return _dataset(files).to_table(columns=columns, filter=expr)

    if tdir.is_file() or not _is_partitioned(tdir):
        files = [tdir] if tdir.is_file() else table_files(tdir, release=release)
        if not files:
            msg = f"No parquet files found in {tdir}"
            raise FileNotFoundError(msg)
        return scan(files, ids), files[0]

    regs = region_of(ids, release=release)
    cells = np.unique(regs)

    def work(reg: str) -> list[tuple[pa.Table, pathlib.Path]]:
        sub = ids[regs == reg]
        files = _region_files(tdir, str(reg))
        if not files:
            return []
        if id_column != "source_id":
            return [(scan(files, sub), files[0])]
        return [(scan([f], s), f) for f, s in _bisect_files(files, sub).items()]

    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        parts = [p for ps in ex.map(work, cells) for p in ps]

    if not parts:
        # No files hold these ids: return an empty table with the table's schema
        any_file = next(
            (
                f
                for e in _ls(_data_dir(tdir))
                if e.name.startswith("region=")
                for f in _region_files(tdir, e.name.removeprefix("region="))[:1]
            ),
            None,
        )
        if any_file is None:
            msg = f"No parquet files found in {tdir}"
            raise FileNotFoundError(msg)
        schema = _dataset([any_file]).schema
        names = schema.names if columns is None else columns
        return schema.empty_table().select(names), any_file

    tbl = pa.concat_tables([t for t, _ in parts], promote_options="permissive")
    return tbl, parts[0][1]


def read_table(
    table: PathLike,
    source_id: npt.ArrayLike | None = None,
    columns: list[str] | None = None,
    filters: Any = None,
    *,
    id_column: str = "source_id",
    workers: int = 8,
    as_arrow: bool = False,
    root: PathLike | None = None,
    release: str = LATEST_RELEASE,
) -> Table | pa.Table:
    """Read rows of a Gaia DR4 table, quickly when selecting by ``source_id``.

    Parameters
    ----------
    table
        An archive table name (e.g., ``"epoch_astrometry"``, which needs the root of the
        release, see :func:`set_root`), a path relative to the root
        (``"Astrometry/EpochAstrometry"``), or the path to a table directory or a
        parquet file.
    source_id
        Only read rows whose ``id_column`` is one of these IDs. For region-partitioned
        tables, the IDs are grouped by region (:func:`region_of`) and only those
        regions' directories are opened, ``workers`` regions at a time. Within a
        region, the files that hold the IDs are found by bisecting on footer
        statistics and read with a short per-file ``isin`` filter. Without
        ``source_id``, the whole table is read, which is only sensible for small
        tables (see :func:`read_region` for one region of a large table).
    columns
        Columns to read. Defaults to all. ``id_column`` is always included when
        ``source_id`` is given.
    filters
        Extra row filter, either a :class:`pyarrow.dataset.Expression` or a list of
        tuples in the DNF format accepted by :func:`pyarrow.parquet.read_table`, e.g.,
        ``[("unreliable_astrometry", "==", False)]``.
    id_column
        The column matched against ``source_id``. Region pruning assumes these IDs
        encode the HEALPix index like Gaia source IDs. File bisection is only used
        for ``"source_id"``.
    workers
        The number of regions read in parallel (threads).
    as_arrow
        Return a :class:`pyarrow.Table` instead of an :class:`astropy.table.Table`
        with units and masked null values.
    root
        The root directory, overriding :func:`set_root` and the
        ``PYIA_<RELEASE>_ROOT`` environment variable.
    release
        The data release, e.g., ``"DR4"`` (the default). This selects the root
        directory and the region metadata.
    """
    tdir = table_dir(table, root, release=release)
    filters = _as_expression(filters)

    if source_id is None:
        files = table_files(tdir, release=release)
        if not files:
            msg = f"No parquet files found in {tdir}"
            raise FileNotFoundError(msg)
        pa_tbl = _dataset(files).to_table(columns=columns, filter=filters)
        return _finalize(pa_tbl, files[0], as_arrow)

    ids = np.unique(np.asarray(source_id, dtype=np.int64))
    pa_tbl, unit_file = _read_ids(
        tdir, ids, columns, filters, id_column, workers, release=release
    )
    return _finalize(pa_tbl, unit_file, as_arrow)


def read_region(
    table: PathLike,
    region: str,
    columns: list[str] | None = None,
    filters: Any = None,
    *,
    as_arrow: bool = False,
    root: PathLike | None = None,
    release: str = LATEST_RELEASE,
) -> Table | pa.Table:
    """Read one region of a DR4 table (see :func:`regions` and :func:`region_of`).

    This is the natural unit of work for passes over a full table. Parameters are as
    for :func:`read_table`.
    """
    files = table_files(table, [region], root=root, release=release)
    if not files:
        msg = f"No files for region {region!r} in {table}"
        raise FileNotFoundError(msg)
    pa_tbl = _dataset(files).to_table(columns=columns, filter=_as_expression(filters))
    return _finalize(pa_tbl, files[0], as_arrow)


def open_dataset(
    path: PathLike, filters: Any = None, *, release: str = LATEST_RELEASE
) -> ds.Dataset:
    """A lazy :class:`pyarrow.dataset.Dataset` over a parquet file, a directory of
    parquet files, or a DR4 table (see :func:`table_dir`).

    Nothing is read until the dataset is scanned (e.g., with ``to_table()``). For
    region-partitioned DR4 tables, the files come from the table's ``_MD5SUM.txt`` (or
    one listing per region) instead of a crawl of the whole table, and ``region`` is a
    string column: filtering on it skips the other regions' files.

    Parameters
    ----------
    path
        A parquet file, a directory of parquet files, or a DR4 table name or path.
    filters
        Row filter, either a :class:`pyarrow.dataset.Expression` or a list of tuples in
        the DNF format accepted by :func:`pyarrow.parquet.read_table`. It is applied
        lazily, with :meth:`pyarrow.dataset.Dataset.filter`.
    release
        The data release, e.g., ``"DR4"`` (the default), for table names and for the
        region metadata.
    """
    tdir = table_dir(path, release=release)
    if tdir.is_dir() and _is_partitioned(tdir):
        dset = ds.dataset(
            [str(f) for f in table_files(tdir, release=release)],
            format="parquet",
            partitioning=_REGION_PARTITIONING,
            partition_base_dir=str(_data_dir(tdir)),
        )
    else:
        dset = ds.dataset(
            tdir,
            format="parquet",
            partitioning=_REGION_PARTITIONING if tdir.is_dir() else None,
        )
    expr = _as_expression(filters)
    return dset if expr is None else dset.filter(expr)


def read_parquet(
    path: PathLike,
    columns: list[str] | None = None,
    filters: Any = None,
    source_id: npt.ArrayLike | None = None,
    *,
    release: str = LATEST_RELEASE,
) -> Table:
    """Read a parquet file or a (Hive-partitioned) directory of parquet files.

    For Gaia DR4 tables, pass the table directory (e.g., ``.../GaiaSource``) or, if the
    DR4 root is set (see :func:`set_root`), the archive table name.

    Parameters
    ----------
    path
        A parquet file, a directory of parquet files, possibly partitioned as
        ``region=<cell>/...``, or a DR4 table name.
    columns
        Columns to read. Defaults to all.
    filters
        Row filter, either a :class:`pyarrow.dataset.Expression` or a list of tuples
        in the DNF format accepted by :func:`pyarrow.parquet.read_table`, e.g.,
        ``[("unreliable_astrometry", "==", False)]``. Filtering on ``region`` only
        reads that region's files.
    source_id
        Only read rows with these source IDs, with :func:`read_table`. Only the
        regions and files that can contain these sources are read, and the
        ``region`` column is not added.
    release
        The data release, e.g., ``"DR4"`` (the default), for table names and for the
        region metadata.
    """
    path = table_dir(path, release=release)
    filters = _as_expression(filters)

    if source_id is not None:
        ids = np.unique(np.asarray(source_id, dtype=np.int64))
        pa_tbl, unit_file = _read_ids(path, ids, columns, filters, release=release)
        return _finalize(pa_tbl, unit_file, as_arrow=False)

    dset = open_dataset(path, filters, release=release)
    tbl = _finalize(dset.to_table(columns=columns), dset.schema, as_arrow=False)

    if "region" in tbl.colnames and np.all(getattr(tbl["region"], "mask", False)):
        del tbl["region"]

    return tbl
