"""Reading Gaia (DR4-style) parquet tables, including Hive-partitioned directories."""

# Standard library
import contextlib
import pathlib
import re
from typing import Any

# Third-party
import astropy.units as u
import numpy as np
import numpy.typing as npt
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq
from astropy.table import MaskedColumn, Table

__all__ = ["read_parquet", "region_names"]

# Force region names to stay strings: inference would turn "021" into 21
_REGION_PARTITIONING = ds.partitioning(
    pa.schema([("region", pa.string())]), flavor="hive"
)

# Fill values for null entries, keyed by numpy dtype kind
_NULL_FILL = {"i": -1, "u": 0, "f": np.nan, "b": False}


def region_names(source_id: npt.ArrayLike) -> list[str]:
    """Candidate DR4 parquet ``region`` partition names for the input source IDs.

    DR4 regions are nested HEALPix tiles at levels 2 to 6, named with one hex digit
    for the (base-12) level-0 tile followed by one base-4 digit per level, e.g.,
    "02130" is tile 156 at level 4. This returns the name at every level for each
    source; names that don't exist are ignored by partition pruning.
    """
    sid = np.unique(np.asarray(source_id, dtype=np.int64))
    names: set[str] = set()
    for level in range(2, 7):
        for pix in np.unique(sid >> (59 - 2 * level)).tolist():
            rest = np.base_repr(pix & (4**level - 1), 4).zfill(level)
            names.add(f"{pix >> (2 * level):X}{rest}")
    return sorted(names)


def _footer_units(path: str) -> dict[str, str]:
    """Column units from the VOTable XML stored in a parquet footer.

    Some DR4 footers are malformed XML, so this reads them as plain text.
    """
    md = pq.read_schema(path).metadata or {}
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


def read_parquet(
    path: str | pathlib.Path,
    columns: list[str] | None = None,
    filters: Any = None,
    source_id: npt.ArrayLike | None = None,
) -> Table:
    """Read a parquet file or a (Hive-partitioned) directory of parquet files.

    For Gaia DR4 tables, pass the table directory (e.g., ``.../GaiaSource``).

    Parameters
    ----------
    path
        A parquet file, or a directory of parquet files, possibly partitioned as
        ``region=<cell>/...``.
    columns
        Columns to read. Defaults to all.
    filters
        Row filter, either a :class:`pyarrow.dataset.Expression` or a list of tuples
        in the DNF format accepted by :func:`pyarrow.parquet.read_table`, e.g.,
        ``[("unreliable_astrometry", "==", False)]``.
    source_id
        Only read rows with these source IDs. For region-partitioned tables, only
        the regions that can contain these sources are read.
    """
    path = pathlib.Path(path)
    sid = (
        None if source_id is None else np.unique(np.asarray(source_id, dtype=np.int64))
    )

    source: Any = path
    base = path / "data" if (path / "data").is_dir() else path
    if sid is not None and path.is_dir():
        # Listing every file of a big table is slow, so only list the region
        # directories that can contain these sources
        files = [
            str(f)
            for r in region_names(sid)
            for f in (base / f"region={r}").rglob("*.parquet")
        ]
        source = files or path  # not region-partitioned: fall back to the whole dir

    # ponytail: a region filter passed in `filters` still lists the whole table; pass
    # a region directory as `path` to load one region quickly.
    dset = ds.dataset(
        source,
        format="parquet",
        partitioning=_REGION_PARTITIONING if path.is_dir() else None,
        partition_base_dir=str(base) if isinstance(source, list) else None,
    )

    if isinstance(filters, list):
        filters = pq.filters_to_expression(filters)

    if sid is not None:
        sel = ds.field("source_id").isin(sid)
        if "region" in dset.schema.names:
            sel &= ds.field("region").isin(region_names(sid))
        filters = sel if filters is None else filters & sel

    tbl = _to_astropy(dset.to_table(columns=columns, filter=filters))

    if "region" in tbl.colnames and np.all(getattr(tbl["region"], "mask", False)):
        del tbl["region"]

    if dset.files:
        for name, unit in _footer_units(dset.files[0]).items():
            if name in tbl.colnames:
                tbl[name].unit = u.Unit(unit, format="vounit", parse_strict="silent")

    return tbl
