"""CCD-level tools for *Gaia* epoch astrometry (e.g., DR4 ``epoch_astrometry``).

``epoch_astrometry`` has one row per (source, transit), with per-CCD array columns in
the order [SM, AF1, ..., AF9]: array index 0 is the Sky Mapper (SM), and AF9 is missing
on CCD row 4. The functions here turn those columns into 2-D ``(n_rows, n_ccd)`` arrays
or a long one-row-per-CCD table, and compute within-transit residuals: each AF centroid
minus the inverse-variance weighted mean of the transit's AF centroids.

Within-transit residuals depend only on the CCD-level noise and calibration, not on the
astrometric model. The motion of the source during a transit (about 40 s from SM to
AF9) is negligible and is ignored.

The functions accept a `pyarrow.Table` (per-CCD columns as list arrays), an astropy
`~astropy.table.Table` as returned by :func:`pyia.io.read_table` (per-CCD columns as
2-D arrays, or object arrays when the lists are ragged), or a `pyia.GaiaData`. The
number of CCDs is taken from the data (the longest list, or the width of the 2-D
column), not hard-coded.

To average the CCDs of each transit, use :meth:`pyia.GaiaData.average_transits`.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import numpy.typing as npt
import pyarrow as pa
import pyarrow.compute as pc
from astropy.table import Table

from pyia.ids import decode_transit_id

__all__ = [
    "PARALLAX_BIAS_COLUMN",
    "PER_CCD_COLUMNS",
    "STRIP_NAMES",
    "ccd_arrays",
    "explode_ccd",
    "list_to_2d",
    "transit_matrix",
    "transit_reference",
    "within_transit_residuals",
]

#: Strip name for each index of the per-CCD arrays.
STRIP_NAMES = np.array(
    ["SM", "AF1", "AF2", "AF3", "AF4", "AF5", "AF6", "AF7", "AF8", "AF9"]
)

#: The per-CCD array columns of DR4 ``epoch_astrometry`` (the across-scan ones, which
#: are empty in DR4, are left out).
PER_CCD_COLUMNS = (
    "obs_time_tcb",
    "scan_pos_angle",
    "colour_factor_al",
    "centroid_pos_al",
    "calculated_pos_ac",
    "centroid_pos_error_al",
    "used_by_agis_al",
    "ccd_proc_flags",
    "ipd_error_al",
    "gates",
    "source_dist_to_last_ci",
    "sub_pixel_coord",
    "mu",
)

#: The column with the parallax bias (zero point) of each source, keyed by release.
#: The bias is to be *subtracted* from ``parallax``. In DR4 it is in ``gaia_source``
#: and ``all_source_astrometry`` (not in the epoch tables). Used by
#: :meth:`pyia.GaiaData.average_transits` (``parallax_bias=True``).
PARALLAX_BIAS_COLUMN: dict[str, str] = {"DR4": "tentative_parallax_bias"}

# Fill values of integer per-CCD columns; others get iinfo(int64).min
_INT_FILL = {"ccd_proc_flags": -1, "gates": -1}
_TIME_FILL = np.iinfo(np.int64).min


def list_to_2d(
    col: pa.Array | pa.ChunkedArray,
    width: int | None = None,
    fill: Any = np.nan,
    dtype: npt.DTypeLike | None = None,
) -> npt.NDArray[Any]:
    """Convert a pyarrow list column (e.g., per-CCD arrays) to a padded 2-D array.

    Each row's values go in its first ``len(list)`` columns. Null lists, null elements,
    and padding become ``fill``; boolean columns are always filled with `False`.

    Parameters
    ----------
    col : `pyarrow.Array` or `pyarrow.ChunkedArray`
        A list, large list, or fixed-size list column.
    width : int, optional
        The number of output columns. Defaults to the longest list. Longer lists are
        truncated.
    fill : scalar, optional
        The fill value. Default NaN.
    dtype : dtype-like, optional
        The output dtype. Defaults to `bool` for boolean lists, the list's own integer
        type for integer lists without null elements, and ``float64`` otherwise.

    Returns
    -------
    `~numpy.ndarray`
        Of shape ``(len(col), width)``.
    """
    if isinstance(col, pa.ChunkedArray):
        col = col.combine_chunks()
    n = len(col)
    lengths = (
        pc.fill_null(pc.list_value_length(col), 0)
        .to_numpy(zero_copy_only=False)
        .astype(np.int64)
    )
    # list_flatten drops the values of null lists, so null rows are length 0 above
    flat = pc.list_flatten(col)
    is_bool = pa.types.is_boolean(flat.type)
    if is_bool:
        flat = pc.fill_null(flat, False)
        fill = False
    elif pa.types.is_integer(flat.type) and flat.null_count == 0 and dtype is None:
        dtype = flat.type.to_pandas_dtype()
    vals = flat.to_numpy(zero_copy_only=False)
    if dtype is None:
        dtype = bool if is_bool else np.float64
    width = int(lengths.max(initial=0)) if width is None else int(width)
    out = np.full((n, width), fill, dtype=dtype)
    rows = np.repeat(np.arange(n), lengths)
    starts = np.concatenate([[0], np.cumsum(lengths)[:-1]]).astype(np.int64)
    cols = np.arange(len(vals)) - np.repeat(starts, lengths)
    keep = cols < width
    out[rows[keep], cols[keep]] = vals[keep]
    return out


def _as_table(tbl: Any) -> pa.Table | Table:
    """A pyarrow or astropy Table from either one or a `pyia.GaiaData`."""
    if isinstance(tbl, pa.Table | Table):
        return tbl
    if hasattr(tbl, "load"):  # pyia.GaiaData
        return tbl.load().data
    return Table(tbl)


def _colnames(tbl: pa.Table | Table) -> list[str]:
    return list(tbl.column_names if isinstance(tbl, pa.Table) else tbl.colnames)


def _is_list_type(t: pa.DataType) -> bool:
    return bool(
        pa.types.is_list(t)
        or pa.types.is_large_list(t)
        or pa.types.is_fixed_size_list(t)
    )


def _is_per_ccd(tbl: pa.Table | Table, name: str) -> bool:
    if isinstance(tbl, pa.Table):
        return _is_list_type(tbl.schema.field(name).type)
    col = tbl[name]
    return bool(col.ndim > 1 or col.dtype.kind == "O")


def _list_column(tbl: pa.Table | Table, name: str) -> pa.Array:
    """A per-CCD column as a pyarrow list array (astropy columns are converted)."""
    if isinstance(tbl, pa.Table):
        col = tbl[name]
        return col.combine_chunks() if isinstance(col, pa.ChunkedArray) else col

    col = tbl[name]
    if col.dtype.kind == "O":  # ragged lists, or lists with nulls
        return pa.array([None if v is None else np.asarray(v) for v in col])
    arr = np.asarray(getattr(col, "data", col))
    if arr.ndim != 2:
        msg = f"Column {name!r} is not a per-CCD (2-D) column"
        raise ValueError(msg)
    mask = np.ma.getmaskarray(col) if hasattr(col, "mask") else None
    flat = pa.array(
        arr.ravel(), mask=None if mask is None or not mask.any() else mask.ravel()
    )
    return pa.FixedSizeListArray.from_arrays(flat, arr.shape[1])


def _max_width(cols: Sequence[pa.Array]) -> int:
    width = 0
    for col in cols:
        if pa.types.is_fixed_size_list(col.type):
            width = max(width, col.type.list_size)
        elif len(col):
            lengths = pc.list_value_length(col)
            width = max(width, int(pc.max(lengths).as_py() or 0))
    return width


def _scalar_column(tbl: pa.Table | Table, name: str) -> npt.NDArray[Any]:
    """A scalar (per-row) column as a numpy array; nulls become NaN (floats)."""
    if isinstance(tbl, pa.Table):
        return np.asarray(tbl[name].to_numpy(zero_copy_only=False))
    col = tbl[name]
    if hasattr(col, "filled") and getattr(col, "mask", None) is not None:
        col = col.filled(np.nan if col.dtype.kind == "f" else col.fill_value)
    return np.asarray(getattr(col, "value", col))


def ccd_arrays(
    tbl: Any, columns: Sequence[str] | None = None, width: int | None = None
) -> dict[str, npt.NDArray[Any]]:
    """The per-CCD columns of a table as 2-D ``(n_rows, n_ccd)`` numpy arrays.

    Floats are padded with NaN and booleans with `False`. Integer columns are padded
    with -1 (``ccd_proc_flags`` and ``gates``, as ``int32``) or with
    ``iinfo(int64).min`` (``obs_time_tcb``, as ``int64``).

    Parameters
    ----------
    tbl : `pyarrow.Table`, `~astropy.table.Table`, or `pyia.GaiaData`
        Rows of ``epoch_astrometry``.
    columns : sequence of str, optional
        The columns to convert. Default: those of :data:`PER_CCD_COLUMNS` in the table.
        Columns not in the table are skipped.
    width : int, optional
        The number of CCDs. Defaults to the longest list (or 2-D width) of all the
        requested columns, so that all output arrays have the same shape.

    Returns
    -------
    dict
        ``{column: array}``.
    """
    tbl = _as_table(tbl)
    names = _colnames(tbl)
    columns = [c for c in (columns or PER_CCD_COLUMNS) if c in names]
    lists = {c: _list_column(tbl, c) for c in columns}
    if width is None:
        width = _max_width(list(lists.values()))

    out = {}
    for c, col in lists.items():
        typ = col.type.value_type
        if pa.types.is_integer(typ):
            fill = _INT_FILL.get(c, _TIME_FILL)
            dtype = np.int32 if c in _INT_FILL else np.int64
            if pc.list_flatten(col).null_count == 0:
                out[c] = list_to_2d(col, width=width, fill=fill, dtype=dtype)
            else:
                # Null elements: go through float, which is exact for |x| < 2**53
                f = list_to_2d(col, width=width)
                out[c] = np.where(np.isfinite(f), f, fill).astype(dtype)
        else:
            out[c] = list_to_2d(col, width=width)
    return out


def transit_reference(
    x: npt.ArrayLike, err: npt.ArrayLike, used: npt.ArrayLike
) -> npt.NDArray[np.float64]:
    """Per-transit along-scan reference position: the inverse-variance weighted mean of
    the used AF CCDs, or else the median of the finite AF CCDs.

    Parameters
    ----------
    x, err : array-like
        ``(n, n_ccd)`` arrays of ``centroid_pos_al`` and ``centroid_pos_error_al``. Bad
        entries are NaN.
    used : array-like
        ``(n, n_ccd)`` boolean array of the CCDs to average (e.g., ``used_by_agis_al``).
        The SM (index 0) is always excluded.

    Returns
    -------
    `~numpy.ndarray`
        Of shape ``(n,)``. NaN only for transits without any finite AF centroid.
    """
    x = np.asarray(x, dtype=float)
    err = np.asarray(err, dtype=float)
    ok = np.isfinite(x)
    use = np.array(used, dtype=bool) & ok
    use[:, 0] = False
    with np.errstate(invalid="ignore", divide="ignore"):
        w = np.where(use, err**-2.0, 0.0)
        ref = np.sum(w * np.where(use, x, 0.0), axis=1) / np.sum(w, axis=1)
    return np.where(np.isfinite(ref), ref, _af_median(x, ok))


def _af_median(
    x: npt.NDArray[np.float64], ok: npt.NDArray[np.bool_]
) -> npt.NDArray[np.float64]:
    """Median of the AF CCDs (index >= 1) where ``ok``; NaN for rows without any."""
    af = np.where(ok[:, 1:], x[:, 1:], np.nan)
    has_af = ok[:, 1:].any(axis=1)
    med = np.full(len(x), np.nan)
    if has_af.any():
        med[has_af] = np.nanmedian(af[has_af], axis=1)
    return med


def within_transit_residuals(
    tbl: Any,
    require_agis: bool = True,
    max_abs_al: float = 1e6,
    min_ccd: int = 2,
    excess_noise: bool = False,
) -> dict[str, npt.NDArray[Any]]:
    """Within-transit along-scan residuals: each AF CCD minus the transit's weighted
    mean AF position.

    The SM CCD is never used in the mean and gets no residual (its errors are known to
    be underestimated). The weights are ``1 / sigma**2`` with
    ``sigma = centroid_pos_error_al``, optionally with ``agis_source_excess_noise``
    added in quadrature (as AGIS does).

    Because CCD *i* is part of the mean, ``r_i = x_i - mean`` has variance
    ``sigma_i**2 - sigma_mean**2`` with ``sigma_mean**2 = 1 / sum(w)``, if the quoted
    errors are right, so ``z = r_i / sqrt(sigma_i**2 - sigma_mean**2)`` should follow
    N(0, 1). The leave-one-out residual ``x_i - mean_(-i)`` has variance
    ``sigma_i**2 + sigma_mean(-i)**2``. Both are returned.

    Parameters
    ----------
    tbl : `pyarrow.Table`, `~astropy.table.Table`, or `pyia.GaiaData`
        Rows of ``epoch_astrometry``, with ``centroid_pos_al``,
        ``centroid_pos_error_al``, and (if ``require_agis``) ``used_by_agis_al``.
    require_agis : bool, optional
        Only use (and compute residuals for) AF CCDs with ``used_by_agis_al``.
    max_abs_al : float, optional
        Don't use centroids with ``|centroid_pos_al|`` at or above this, in mas (DR4
        has values above 1e9 mas).
    min_ccd : int, optional
        Transits with fewer good AF CCDs than this get no residuals.
    excess_noise : bool, optional
        Add ``agis_source_excess_noise`` in quadrature to the per-CCD errors.

    Returns
    -------
    dict
        ``(n_rows, n_ccd)`` arrays, NaN where undefined (always in column 0, the SM):
        ``resid`` (mas), ``sigma`` (the per-CCD error used, mas), ``z`` (normalized
        residual), ``resid_loo`` and ``z_loo`` (leave-one-out), and ``good`` (the
        boolean mask of CCDs used). Plus per-row arrays ``mean`` (mas), ``mean_err``
        (mas), and ``n_good``.
    """
    tbl = _as_table(tbl)
    cols = ["centroid_pos_al", "centroid_pos_error_al"]
    if require_agis:
        cols.append("used_by_agis_al")
    arr = ccd_arrays(tbl, cols)
    pos = arr["centroid_pos_al"]
    sig = arr["centroid_pos_error_al"]
    if excess_noise:
        en = _scalar_column(tbl, "agis_source_excess_noise").astype(np.float64)
        sig = np.sqrt(sig**2 + np.nan_to_num(en)[:, None] ** 2)
    with np.errstate(invalid="ignore"):
        good = np.isfinite(pos) & np.isfinite(sig) & (sig > 0)
        good &= np.abs(pos) < max_abs_al
    if require_agis:
        good &= arr["used_by_agis_al"]
    good[:, 0] = False
    good &= (good.sum(axis=1) >= min_ccd)[:, None]
    n_good = good.sum(axis=1)

    w = np.where(good, 1.0 / np.where(good, sig, 1.0) ** 2, 0.0)
    wsum = w.sum(axis=1)
    wx = np.where(good, w * np.where(good, pos, 0.0), 0.0)
    wxsum = wx.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = wxsum / wsum
        mean_var = 1.0 / wsum
        resid = np.where(good, pos - mean[:, None], np.nan)
        z = resid / np.sqrt(sig**2 - mean_var[:, None])
        w_loo = wsum[:, None] - w
        mean_loo = (wxsum[:, None] - wx) / w_loo
        resid_loo = np.where(good, pos - mean_loo, np.nan)
        z_loo = resid_loo / np.sqrt(sig**2 + 1.0 / w_loo)
    return {
        "resid": resid,
        "sigma": np.where(good, sig, np.nan),
        "z": np.where(good, z, np.nan),
        "resid_loo": resid_loo,
        "z_loo": np.where(good, z_loo, np.nan),
        "good": good,
        "mean": np.where(n_good > 0, mean, np.nan),
        "mean_err": np.where(n_good > 0, np.sqrt(mean_var), np.nan),
        "n_good": n_good,
    }


def transit_matrix(
    tbl: Any,
    transit_columns: Sequence[str] = (),
    ccd_columns: Sequence[str] = (),
    max_abs_al: float = 1e6,
    **wtr_kwargs: Any,
) -> dict[str, npt.NDArray[Any]]:
    """Pack ``epoch_astrometry`` rows into rectangular ``(n_transits, n_ccd)`` arrays.

    There is one row per (source, transit), in the order of ``tbl``. Each transit's
    centroids are given relative to a reference position, so that rows from different
    transits and sources can be stacked (e.g., for a PCA of the within-transit shape):

    - ``ref_kind == 0``: the inverse-variance weighted mean of the good AF CCDs (see
      :func:`within_transit_residuals`; by default the CCDs used by AGIS);
    - ``ref_kind == 1``: no good CCD (e.g., transits before the AGIS data start on
      2014-10-11), so the median of the valid AF centroids is used;
    - ``ref_kind == -1``: no valid AF centroid at all, and ``resid`` is all NaN.

    Parameters
    ----------
    tbl : `pyarrow.Table`, `~astropy.table.Table`, or `pyia.GaiaData`
        Rows of ``epoch_astrometry`` with at least ``source_id``, ``transit_id``,
        ``obs_time_tcb``, ``centroid_pos_al``, ``centroid_pos_error_al``, and
        ``used_by_agis_al``.
    transit_columns : sequence of str, optional
        Scalar columns to copy as ``(n,)`` arrays (e.g., ``parallax_factor_al``).
    ccd_columns : sequence of str, optional
        Other per-CCD columns to copy as ``(n, n_ccd)`` arrays (e.g., ``gates``).
    max_abs_al : float, optional
        Centroids with ``|centroid_pos_al|`` at or above this (mas) are treated as
        missing (DR4 has values above 1e9 mas).
    **wtr_kwargs
        Passed to :func:`within_transit_residuals` (``require_agis``, ``min_ccd``,
        ``excess_noise``).

    Returns
    -------
    dict
        Per transit, ``(n,)`` arrays: ``source_id``, ``transit_id``, ``fov`` (1 or 2),
        ``ccd_row`` (1--7), ``time`` (ns since J2010.0 TCB, the mean time of the valid
        CCDs, or ``iinfo(int64).min`` if there are none), ``ref`` (mas), ``ref_err``
        (mas), ``ref_kind``, ``n_good``, and the ``transit_columns``.

        Per CCD, ``(n, n_ccd)`` arrays: ``pos`` (the raw centroid, NaN where not
        valid, mas), ``sigma`` (``centroid_pos_error_al``), ``used``
        (``used_by_agis_al``), ``valid`` (finite and below ``max_abs_al``), ``dt``
        (s from ``time``), ``resid`` (``pos - ref``, mas), ``z`` (the normalized
        within-transit residual, NaN where not ``good``), ``good`` (the CCDs in the
        weighted mean), and the ``ccd_columns``.
    """
    tbl = _as_table(tbl)
    arr = ccd_arrays(
        tbl,
        [
            "obs_time_tcb",
            "centroid_pos_al",
            "centroid_pos_error_al",
            "used_by_agis_al",
            *ccd_columns,
        ],
    )
    pos = arr["centroid_pos_al"]
    with np.errstate(invalid="ignore"):
        valid = np.isfinite(pos) & (np.abs(pos) < max_abs_al)
    pos = np.where(valid, pos, np.nan)
    wt = within_transit_residuals(tbl, max_abs_al=max_abs_al, **wtr_kwargs)

    use_mean = np.isfinite(wt["mean"])
    has_af = valid[:, 1:].any(axis=1)
    ref = np.where(use_mean, wt["mean"], _af_median(pos, valid))
    ref_kind = np.where(use_mean, 0, np.where(has_af, 1, -1)).astype(np.int8)

    t = arr["obs_time_tcb"].astype(np.int64)
    t_ok = valid & (t != _TIME_FILL)
    n_t = t_ok.sum(axis=1)
    # Any valid time, to keep the int64 sum small
    t0 = np.where(t_ok, t, 0).max(axis=1)
    dsum = np.where(t_ok, t - t0[:, None], 0).sum(axis=1)
    time = t0 + np.where(n_t > 0, dsum // np.maximum(n_t, 1), 0)
    dt = np.where(t_ok, (t - time[:, None]) / 1e9, np.nan)

    tid = _scalar_column(tbl, "transit_id")
    dec = decode_transit_id(tid)
    out: dict[str, npt.NDArray[Any]] = {
        "source_id": _scalar_column(tbl, "source_id"),
        "transit_id": tid,
        "fov": dec["fov"].astype(np.int8),
        "ccd_row": dec["ccd_row"].astype(np.int8),
        "time": np.where(n_t > 0, time, _TIME_FILL),
        "ref": ref,
        "ref_err": wt["mean_err"],
        "ref_kind": ref_kind,
        "n_good": wt["n_good"],
        "pos": pos,
        "sigma": arr["centroid_pos_error_al"],
        "used": arr["used_by_agis_al"],
        "valid": valid,
        "dt": dt,
        "resid": pos - ref[:, None],
        "z": wt["z"],
        "good": wt["good"],
    }
    for c in transit_columns:
        out[c] = _scalar_column(tbl, c)
    for c in ccd_columns:
        out[c] = arr[c]
    return out


def explode_ccd(
    tbl: Any,
    ccd_columns: Sequence[str] | None = None,
    transit_columns: Sequence[str] | None = None,
    drop_sm: bool = False,
    drop_missing: bool = True,
) -> dict[str, npt.NDArray[Any]]:
    """Explode ``epoch_astrometry`` rows into a long table with one row per (source,
    transit, CCD).

    Parameters
    ----------
    tbl : `pyarrow.Table`, `~astropy.table.Table`, or `pyia.GaiaData`
        Rows of ``epoch_astrometry``, with ``transit_id``.
    ccd_columns : sequence of str, optional
        The per-CCD columns to keep. Default: those of :data:`PER_CCD_COLUMNS` in the
        table.
    transit_columns : sequence of str, optional
        Scalar (per-transit) columns to repeat for every CCD. Default: all columns that
        are not per-CCD.
    drop_sm : bool, optional
        Leave out the Sky Mapper (index 0).
    drop_missing : bool, optional
        Leave out CCDs without a finite ``centroid_pos_al`` (e.g., AF9 on CCD row 4).

    Returns
    -------
    dict
        1-D arrays: the requested columns, plus ``ccd_index`` (0 for SM, 1--9 for
        AF1--AF9), ``strip`` (the name, see :data:`STRIP_NAMES`), and ``fov`` (1
        preceding, 2 following) and ``ccd_row`` (1--7) from ``transit_id``. Convert it
        with ``astropy.table.Table(out)``, ``pyarrow.table(out)``, or
        ``pandas.DataFrame(out)``.
    """
    tbl = _as_table(tbl)
    names = _colnames(tbl)
    if transit_columns is None:
        transit_columns = [c for c in names if not _is_per_ccd(tbl, c)]
    ccd_cols = [c for c in (ccd_columns or PER_CCD_COLUMNS) if c in names]
    need_pos = drop_missing and "centroid_pos_al" in names
    arrs = ccd_arrays(tbl, [*ccd_cols, "centroid_pos_al"] if need_pos else ccd_cols)
    n = len(tbl)
    width = next(iter(arrs.values())).shape[1] if arrs else len(STRIP_NAMES)
    mask = np.ones((n, width), dtype=bool)
    if drop_sm:
        mask[:, 0] = False
    if need_pos:
        mask &= np.isfinite(arrs["centroid_pos_al"])
    rows, cols = np.nonzero(mask)

    out: dict[str, npt.NDArray[Any]] = {}
    for c in transit_columns:
        out[c] = _scalar_column(tbl, c)[rows]
    dec = decode_transit_id(_scalar_column(tbl, "transit_id"))
    out["fov"] = dec["fov"][rows].astype(np.int8)
    out["ccd_row"] = dec["ccd_row"][rows].astype(np.int8)
    out["ccd_index"] = cols.astype(np.int8)
    out["strip"] = STRIP_NAMES[cols]
    for c in ccd_cols:
        out[c] = arrs[c][rows, cols]
    return out
