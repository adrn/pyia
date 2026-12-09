"""Select *Gaia* epoch (per-transit) radial velocities.

DR4 publishes one radial velocity per RVS transit in ``rvs_epoch_parameters_single``
(for single-lined sources). Epoch RVs exist only for bright sources,
``external_apparent_grvs`` (G_RVS,ext) ≤ 14: fainter sources have rows, but with a null
``radial_velocity`` and only bit 11 of ``rv_invalid_reason`` set. To find the sources
with epoch RVs, use the ``has_epoch_rvs`` column of ``all_source_flags`` (a class from
0 to 3), not ``has_epoch_rv``, which is broken in DR4.

Each epoch has a boolean ``rv_validity_flag`` and an integer bitmask,
``rv_invalid_reason`` (int64), with one bit per reason (see
:data:`RV_INVALID_REASON_BITS`). Most invalidations were applied in post-processing,
after the epochs were combined: in DR4, only bits 8 (bright neighbour), 15 (duplicated
transit) and 62 (assumed SB2) removed a transit from the combined RV
(the data model also lists bit 3, emission lines). So ``rv_validity_flag`` is often
too strict for the science of a single star, and :func:`select_rv_epochs` offers two
policies:

* ``"hard"`` drops only the epochs whose RV is broken (:data:`RV_HARD_BITS`) or absurd,
  and keeps the post-processing outliers (bit 9, :data:`RV_OUTLIER_BIT`, set for
  roughly ``rv_outlier_probability`` ≳ 0.63). Keep the outliers for binaries with
  semi-amplitudes K ≳ tens of km/s, whose real excursions they include; drop them
  (``drop_outliers=True``) for sources with K ≪ sigma_RV, e.g. planet hosts.
* ``"dpac_valid"`` keeps only the epochs with ``rv_invalid_reason == 0``. The
  source-level bits 1, 13 and 62 (:data:`RV_SOURCE_BITS`) were not propagated to the
  epochs of ~36.7k potential SB2s (DPACP-241), so pass the source-level
  ``all_source_rvs.rv_invalid_reason`` to drop those sources' epochs too.

For example::

    from pyia import io, rv

    tbl = rv.epoch_rvs(
        io.read_table("rvs_epoch_parameters_single", source_id=source_ids),
        valid_only=False,
    )
    ok = rv.select_rv_epochs(tbl["radial_velocity"], tbl["rv_invalid_reason"])
    tbl = tbl[ok]

Release-specific values are dicts keyed by data release (only ``"DR4"`` has epoch RVs),
and the functions that use them take a ``release`` keyword argument.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import astropy.units as u
import numpy as np
import numpy.typing as npt
import pyarrow as pa
from astropy.table import Table

from pyia._releases import LATEST_RELEASE, _check_release
from pyia.data import GaiaData

__all__ = [
    "RV_HARD_BITS",
    "RV_INVALID_REASON_BITS",
    "RV_OUTLIER_BIT",
    "RV_SOURCE_BITS",
    "epoch_rvs",
    "rv_bitmask",
    "select_rv_epochs",
]

#: The documented bits of the epoch ``rv_invalid_reason`` bitmask, keyed by release.
RV_INVALID_REASON_BITS: dict[str, dict[int, str]] = {
    "DR4": {
        1: "Hot star",
        3: "Emission lines detected",
        6: "Too large uncertainty (radial_velocity_error > 1000 km/s)",
        8: "Contamination by a bright neighbour",
        9: "Too high probability of being an outlier",
        10: "Significant scan angle signal",
        11: "The pipeline did not provide a radial velocity",
        12: "Excessive standard deviation in the epoch radial velocities",
        13: "Template mismatch",
        14: "Large discrepancy between two methods",
        15: "Duplicated transit",
        16: "Only one valid transit remaining after post-processing",
        17: "No atmospheric parameters associated with the star",
        62: "Other reasons (rv_assumed_sb2 is True)",
    },
}

#: ``rv_invalid_reason`` bits that mark a broken epoch RV, keyed by release. For DR4
#: (DPACP-240/241): 6 error > 1000 km/s, 8 contamination by a bright neighbour, 11 no
#: value, 13 template mismatch, 15 duplicated transit, 62 assumed SB2. The outlier bit
#: (:data:`RV_OUTLIER_BIT`, set for ~50% of finite DR4 epochs) is deliberately not
#: included, because it can remove the large excursions of real high-K binaries.
RV_HARD_BITS: dict[str, tuple[int, ...]] = {"DR4": (6, 8, 11, 13, 15, 62)}

#: Source-level ``all_source_rvs.rv_invalid_reason`` bits that were not propagated to
#: the epochs of some sources, keyed by release. In DR4, bits 1 (hot star), 13
#: (template mismatch) and 62 (assumed SB2) are missing from the epochs of ~36.7k
#: potential SB2s (DPACP-241).
RV_SOURCE_BITS: dict[str, tuple[int, ...]] = {"DR4": (1, 13, 62)}

#: The post-processing outlier bit of ``rv_invalid_reason``, keyed by release. In DR4,
#: bit 9 is set for roughly ``rv_outlier_probability`` ≳ 0.63.
RV_OUTLIER_BIT: dict[str, int] = {"DR4": 9}

# Units of the DR4 columns, assumed when a column has no (recognized) unit
_TIME_UNIT = u.day
_RV_UNIT = u.km / u.s


def _release_value(values: dict[str, Any], release: str) -> Any:
    name = _check_release(release)
    if name not in values:
        msg = (
            f"No epoch radial velocity bits for Gaia {name}: known for "
            f"{', '.join(values)}"
        )
        raise ValueError(msg)
    return values[name]


def rv_bitmask(bits: Iterable[int]) -> int:
    """Return the integer mask with the given ``rv_invalid_reason`` bits set.

    Parameters
    ----------
    bits : iterable of int
        Bit indices, 0-based (e.g. ``RV_HARD_BITS["DR4"]``).

    Returns
    -------
    mask : int
        ``sum(1 << b for b in bits)``, e.g. for ``(invalid_reason & mask) != 0``.
    """
    return sum(1 << int(b) for b in set(bits))


def _plain(x: Any, fill: Any) -> npt.NDArray[Any]:
    """A plain numpy array of a column (pyarrow, astropy, masked or not), with nulls
    replaced by ``fill`` and units dropped."""
    if isinstance(x, (pa.Array, pa.ChunkedArray)):
        x = x.fill_null(fill).to_numpy(zero_copy_only=False)
    if isinstance(x, np.ma.MaskedArray):  # including astropy MaskedColumn
        x = x.filled(fill)
    if isinstance(x, u.Quantity):
        x = x.value
    return np.array(x)


def _invalid_reason(x: Any) -> npt.NDArray[np.int64]:
    """``rv_invalid_reason`` as int64, with nulls (masked, pyarrow null or the -1 fill
    of pyia's unmasked columns) as 0."""
    a = _plain(x, 0).astype(np.int64)
    # pyia fills null integers with -1 when it drops a mask (e.g. GaiaData attribute
    # access). No release sets bit 63, so negative values can only be nulls.
    return np.where(a < 0, 0, a)


def _float_column(x: Any, unit: u.UnitBase) -> npt.NDArray[np.float64]:
    """A float column in ``unit`` (assumed if it has none), with nulls as NaN."""
    col_unit = getattr(x, "unit", None)
    a = _plain(x, np.nan).astype(np.float64)
    if isinstance(col_unit, u.UnitBase) and not isinstance(
        col_unit, u.UnrecognizedUnit
    ):
        a = col_unit.to(unit, a)
    return np.asarray(a, dtype=np.float64)


def _int_column(x: Any) -> npt.NDArray[np.int64]:
    return _plain(x, -1).astype(np.int64)


def _bool_column(x: Any) -> npt.NDArray[np.bool_]:
    return _plain(x, False).astype(bool)


def epoch_rvs(tbl: Any, valid_only: bool = True) -> Table:
    """Return the per-transit radial velocities of ``rvs_epoch_parameters_single`` rows.

    Rows with a non-finite (or null) RV, RV error or time are dropped: epoch RVs exist
    only for G_RVS,ext ≤ 14, so most rows of the table have none. The rest are sorted by
    ``source_id`` and then time.

    Parameters
    ----------
    tbl : `~astropy.table.Table`, `pyarrow.Table` or `~pyia.GaiaData`
        Rows of DR4 ``rvs_epoch_parameters_single``, e.g. from
        :func:`pyia.io.read_table`, with at least the columns ``source_id``,
        ``transit_id``, ``obs_time_rv``, ``radial_velocity``,
        ``radial_velocity_error``, ``rv_validity_flag`` and ``rv_invalid_reason``.
        Columns without units are assumed to be in days and km/s.
    valid_only : bool, optional
        Keep only rows with ``rv_validity_flag`` True. Many invalidations were applied
        after the epochs were combined, so consider ``valid_only=False`` with
        :func:`select_rv_epochs` before discarding data for a specific star.

    Returns
    -------
    rvs : `~astropy.table.Table`
        With columns ``source_id`` and ``transit_id`` (int64), ``obs_time_rv``
        (float64, days since J2010.0 TCB, i.e. BJD(TCB) - 2455197.5: convert with
        :func:`pyia.gaia_time`), ``radial_velocity`` and ``radial_velocity_error``
        (float64, km/s), ``rv_validity_flag`` (bool; null is False) and
        ``rv_invalid_reason`` (int64; null is 0).
    """
    if isinstance(tbl, GaiaData):
        tbl = tbl.load().data

    out = Table()
    out["source_id"] = _int_column(tbl["source_id"])
    out["transit_id"] = _int_column(tbl["transit_id"])
    out["obs_time_rv"] = _float_column(tbl["obs_time_rv"], _TIME_UNIT) * _TIME_UNIT
    for name in ("radial_velocity", "radial_velocity_error"):
        out[name] = _float_column(tbl[name], _RV_UNIT) * _RV_UNIT
    out["rv_validity_flag"] = _bool_column(tbl["rv_validity_flag"])
    out["rv_invalid_reason"] = _invalid_reason(tbl["rv_invalid_reason"])

    keep = np.ones(len(out), dtype=bool)
    for name in ("obs_time_rv", "radial_velocity", "radial_velocity_error"):
        keep &= np.isfinite(out[name].value)
    if valid_only:
        keep &= out["rv_validity_flag"]
    out = out[keep]

    order = np.lexsort((out["obs_time_rv"].value, out["source_id"]))
    return out[order]


def select_rv_epochs(
    rv: Any,
    invalid_reason: Any,
    policy: str = "hard",
    max_abs_rv: float = 1000.0,
    source_invalid_reason: Any = None,
    *,
    drop_outliers: bool = False,
    release: str = LATEST_RELEASE,
) -> npt.NDArray[np.bool_]:
    """Return a boolean mask of the epoch radial velocities to use (e.g. to fit).

    Epochs with a non-finite RV are never selected.

    Parameters
    ----------
    rv : array-like or `~astropy.units.Quantity`
        The epoch ``radial_velocity``, in km/s if it has no unit.
    invalid_reason : array-like
        The epoch ``rv_invalid_reason`` integer bitmask. Nulls (masked or pyarrow null
        values, or the -1 that pyia fills them with when it drops a mask) count as 0.
    policy : {"hard", "dpac_valid"}, optional
        ``"hard"`` drops epochs with any of :data:`RV_HARD_BITS` set or
        ``|rv| > max_abs_rv``, and keeps the post-processing outliers
        (:data:`RV_OUTLIER_BIT`) unless ``drop_outliers``. ``"dpac_valid"`` keeps only
        epochs with ``invalid_reason == 0``, and also drops every epoch whose
        ``source_invalid_reason`` has any of :data:`RV_SOURCE_BITS` set.
    max_abs_rv : float, optional
        The largest ``|rv|`` kept by the ``"hard"`` policy, in km/s.
    source_invalid_reason : array-like, optional
        The source-level ``all_source_rvs.rv_invalid_reason`` of each epoch's source
        (a scalar or one value per epoch; nulls count as 0). Only used by the
        ``"dpac_valid"`` policy: in DR4, bits 1, 13 and 62 were not propagated to the
        epochs of ~36.7k potential SB2s (DPACP-241).
    drop_outliers : bool, optional
        For the ``"hard"`` policy, also drop the post-processing outliers (bit 9 in
        DR4, roughly ``rv_outlier_probability`` ≳ 0.63). Do this for sources with a
        semi-amplitude K ≪ sigma_RV (e.g. planet hosts), but not for binaries with
        K ≳ tens of km/s, whose real excursions are often flagged. ``"dpac_valid"``
        drops them anyway.
    release : str, optional
        The data release that defines the bits. Defaults to the latest.

    Returns
    -------
    mask : `~numpy.ndarray`
        A boolean array with the shape of ``rv``.

    Raises
    ------
    ValueError
        If ``policy`` is unknown, or the release is unknown or has no epoch RVs.
    """
    hard_bits = _release_value(RV_HARD_BITS, release)
    source_bits = _release_value(RV_SOURCE_BITS, release)
    outlier_bit = _release_value(RV_OUTLIER_BIT, release)

    rv = _float_column(rv, _RV_UNIT)
    bits = _invalid_reason(invalid_reason)
    ok = np.isfinite(rv)

    if policy == "hard":
        mask = rv_bitmask((*hard_bits, outlier_bit) if drop_outliers else hard_bits)
        with np.errstate(invalid="ignore"):
            ok &= np.abs(rv) <= max_abs_rv
        return np.asarray(ok & ((bits & mask) == 0), dtype=bool)

    if policy == "dpac_valid":
        ok &= bits == 0
        if source_invalid_reason is not None:
            src = _invalid_reason(source_invalid_reason)
            ok &= (src & rv_bitmask(source_bits)) == 0
        return np.asarray(ok, dtype=bool)

    msg = f"Unknown policy {policy!r}: expected 'hard' or 'dpac_valid'"
    raise ValueError(msg)
