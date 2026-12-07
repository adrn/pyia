"""Tests for pyia.rv."""

import os
from typing import Any

import astropy.units as u
import numpy as np
import pyarrow as pa
import pytest
from astropy.table import MaskedColumn, Table

from pyia import GaiaData
from pyia.rv import (
    RV_HARD_BITS,
    RV_INVALID_REASON_BITS,
    RV_OUTLIER_BIT,
    RV_SOURCE_BITS,
    epoch_rvs,
    rv_bitmask,
    select_rv_epochs,
)


def test_rv_bitmask():
    assert rv_bitmask([]) == 0
    assert rv_bitmask([0, 3]) == 0b1001
    assert rv_bitmask((3, 3)) == 8
    assert rv_bitmask(RV_HARD_BITS["DR4"]) == sum(2**b for b in (6, 8, 11, 13, 15, 62))
    assert rv_bitmask([62]) == 2**62
    # The documented bits include all the bits used by the selections
    used = {*RV_HARD_BITS["DR4"], *RV_SOURCE_BITS["DR4"], RV_OUTLIER_BIT["DR4"]}
    assert used <= set(RV_INVALID_REASON_BITS["DR4"])


def test_select_hard():
    b = rv_bitmask
    rv = np.array([10.0, 20.0, 30.0, 40.0, 50.0, 2000.0, np.nan, -999.0])
    bits = np.array([0, b([9]), b([8]), b([62]), b([10, 12]), 0, 0, b([3])])
    ok = select_rv_epochs(rv, bits)
    np.testing.assert_array_equal(ok, [1, 1, 0, 0, 1, 0, 0, 1])
    assert ok.dtype == bool

    ok = select_rv_epochs(rv, bits, drop_outliers=True)
    np.testing.assert_array_equal(ok, [1, 0, 0, 0, 1, 0, 0, 1])

    ok = select_rv_epochs(rv, bits, max_abs_rv=35.0)
    np.testing.assert_array_equal(ok, [1, 1, 0, 0, 0, 0, 0, 0])

    # A Quantity is converted to km/s
    ok = select_rv_epochs(rv * 1000 * u.m / u.s, bits)
    np.testing.assert_array_equal(ok, [1, 1, 0, 0, 1, 0, 0, 1])


def test_select_dpac_valid_and_source_bits():
    b = rv_bitmask
    rv = np.array([1.0, 2.0, 3.0, 4.0, np.nan])
    bits = np.array([0, b([9]), 0, 0, 0])
    ok = select_rv_epochs(rv, bits, policy="dpac_valid")
    np.testing.assert_array_equal(ok, [1, 0, 1, 1, 0])

    # Source-level bits 1, 13, 62 were not propagated to the epochs
    src = np.array([b([1]), 0, b([13]), b([12]), 0])
    ok = select_rv_epochs(rv, bits, policy="dpac_valid", source_invalid_reason=src)
    np.testing.assert_array_equal(ok, [0, 0, 0, 1, 0])
    ok = select_rv_epochs(rv, bits, policy="dpac_valid", source_invalid_reason=b([62]))
    assert not ok.any()

    # The hard policy ignores source-level reasons
    ok = select_rv_epochs(rv, bits, source_invalid_reason=src)
    np.testing.assert_array_equal(ok, [1, 1, 1, 1, 0])


def test_select_null_invalid_reason():
    rv = np.array([1.0, 2.0, 3.0])
    bits = np.ma.MaskedArray([rv_bitmask([8]), 0, 0], mask=[True, False, False])
    np.testing.assert_array_equal(select_rv_epochs(rv, bits), [1, 1, 1])
    np.testing.assert_array_equal(
        select_rv_epochs(rv, bits, policy="dpac_valid"), [1, 1, 1]
    )
    col = MaskedColumn([rv_bitmask([8]), 0, 0], mask=[True, False, True])
    np.testing.assert_array_equal(select_rv_epochs(rv, col), [1, 1, 1])
    arr = pa.array([None, rv_bitmask([8]), None], type=pa.int64())
    np.testing.assert_array_equal(select_rv_epochs(rv, arr), [1, 0, 1])
    # -1: the fill value of null integers in an unmasked pyia table
    np.testing.assert_array_equal(
        select_rv_epochs(rv, [-1, 0, rv_bitmask([62])], policy="dpac_valid"),
        [1, 1, 0],
    )
    src = np.ma.MaskedArray([rv_bitmask([1])] * 3, mask=[True, False, True])
    np.testing.assert_array_equal(
        select_rv_epochs(rv, [0, 0, 0], "dpac_valid", source_invalid_reason=src),
        [1, 0, 1],
    )


def test_select_errors():
    with pytest.raises(ValueError, match="Unknown policy"):
        select_rv_epochs([1.0], [0], policy="nope")
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        select_rv_epochs([1.0], [0], release="DR9")
    with pytest.raises(ValueError, match="No epoch radial velocity bits"):
        select_rv_epochs([1.0], [0], release="DR3")
    np.testing.assert_array_equal(select_rv_epochs([1.0], [0], release="dr4"), [1])


def _epoch_table() -> dict[str, list[Any]]:
    """Rows of a fake rvs_epoch_parameters_single, unsorted, with nulls."""
    return {
        "source_id": [2, 1, 2, 1, 1, 3],
        "transit_id": [20, 11, 21, 10, 12, 30],
        "obs_time_rv": [200.0, 110.0, 100.0, 100.0, np.nan, 50.0],
        "radial_velocity": [5.0, 1.0, 4.0, 2.0, 3.0, np.nan],
        "radial_velocity_error": [0.5, 0.1, 0.4, 0.2, 0.3, 1.0],
        "rv_validity_flag": [True, True, False, True, True, False],
        "rv_invalid_reason": [0, 0, rv_bitmask([9]), None, 0, 2048],
    }


def _check_epoch_rvs(out: Table, valid_only: bool) -> None:
    assert isinstance(out, Table)
    if valid_only:
        np.testing.assert_array_equal(out["source_id"], [1, 1, 2])
        np.testing.assert_array_equal(out["transit_id"], [10, 11, 20])
    else:
        np.testing.assert_array_equal(out["source_id"], [1, 1, 2, 2])
        np.testing.assert_array_equal(out["transit_id"], [10, 11, 21, 20])
        np.testing.assert_array_equal(out["rv_validity_flag"], [1, 1, 0, 1])
        np.testing.assert_array_equal(
            out["rv_invalid_reason"], [0, 0, rv_bitmask([9]), 0]
        )
        np.testing.assert_allclose(out["radial_velocity"], [2.0, 1.0, 4.0, 5.0])
    assert out["obs_time_rv"].unit == u.day
    assert out["radial_velocity"].unit == u.km / u.s
    assert out["radial_velocity_error"].unit == u.km / u.s
    assert out["rv_invalid_reason"].dtype == np.int64
    assert out["rv_validity_flag"].dtype == bool
    assert out.colnames == [
        "source_id",
        "transit_id",
        "obs_time_rv",
        "radial_velocity",
        "radial_velocity_error",
        "rv_validity_flag",
        "rv_invalid_reason",
    ]


@pytest.mark.parametrize("valid_only", [True, False])
def test_epoch_rvs_inputs(valid_only):
    d = _epoch_table()
    pa_tbl = pa.table(d)
    _check_epoch_rvs(epoch_rvs(pa_tbl, valid_only=valid_only), valid_only)

    reason = d.pop("rv_invalid_reason")
    tbl = Table(d)
    tbl["rv_invalid_reason"] = MaskedColumn(
        [0 if x is None else x for x in reason], mask=[x is None for x in reason]
    )
    _check_epoch_rvs(epoch_rvs(tbl, valid_only=valid_only), valid_only)

    g = GaiaData(pa_tbl)
    _check_epoch_rvs(epoch_rvs(g, valid_only=valid_only), valid_only)


def test_epoch_rvs_units():
    tbl = Table(_epoch_table())
    tbl["rv_invalid_reason"] = [0, 0, 0, 0, 0, 0]
    tbl["obs_time_rv"].unit = u.hour
    tbl["radial_velocity"].unit = u.m / u.s
    out = epoch_rvs(tbl)
    np.testing.assert_allclose(out["obs_time_rv"].value, np.array([100, 110, 200]) / 24)
    np.testing.assert_allclose(out["radial_velocity"].value, [0.002, 0.001, 0.005])
    # Units that don't parse are ignored
    tbl["radial_velocity"].unit = u.Unit("km.s**-1.foo", parse_strict="silent")
    np.testing.assert_allclose(epoch_rvs(tbl)["radial_velocity"].value, [2, 1, 5])


def test_epoch_rvs_then_select():
    out = epoch_rvs(pa.table(_epoch_table()), valid_only=False)
    ok = select_rv_epochs(out["radial_velocity"], out["rv_invalid_reason"])
    assert ok.all()
    ok = select_rv_epochs(
        out["radial_velocity"], out["rv_invalid_reason"], drop_outliers=True
    )
    np.testing.assert_array_equal(out["transit_id"][ok], [10, 11, 20])


# A bright (G_RVS < 14) DR4 source with epoch RVs
_REAL_SOURCE_ID = 5821616861650816640  # region A0121, 136 epochs


@pytest.mark.skipif(
    not os.environ.get("PYIA_DR4_ROOT"), reason="needs PYIA_DR4_ROOT (DR4 data)"
)
def test_real_epoch_rvs():
    from pyia.io import read_table

    raw = read_table("rvs_epoch_parameters_single", source_id=[_REAL_SOURCE_ID])
    assert len(raw) > 0
    assert raw["rv_invalid_reason"].dtype == np.int64
    assert raw["rv_validity_flag"].dtype == bool

    out = epoch_rvs(raw, valid_only=False)
    assert 0 < len(out) <= len(raw)
    assert (out["source_id"] == _REAL_SOURCE_ID).all()
    assert np.all(np.diff(out["obs_time_rv"].value) >= 0)
    assert np.isfinite(out["radial_velocity"].value).all()
    assert len(epoch_rvs(raw)) == out["rv_validity_flag"].sum()

    hard = select_rv_epochs(out["radial_velocity"], out["rv_invalid_reason"])
    strict = select_rv_epochs(
        out["radial_velocity"], out["rv_invalid_reason"], policy="dpac_valid"
    )
    assert hard.sum() > 0
    assert np.all(hard[strict])  # dpac_valid selects a subset of hard
