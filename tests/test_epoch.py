"""Tests for pyia.epoch and the CCD-level options of GaiaData.average_transits()."""

import os
from typing import Any

import astropy.units as u
import numpy as np
import pyarrow as pa
import pytest
from astropy.table import Table

from pyia import GaiaData, epoch


def _tbl(n: int = 2000, seed: int = 0) -> pa.Table:
    """Synthetic epoch_astrometry rows: n transits of 2 sources, FoV 2, CCD row 3."""
    rng = np.random.default_rng(seed)
    sig = rng.uniform(0.1, 1.0, (n, 10))
    pos = rng.normal(0, 1, (n, 1)) + rng.normal(0, sig)
    pos[0, :] = np.nan  # a transit without centroids
    tid = (np.arange(n, dtype=np.int64) << 17) | (1 << 15) | (3 << 12)
    t = np.arange(n, dtype=np.int64)[:, None] * 10**12
    t = t + np.arange(10, dtype=np.int64) * 4_850_000_000
    return pa.table(
        {
            "source_id": np.repeat([1, 2], n // 2),
            "transit_id": tid,
            "centroid_pos_al": pa.array(list(pos), pa.list_(pa.float64())),
            "centroid_pos_error_al": pa.array(
                list(sig.astype(np.float32)), pa.list_(pa.float32())
            ),
            "used_by_agis_al": pa.array([[True] * 10] * n, pa.list_(pa.bool_())),
            "obs_time_tcb": pa.array(list(t), pa.list_(pa.int64())),
            "gates": pa.array([[12] + [0] * 9] * n, pa.list_(pa.int32())),
        }
    )


def _val(g: GaiaData, name: str) -> Any:
    """The values of a GaiaData column, without the unit."""
    return np.asarray(g.data[name])


def _astropy(t: pa.Table) -> Table:
    """The astropy Table that pyia.io.read_table would give for a pyarrow table."""
    return GaiaData(t).data


# --- pyia.epoch -----------------------------------------------------------------


def test_list_to_2d() -> None:
    col = pa.array([[1.0, 2.0], None, [3.0, None, 5.0]], pa.list_(pa.float64()))
    out = epoch.list_to_2d(col)
    assert out.shape == (3, 3)
    assert np.array_equal(out, [[1, 2, np.nan], [np.nan] * 3, [3, np.nan, 5]], True)
    assert epoch.list_to_2d(col, width=2).shape == (3, 2)

    b = epoch.list_to_2d(pa.array([[True], [None, True]], pa.list_(pa.bool_())))
    assert b.dtype == bool
    assert b.tolist() == [[True, False], [False, True]]

    i = epoch.list_to_2d(pa.chunked_array([pa.array([[1, 2], [3]])]), fill=-1)
    assert i.dtype == np.int64
    assert i.tolist() == [[1, 2], [3, -1]]


def test_ccd_arrays_width_from_data() -> None:
    t = _tbl(4)
    a = epoch.ccd_arrays(t, ["centroid_pos_al", "gates", "obs_time_tcb"])
    assert a["centroid_pos_al"].shape == (4, 10)
    assert a["gates"].dtype == np.int32
    assert a["obs_time_tcb"].dtype == np.int64

    # The width comes from the data, not a constant: 8-CCD lists give 8 columns
    short = pa.table({"x": pa.array([[1.0] * 8, [2.0] * 7], pa.list_(pa.float64()))})
    assert epoch.ccd_arrays(short, ["x"])["x"].shape == (2, 8)

    # Same arrays from an astropy table (2-D columns) and from GaiaData
    for tbl in (_astropy(t), GaiaData(t)):
        b = epoch.ccd_arrays(tbl, ["centroid_pos_al", "gates", "obs_time_tcb"])
        for c in a:
            assert np.array_equal(a[c], b[c], equal_nan=True)
            assert a[c].dtype == b[c].dtype


def test_ccd_arrays_ragged_astropy() -> None:
    # Ragged lists stay object columns in astropy: they are padded like pyarrow lists
    col = np.empty(2, dtype=object)
    col[0] = np.array([1.0, 2.0, 3.0])
    col[1] = np.array([4.0])
    out = epoch.ccd_arrays(Table({"centroid_pos_al": col}), ["centroid_pos_al"])
    expected = np.array([[1, 2, 3], [4, np.nan, np.nan]])
    assert np.array_equal(out["centroid_pos_al"], expected, equal_nan=True)


@pytest.mark.parametrize("kind", ["arrow", "astropy"])
def test_within_transit_residuals_are_unit_normal(kind: str) -> None:
    t = _tbl()
    r = epoch.within_transit_residuals(t if kind == "arrow" else _astropy(t))
    assert not r["good"][:, 0].any()  # SM never used
    assert r["n_good"][0] == 0
    z = r["z"][r["good"]]
    assert abs(np.std(z) - 1) < 0.03
    assert abs(np.std(r["z_loo"][r["good"]]) - 1) < 0.03


@pytest.mark.parametrize("kind", ["arrow", "astropy"])
def test_explode_ccd(kind: str) -> None:
    t = _tbl(10)
    out = epoch.explode_ccd(t if kind == "arrow" else _astropy(t))
    assert len(out["strip"]) == 9 * 10  # first transit dropped (all NaN)
    assert set(out["fov"]) == {2}
    assert set(out["ccd_row"]) == {3}
    assert out["gates"][out["strip"] == "SM"].tolist() == [12] * 9
    assert set(out["source_id"]) == {1, 2}
    assert "centroid_pos_al" in out

    out = epoch.explode_ccd(t, drop_sm=True, drop_missing=False)
    assert len(out["strip"]) == 9 * 10
    assert "SM" not in set(out["strip"])


def test_transit_matrix() -> None:
    t = _tbl(50)
    # transit 1: no AGIS-used CCD -> AF median reference; transit 2: one huge outlier
    used = np.ones((50, 10), bool)
    used[1] = False
    t = t.set_column(
        t.schema.get_field_index("used_by_agis_al"),
        "used_by_agis_al",
        pa.array(list(used), pa.list_(pa.bool_())),
    )
    pos = epoch.ccd_arrays(t, ["centroid_pos_al"])["centroid_pos_al"]
    pos[2, 5] = 1e10
    t = t.set_column(
        t.schema.get_field_index("centroid_pos_al"),
        "centroid_pos_al",
        pa.array(list(pos), pa.list_(pa.float64())),
    )

    m = epoch.transit_matrix(t, transit_columns=["source_id"], ccd_columns=["gates"])
    assert m["resid"].shape == (50, 10)
    assert m["gates"].shape == (50, 10)
    assert m["ref_kind"].tolist()[:3] == [-1, 1, 0]
    assert (m["ref_kind"][3:] == 0).all()
    assert np.isnan(m["resid"][0]).all()
    assert m["time"][0] == np.iinfo(np.int64).min
    assert np.isclose(m["ref"][1], np.median(pos[1, 1:]))
    assert not m["valid"][2, 5]
    assert np.isnan(m["resid"][2, 5])
    # weighted AF residuals sum to zero where the weighted mean is the reference
    w = np.where(m["good"], 1 / m["sigma"] ** 2, 0)
    wr = np.nansum(w * np.where(m["good"], m["resid"], 0), axis=1)
    assert np.allclose(wr[3:], 0, atol=1e-9)
    # CCD times: 4.85 s apart, centred on the transit mean
    assert np.allclose(m["dt"][3], (np.arange(10) - 4.5) * 4.85)

    # The same from an astropy table
    m2 = epoch.transit_matrix(
        _astropy(t), transit_columns=["source_id"], ccd_columns=["gates"]
    )
    for k in ("ref", "ref_kind", "time", "resid", "z", "dt", "gates"):
        assert np.array_equal(m[k], m2[k], equal_nan=True)


def test_transit_reference() -> None:
    x = np.array(
        [[0.0, 1.0, 3.0, np.nan] + [np.nan] * 6, [0.0, 1.0, 5.0, 9.0] + [np.nan] * 6]
    )
    err = np.ones((2, 10))
    used = np.zeros((2, 10), bool)
    used[0, :3] = True  # SM ignored -> mean of AF1, AF2
    r = epoch.transit_reference(x, err, used)
    assert r[0] == 2.0
    assert r[1] == 5.0  # nothing used: AF median
    err[0, 2] = 0.5  # weights 1, 4
    assert np.isclose(epoch.transit_reference(x, err, used)[0], (1 + 4 * 3) / 5)
    assert not used[1].any()  # the input is not changed


# --- GaiaData.average_transits() options ------------------------------------------


def _epoch_table(n_ccd: int = 10) -> Table:
    """3 transits of 2 sources, with simple values to check by hand."""
    pos = np.ones((3, n_ccd))
    pos[0, 1:4] = np.nan  # 7 usable CCDs, including the SM
    pos[1] = np.arange(n_ccd, dtype=float)
    pos[2, 4:] = np.nan  # 4 usable CCDs
    # FoV 1, row 4; FoV 2, row 1; FoV 2, row 7
    tid = np.array(
        [
            (10 << 17) | (0 << 15) | (4 << 12),
            (20 << 17) | (1 << 15) | (1 << 12),
            (30 << 17) | (1 << 15) | (7 << 12),
        ]
    )
    return Table(
        {
            "source_id": [1, 1, 2],
            "transit_id": tid,
            "centroid_pos_al": pos * u.mas,
            "centroid_pos_error_al": np.ones((3, n_ccd)) * u.mas,
            "scan_pos_angle": np.zeros((3, n_ccd)) * u.deg,
            "obs_time_tcb": np.arange(3 * n_ccd, dtype=np.int64).reshape(3, n_ccd),
            "used_by_agis_al": np.ones((3, n_ccd), dtype=bool),
            "parallax_factor_al": np.array([0.5, -1.0, 2.0], dtype=np.float32),
        }
    )


def _old_average_transits(
    tbl: Table,
    ccd_mask: str,
    clip_sigma: float | None,
    drop_sm: bool,
    max_abs_al: float,
) -> tuple[Any, Any, dict[str, Any]]:
    """The algorithm of average_transits() before the new options, for comparison."""
    pos = np.asarray(tbl["centroid_pos_al"], dtype=float)
    err = np.asarray(tbl["centroid_pos_error_al"], dtype=float)
    t = np.asarray(tbl["obs_time_tcb"], dtype=float)
    psi = np.deg2rad(np.asarray(tbl["scan_pos_angle"], dtype=float))
    m = np.array(tbl[ccd_mask], dtype=bool)
    with np.errstate(invalid="ignore"):
        m &= np.isfinite(pos) & (np.abs(pos) < max_abs_al)
        m &= np.isfinite(err) & (err > 0) & np.isfinite(t) & np.isfinite(psi)
    if drop_sm:
        m[:, 0] = False
    if clip_sigma is not None:
        rows = m.sum(axis=1) >= 3
        x = np.where(m[rows], pos[rows], np.nan)
        med = np.nanmedian(x, axis=1, keepdims=True)
        mad = 1.4826 * np.nanmedian(np.abs(x - med), axis=1, keepdims=True)
        m[rows] &= np.abs(pos[rows] - med) <= clip_sigma * mad
    keep = m.any(axis=1)
    m, pos, err, t, psi = (a[keep] for a in (m, pos, err, t, psi))
    w = np.where(m, err, np.inf) ** -2
    pos = np.where(m, pos, 0.0)
    wsum = w.sum(axis=1)

    def total(x: Any) -> Any:
        return np.where(m, x, 0.0).sum(axis=1)

    return (
        keep,
        m,
        {
            "centroid_pos_al": total(w * pos) / wsum,
            "centroid_pos_error_al": wsum**-0.5,
            "obs_time_tcb": total(t) / m.sum(axis=1),
            "scan_pos_angle": np.rad2deg(
                np.arctan2(total(np.sin(psi)), total(np.cos(psi)))
            ),
        },
    )


@pytest.mark.parametrize(
    "kw", [{}, {"clip_sigma": 3.0}, {"drop_sm": True, "max_abs_al": 2.5}]
)
def test_average_transits_default_unchanged(kw: dict[str, Any]) -> None:
    rng = np.random.default_rng(42)
    n = 300
    pos = rng.normal(0, 1, (n, 10))
    pos[rng.random((n, 10)) < 0.1] = np.nan
    pos[rng.random((n, 10)) < 0.02] = 1e10
    err = rng.uniform(0.1, 1, (n, 10))
    used = rng.random((n, 10)) < 0.8
    tbl = Table(
        {
            "source_id": np.arange(n),
            "transit_id": np.arange(n) << 17,
            "centroid_pos_al": pos * u.mas,
            "centroid_pos_error_al": err * u.mas,
            "scan_pos_angle": rng.uniform(0, 360, (n, 10)) * u.deg,
            "obs_time_tcb": rng.integers(0, 10**17, (n, 10)),
            "used_by_agis_al": used,
            "parallax_factor_al": rng.normal(size=n),
        }
    )
    opts = {"clip_sigma": None, "drop_sm": False, "max_abs_al": 1e6} | kw
    keep, m, expected = _old_average_transits(tbl, "used_by_agis_al", **opts)

    tr = GaiaData(tbl).average_transits(**kw)
    tr_explicit = GaiaData(tbl).average_transits(
        **opts, min_ccd=1, add_transit_info=False, parallax_bias=None
    )
    for out in (tr, tr_explicit):
        assert out.colnames == [*tbl.colnames, "ccd_mask"]
        assert np.array_equal(out.source_id, tbl["source_id"][keep])
        assert np.array_equal(out.ccd_mask, m)
        for c, val in expected.items():
            assert np.array_equal(np.asarray(out.data[c]), val)  # bit-for-bit
    assert np.array_equal(tr.ccd_mask, tr_explicit.ccd_mask)


def test_average_transits_min_ccd() -> None:
    g = GaiaData(_epoch_table())
    assert len(g.average_transits()) == 3
    assert len(g.average_transits(min_ccd=0)) == 3
    # transit 0 has 7 finite CCDs, transit 1 has 10, transit 2 has 4
    assert list(g.average_transits(min_ccd=5).transit_id) == list(
        g.data["transit_id"][:2]
    )
    # counted after drop_sm: transit 0 has 6 AF CCDs
    assert len(g.average_transits(min_ccd=7)) == 2
    assert len(g.average_transits(min_ccd=7, drop_sm=True)) == 1
    # and after clipping: a 100 mas outlier in transit 2 leaves 3 CCDs
    tbl = _epoch_table()
    tbl["centroid_pos_al"][2, 1] = 100.0
    g = GaiaData(tbl)
    assert len(g.average_transits(min_ccd=4)) == 3
    assert len(g.average_transits(min_ccd=4, clip_sigma=3)) == 2


def test_average_transits_transit_info() -> None:
    g = GaiaData(_epoch_table())
    tr = g.average_transits(add_transit_info=True, drop_sm=True)
    assert tr.fov.tolist() == [1, 2, 2]
    assert tr.ccd_row.tolist() == [4, 1, 7]
    assert tr.n_ccd.tolist() == [6, 9, 3]
    assert np.array_equal(tr.n_ccd, tr.ccd_mask.sum(axis=1))
    assert "fov" not in g.average_transits().colnames


def test_average_transits_ccd_width_from_shape() -> None:
    # 6 CCDs per transit instead of 10
    tr = GaiaData(_epoch_table(n_ccd=6)).average_transits(add_transit_info=True)
    assert tr.ccd_mask.shape == (3, 6)
    assert tr.n_ccd.tolist() == [3, 6, 4]
    assert np.isclose(_val(tr, "centroid_pos_al")[1], np.mean(np.arange(6)))


def test_average_transits_parallax_bias() -> None:
    g = GaiaData(_epoch_table())
    raw = g.average_transits()
    pf = np.array([0.5, -1.0, 2.0])

    # A scalar: pos - pf * bias, for every CCD and so for the mean
    tr = g.average_transits(parallax_bias=0.2)
    assert np.allclose(
        _val(tr, "centroid_pos_al"), _val(raw, "centroid_pos_al") - pf * 0.2
    )
    # by hand: transit 0 has all CCDs at 1 mas -> 1 - 0.5 * 0.2 = 0.9 mas
    assert np.isclose(_val(tr, "centroid_pos_al")[0], 0.9)
    # transit 1: mean(0..9) = 4.5 -> 4.5 + 1.0 * 0.2 = 4.7 mas
    assert np.isclose(_val(tr, "centroid_pos_al")[1], 4.7)
    # errors are unchanged
    assert np.array_equal(tr.centroid_pos_error_al, raw.centroid_pos_error_al)

    # A quantity is converted to the unit of centroid_pos_al
    tr = g.average_transits(parallax_bias=200 * u.uas)
    assert np.isclose(_val(tr, "centroid_pos_al")[0], 0.9)

    # An array aligned with the rows
    bias = np.array([0.2, 0.2, -0.1])
    tr = g.average_transits(parallax_bias=bias)
    assert np.allclose(
        _val(tr, "centroid_pos_al"), _val(raw, "centroid_pos_al") - pf * bias
    )
    assert np.isclose(_val(tr, "centroid_pos_al")[2], 1 + 2.0 * 0.1)

    # A column of the table, by name or with True (the release's column)
    tbl = _epoch_table()
    tbl["tentative_parallax_bias"] = bias * u.mas
    tbl["my_bias"] = bias
    for b in (True, "tentative_parallax_bias", "my_bias"):
        tr = GaiaData(tbl).average_transits(parallax_bias=b)
        assert np.allclose(
            _val(tr, "centroid_pos_al"), _val(raw, "centroid_pos_al") - pf * bias
        )

    # A source table (e.g. gaia_source rows), matched on source_id
    src = Table(
        {
            "source_id": [2, 1, 3],
            "tentative_parallax_bias": [-0.1, 0.2, 99.0] * u.mas,
        }
    )
    src_arrow = pa.table({"source_id": [2, 1], "tentative_parallax_bias": [-0.1, 0.2]})
    for s in (src, GaiaData(src), src_arrow):
        tr = g.average_transits(parallax_bias=s)
        assert np.allclose(
            _val(tr, "centroid_pos_al"), _val(raw, "centroid_pos_al") - pf * bias
        )

    # Errors
    with pytest.raises(ValueError, match="not in parallax_bias"):
        g.average_transits(parallax_bias=src[:1])
    with pytest.raises(ValueError, match="all_source_astrometry"):
        g.average_transits(parallax_bias=True)
    with pytest.raises(ValueError, match="No parallax bias column"):
        GaiaData(tbl).average_transits(parallax_bias=True, release="DR3")

    # NaN bias: the row is dropped
    tr = g.average_transits(parallax_bias=np.array([0.2, np.nan, 0.0]))
    assert len(tr) == 2


# --- real DR4 data ------------------------------------------------------------------

DR4_ROOT = os.environ.get("PYIA_DR4_ROOT")
SOURCE_ID = 5821466159821506816


def _transit_average_astrometry(tbl: Table) -> dict[str, Any]:
    """Re-implementation of gaia_dr4_helpers.epoch.transit_average_astrometry
    (drop_sm=True, require_agis=True, max_abs_al=1e6), returning per-transit arrays in
    the row order of tbl, for the transits with at least one good CCD."""
    pos = np.asarray(tbl["centroid_pos_al"], dtype=float)
    err = np.asarray(tbl["centroid_pos_error_al"], dtype=float)
    t_ns = np.asarray(tbl["obs_time_tcb"], dtype=float)
    psi = np.deg2rad(np.asarray(tbl["scan_pos_angle"], dtype=float))
    with np.errstate(invalid="ignore"):
        good = np.isfinite(pos) & np.isfinite(err) & (err > 0)
        good &= (np.abs(pos) < 1e6) & np.isfinite(t_ns) & np.isfinite(psi)
    good &= np.asarray(tbl["used_by_agis_al"], dtype=bool)
    good[:, 0] = False  # AF CCDs only

    w = np.where(good, 1.0 / np.where(good, err, 1.0) ** 2, 0.0)
    wsum = w.sum(axis=1)
    n_ccd = good.sum(axis=1)
    ok = n_ccd > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        out = {
            "transit_id": np.asarray(tbl["transit_id"]),
            "pos_al": np.where(good, w * pos, 0.0).sum(axis=1) / wsum,
            "pos_al_err": 1.0 / np.sqrt(wsum),
            "t_ns": np.where(good, t_ns, 0.0).sum(axis=1) / n_ccd,
            "scan_angle": np.rad2deg(
                np.arctan2(
                    np.where(good, np.sin(psi), 0).sum(1),
                    np.where(good, np.cos(psi), 0).sum(1),
                )
            ),
            "n_ccd": n_ccd,
        }
    return {k: v[ok] for k, v in out.items()}


@pytest.fixture(scope="module")
def dr4_epoch() -> Table:
    if not DR4_ROOT:
        pytest.skip("PYIA_DR4_ROOT is not set")
    from pyia import io

    tbl = io.read_table("epoch_astrometry", source_id=[SOURCE_ID], root=DR4_ROOT)
    assert len(tbl) > 0
    return tbl


def test_dr4_average_transits_matches_reference(dr4_epoch: Table) -> None:
    tbl = dr4_epoch
    assert tbl["centroid_pos_al"].ndim == 2
    assert tbl["parallax_factor_al"].ndim == 1  # one value per transit
    assert "tentative_parallax_bias" not in tbl.colnames

    ref = _transit_average_astrometry(tbl)
    tr = GaiaData(tbl).average_transits(drop_sm=True, add_transit_info=True)
    assert np.array_equal(tr.transit_id, ref["transit_id"])
    assert np.allclose(_val(tr, "centroid_pos_al"), ref["pos_al"], rtol=0, atol=1e-9)
    assert np.allclose(_val(tr, "centroid_pos_error_al"), ref["pos_al_err"], rtol=1e-12)
    assert np.allclose(_val(tr, "obs_time_tcb"), ref["t_ns"], rtol=0, atol=1.0)
    dpsi = (_val(tr, "scan_pos_angle") - ref["scan_angle"] + 180) % 360 - 180
    assert np.allclose(dpsi, 0, atol=1e-9)
    assert np.array_equal(tr.n_ccd, ref["n_ccd"])
    assert set(np.unique(tr.fov)) <= {1, 2}


def test_dr4_parallax_bias(dr4_epoch: Table) -> None:
    from pyia import io

    gs = io.read_table(
        "gaia_source",
        source_id=[SOURCE_ID],
        columns=["source_id", "tentative_parallax_bias"],
        root=DR4_ROOT,
    )
    bias = float(gs["tentative_parallax_bias"][0])
    g = GaiaData(dr4_epoch)
    raw = g.average_transits(drop_sm=True)
    tr = g.average_transits(drop_sm=True, parallax_bias=gs)
    pf = np.asarray(raw.data["parallax_factor_al"], dtype=float)
    assert np.allclose(
        _val(tr, "centroid_pos_al"), _val(raw, "centroid_pos_al") - pf * bias, atol=1e-9
    )


def test_ccd_arrays_int64_with_nulls_is_exact():
    """Nullable int64 per-CCD columns (e.g. obs_time_tcb, ~3e17 ns) stay exact."""
    big = 300_000_000_000_000_001
    col = pa.array([[big, None, big + 3], None, [1]], type=pa.list_(pa.int64()))
    a = epoch.ccd_arrays(pa.table({"obs_time_tcb": col}), ["obs_time_tcb"])
    t = a["obs_time_tcb"]
    assert t.dtype == np.int64
    assert t[0, 0] == big
    assert t[0, 2] == big + 3
    assert t[0, 1] == np.iinfo(np.int64).min
