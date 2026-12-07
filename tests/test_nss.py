"""Tests for pyia.nss."""

import os
from typing import Any

import numpy as np
import numpy.typing as npt
import pyarrow as pa
import pyarrow.compute as pc
import pytest
from astropy.table import Table

from pyia import GaiaData, nss
from pyia.linalg import cov_from_corr_vector

DR4_ROOT = os.environ.get("PYIA_DR4_ROOT")
needs_dr4 = pytest.mark.skipif(DR4_ROOT is None, reason="PYIA_DR4_ROOT is not set")


# ---- parameter table -------------------------------------------------------------------


def test_parameter_table_release_key():
    assert "DR4" in nss.NSS_PARAMETERS
    assert nss.NSS_PARAMETERS["DR4"]["Orbital"][5:9] == (
        "semi_major_axis",
        "arg_periastron",
        "pos_ascending_node",
        "inclination",
    )
    names, _ = nss.nss_parameter_names("Orbital", release="dr4")
    assert names == list(nss.NSS_PARAMETERS["DR4"]["Orbital"])
    with pytest.raises(KeyError, match="DR3"):
        nss.nss_parameter_names("Orbital", release="DR3")
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        nss.nss_parameter_names("Orbital", release="DR9")


# Parameter counts checked against the bit_index bit counts and correlation lengths of
# the real DR4 data (or, for types not seen there, the data model's bit_index values).
DR4_COUNTS = {
    "AstroSpectroSB1": (14, 32767),
    "AstroSpectroSB2": (15, 65535),
    "EclipsingBinary": (20, 1337408),
    "EclipsingSpectroSB1": (20, 1534016),
    "EclipsingSpectroSB2": (20, 1550400),
    "Orbital": (12, 8191),
    "OrbitalPoorlyConstrained": (12, 8191),
    "OrbitalAlternative": (17, 262143),
    "Pulsation": (6, 111),
    "PulsationScanAngleK1": (8, 447),
    "PulsationScanAngleK12": (10, 1791),
    "SB1": (6, 127),
    "SB1ScanAngleK1": (8, 511),
    "SB1ScanAngleK12": (10, 2047),
    "SB2": (7, 255),
    "SB2ScanAngleK1": (9, 1023),
    "SB2ScanAngleK12": (11, 4095),
    "VIMO": (13, 16383),
    "OrbitalAlternativeAcceleration": (19, 1048575),
    "OrbitalAlternativeJerk": (21, 4194303),
    "OrbitalAlternativeMultiple": (28, 536870911),
    "PulsationSB1": (11, 3583),
    "PulsationTrendSB1": (10, 1791),
    "SB1SB1": (11, 4095),
    "SB1TrendSB1": (10, 2047),
    "SB2SB1": (12, 8191),
    "SB2TrendSB1": (10, 2047),
    "TrendSB1": (5, 63),
    "TrendSB1ScanAngleK1": (7, 255),
    "TrendSB1ScanAngleK12": (9, 1023),
    "TrendSB2": (9, 1008),
    "JerkColour": (10, None),
    "VIMA2": (11, None),
    "VIMA4": (13, None),
    "ResolvedPairFixed": (7, None),
    "ResolvedPairLinear": (9, None),
    "ResolvedPairAcceleration": (13, None),
    "DiverseAcceleration": (13, None),
    "ResolvedPairJerk": (17, None),
    "DiverseJerk": (17, None),
    "VIMF": (7, None),
    "VIML": (9, None),
}


@pytest.mark.parametrize(("solution_type", "count"), DR4_COUNTS.items())
def test_dr4_parameter_counts(solution_type, count):
    n, bit_index = count
    table = nss.NSS_PARAMETERS["DR4"][solution_type]
    assert len(table) >= n
    assert len(set(table)) == len(table)  # names are unique
    names, fitted = nss.nss_parameter_names(solution_type, bit_index)
    assert len(names) == len(fitted) == n


def test_dr4_all_types_tested():
    assert set(nss.NSS_PARAMETERS["DR4"]) == set(DR4_COUNTS)


def test_orbital_alternative_jerk():
    names, fitted = nss.nss_parameter_names("OrbitalAlternativeJerk", 4194303)
    assert len(names) == 21
    assert fitted.all()
    assert names[5:9] == [
        "acceleration_ra",
        "acceleration_dec",
        "derivative_acceleration_ra",
        "derivative_acceleration_dec",
    ]
    assert names[-1] == "astrometric_jitter"


def test_parameter_names_bit_index():
    names, fitted = nss.nss_parameter_names("Orbital", 8155)  # Circular
    unfitted = {n for n, f in zip(names, fitted, strict=True) if not f}
    assert unfitted == {"arg_periastron", "eccentricity"}

    names, fitted = nss.nss_parameter_names("Orbital", 8167)  # Faceon
    unfitted = {n for n, f in zip(names, fitted, strict=True) if not f}
    assert unfitted == {"pos_ascending_node", "inclination"}

    names, fitted = nss.nss_parameter_names("Orbital")
    assert len(names) == 12
    assert fitted.all()

    with pytest.raises(ValueError, match="parameter bits"):
        nss.nss_parameter_names("Orbital", 255)
    with pytest.raises(KeyError, match="not tabulated"):
        nss.nss_parameter_names("NotAType")


def test_parameter_names_trend():
    # TrendSB1ScanAngleK1 with one derivative: the unused ones are in the middle
    names, fitted = nss.nss_parameter_names("TrendSB1ScanAngleK1", 31)
    assert names == [
        "mean_velocity",
        "first_derivative_velocity",
        "velocity_scan_angle_cosine1",
        "velocity_scan_angle_sine1",
    ]
    assert fitted.all()

    names, _ = nss.nss_parameter_names("TrendSB1", 15)
    assert names == [
        "mean_velocity",
        "first_derivative_velocity",
        "second_derivative_velocity",
    ]

    # TrendSB2 internal parameters are never fitted
    names, fitted = nss.nss_parameter_names("TrendSB2", 112)
    assert len(names) == 6
    assert fitted.tolist() == [True, True, False, False, False, False]

    names, fitted = nss.nss_parameter_names("PulsationTrendSB1", 223)
    assert names[-1] == "first_derivative_velocity"
    assert not fitted[1]

    # Only the trend types may have fewer parameters than tabulated
    with pytest.raises(ValueError, match="parameter bits"):
        nss.nss_parameter_names("SB1", 31)
    with pytest.raises(ValueError, match="parameter bits"):
        nss.nss_parameter_names("TrendSB1", 3)  # zero derivatives


def test_is_astrometric_solution():
    assert nss.is_astrometric_solution("Orbital")
    assert nss.is_astrometric_solution("AstroSpectroSB1")
    assert nss.is_astrometric_solution("JerkColour")
    assert nss.is_astrometric_solution("ResolvedPairFixed")
    assert not nss.is_astrometric_solution("SB1")
    assert not nss.is_astrometric_solution("SB2TrendSB1")
    assert not nss.is_astrometric_solution("TrendSB1")
    assert not nss.is_astrometric_solution("Pulsation")
    assert not nss.is_astrometric_solution("EclipsingSpectroSB1")


# ---- covariances -----------------------------------------------------------------------


def _sb1_row(bit_index: int = 127, seed: int = 0) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    names = nss.NSS_PARAMETERS["DR4"]["SB1"]
    row: dict[str, Any] = {"solution_type": "SB1", "bit_index": bit_index}
    for i, n in enumerate(names):
        row[n] = float(i)
        row[f"{n}_error"] = 0.1 * (i + 1)
    corr = rng.uniform(-0.3, 0.3, 15)
    if bit_index == 121:  # Circular: eccentricity, arg_periastron not fitted
        _, fitted = nss.nss_parameter_names("SB1", bit_index)
        rows, cols = np.triu_indices(6, 1)
        order = np.lexsort((rows, cols))  # column-major
        rows, cols = rows[order], cols[order]
        corr[~(fitted[rows] & fitted[cols])] = np.nan
        row["eccentricity_error"] = None
        row["arg_periastron_error"] = None
    row["correlations"] = [None if np.isnan(c) else float(c) for c in corr]
    return row


def test_nss_covariance_dict():
    row = _sb1_row()
    res = nss.nss_covariance(row)
    names, fitted, vals, errs, cov = res  # unpacks like a tuple
    assert names == list(nss.NSS_PARAMETERS["DR4"]["SB1"])
    assert fitted.all()
    np.testing.assert_allclose(vals, np.arange(6))
    np.testing.assert_allclose(np.sqrt(np.diag(cov)), errs)
    np.testing.assert_allclose(cov, cov_from_corr_vector(errs, row["correlations"]))
    assert res.cov is cov


def test_nss_covariance_unfitted_and_missing():
    row = _sb1_row(121)
    del row["t_periastron"]  # missing value column -> NaN value
    res = nss.nss_covariance(row)
    assert res.fitted.tolist() == [True, True, True, False, False, True]
    assert np.isnan(res.values[5])
    assert np.isnan(res.cov[3]).all()
    assert np.isnan(res.cov[:, 4]).all()
    sub = np.ix_(res.fitted, res.fitted)
    assert np.isfinite(res.cov[sub]).all()


def test_nss_covariance_table_inputs():
    rows = [_sb1_row(seed=s) for s in range(3)]
    pa_tbl = pa.Table.from_pylist(rows)
    ref = [nss.nss_covariance(r) for r in rows]

    one = nss.nss_covariance(pa_tbl.slice(1, 1))
    np.testing.assert_allclose(one.cov, ref[1].cov)

    ap = Table(rows=[{k: v for k, v in r.items() if k != "correlations"} for r in rows])
    ap["correlations"] = np.array([r["correlations"] for r in rows], dtype=float)
    np.testing.assert_allclose(nss.nss_covariance(ap[2]).cov, ref[2].cov)
    np.testing.assert_allclose(nss.nss_covariance(ap[2:3]).cov, ref[2].cov)

    with pytest.raises(ValueError, match="one row"):
        nss.nss_covariance(pa_tbl)


def test_nss_covariances_vectorized():
    rows = [_sb1_row(127, 0), _sb1_row(121, 1), _sb1_row(127, 2)]
    ref = [nss.nss_covariance(r) for r in rows]
    for tbl in (pa.Table.from_pylist(rows), GaiaData(pa.Table.from_pylist(rows))):
        res = nss.nss_covariances(tbl)
        assert res.cov.shape == (3, 6, 6)
        assert res.fitted.shape == (3, 6)
        for i in range(3):
            np.testing.assert_array_equal(res.fitted[i], ref[i].fitted)
            np.testing.assert_allclose(res.cov[i], ref[i].cov)
            np.testing.assert_allclose(res.errors[i], ref[i].errors)

    mixed = pa.Table.from_pylist([rows[0], {**rows[1], "solution_type": "SB2"}])
    with pytest.raises(ValueError, match="same solution_type"):
        nss.nss_covariances(mixed)

    trend = pa.Table.from_pylist(
        [
            {"solution_type": "TrendSB1", "bit_index": 7, "correlations": [0.1]},
            {"solution_type": "TrendSB1", "bit_index": 15, "correlations": [0.1] * 3},
        ]
    )
    with pytest.raises(ValueError, match="different numbers of parameters"):
        nss.nss_covariances(trend)
    res = nss.nss_covariances(trend.slice(1, 1))
    assert res.names[-1] == "second_derivative_velocity"
    assert np.isnan(res.cov).all()  # no error columns


def test_nss_covariances_no_bit_index():
    tbl = pa.table(
        {
            "solution_type": ["ResolvedPairFixed"],
            "correlations": pa.array([[0.0] * 21], pa.list_(pa.float32())),
            "parallax_error": [2.0],
        }
    )
    res = nss.nss_covariances(tbl)
    assert res.fitted.all()
    assert res.cov[0, 2, 2] == 4.0


# ---- epoch flags -----------------------------------------------------------------------


def _flags(solution_type: str, width: int = 10) -> pa.Table:
    ccd = [[True] * width, [False] + [True] * (width - 1), [True] * width]
    return pa.table(
        {
            "solution_type": [solution_type] * 3,
            "transit_id": np.array([10, 20, 30], dtype=np.int64),
            "al_used": [True, True, False],
            "al_ccd_used": pa.array(ccd, pa.list_(pa.bool_())),
        }
    )


def _check_mask(m: npt.NDArray[np.bool_] | None, width: int = 10) -> None:
    assert m is not None
    assert m.shape == (4, width)
    assert m[0].tolist() == [False] + [True] * (width - 1)
    assert not m[1].any()  # not in nss_epoch_flags
    assert m[2].all()
    assert not m[3].any()  # al_used = False


def test_nss_ccd_mask():
    m = nss.nss_ccd_mask(_flags("Orbital"), [20, 40, 10, 30])
    _check_mask(m)
    assert nss.nss_ccd_mask(_flags("SB1"), [10]) is None
    assert nss.nss_ccd_mask(_flags("TrendSB1"), [10]) is None
    assert nss.nss_ccd_mask(_flags("EclipsingBinary"), [10]) is None
    assert nss.nss_ccd_mask(_flags("Orbital").slice(0, 0), [10]) is None


def test_nss_ccd_mask_width():
    m = nss.nss_ccd_mask(_flags("Orbital", width=9), [20, 40, 10, 30])
    _check_mask(m, width=9)


def test_nss_ccd_mask_inputs():
    flags = _flags("Orbital")
    tids = np.array([20, 40, 10, 30])
    _check_mask(nss.nss_ccd_mask(flags.to_pandas().pipe(Table.from_pandas), tids))
    _check_mask(nss.nss_ccd_mask(GaiaData(flags), tids))
    # big-endian transit ids, e.g. from FITS
    _check_mask(nss.nss_ccd_mask(flags, tids.astype(">i8")))
    # a ragged astropy column with a null row
    ap = Table(
        {
            "solution_type": ["Orbital"] * 3,
            "transit_id": [10, 20, 30],
            "al_used": [True, True, False],
        }
    )
    ccd = np.empty(3, dtype=object)
    ccd[:] = [np.ones(10, bool), np.r_[False, np.ones(9, bool)], None]
    ap["al_ccd_used"] = ccd
    _check_mask(nss.nss_ccd_mask(ap, tids))


def test_nss_ccd_mask_vectorized_alignment():
    rng = np.random.default_rng(42)
    n = 500
    tid = rng.choice(10**9, size=n, replace=False).astype(np.int64)
    used = rng.random(n) < 0.8
    ccd = rng.random((n, 10)) < 0.9
    flags = pa.table(
        {
            "solution_type": ["Orbital"] * n,
            "transit_id": tid,
            "al_used": used,
            "al_ccd_used": pa.array(list(ccd), pa.list_(pa.bool_())),
        }
    )
    query = np.concatenate([rng.permutation(tid), [-1, 10**9 + 1]])
    m = nss.nss_ccd_mask(flags, query)
    lookup = {int(t): c for t, c, u in zip(tid, ccd, used, strict=True) if u}
    ref = np.array([lookup.get(int(t), np.zeros(10, bool)) for t in query])
    np.testing.assert_array_equal(m, ref)


def test_nss_ccd_mask_errors():
    flags = _flags("Orbital")
    mixed = pa.concat_tables([flags, _flags("JerkColour")])
    with pytest.raises(ValueError, match="one solution"):
        nss.nss_ccd_mask(mixed, [10])
    dup = pa.concat_tables([flags.slice(0, 1), flags.slice(0, 1)])
    with pytest.raises(ValueError, match="more than one"):
        nss.nss_ccd_mask(dup, [10])
    with pytest.raises(TypeError, match="Expected"):
        nss.nss_ccd_mask([1, 2, 3], [10])


def test_nss_ccd_mask_feeds_average_transits():
    rng = np.random.default_rng(1)
    tids = np.array([10, 20, 30, 40])
    ep = Table(
        {
            "transit_id": tids,
            "centroid_pos_al": rng.normal(0, 1, (4, 10)),
            "centroid_pos_error_al": np.full((4, 10), 0.5),
            "obs_time_tcb": np.arange(40.0).reshape(4, 10),
            "scan_pos_angle": np.full((4, 10), 30.0),
            "used_by_agis_al": np.ones((4, 10), bool),
        }
    )
    m = nss.nss_ccd_mask(_flags("Orbital"), ep["transit_id"])
    assert m is not None
    tr = GaiaData(ep).average_transits(ccd_mask=m)
    assert list(tr.data["transit_id"]) == [10, 20]
    np.testing.assert_array_equal(tr.data["ccd_mask"], m[:2])


# ---- real DR4 data (one region or a few sources) ---------------------------------------


@needs_dr4
def test_dr4_one_region_counts():
    from pyia.io import read_region

    for table in (
        "nss_two_body_orbit",
        "nss_multiple_orbits",
        "nss_non_linear_spectro",
    ):
        t = read_region(
            table,
            "000",
            columns=["solution_type", "bit_index", "correlations"],
            as_arrow=True,
        )
        for st, b, c in zip(
            t["solution_type"].to_pylist(),
            t["bit_index"].to_pylist(),
            t["correlations"].to_pylist(),
            strict=True,
        ):
            names, _ = nss.nss_parameter_names(st, b)
            n = len(names)
            assert len(c) == n * (n - 1) // 2, (table, st, b)


@needs_dr4
def test_dr4_orbital_alternative_jerk_row():
    from pyia.io import read_region, read_table

    sel = read_region(
        "nss_multiple_orbits",
        "000",
        columns=["source_id"],
        filters=[("solution_type", "==", "OrbitalAlternativeJerk")],
        as_arrow=True,
    )
    sid = sel["source_id"].to_numpy()[:1]
    t = read_table("nss_multiple_orbits", source_id=sid, as_arrow=True)
    t = t.filter(pc.equal(t["solution_type"], "OrbitalAlternativeJerk"))
    row = t.slice(0, 1).to_pylist()[0]
    assert len(row["correlations"]) == 210
    assert int(row["bit_index"]).bit_length() - 1 == 21
    res = nss.nss_covariance(row)
    assert len(res.names) == 21
    assert np.isfinite(res.errors).all()
    # Thiele-Innes and Campbell elements together: the covariance is singular-ish
    assert np.linalg.cond(res.cov) > 1e8


@needs_dr4
def test_dr4_nss_ccd_mask_real_source():
    from pyia.io import read_region, read_table

    sel = read_region(
        "nss_two_body_orbit",
        "000",
        columns=["source_id"],
        filters=[("solution_type", "==", "Orbital")],
        as_arrow=True,
    )
    sid = sel["source_id"].to_numpy()[:1]
    flags = read_table("nss_epoch_flags", source_id=sid, as_arrow=True)
    flags = flags.filter(pc.equal(flags["solution_type"], "Orbital"))
    ep = read_table(
        "epoch_astrometry",
        source_id=sid,
        columns=[
            "transit_id",
            "obs_time_tcb",
            "scan_pos_angle",
            "centroid_pos_al",
            "centroid_pos_error_al",
        ],
    )
    m = nss.nss_ccd_mask(flags, ep["transit_id"])
    assert m is not None
    assert m.shape == (len(ep), 10)
    assert m.any()
    n_used = int(np.sum(flags["al_used"].to_numpy(zero_copy_only=False)))
    assert m.any(axis=1).sum() <= n_used
    tr = GaiaData(ep).average_transits(ccd_mask=m)
    assert len(tr) == m.any(axis=1).sum()


@needs_dr4
def test_dr4_sb1_epoch_flags_not_astrometric():
    from pyia.io import read_region, read_table

    sel = read_region(
        "nss_two_body_orbit",
        "000",
        columns=["source_id"],
        filters=[("solution_type", "==", "SB1")],
        as_arrow=True,
    )
    sid = sel["source_id"].to_numpy()[:1]
    flags = read_table("nss_epoch_flags", source_id=sid, as_arrow=True)
    flags = flags.filter(pc.equal(flags["solution_type"], "SB1"))
    assert flags.num_rows > 0
    assert not np.any(flags["al_used"].to_numpy(zero_copy_only=False))
    assert nss.nss_ccd_mask(flags, flags["transit_id"].to_numpy()) is None
