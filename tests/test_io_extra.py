"""Tests for cone_search, match_ids, take_rows, align_by_id and arrow_to_astropy."""

import os
import pathlib
from typing import Any

import astropy.units as u
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest
from astropy.table import MaskedColumn, Table
from astropy_healpix import HEALPix

import pyia.io
from pyia import GaiaData
from pyia._releases import _neighbourhood_table
from pyia.io import (
    align_by_id,
    arrow_to_astropy,
    cone_search,
    match_ids,
    read_table,
    region_of,
    take_rows,
)

FOOTER = {
    b"IVOA.VOTable-Parquet.content": b"""<?xml version="1.0"?><VOTABLE><RESOURCE><TABLE>
<FIELD name="ra" datatype="double" unit="deg"/>
<FIELD name="dec" datatype="double" unit="deg"/>
<FIELD name="angular_distance" datatype="float" unit="mas"/>
<FIELD name="magnitude_difference" datatype="float" unit="mag"/>
</TABLE></RESOURCE></VOTABLE>"""
}

HPX12 = HEALPix(nside=2**12, order="nested")


def _write_regions(tdir: pathlib.Path, tbl: pa.Table) -> pathlib.Path:
    """Write tbl like the DR4 bulk download, sorted by source_id, one file per region:
    <tdir>/data/region=<r>/sector_000/<name>_<r>_000_000.parquet, with an _MD5SUM.txt.
    """
    tbl = tbl.replace_schema_metadata(FOOTER).sort_by("source_id")
    regs = region_of(tbl["source_id"].to_numpy())
    md5 = []
    for r in np.unique(regs):
        path = tdir / "data" / f"region={r}" / "sector_000"
        path.mkdir(parents=True)
        fname = path / f"{tdir.name}_{r}_000_000.parquet"
        pq.write_table(tbl.filter(pa.array(regs == r)), fname)
        md5.append(f"0123abcd  ./{fname.relative_to(tdir)}")
    (tdir / "_MD5SUM.txt").write_text("\n".join(md5) + "\n")
    return tdir


def _source_ids(ra: Any, dec: Any) -> Any:
    """Source IDs that encode the level-12 HEALPix index of each position."""
    pix = HPX12.lonlat_to_healpix(ra * u.deg, dec * u.deg).astype(np.int64)
    return (pix << 35) + np.arange(len(pix), dtype=np.int64)


def _sep(ra0: Any, dec0: Any, ra: Any, dec: Any) -> Any:
    """Angular separation in degrees (haversine)."""
    r0, d0, r1, d1 = (np.radians(x) for x in (ra0, dec0, ra, dec))
    hav = (
        np.sin((d1 - d0) / 2) ** 2
        + np.cos(d0) * np.cos(d1) * np.sin((r1 - r0) / 2) ** 2
    )
    return np.degrees(2 * np.arcsin(np.sqrt(hav)))


# Cone centers (ra, dec, radius): ordinary, across RA = 0 from both sides, near the
# poles, at a pole, and one that only clips a few pixels
CONES = [
    (120.0, -30.0, 0.7),
    (0.3, 5.0, 1.0),
    (359.6, -12.0, 1.0),
    (45.0, 89.4, 0.8),
    (200.0, -89.8, 0.5),
    (10.0, 90.0, 0.4),
    (250.0, 40.0, 0.003),
]


@pytest.fixture(scope="module")
def sky(tmp_path_factory):
    """A gaia_source-like table: random positions over the sky, clustered around the
    cone centers, with source IDs that match the positions."""
    root = tmp_path_factory.mktemp("sky")
    rng = np.random.default_rng(7)
    n_all = 3000
    ras = [rng.uniform(0, 360, n_all)]
    decs = [np.degrees(np.arcsin(rng.uniform(-1, 1, n_all)))]
    for ra0, dec0, rad in CONES:
        # uniform within 2 radii of the center (and a bit over the RA wrap / poles)
        n = 600
        pa_ = rng.uniform(0, 2 * np.pi, n)
        sep = 2 * rad * np.sqrt(rng.uniform(0, 1, n))
        d = np.radians(dec0)
        s = np.radians(sep)
        dec1 = np.arcsin(np.sin(d) * np.cos(s) + np.cos(d) * np.sin(s) * np.cos(pa_))
        ra1 = np.radians(ra0) + np.arctan2(
            np.sin(pa_) * np.sin(s) * np.cos(d),
            np.cos(s) - np.sin(d) * np.sin(dec1),
        )
        ras.append(np.degrees(ra1) % 360)
        decs.append(np.degrees(dec1))
    ra, dec = np.concatenate(ras), np.concatenate(decs)
    sid = _source_ids(ra, dec)
    g = rng.uniform(5, 21, len(ra))
    flag = pa.array(
        [None if i % 7 == 0 else bool(i % 2) for i in range(len(ra))], pa.bool_()
    )
    tbl = pa.table(
        {"source_id": sid, "ra": ra, "dec": dec, "phot_g_mean_mag": g, "flag": flag}
    )
    _write_regions(root / "GaiaSource", tbl)
    return root, tbl


@pytest.mark.parametrize(("ra0", "dec0", "rad"), CONES)
def test_cone_search(sky, ra0, dec0, rad):
    root, tbl = sky
    ra, dec = tbl["ra"].to_numpy(), tbl["dec"].to_numpy()
    expected = set(tbl["source_id"].to_numpy()[_sep(ra0, dec0, ra, dec) <= rad])

    out = cone_search(root / "GaiaSource", ra0, dec0, rad)
    assert isinstance(out, Table)
    assert set(out["source_id"]) == expected
    assert len(out) == len(expected)
    assert out["ra"].unit == u.deg

    # Quantities, as_arrow, and a radius just too small for the farthest source
    out = cone_search(
        root / "GaiaSource",
        ra0 * u.deg,
        (dec0 * u.deg).to(u.rad),
        rad * 60 * u.arcmin,
        as_arrow=True,
    )
    assert isinstance(out, pa.Table)
    assert set(out["source_id"].to_numpy()) == expected


def test_cone_search_pixels_cover_cone():
    """The padded pixel search finds every pixel (of the grid cone_search uses) that
    the cone touches, for tiny to large cones, and regions are no finer than it."""
    hpx = pyia.io._CONE_HEALPIX
    _, first = pyia.io._region_table("DR4")
    # regions start on whole pixels of the cone grid (first pixels are level 8)
    assert np.all(first % 4 ** (8 - pyia.io._CONE_LEVEL) == 0)
    rng = np.random.default_rng(3)
    pad = hpx.pixel_resolution
    for _ in range(100):
        ra0, dec0 = rng.uniform(0, 360), np.degrees(np.arcsin(rng.uniform(-1, 1)))
        rad = 10 ** rng.uniform(-4, 1.5)
        pix = set(hpx.cone_search_lonlat(ra0 * u.deg, dec0 * u.deg, rad * u.deg + pad))
        # points on the edge of the cone
        theta = np.linspace(0, 2 * np.pi, 400)
        d, s = np.radians(dec0), np.radians(rad)
        dec1 = np.arcsin(np.sin(d) * np.cos(s) + np.cos(d) * np.sin(s) * np.cos(theta))
        ra1 = np.radians(ra0) + np.arctan2(
            np.sin(theta) * np.sin(s) * np.cos(d), np.cos(s) - np.sin(d) * np.sin(dec1)
        )
        edge = hpx.lonlat_to_healpix(ra1 * u.rad, dec1 * u.rad)
        assert set(edge.tolist()) <= pix


def test_cone_search_options(sky):
    root, tbl = sky
    ra0, dec0, rad = CONES[0]
    ra, dec = tbl["ra"].to_numpy(), tbl["dec"].to_numpy()
    inside = _sep(ra0, dec0, ra, dec) <= rad

    # ra/dec are always read
    out = cone_search(root / "GaiaSource", ra0, dec0, rad, columns=["source_id"])
    assert out.colnames == ["source_id", "ra", "dec"]

    # extra filters, as DNF lists or expressions
    g = tbl["phot_g_mean_mag"].to_numpy()
    n_bright = np.sum(inside & (g < 15))
    for filters in ([("phot_g_mean_mag", "<", 15)], pc.field("phot_g_mean_mag") < 15):
        out = cone_search(root / "GaiaSource", ra0, dec0, rad, filters=filters)
        assert len(out) == n_bright

    # nulls are masked in astropy output
    out = cone_search(root / "GaiaSource", ra0, dec0, rad)
    assert isinstance(out["flag"], MaskedColumn)
    assert out["flag"].mask.sum() > 0

    # nothing in the cone: an empty table with the table's columns
    empty = cone_search(root / "GaiaSource", 300.0, 60.0, 1e-5, columns=["source_id"])
    assert len(empty) == 0
    assert empty.colnames == ["source_id", "ra", "dec"]
    empty = cone_search(root / "GaiaSource", 300.0, 60.0, 1e-5, as_arrow=True)
    assert empty.num_rows == 0
    assert empty.column_names == tbl.column_names

    with pytest.raises(ValueError, match="dec"):
        cone_search(root / "GaiaSource", 0.0, 91.0, 1.0)
    with pytest.raises(ValueError, match="radius"):
        cone_search(root / "GaiaSource", 0.0, 0.0, -1.0)


def test_cone_search_single_file(sky, tmp_path):
    """Tables without regions are read in full and cut on separation."""
    _, tbl = sky
    pq.write_table(tbl, tmp_path / "flat.parquet")
    ra0, dec0, rad = CONES[1]
    expected = np.sum(
        _sep(ra0, dec0, tbl["ra"].to_numpy(), tbl["dec"].to_numpy()) <= rad
    )
    assert len(cone_search(tmp_path / "flat.parquet", ra0, dec0, rad)) == expected


def test_cone_box_wrap():
    """The pushed-down box keeps both sides of RA = 0 and has no RA cut at the poles."""
    box = pyia.io._cone_box(0.5, 0.0, 1.0, "ra", "dec")
    t = pa.table({"ra": [359.8, 0.2, 1.4, 180.0, 358.0], "dec": [0.0] * 5})
    assert t.filter(box)["ra"].to_pylist() == [359.8, 0.2, 1.4]
    box = pyia.io._cone_box(359.5, 0.0, 1.0, "ra", "dec")
    assert t.filter(box)["ra"].to_pylist() == [359.8, 0.2]
    box = pyia.io._cone_box(10.0, 88.5, 1.0, "ra", "dec")
    t = pa.table({"ra": [10.0, 190.0, 100.0], "dec": [89.0, 89.4, 87.0]})
    assert t.filter(box)["ra"].to_pylist() == [10.0, 190.0]


# ---- align_by_id / take_rows ---------------------------------------------------------


def test_align_by_id_order_and_nulls():
    tbl = pa.table({"source_id": [30, 10, 20], "x": [3.0, 1.0, 2.0]})
    out = align_by_id(tbl, pa.array([20, None, 99, 10, 30], type=pa.int64()))
    assert out["x"].to_pylist() == [2.0, None, None, 1.0, 3.0]
    assert out["source_id"].to_pylist() == [20, None, None, 10, 30]

    # the same with nulls as None, masked values, and from a chunked array
    for ids in (
        [20, None, 99, 10, 30],
        np.ma.MaskedArray([20, 0, 99, 10, 30], mask=[False, True, False, False, False]),
        MaskedColumn([20, 0, 99, 10, 30], mask=[0, 1, 0, 0, 0]),
        pa.chunked_array([[20, None], [99, 10, 30]]),
    ):
        assert align_by_id(tbl, ids)["x"].to_pylist() == [2.0, None, None, 1.0, 3.0]

    # big-endian input, as read from FITS
    out = align_by_id(tbl, np.array([10, 30], dtype=">i8"))
    assert out["x"].to_pylist() == [1.0, 3.0]


def test_align_by_id_astropy():
    tbl = Table({"source_id": [30, 10, 20], "x": [3.0, 1.0, 2.0], "s": ["c", "a", "b"]})
    tbl["x"].unit = u.mas
    tbl["v"] = np.arange(6).reshape(3, 2)

    out = align_by_id(tbl, [20, None, 99, 10])
    assert isinstance(out, Table)
    assert out["x"].unit == u.mas
    assert out["x"].mask.tolist() == [False, True, True, False]
    assert out["x"].compressed().tolist() == [2.0, 1.0]
    assert out["s"][0] == "b"
    assert out["v"].shape == (4, 2)
    assert out["v"].mask[:, 0].tolist() == [False, True, True, False]

    # all found: plain columns
    out = align_by_id(tbl, [10, 20])
    assert not isinstance(out["x"], MaskedColumn)
    assert out["x"].tolist() == [1.0, 2.0]

    # null IDs in the table are never matched; duplicates raise
    tbl2 = Table({"source_id": MaskedColumn([1, 2, 2], mask=[0, 0, 1]), "x": [1, 2, 3]})
    assert align_by_id(tbl2, [2, 1])["x"].tolist() == [2, 1]
    with pytest.raises(ValueError, match="duplicate"):
        align_by_id(Table({"source_id": [1, 1]}), [1])
    with pytest.raises(ValueError, match="duplicate"):
        align_by_id(pa.table({"source_id": [1, 1]}), [1])


def test_align_by_id_empty_table():
    tbl = pa.table(
        {"source_id": pa.array([], pa.int64()), "x": pa.array([], pa.float64())}
    )
    out = align_by_id(tbl, np.array([1, 2]))
    assert out.num_rows == 2
    assert out["x"].null_count == 2

    tbl = Table({"source_id": np.array([], np.int64), "x": np.array([], float)})
    tbl["x"].unit = u.mas
    out = align_by_id(tbl, [1, 2, None])
    assert len(out) == 3
    assert out["x"].mask.all()
    assert out["x"].unit == u.mas


def test_take_rows(sky):
    root, tbl = sky
    sid = tbl["source_id"].to_numpy()
    ids = pa.array([sid[5], None, 12345, sid[0]], type=pa.int64())

    out = take_rows(root / "GaiaSource", ids, columns=["phot_g_mean_mag"])
    assert out.colnames == ["source_id", "phot_g_mean_mag"]
    assert out["source_id"].mask.tolist() == [False, True, True, False]
    assert out["source_id"][[0, 3]].tolist() == [sid[5], sid[0]]

    out = take_rows(root / "GaiaSource", ids, ["ra"], prefix="dr4_", as_arrow=True)
    assert out.column_names == ["dr4_source_id", "dr4_ra"]
    assert out["dr4_ra"].to_pylist()[1:3] == [None, None]
    assert out["dr4_ra"][0].as_py() == tbl["ra"][5].as_py()

    out = take_rows(root / "GaiaSource", [sid[1]], prefix="dr4_")
    assert out.colnames[0] == "dr4_source_id"
    assert out["dr4_ra"].unit == u.deg

    # no valid IDs: all-null rows
    out = take_rows(root / "GaiaSource", [None, None], columns=["ra"])
    assert len(out) == 2
    assert out["ra"].mask.all()


# ---- match_ids -----------------------------------------------------------------------

# DR3 and DR4 IDs share the HEALPix bits, so they are in the same region
BASE = np.int64(5821466159821506816)


def _id(k: int) -> int:
    return int(BASE + k)


# (dr3_source_id, source_id, angular_distance, magnitude_difference, probable_match)
NEIGHBOURS = [
    # several candidates: the closest is not probable, two probable ones
    (_id(1), _id(101), 20.0, 0.05, True),
    (_id(1), _id(102), 10.0, 0.30, True),
    (_id(1), _id(103), 5.0, 0.40, False),
    # equal distances: smallest |magnitude_difference|
    (_id(2), _id(201), 10.0, -0.20, True),
    (_id(2), _id(202), 10.0, 0.10, True),
    # only a non-probable candidate
    (_id(3), _id(301), 150.0, 1.0, False),
    # two DR3 sources merged into one DR4 source
    (_id(4), _id(401), 30.0, 0.0, True),
    (_id(5), _id(401), 40.0, -0.1, True),
    # null magnitude difference sorts last
    (_id(6), _id(601), 10.0, None, True),
    (_id(6), _id(602), 10.0, 0.2, True),
]


@pytest.fixture(scope="module")
def dr4_xmatch(tmp_path_factory):
    root = tmp_path_factory.mktemp("dr4x")
    cols = list(zip(*NEIGHBOURS, strict=True))
    tbl = pa.table(
        {
            "source_id": pa.array(cols[1], pa.int64()),
            "dr3_source_id": pa.array(cols[0], pa.int64()),
            "angular_distance": pa.array(cols[2], pa.float32()),
            "magnitude_difference": pa.array(cols[3], pa.float32()),
            "proper_motion_propagation": pa.array([True] * len(NEIGHBOURS)),
            "probable_match": pa.array(cols[4]),
        }
    )
    _write_regions(root / "Cross_match" / "Dr3Neighbourhood", tbl)
    return root


def test_match_ids(dr4_xmatch):
    ids = [_id(1), _id(2), _id(3), _id(7), None, _id(4), _id(5), _id(6), _id(1)]
    out = match_ids(ids, root=dr4_xmatch, as_arrow=True)
    assert out.column_names == [
        "dr3_source_id",
        "source_id",
        "angular_distance",
        "magnitude_difference",
        "proper_motion_propagation",
        "probable_match",
        "n_candidates",
        "n_probable",
        "n_dr3_per_dr4",
    ]
    assert out["dr3_source_id"].to_pylist() == ids
    assert out["source_id"].to_pylist() == [
        _id(102),
        _id(202),
        None,
        None,
        None,
        _id(401),
        _id(401),
        _id(602),
        _id(102),
    ]
    assert out["angular_distance"].to_pylist()[:3] == [10.0, 10.0, None]
    assert out["n_candidates"].to_pylist() == [3, 2, 1, 0, 0, 1, 1, 2, 3]
    assert out["n_probable"].to_pylist() == [2, 2, 0, 0, 0, 1, 1, 2, 2]
    # distinct input IDs per match: the duplicated _id(1) counts once
    assert out["n_dr3_per_dr4"].to_pylist() == [1, 1, 0, 0, 0, 2, 2, 1, 1]

    # the best candidate, even if not probable
    out = match_ids(ids, probable_only=False, root=dr4_xmatch, as_arrow=True)
    assert out["source_id"].to_pylist()[:3] == [_id(102), _id(202), _id(301)]
    assert out["probable_match"].to_pylist()[:3] == [True, True, False]


def test_match_ids_astropy(dr4_xmatch, monkeypatch):
    monkeypatch.setenv("PYIA_DR4_ROOT", str(dr4_xmatch))
    dr3 = np.array([_id(9), _id(4)], dtype=">i8")  # big-endian, like a FITS column
    out = match_ids(dr3)
    assert isinstance(out, Table)
    assert out["dr3_source_id"].tolist() == [_id(9), _id(4)]
    assert out["source_id"].mask.tolist() == [True, False]
    assert out["angular_distance"].unit == u.mas
    assert out["magnitude_difference"].unit == u.mag
    assert out["n_candidates"].tolist() == [0, 1]

    # no candidates at all
    out = match_ids([_id(9)], as_arrow=True)
    assert out["source_id"].null_count == 1
    assert out["n_dr3_per_dr4"].to_pylist() == [0]


def test_match_ids_releases(dr4_xmatch):
    with pytest.raises(NotImplementedError, match="DR3 to DR4"):
        match_ids([1], "DR2", "DR3", root=dr4_xmatch)
    with pytest.raises(NotImplementedError):
        match_ids([1], "DR4", "DR3", root=dr4_xmatch)
    with pytest.raises(ValueError, match="No cross-match table"):
        match_ids([1], "DR2", "DR4", root=dr4_xmatch)
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        match_ids([1], "DR9", "DR4", root=dr4_xmatch)


def test_neighbourhood_table():
    assert _neighbourhood_table("dr3", "DR4") == (
        "gaiadr4.dr3_neighbourhood",
        "dr3_source_id",
        "source_id",
    )
    assert _neighbourhood_table("DR4", "DR3") == (
        "gaiadr4.dr3_neighbourhood",
        "source_id",
        "dr3_source_id",
    )
    assert _neighbourhood_table("edr3", "dr2") == (
        "gaiaedr3.dr2_neighbourhood",
        "dr3_source_id",
        "dr2_source_id",
    )
    with pytest.raises(KeyError):
        _neighbourhood_table("DR2", "DR4")


@pytest.mark.parametrize(
    ("source_id_dr", "data_dr", "table", "on", "where"),
    [
        ("dr3", "dr4", "gaiadr4.dr3_neighbourhood", "source_id", "dr3_source_id"),
        ("dr4", "dr3", "gaiadr4.dr3_neighbourhood", "dr3_source_id", "source_id"),
        ("dr2", "edr3", "gaiaedr3.dr2_neighbourhood", "dr3_source_id", "dr2_source_id"),
        ("dr2", "dr3", "gaiadr3.dr2_neighbourhood", "dr3_source_id", "dr2_source_id"),
        ("dr2", "dr1", "gaiadr2.dr1_neighbourhood", "dr1_source_id", "dr2_source_id"),
    ],
)
def test_from_source_id_query(monkeypatch, source_id_dr, data_dr, table, on, where):
    """from_source_id builds the same archive queries from the shared mapping."""
    queries = []
    monkeypatch.setattr(
        GaiaData, "from_query", classmethod(lambda _, q, **__: queries.append(q))
    )
    GaiaData.from_source_id(123, source_id_dr, data_dr)
    q = " ".join(queries[0].split())
    assert f"FROM gaia{data_dr}.gaia_source AS gaia" in q
    assert f"JOIN {table} AS old_gaia" in q
    assert f"ON gaia.source_id = old_gaia.{on}" in q
    assert f"WHERE old_gaia.{where} = 123" in q

    with pytest.raises(KeyError, match="Failed to find join table"):
        GaiaData.from_source_id(123, "dr2", "dr4")


# ---- arrow_to_astropy ----------------------------------------------------------------


def test_arrow_to_astropy_nulls():
    assert pyia.io._to_astropy is arrow_to_astropy
    t = pa.table(
        {
            "i": pa.array([1, None, 3], pa.int32()),
            "u": pa.array([1, None, 3], pa.uint8()),
            "f": pa.array([1.0, None, 3.0], pa.float32()),
            "b": pa.array([True, None, False]),
            "s": pa.array(["a", None, "c"]),
            "d": pa.array(["x", "y", "x"]).dictionary_encode(),
            "v": pa.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]),
            "r": pa.array([[1.0], None, [2.0, 3.0]]),
            "n": pa.array([1, 2, 3], pa.int64()),
        }
    )
    out = arrow_to_astropy(t)
    for name, fill in [("i", -1), ("u", 0), ("b", False), ("s", "")]:
        assert isinstance(out[name], MaskedColumn)
        assert out[name].mask.tolist() == [False, True, False]
        assert np.ma.getdata(out[name])[1] == fill
    assert np.isnan(np.ma.getdata(out["f"])[1])
    assert out["i"].dtype == np.int32
    assert out["b"].dtype == bool
    assert out["d"].tolist() == ["x", "y", "x"]
    assert out["v"].shape == (3, 2)
    assert out["r"].dtype == object
    assert not isinstance(out["n"], MaskedColumn)


# ---- real data (skipped without PYIA_DR4_ROOT) ---------------------------------------

needs_dr4 = pytest.mark.skipif(
    not os.environ.get("PYIA_DR4_ROOT"), reason="PYIA_DR4_ROOT is not set"
)

# A source in region A0121 (from the DR4 lookup notes)
SID = 5821466159821506816


@needs_dr4
def test_real_region_of():
    assert region_of(SID) == "A0121"


@needs_dr4
def test_real_epoch_astrometry():
    ep = read_table("epoch_astrometry", [SID], columns=["transit_id", "obs_time_tcb"])
    assert len(ep) > 0
    assert set(ep["source_id"]) == {SID}
    assert ep["obs_time_tcb"].ndim == 2


@needs_dr4
def test_real_cone_search():
    src = read_table("gaia_source", [SID], columns=["ra", "dec"])
    ra0, dec0 = float(src["ra"][0]), float(src["dec"][0])
    rad = 0.01
    out = cone_search("gaia_source", ra0, dec0, rad, columns=["source_id"])
    assert SID in set(out["source_id"])
    assert np.all(_sep(ra0, dec0, out["ra"], out["dec"]) <= rad)
    # the same rows as the regions of those sources, cut on separation
    regs = sorted(set(region_of(np.asarray(out["source_id"]))))
    full = pa.concat_tables(
        [
            pyia.io.read_region(
                "gaia_source", r, ["source_id", "ra", "dec"], as_arrow=True
            )
            for r in regs
        ]
    )
    sep = _sep(ra0, dec0, full["ra"].to_numpy(), full["dec"].to_numpy())
    assert set(full["source_id"].to_numpy()[sep <= rad]) == set(out["source_id"])


@needs_dr4
def test_real_match_ids():
    nb = pyia.io.read_region(
        "dr3_neighbourhood",
        "A0121",
        columns=["dr3_source_id", "source_id", "probable_match"],
        as_arrow=True,
    )
    dr3 = nb["dr3_source_id"].to_numpy()
    prob = nb["probable_match"].to_numpy(zero_copy_only=False)
    uniq, counts = np.unique(dr3, return_counts=True)
    # only DR3 IDs in this region: the regions to read are chosen from the DR3 IDs
    here = region_of(uniq) == "A0121"
    uniq, counts = uniq[here], counts[here]
    one = uniq[counts == 1]
    single = one[np.isin(one, dr3[prob])][0]  # one probable candidate
    multi = uniq[counts > 2][0]  # several candidates

    out = match_ids([single, multi, 3080630718298138752], as_arrow=True)
    assert out["dr3_source_id"].to_pylist()[:2] == [single, multi]
    expected = nb["source_id"][int(np.flatnonzero(dr3 == single)[0])].as_py()
    assert out["source_id"][0].as_py() == expected
    assert out["n_candidates"].to_pylist()[:2] == [1, int(counts[uniq == multi][0])]
    # a GD-1 star that DR4 has only in all_source_astrometry: no row
    assert out["source_id"][2].as_py() is None
    assert out["n_candidates"][2].as_py() == 0

    # a GD-1 member with one probable match
    out = match_ids(np.array([3066258005375756288], dtype=">i8"))
    assert out["n_probable"].tolist() == [1]
    assert out["angular_distance"].quantity[0] < 60 * u.mas
