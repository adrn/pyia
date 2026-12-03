"""Tests for reading Gaia DR4-style (Hive-partitioned) parquet tables."""

import pathlib

import astropy.units as u
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq
import pytest
from astropy.table import Table
from astropy.utils.data import get_pkg_data_filename

import pyia.io
from pyia import GaiaData, read_parquet, read_table
from pyia.io import list_tables, region_names, region_of, regions, set_dr4_root

# VOTable-in-footer metadata, including a bare <Fg> tag like some real DR4 footers
FOOTER = {
    b"IVOA.VOTable-Parquet.content": b"""<?xml version="1.0"?><VOTABLE><RESOURCE><TABLE>
<FIELD name="ra" datatype="double" unit="deg"/>
<FIELD unit="mas" datatype="double" name="parallax"/>
<FIELD name="pmra" datatype="double" unit="mas.yr**-1"/>
<FIELD name="g_obs_time" datatype="double" unit="d"/>
<Fg>
</TABLE></RESOURCE></VOTABLE>"""
}


def _write_regions(root: pathlib.Path, tbl: pa.Table) -> pathlib.Path:
    """Write a pyarrow table like the DR4 bulk download, sorted by source_id:
    <root>/data/region=<r>/sector_<k>/<name>_<r>_<k>_<j>.parquet, with up to 4 files in
    2 sectors per region, and an _MD5SUM.txt listing them.
    """
    tbl = tbl.replace_schema_metadata(FOOTER).sort_by("source_id")
    regs = region_of(tbl["source_id"].to_numpy())
    md5 = []
    for r in np.unique(regs):
        sub = tbl.filter(pa.array(regs == r))
        # split on source_id boundaries so files don't overlap
        sid = sub["source_id"].to_numpy()
        uniq = np.unique(sid)
        for j, chunk in enumerate(np.array_split(uniq, min(4, len(uniq)))):
            path = root / "data" / f"region={r}" / f"sector_{j // 2:03d}"
            path.mkdir(parents=True, exist_ok=True)
            fname = path / f"{root.name}_{r}_{j // 2:03d}_{j:03d}.parquet"
            pq.write_table(sub.filter(pa.array(np.isin(sid, chunk))), fname)
            md5.append(f"0123abcd  ./{fname.relative_to(root)}")
    (root / "_MD5SUM.txt").write_text("\n".join(md5) + "\n")
    return root


@pytest.fixture(scope="module")
def dr4(tmp_path_factory):
    root = tmp_path_factory.mktemp("dr4")
    src = Table.read(
        get_pkg_data_filename("data/gdr3_sm.fits"), unit_parse_strict="silent"
    )
    sid = np.asarray(src["source_id"], dtype=np.int64)
    # gaia_source ids are DR3 ids, which also encode the HEALPix index
    _write_regions(
        root / "GaiaSource", pa.Table.from_pandas(src.to_pandas(), preserve_index=False)
    )

    # 3 transits per source, plus one with a null time
    n = 4
    ep_sid = np.repeat(sid, n)
    t = np.tile([3000.0, 1000.0, 2000.0, np.nan], len(sid))
    ep = pa.table(
        {
            "source_id": ep_sid,
            "transit_id": np.arange(len(ep_sid)),
            "g_obs_time": pa.array(t, from_pandas=True),
            "g_flux": np.ones(len(ep_sid)),
        }
    )
    _write_regions(root / "Photometry" / "EpochPhotometry", ep)

    flux = pa.array(np.ones(len(sid) * 961, dtype=np.float32))
    rvs = pa.table(
        {
            "source_id": sid,
            "flux": pa.FixedSizeListArray.from_arrays(flux, 961),
            "flux_error": pa.FixedSizeListArray.from_arrays(flux, 961),
        }
    )
    _write_regions(root / "Spectroscopy" / "RvsMeanSpectrum", rvs)
    return root, src


def test_regions():
    names = regions()
    assert len(names) == 1788
    assert all(3 <= len(n) <= 7 for n in names)  # levels 2 to 6
    assert names[0] == "000"

    # Example from the DR4 lookup notes
    assert region_of(5821466159821506816) == "A0121"
    assert isinstance(region_of(5821466159821506816), str)

    # Each region's first level-8 pixel maps back to that region; level-0 tiles
    # 10 and 11 use uppercase hex, as in the DR4 directory names
    names_sorted, first = pyia.io._region_table()
    assert np.all(region_of(first << 43) == names_sorted)
    assert np.all(region_of((first << 43) + (1 << 43) - 1) == names_sorted)
    assert region_of(10 << 59).startswith("A")
    assert region_of(11 << 59).startswith("B")

    sid = [5821466159821506816, 0, 5821466159821506816]
    assert region_names(sid) == sorted({"A0121", "000"})


def test_read_gaia_source(dr4):
    root, src = dr4
    gd = GaiaData(root / "GaiaSource")
    assert len(gd) == len(src)
    assert set(gd.source_id) == set(src["source_id"])
    assert set(gd.data["region"]) <= set(regions())  # leading zeros kept

    tbl = read_parquet(root / "GaiaSource", columns=["source_id", "pmra", "parallax"])
    assert tbl.colnames == ["source_id", "pmra", "parallax"]
    assert tbl["pmra"].unit == u.mas / u.yr
    assert tbl["parallax"].unit == u.mas

    gd = GaiaData(root / "GaiaSource", filters=[("phot_g_mean_mag", "<", 15)])
    assert len(gd) == np.sum(np.asarray(src["phot_g_mean_mag"]) < 15)

    # GaiaData methods work on parquet-loaded data
    gd.get_cov()
    assert len(gd.get_skycoord(distance=False)) == len(gd)


def test_lazy_gaia_source(dr4):
    root, src = dr4
    gd = GaiaData(root / "GaiaSource")
    dset = gd.data
    assert isinstance(dset, ds.Dataset)

    # None of these read the data
    assert "region" in gd.colnames
    assert "parallax" in dir(gd)
    assert len(gd) == len(src)
    assert "lazy" in repr(gd)
    assert str(gd).split()[0] == "ra"  # a preview of the first rows
    assert not hasattr(gd, "_repr_html_")
    assert gd.data is dset

    # The first value access loads the table, once, in place
    assert set(gd.source_id) == set(src["source_id"])
    assert not gd.is_lazy
    assert isinstance(gd.data, Table)
    assert set(gd.data["region"]) <= set(regions())  # leading zeros kept
    assert gd.units["pmra"] == u.mas / u.yr  # units from the parquet footer


def test_lazy_columns_and_filters(dr4):
    root, src = dr4
    cols = ["source_id", "parallax", "phot_g_mean_mag"]
    gd = GaiaData(
        root / "GaiaSource", columns=cols, filters=[("phot_g_mean_mag", "<", 15)]
    )
    n = np.sum(np.asarray(src["phot_g_mean_mag"]) < 15)
    assert gd.is_lazy
    assert gd.colnames == cols
    assert len(gd) == n

    loaded = gd.load()
    assert loaded is gd  # loaded in place
    assert not loaded.is_lazy
    assert loaded.data.colnames == cols
    assert len(loaded) == n
    assert loaded.units["parallax"] == u.mas

    with pytest.raises(TypeError, match="nonsense"):
        GaiaData(root / "GaiaSource", nonsense=1)


def test_lazy_filter_matches_eager(dr4):
    root, _ = dr4
    lazy = GaiaData(root / "GaiaSource")
    eager = GaiaData(root / "GaiaSource").load()

    ranges = {"parallax": (0.5, 5) * u.mas, "phot_g_mean_mag": (None, 15 * u.mag)}
    lazy_f = lazy.filter(**ranges)
    assert lazy_f.is_lazy
    assert lazy.filter().is_lazy
    assert lazy.is_lazy  # filtering doesn't load

    eager_f = eager.filter(**ranges)
    assert not eager_f.is_lazy
    assert len(eager_f) > 0
    assert set(lazy_f.source_id) == set(eager_f.source_id)

    # Chained filters are ANDed
    chained = lazy.filter(parallax=(0.5, 5) * u.mas).filter(
        phot_g_mean_mag=(None, 15 * u.mag)
    )
    assert chained.is_lazy
    assert set(chained.source_id) == set(eager_f.source_id)


def test_filter_expressions(dr4):
    root, src = dr4
    eager = GaiaData(root / "GaiaSource").load()
    g = np.asarray(eager.data["phot_g_mean_mag"])
    expected = set(eager.source_id[g < 15])

    for gd in (GaiaData(root / "GaiaSource"), eager):
        for f in (pc.field("phot_g_mean_mag") < 15, [("phot_g_mean_mag", "<", 15)]):
            out = gd.filter(f)
            assert out.is_lazy == gd.is_lazy
            assert set(out.source_id) == expected

    # Region (a partition column for lazy data, a string column once loaded)
    sid = np.asarray(src["source_id"], dtype=np.int64)
    r = region_of(sid[0])
    for gd in (GaiaData(root / "GaiaSource"), eager):
        out = gd.filter(pc.field("region") == r)
        assert set(out.source_id) == set(sid[region_of(sid) == r])


def test_open_dataset_region_pruning(dr4):
    root, src = dr4
    r = region_of(int(src["source_id"][0]))
    dset = pyia.io.open_dataset(root / "GaiaSource")
    # Fragments carry their region, so a region filter skips other regions' files
    frags = list(dset.get_fragments(filter=pc.field("region") == r))
    assert 0 < len(frags) < len(list(dset.get_fragments()))
    assert all(f"region={r}/" in f.path for f in frags)


def test_filter_units(dr4):
    root, _ = dr4
    for gd in (GaiaData(root / "GaiaSource"), GaiaData(root / "GaiaSource").load()):
        a = gd.filter(parallax=(0.5, 5) * u.mas)
        b = gd.filter(parallax=(0.5e-3, 5e-3) * u.arcsec)
        assert len(a) > 0
        assert set(a.source_id) == set(b.source_id)
        with pytest.raises(u.UnitConversionError):
            gd.filter(parallax=(0.5, 5))


def test_gaiadata_from_arrow(dr4):
    root, src = dr4
    pa_tbl = read_table(root / "GaiaSource", as_arrow=True)

    gd = GaiaData(pa_tbl)
    assert not gd.is_lazy
    assert len(gd) == len(src)
    assert gd.units["parallax"] == u.mas

    lazy = GaiaData(ds.dataset(pa_tbl), filters=[("phot_g_mean_mag", "<", 15)])
    assert lazy.is_lazy
    assert len(lazy) == np.sum(np.asarray(src["phot_g_mean_mag"]) < 15)


@pytest.mark.parametrize("lazy", [False, True])
def test_null_values(lazy):
    t = pa.table(
        {
            "source_id": [1, 2, 3],
            "flag": pa.array([True, None, False]),
            "ival": pa.array([5, None, 7], pa.int64()),
            "uval": pa.array([5, None, 7], pa.uint8()),
            "fval": pa.array([1.0, None, 2.0]),
            "sval": pa.array(["x", None, "z"]),
        }
    )

    def make() -> GaiaData:
        return GaiaData(ds.dataset(t) if lazy else t)

    # Attribute access fills nulls by type
    g = make()
    assert np.asarray(g.flag).tolist() == [True, False, False]
    assert np.asarray(g.ival).tolist() == [5, -1, 7]
    assert np.asarray(g.uval).tolist() == [5, 0, 7]
    assert np.isnan(np.asarray(g.fval)[1])
    assert np.asarray(g.sval).tolist() == ["x", "", "z"]

    # Comparisons in filters drop nulls, the same way for in-memory and lazy data
    assert np.asarray(make().filter([("flag", "==", False)]).source_id).tolist() == [3]
    assert np.asarray(make().filter(ival=(None, 6)).source_id).tolist() == [1]
    assert np.asarray(make().filter(sval=("a", None)).source_id).tolist() == [1, 3]


def test_lazy_custom_distance_column(dr4):
    root, _ = dr4
    pa_tbl = read_table(root / "GaiaSource", as_arrow=True)
    pa_tbl = pa_tbl.append_column("dist", pa.array(np.full(pa_tbl.num_rows, 2.0)))

    gd = GaiaData(ds.dataset(pa_tbl), distance_colname="dist", distance_unit=u.kpc)
    assert gd.is_lazy
    assert gd.units["dist"] == u.kpc
    assert u.allclose(gd.get_distance(), 2 * u.kpc)

    with pytest.raises(ValueError, match="does not have a unit"):
        GaiaData(ds.dataset(pa_tbl), distance_colname="dist")


def test_lazy_mutation_loads(dr4):
    root, src = dr4
    gd = GaiaData(root / "GaiaSource")
    gd["flag"] = np.zeros(len(src), dtype=bool)
    assert not gd.is_lazy
    assert "flag" in gd.colnames


def test_read_by_source_id(dr4):
    root, src = dr4
    subset = np.asarray(src["source_id"][::100])
    tbl = read_parquet(root / "Photometry/EpochPhotometry", source_id=subset)
    assert set(tbl["source_id"]) == set(subset)
    assert len(tbl) == 4 * len(subset)
    assert tbl["g_obs_time"].mask.sum() == len(subset)  # nulls are masked
    assert tbl["g_obs_time"].unit == u.day

    # Relative paths and sources with no data in the table
    rel = (root / "Photometry/EpochPhotometry").relative_to(
        pathlib.Path.cwd(), walk_up=True
    )
    assert len(read_parquet(rel, source_id=subset)) == 4 * len(subset)
    assert len(read_parquet(rel, source_id=[156 << 51])) == 0


def test_timeseries(dr4):
    root, _ = dr4
    gd = GaiaData(root / "GaiaSource")[:10]
    ts = gd.get_timeseries(root / "Photometry/EpochPhotometry")
    assert set(ts) == set(gd.source_id)
    for t in ts.values():
        assert len(t) == 3
        assert t.time.scale == "tcb"
        assert np.all(np.diff(t.time.jd) > 0)

    # Also works with a pre-loaded table
    ts2 = gd.get_timeseries(read_parquet(root / "Photometry/EpochPhotometry"))
    assert set(ts2) == set(ts)


def test_rvs_spectra(dr4):
    root, _ = dr4
    gd = GaiaData(root / "GaiaSource")[:10]
    spec = gd.get_rvs_spectra(root / "Spectroscopy/RvsMeanSpectrum")
    assert spec.flux.shape == (10, 961)
    assert u.allclose(spec.spectral_axis[[0, -1]], [846, 870] * u.nm)
    assert set(spec.meta["table"]["source_id"]) == set(gd.source_id)


@pytest.fixture
def dr4_root(dr4, monkeypatch):
    root, src = dr4
    monkeypatch.delenv("PYIA_DR4_ROOT", raising=False)
    set_dr4_root(root)
    yield root, src
    set_dr4_root(None)


def test_list_tables(dr4_root):
    root, _ = dr4_root
    tables = list_tables()
    assert tables["gaia_source"] == root / "GaiaSource"  # table at the group level
    assert tables["epoch_photometry"] == root / "Photometry" / "EpochPhotometry"
    assert tables["rvs_mean_spectrum"] == root / "Spectroscopy" / "RvsMeanSpectrum"


def test_root_from_env(dr4, monkeypatch):
    root, src = dr4
    set_dr4_root(None)
    monkeypatch.delenv("PYIA_DR4_ROOT", raising=False)
    with pytest.raises(FileNotFoundError, match="PYIA_DR4_ROOT"):
        read_table("gaia_source", source_id=src["source_id"][:3])

    monkeypatch.setenv("PYIA_DR4_ROOT", str(root))
    tbl = read_table("gaia_source", source_id=src["source_id"][:3])
    assert len(tbl) == 3

    # explicit root= wins
    monkeypatch.setenv("PYIA_DR4_ROOT", "/nonexistent")
    assert (
        len(read_table("gaia_source", source_id=src["source_id"][:3], root=root)) == 3
    )


def test_read_table(dr4_root):
    root, src = dr4_root
    sid = np.asarray(src["source_id"], dtype=np.int64)
    subset = sid[::37]

    tbl = read_table("gaia_source", source_id=subset, columns=["parallax", "ra"])
    assert tbl.colnames == ["source_id", "parallax", "ra"]  # id column added
    assert set(tbl["source_id"]) == set(subset)
    assert len(tbl) == len(subset)
    assert tbl["parallax"].unit == u.mas

    # Same result by relative path, absolute path, and with duplicated input ids
    for t in ("GaiaSource", root / "GaiaSource"):
        tbl2 = read_table(t, source_id=np.concatenate([subset, subset]))
        assert set(tbl2["source_id"]) == set(subset)
        assert len(tbl2) == len(subset)

    # Raw pyarrow output
    pa_tbl = read_table("epoch_photometry", source_id=subset, as_arrow=True)
    assert isinstance(pa_tbl, pa.Table)
    assert pa_tbl.num_rows == 4 * len(subset)

    # Extra filters are combined with the id selection
    g = np.asarray(src["phot_g_mean_mag"])
    tbl = read_table(
        "gaia_source", source_id=subset, filters=[("phot_g_mean_mag", "<", 15)]
    )
    assert len(tbl) == np.sum(g[::37] < 15)

    # Sources not in the table give an empty table with the right columns
    empty = read_table("gaia_source", source_id=[156 << 51], columns=["ra"])
    assert len(empty) == 0
    assert empty.colnames == ["source_id", "ra"]

    # Whole (small) table, read through _MD5SUM.txt
    assert len(read_table("gaia_source")) == len(src)

    # GaiaData by table name, and time series by table name
    gd = GaiaData("gaia_source", source_id=subset)
    assert not gd.is_lazy  # source_id selections are read right away
    assert len(gd) == len(subset)
    assert set(gd.get_timeseries("epoch_photometry")) == set(subset)


def test_read_region(dr4_root):
    _, src = dr4_root
    sid = np.asarray(src["source_id"], dtype=np.int64)
    r = region_of(sid[0])
    tbl = pyia.io.read_region("gaia_source", r)
    assert len(tbl) > 0
    assert set(tbl["source_id"]) == set(sid[region_of(sid) == r])


def test_bisection_opens_few_footers(dr4_root, monkeypatch):
    _, src = dr4_root
    sid = np.asarray(src["source_id"], dtype=np.int64)
    calls = []
    orig = pyia.io._id_range

    def counting(path, id_column):
        calls.append(path)
        return orig(path, id_column)

    monkeypatch.setattr(pyia.io, "_id_range", counting)
    # one source: at most ceil(log2(4)) + 1 footers in its region (4 files max)
    tbl = read_table("epoch_photometry", source_id=sid[:1])
    assert len(tbl) == 4
    assert 1 <= len(calls) <= 3
