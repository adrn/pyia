"""Tests for reading Gaia DR4-style (Hive-partitioned) parquet tables."""

import pathlib

import astropy.units as u
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from astropy.table import Table
from astropy.utils.data import get_pkg_data_filename

from pyia import GaiaData, read_parquet
from pyia.io import region_names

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
    """Write a pyarrow table as <root>/data/region=<level-2 tile>/sector_0/*.parquet"""
    tbl = tbl.replace_schema_metadata(FOOTER)
    sid = tbl["source_id"].to_numpy()
    regions = np.array([next(r for r in region_names([s]) if len(r) == 3) for s in sid])
    for r in np.unique(regions):
        path = root / "data" / f"region={r}" / "sector_0"
        path.mkdir(parents=True)
        pq.write_table(tbl.filter(pa.array(regions == r)), path / "part-0.parquet")
    (root / "_MD5SUM.txt").write_text("not a parquet file\n")
    return root


@pytest.fixture(scope="module")
def dr4(tmp_path_factory):
    root = tmp_path_factory.mktemp("dr4")
    src = Table.read(
        get_pkg_data_filename("data/gdr3_sm.fits"), unit_parse_strict="silent"
    )
    sid = np.asarray(src["source_id"], dtype=np.int64)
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
    _write_regions(root / "EpochPhotometry", ep)

    flux = pa.array(np.ones(len(sid) * 961, dtype=np.float32))
    rvs = pa.table(
        {
            "source_id": sid,
            "flux": pa.FixedSizeListArray.from_arrays(flux, 961),
            "flux_error": pa.FixedSizeListArray.from_arrays(flux, 961),
        }
    )
    _write_regions(root / "RvsMeanSpectrum", rvs)
    return root, src


def test_region_names():
    # Examples from the DR4 partitioning description: tile 156 at level 4 is "02130",
    # inside tile 39 at level 3 ("0213") and tile 9 at level 2 ("021")
    names = region_names([156 << 51])
    assert {"021", "0213", "02130"} <= set(names)
    assert all(3 <= len(n) <= 7 for n in names)
    # Level-0 tiles 10 and 11 use uppercase hex, as in the DR4 directory names
    assert "A00" in region_names([10 << 59])


def test_read_gaia_source(dr4):
    root, src = dr4
    gd = GaiaData(root / "GaiaSource")
    assert len(gd) == len(src)
    assert set(gd.source_id) == set(src["source_id"])
    assert all(len(r) == 3 for r in gd.data["region"])  # leading zeros kept

    tbl = read_parquet(root / "GaiaSource", columns=["source_id", "pmra", "parallax"])
    assert tbl.colnames == ["source_id", "pmra", "parallax"]
    assert tbl["pmra"].unit == u.mas / u.yr
    assert tbl["parallax"].unit == u.mas

    gd = GaiaData(root / "GaiaSource", filters=[("phot_g_mean_mag", "<", 15)])
    assert len(gd) == np.sum(np.asarray(src["phot_g_mean_mag"]) < 15)

    # GaiaData methods work on parquet-loaded data
    gd.get_cov()
    assert len(gd.get_skycoord(distance=False)) == len(gd)


def test_read_by_source_id(dr4):
    root, src = dr4
    subset = np.asarray(src["source_id"][::100])
    tbl = read_parquet(root / "EpochPhotometry", source_id=subset)
    assert set(tbl["source_id"]) == set(subset)
    assert len(tbl) == 4 * len(subset)
    assert tbl["g_obs_time"].mask.sum() == len(subset)  # nulls are masked
    assert all(len(r) == 3 for r in tbl["region"])  # partitions parsed from file list

    # Relative paths and sources with no data in the table
    rel = (root / "EpochPhotometry").relative_to(pathlib.Path.cwd(), walk_up=True)
    assert len(read_parquet(rel, source_id=subset)) == 4 * len(subset)
    assert len(read_parquet(rel, source_id=[156 << 51])) == 0


def test_timeseries(dr4):
    root, _ = dr4
    gd = GaiaData(root / "GaiaSource")[:10]
    ts = gd.get_timeseries(root / "EpochPhotometry")
    assert set(ts) == set(gd.source_id)
    for t in ts.values():
        assert len(t) == 3
        assert t.time.scale == "tcb"
        assert np.all(np.diff(t.time.jd) > 0)

    # Also works with a pre-loaded table
    ts2 = gd.get_timeseries(read_parquet(root / "EpochPhotometry"))
    assert set(ts2) == set(ts)


def test_rvs_spectra(dr4):
    root, _ = dr4
    gd = GaiaData(root / "GaiaSource")[:10]
    spec = gd.get_rvs_spectra(root / "RvsMeanSpectrum")
    assert spec.flux.shape == (10, 961)
    assert u.allclose(spec.spectral_axis[[0, -1]], [846, 870] * u.nm)
    assert set(spec.meta["table"]["source_id"]) == set(gd.source_id)
