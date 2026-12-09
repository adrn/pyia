"""Tests for the data release plumbing: release=, set_root/get_root, PYIA_<R>_ROOT."""

import pathlib

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import pyia.data
import pyia.io
from pyia._releases import LATEST_RELEASE, RELEASES, _check_release
from pyia.io import (
    get_dr4_root,
    get_root,
    list_tables,
    read_table,
    region_names,
    region_of,
    regions,
    set_dr4_root,
    set_root,
    table_files,
)

# Source IDs spread over the sky: level-12 HEALPix index in the top bits
SOURCE_IDS = np.sort(
    np.random.default_rng(42).integers(0, 12 * 4**12, size=50, dtype=np.int64) << 35
)


def _write_regions(tdir: pathlib.Path, tbl: pa.Table) -> None:
    """Write tbl as <tdir>/data/region=<r>/sector_000/<name>_<r>_000_000.parquet,
    with an _MD5SUM.txt, like the DR4 bulk download (one file per region)."""
    regs = region_of(tbl["source_id"].to_numpy())
    md5 = []
    for r in np.unique(regs):
        path = tdir / "data" / f"region={r}" / "sector_000"
        path.mkdir(parents=True)
        fname = path / f"{tdir.name}_{r}_000_000.parquet"
        pq.write_table(tbl.filter(pa.array(regs == r)), fname)
        md5.append(f"0123abcd  ./{fname.relative_to(tdir)}")
    (tdir / "_MD5SUM.txt").write_text("\n".join(md5) + "\n")


@pytest.fixture(scope="module")
def dr4(tmp_path_factory):
    root = tmp_path_factory.mktemp("dr4")
    tbl = pa.table({"source_id": SOURCE_IDS, "x": np.arange(len(SOURCE_IDS))})
    _write_regions(root / "GaiaSource", tbl)
    return root


@pytest.fixture
def clean_roots(monkeypatch):
    """No root set for any release, before and after the test."""
    for r in RELEASES:
        monkeypatch.delenv(f"PYIA_{r}_ROOT", raising=False)
        set_root(None, release=r)
    yield
    for r in RELEASES:
        set_root(None, release=r)


def test_releases():
    assert RELEASES == ("DR2", "EDR3", "DR3", "DR4")
    assert LATEST_RELEASE == "DR4"
    assert pyia.data.LATEST_RELEASE == LATEST_RELEASE
    assert set(pyia.REF_EPOCH) == set(RELEASES)

    assert _check_release("dr4") == "DR4"
    assert _check_release(" eDR3 ") == "EDR3"
    with pytest.raises(ValueError, match="Unknown Gaia data release 'DR9'"):
        _check_release("DR9")


def test_region_release():
    sid = 5821466159821506816
    assert region_of(sid, release="DR4") == region_of(sid) == "A0121"
    assert region_of(sid, release="dr4") == "A0121"
    assert np.all(region_of(SOURCE_IDS, release="DR4") == region_of(SOURCE_IDS))
    assert regions(release="DR4") == regions()
    assert region_names(SOURCE_IDS, release="DR4") == region_names(SOURCE_IDS)
    assert pyia.io._region_table("dr4") is pyia.io._region_table()  # cached

    # Known releases without region metadata, and unknown releases
    with pytest.raises(ValueError, match="No region metadata for Gaia DR3"):
        region_of(sid, release="DR3")
    with pytest.raises(ValueError, match="No region metadata for Gaia EDR3"):
        regions(release="EDR3")
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        region_names([sid], release="DR9")


@pytest.mark.usefixtures("clean_roots")
def test_set_get_root(dr4, monkeypatch, tmp_path):
    with pytest.raises(RuntimeError, match="PYIA_DR4_ROOT"):
        get_root()
    with pytest.raises(RuntimeError, match="PYIA_DR3_ROOT"):
        get_root(release="DR3")
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        get_root(release="DR9")
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        set_root(dr4, release="DR9")

    # Environment variable, per release
    monkeypatch.setenv("PYIA_DR4_ROOT", str(dr4))
    assert get_root() == get_root(release="dr4") == dr4
    with pytest.raises(RuntimeError, match="PYIA_DR3_ROOT"):
        get_root(release="DR3")
    monkeypatch.setenv("PYIA_DR3_ROOT", str(tmp_path))
    assert get_root(release="DR3") == tmp_path

    # set_root wins over the environment variable, root= wins over both
    set_root(tmp_path / "set")
    assert get_root() == tmp_path / "set"
    assert get_root(dr4) == dr4
    assert get_root(release="DR3") == tmp_path  # other releases unaffected
    set_root(None)
    assert get_root() == dr4

    set_root(tmp_path / "dr3", release="DR3")
    assert get_root(release="DR3") == tmp_path / "dr3"
    assert get_root() == dr4


@pytest.mark.usefixtures("clean_roots")
def test_dr4_aliases(dr4, tmp_path):
    set_dr4_root(dr4)
    assert get_dr4_root() == get_root() == get_root(release="DR4") == dr4
    assert get_dr4_root(tmp_path) == tmp_path

    set_root(tmp_path, release="DR4")
    assert get_dr4_root() == tmp_path

    set_dr4_root(None)
    with pytest.raises(RuntimeError, match="PYIA_DR4_ROOT"):
        get_dr4_root()


@pytest.mark.usefixtures("clean_roots")
def test_read_with_release(dr4, monkeypatch):
    sid = SOURCE_IDS[::7]
    monkeypatch.setenv("PYIA_DR4_ROOT", str(dr4))

    assert list_tables(release="DR4") == list_tables()
    assert list_tables(release="DR4")["gaia_source"] == dr4 / "GaiaSource"
    assert pyia.io.table_dir("gaia_source", release="DR4") == dr4 / "GaiaSource"
    assert table_files("gaia_source", release="DR4") == table_files("gaia_source")

    tbl = read_table("gaia_source", source_id=sid, release="DR4")
    assert set(tbl["source_id"]) == set(sid)
    tbl = pyia.io.read_parquet("gaia_source", source_id=sid, release="DR4")
    assert set(tbl["source_id"]) == set(sid)
    assert pyia.io.open_dataset("gaia_source", release="DR4").count_rows() == len(
        SOURCE_IDS
    )
    r = region_of(sid[0])
    tbl = pyia.io.read_region("gaia_source", r, release="DR4")
    assert set(tbl["source_id"]) == set(SOURCE_IDS[region_of(SOURCE_IDS) == r])

    # Table names are looked up under the root of the requested release
    with pytest.raises(FileNotFoundError, match="PYIA_DR3_ROOT"):
        read_table("gaia_source", source_id=sid, release="DR3")
    with pytest.raises(FileNotFoundError, match="PYIA_DR3_ROOT"):
        pyia.io.table_dir("gaia_source", release="DR3")
    with pytest.raises(RuntimeError, match="PYIA_DR3_ROOT"):
        list_tables(release="DR3")

    # A DR3 root works for paths, but region pruning needs region metadata
    monkeypatch.setenv("PYIA_DR3_ROOT", str(dr4))
    with pytest.raises(ValueError, match="No region metadata for Gaia DR3"):
        read_table("gaia_source", source_id=sid, release="DR3")
    with pytest.raises(ValueError, match="Unknown Gaia data release"):
        read_table("gaia_source", source_id=sid, release="DR9")
