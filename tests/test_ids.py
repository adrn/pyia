"""Tests for pyia.ids (synthetic ids only)."""

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pytest

from pyia.ids import (
    component_number,
    decode_transit_id,
    dpc_code,
    healpix_id_string,
    healpix_index,
    pipeline_of,
)

SID = 4373465352415301632  # Gaia BH1 (DR4)


def _make_sid(hpx12: int, dpc: int = 0, running: int = 1, comp: int = 0) -> int:
    return (hpx12 << 35) | (dpc << 32) | (running << 7) | comp


def test_transit_id_decoding():
    obmt_units, fov_bits, row, pix = 123456789, 1, 5, 1234
    tid = (obmt_units << 17) | (fov_bits << 15) | (row << 12) | pix
    d = decode_transit_id(tid)
    assert d["obmt_ns"] == 204800 * obmt_units
    assert d["fov"] == 2
    assert d["ccd_row"] == row
    assert d["ac_pixel"] == pix
    assert np.ndim(d["fov"]) == 0


def test_transit_id_decoding_array():
    obmt = np.array([1, 2**41, 7])
    fov = np.array([0, 1, 3])
    row = np.array([1, 7, 4])
    pix = np.array([0, 4095, 17])
    tid = (obmt << 17) | (fov << 15) | (row << 12) | pix
    d = decode_transit_id(tid.astype(">i8"))
    np.testing.assert_array_equal(d["obmt_ns"], 204800 * obmt)
    np.testing.assert_array_equal(d["fov"], fov + 1)
    np.testing.assert_array_equal(d["ccd_row"], row)
    np.testing.assert_array_equal(d["ac_pixel"], pix)


def test_source_id_fields():
    assert healpix_index(SID, 12) == SID // 34359738368
    assert healpix_index(SID) == SID >> 35
    assert healpix_index(SID, 10) == SID // 549755813888
    assert healpix_index(SID, 0) == SID >> 59
    assert np.ndim(healpix_index(SID)) == 0
    assert component_number(SID) == SID & 0x7F
    assert dpc_code(SID) == (SID >> 32) & 7
    with pytest.raises(ValueError, match="level"):
        healpix_index(SID, 13)


def test_source_id_fields_synthetic():
    sid = _make_sid(hpx12=123456, dpc=5, running=999, comp=3)
    assert healpix_index(sid) == 123456
    assert dpc_code(sid) == 5
    assert component_number(sid) == 3


def test_healpix_id_string():
    s = healpix_id_string(SID)
    assert isinstance(s, str)
    assert len(s) == 13
    # Rebuild the level-12 index from the string
    pix = int(s[0], 16)
    for c in s[1:]:
        pix = 4 * pix + int(c)
    assert pix == healpix_index(SID)

    # Base pixel 11 (B), all sub-pixel digits = 3: the last level-12 pixel
    last = 12 * 4**12 - 1
    assert healpix_id_string(_make_sid(last)) == "B" + "3" * 12
    assert healpix_id_string(_make_sid(0)) == "0" * 13
    # Sub-pixel digits 0,1,2,3,... in base pixel 10
    digits = [0, 1, 2, 3] * 3
    pix = 10
    for d in digits:
        pix = 4 * pix + d
    assert healpix_id_string(_make_sid(pix)) == "A" + "".join(map(str, digits))


def test_healpix_id_string_array():
    sids = np.array([[SID, _make_sid(0)], [_make_sid(5), SID]])
    out = healpix_id_string(sids)
    assert out.shape == (2, 2)
    assert out.dtype.kind == "U"
    assert out[0, 0] == healpix_id_string(SID)
    assert out[0, 1] == "0" * 13
    assert out[1, 0] == "0" * 11 + "11"
    assert healpix_id_string([SID]).shape == (1,)


def test_pipeline_of():
    idu = _make_sid(1000, dpc=0, comp=0)
    sea_odd = _make_sid(1000, dpc=0, comp=1)
    sea_even = _make_sid(1000, dpc=5, comp=2)
    sif = _make_sid(1000, dpc=6, comp=0)
    sif_comp = _make_sid(1000, dpc=6, comp=5)  # SIF-CF takes precedence
    assert pipeline_of(idu) == "IDU"
    assert isinstance(pipeline_of(idu), str)
    assert idu % 128 == 0
    out = pipeline_of([idu, sea_odd, sea_even, sif, sif_comp])
    np.testing.assert_array_equal(
        out, ["IDU", "SEAPipe", "SEAPipe", "SIF-CF", "SIF-CF"]
    )
    assert pipeline_of(np.array([[idu], [sif]])).shape == (2, 1)
    assert pipeline_of(SID) == "IDU"


def test_big_endian_input():
    sids = np.array([SID, _make_sid(77, dpc=6, comp=9)], dtype=">i8")
    native = sids.astype(np.int64)
    np.testing.assert_array_equal(healpix_index(sids), native >> 35)
    np.testing.assert_array_equal(dpc_code(sids), [(SID >> 32) & 7, 6])
    np.testing.assert_array_equal(component_number(sids), [SID & 0x7F, 9])
    np.testing.assert_array_equal(healpix_id_string(sids), healpix_id_string(native))
    np.testing.assert_array_equal(pipeline_of(sids), pipeline_of(native))
    assert healpix_index(sids).dtype == np.dtype(np.int64)
    assert healpix_index(sids).dtype.isnative

    # The docstring advice: cast big-endian columns before pyarrow is_in
    with pytest.raises((pa.ArrowNotImplementedError, pa.ArrowInvalid, ValueError)):
        pc.is_in(pa.array(sids), value_set=pa.array([SID]))
    mask = pc.is_in(pa.array(sids.astype(np.int64)), value_set=pa.array([SID]))
    assert mask.to_pylist() == [True, False]
