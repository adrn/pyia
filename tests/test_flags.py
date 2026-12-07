"""Tests for pyia.flags."""

import numpy as np
import pyarrow as pa
import pytest

from pyia.flags import flag_digits


def test_flag_digits_bytes_and_padding():
    a = np.array([b"0120", b"9", b""], dtype="S4")
    d = flag_digits(a)
    assert d.dtype == np.int8
    np.testing.assert_array_equal(d, [[0, 1, 2, 0], [9, 9, 9, 9], [9, 9, 9, 9]])
    np.testing.assert_array_equal(flag_digits(a, 2), [[0, 1], [9, 9], [9, 9]])


def test_flag_digits_str_and_arrow():
    exp = [[0, 0, 3], [1, 2, 9]]
    np.testing.assert_array_equal(flag_digits(["003", "129"]), exp)
    np.testing.assert_array_equal(
        flag_digits(np.array(["003", "129"], dtype=object)), exp
    )
    np.testing.assert_array_equal(flag_digits(pa.array(["003", "129"])), exp)
    np.testing.assert_array_equal(
        flag_digits(pa.chunked_array([["003"], ["129"]])), exp
    )


def test_flag_digits_missing_and_errors():
    d = flag_digits(["0x1", "  "], missing=-1)
    np.testing.assert_array_equal(d, [[0, -1, 1], [-1, -1, -1]])
    with pytest.raises(TypeError, match="expected strings"):
        flag_digits(np.array([1, 2]))


def test_flag_digits_recommended_cut():
    flags = np.array([b"000000000000123", b"000000000010000"], dtype="S15")
    good = (flag_digits(flags, 12) == 0).all(axis=1)
    np.testing.assert_array_equal(good, [True, False])


def test_flag_digits_n_wider_than_strings():
    """Characters beyond the longest string are ``missing``, so shape is (N, n)."""
    d = flag_digits(pa.array(["0000000000", ""]), 12)
    assert d.shape == (2, 12)
    assert np.all(d[0, :10] == 0)
    assert np.all(d[:, 10:] == 9)
    assert not (d == 0).all(axis=1).any()
