"""Tests for pyia.linalg."""

import numpy as np
import numpy.typing as npt
import pytest

from pyia.linalg import corr_vector_to_matrix, cov_from_corr_vector


def _loop_reference(corr: npt.ArrayLike, n: int) -> npt.NDArray[np.float64]:
    """Straightforward loop over the column-major strict upper triangle."""
    c = np.asarray(corr, dtype=np.float64)
    M = np.eye(n)
    k = 0
    for j in range(1, n):
        for i in range(j):
            M[i, j] = M[j, i] = c[k]
            k += 1
    return M


def test_corr_vector_column_major():
    # M01, M02, M12 for n = 3
    M = corr_vector_to_matrix([0.1, 0.2, 0.3])
    assert M[0, 1] == 0.1
    assert M[0, 2] == 0.2
    assert M[1, 2] == 0.3
    assert M[2, 1] == 0.3
    np.testing.assert_array_equal(np.diag(M), 1.0)
    C = cov_from_corr_vector([1.0, 2.0, 3.0], [0.1, 0.2, 0.3])
    assert np.isclose(C[1, 2], 0.3 * 2 * 3)
    assert np.isclose(C[2, 2], 9.0)
    with pytest.raises(ValueError, match="n\\(n-1\\)/2"):
        corr_vector_to_matrix([0.1, 0.2])


def test_index_formula():
    n = 7
    k = n * (n - 1) // 2
    M = corr_vector_to_matrix(np.arange(k, dtype=float))
    for j in range(n):
        for i in range(j):
            assert M[i, j] == j * (j - 1) // 2 + i
            assert M[j, i] == M[i, j]
    # Not row-major
    assert M[0, 3] == 3
    assert M[1, 2] == 2


@pytest.mark.parametrize("n", [1, 2, 5, 22])
def test_matches_loop(n):
    rng = np.random.default_rng(42)
    corr = rng.uniform(-1, 1, n * (n - 1) // 2)
    np.testing.assert_array_equal(corr_vector_to_matrix(corr), _loop_reference(corr, n))
    np.testing.assert_array_equal(
        corr_vector_to_matrix(corr, n=n), _loop_reference(corr, n)
    )


def test_stacked_input():
    rng = np.random.default_rng(0)
    n = 6
    corr = rng.uniform(-1, 1, (4, 3, n * (n - 1) // 2))
    M = corr_vector_to_matrix(corr)
    assert M.shape == (4, 3, n, n)
    for idx in np.ndindex(4, 3):
        np.testing.assert_array_equal(M[idx], _loop_reference(corr[idx], n))

    err = rng.uniform(0.1, 2, (4, 3, n))
    C = cov_from_corr_vector(err, corr)
    assert C.shape == (4, 3, n, n)
    for idx in np.ndindex(4, 3):
        ref = _loop_reference(corr[idx], n) * np.outer(err[idx], err[idx])
        np.testing.assert_allclose(C[idx], ref)

    # Leading dimensions broadcast: one correlation vector for many error vectors
    C1 = cov_from_corr_vector(err[:, 0], corr[0, 0])
    assert C1.shape == (4, n, n)
    np.testing.assert_allclose(
        C1[2], _loop_reference(corr[0, 0], n) * np.outer(err[2, 0], err[2, 0])
    )


def test_nan_and_length_checks():
    M = corr_vector_to_matrix([0.1, np.nan, 0.3])
    assert np.isnan(M[0, 2])
    assert np.isnan(M[2, 0])
    np.testing.assert_array_equal(np.diag(M), 1.0)
    assert np.isfinite(M[0, 1])
    with pytest.raises(ValueError, match="n=4"):
        corr_vector_to_matrix([0.1, 0.2, 0.3], n=4)
    with pytest.raises(ValueError, match="needs length"):
        cov_from_corr_vector([1.0, 2.0], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError, match="at least one dimension"):
        corr_vector_to_matrix(0.5)
