"""Unpack *Gaia* correlation vectors into correlation and covariance matrices.

*Gaia* stores correlation matrices as vectors that hold the strict upper triangle in
**column-major** order: for ``i < j``, the element ``M[i, j]`` is at index
``j * (j - 1) / 2 + i``, so the order is ``M01, M02, M12, M03, M13, M23, ...``. This is
used, for example, by the NSS ``corr_vec`` / ``correlations`` columns and the XP
``bp_coefficient_correlations`` / ``rp_coefficient_correlations`` columns.

The same ordering is documented for DR3, in the ``nss_two_body_orbit.corr_vec``
(https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_non--single_stars_tables/ssec_dm_nss_two_body_orbit.html)
and ``xp_continuous_mean_spectrum`` coefficient correlation
(https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_spectroscopic_tables/ssec_dm_xp_continuous_mean_spectrum.html)
descriptions, so these functions take no ``release`` argument.
"""

from __future__ import annotations

import math

import numpy as np
import numpy.typing as npt

__all__ = ["corr_vector_to_matrix", "cov_from_corr_vector"]


def _n_from_len(k: int) -> int:
    """The matrix size ``n`` with ``n (n - 1) / 2 == k``."""
    n = (1 + math.isqrt(1 + 8 * k)) // 2
    if n * (n - 1) // 2 != k:
        msg = f"length {k} is not n(n-1)/2 for any integer n"
        raise ValueError(msg)
    return n


def _upper_indices(n: int) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
    """Row and column indices of the strict upper triangle, in column-major order."""
    # tril_indices is row-major over the lower triangle: (1, 0), (2, 0), (2, 1), ...
    # Swapping rows and columns gives (0, 1), (0, 2), (1, 2), ...: column-major upper.
    lower_rows, lower_cols = np.tril_indices(n, -1)
    return lower_cols, lower_rows


def corr_vector_to_matrix(
    corr: npt.ArrayLike, n: int | None = None
) -> npt.NDArray[np.float64]:
    """Convert correlation vector(s) to symmetric correlation matrices.

    Parameters
    ----------
    corr : array-like
        Correlation vector(s) of length ``k = n (n - 1) / 2``, with shape ``(..., k)``.
        The elements are the strict upper triangle in column-major order (see
        :mod:`pyia.linalg`).
    n : int, optional
        The matrix size. By default it is inferred from ``k``.

    Returns
    -------
    matrix : `~numpy.ndarray`
        Correlation matrices with shape ``(..., n, n)``, symmetric, with a unit
        diagonal. NaN elements (e.g., parameters that were not fitted) stay NaN.

    Raises
    ------
    ValueError
        If ``k`` is not ``n (n - 1) / 2``.
    """
    c = np.asarray(corr, dtype=np.float64)
    if c.ndim == 0:
        msg = "corr must have at least one dimension"
        raise ValueError(msg)
    k = c.shape[-1]
    if n is None:
        n = _n_from_len(k)
    elif n * (n - 1) // 2 != k:
        msg = f"corr has length {k}, but n={n} needs length {n * (n - 1) // 2}"
        raise ValueError(msg)

    M = np.zeros((*c.shape[:-1], n, n), dtype=np.float64)
    diag = np.arange(n)
    M[..., diag, diag] = 1.0
    i, j = _upper_indices(n)
    M[..., i, j] = c
    M[..., j, i] = c
    return M


def cov_from_corr_vector(
    errors: npt.ArrayLike, corr: npt.ArrayLike
) -> npt.NDArray[np.float64]:
    """Build covariance matrices from errors and correlation vectors.

    Parameters
    ----------
    errors : array-like
        Per-parameter uncertainties, with shape ``(..., n)``.
    corr : array-like
        Correlation vector(s), with shape ``(..., n (n - 1) / 2)``, in the order
        described in :mod:`pyia.linalg`. The leading dimensions broadcast against those
        of ``errors``.

    Returns
    -------
    cov : `~numpy.ndarray`
        Covariance matrices with shape ``(..., n, n)``.
    """
    err = np.asarray(errors, dtype=np.float64)
    if err.ndim == 0:
        msg = "errors must have at least one dimension"
        raise ValueError(msg)
    M = corr_vector_to_matrix(corr, n=err.shape[-1])
    return M * err[..., :, None] * err[..., None, :]
