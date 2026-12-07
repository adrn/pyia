"""Decode *Gaia* digit-chain flag strings.

Many Apsis flags (e.g. ``flags_gspspec``, ``flags_gspspec_ann``, ``flags_flame``) are
strings in which character *k* is one digit for one quality aspect (0 is best, 9 is
worst or filtered). :func:`flag_digits` turns an array of such strings into an
``(N, n)`` integer array, so quality cuts become vectorized comparisons. For example,
the DR4 GSP-Spec recommended selection "characters 1--12 are all zero" is::

    d = flag_digits(flags_gspspec, 12)
    good = (d == 0).all(axis=1)

Column ``k`` of the output is 0-based, i.e. character ``k + 1`` in the data model.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import numpy.typing as npt

__all__ = ["flag_digits"]


def flag_digits(
    flags: Any, n: int | None = None, missing: int = 9
) -> npt.NDArray[np.int8]:
    """Split digit-chain flag strings into an ``(N, n)`` ``int8`` array.

    Parameters
    ----------
    flags : array-like
        A 1D array of strings: fixed-width bytes (e.g. ``|S59`` from FITS or HDF5),
        unicode or object strings, or a pyarrow string ``Array`` / ``ChunkedArray``.
    n : int, optional
        Keep only the first ``n`` characters. By default, the full width is kept.
    missing : int, optional
        The value for characters that are not digits, including the padding of short or
        empty strings (an empty string means no flags, i.e. no solution). The default,
        9 ("filtered"), makes missing values fail ``== 0`` cuts.

    Returns
    -------
    digits : `~numpy.ndarray`
        The digits, with shape ``(N, n)`` and dtype ``int8``.

    Raises
    ------
    TypeError
        If ``flags`` is not an array of strings.
    """
    if hasattr(flags, "to_numpy"):  # pyarrow Array or ChunkedArray
        flags = flags.to_numpy(zero_copy_only=False)
    a = np.asarray(flags)
    if a.dtype.kind in "UO":
        a = a.astype("S")
    if a.dtype.kind != "S":
        msg = f"expected strings, got dtype {a.dtype}"
        raise TypeError(msg)
    a = a.reshape(-1)
    if n is not None and n > a.dtype.itemsize:
        a = a.astype(f"S{n}")  # pad with null bytes, which become ``missing``
    a = np.ascontiguousarray(a)
    width = a.dtype.itemsize
    chars = a.view(np.uint8).reshape(a.shape[0], width)
    if n is not None:
        chars = chars[:, :n]
    out = chars.astype(np.int16) - ord("0")
    out[(out < 0) | (out > 9)] = missing
    return out.astype(np.int8)
