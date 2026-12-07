"""Decode the bit fields of *Gaia* ``source_id`` and ``transit_id`` values.

All functions are vectorized: they accept a scalar or an array of ids and return a
scalar or an array of the same shape. Inputs are cast to native-endian ``int64`` first,
so big-endian columns read from FITS files work directly.

``source_id`` bit layout (bit 1 is the least significant bit):

=========  =================================  ============================
Bits       Field                              Decoding
=========  =================================  ============================
36--63     nested HEALPix level-12 index      ``source_id >> 35``
33--35     Data Processing Centre (DPC) code  ``(source_id >> 32) & 7``
8--32      running number
1--7       component number                   ``source_id & 0x7F``
=========  =================================  ============================

The DPC code is 0 for IGSL sources, 5 for sources from the bright-star list, and 6 for
sources from the crowded-field (SIF-CF) processing. The component number is non-zero
for environment components found by SEAPipe.

``transit_id`` bit layout, as used in all epoch tables:

* OBMT [ns] = ``204800 * ((transit_id >> 17) & 0x3FFFFFFFFFF)``
* field of view = ``1 + ((transit_id >> 15) & 3)`` (1 preceding, 2 following; 3 and 4
  mark virtual objects)
* CCD row = ``(transit_id >> 12) & 7``
* across-scan acquisition pixel in AF1 = ``transit_id & 0xFFF``

The ``transit_id`` encoding is the one documented for DR3 in the ``epoch_photometry``
table of the DR3 data model
(https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html),
and is unchanged in DR4. These encodings have been stable across releases, so the
functions here take no ``release`` argument.

.. note::

    ``source_id`` columns read from FITS files are big-endian, and
    ``pyarrow.compute.is_in`` rejects big-endian arrays. Cast them first, e.g. with
    ``np.asarray(ids).astype(np.int64)``.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import numpy.typing as npt

__all__ = [
    "component_number",
    "decode_transit_id",
    "dpc_code",
    "healpix_id_string",
    "healpix_index",
    "pipeline_of",
]

_HEX = np.frombuffer(b"0123456789AB", dtype=np.uint8)


def _as_int64(x: npt.ArrayLike) -> npt.NDArray[np.int64]:
    """Cast to a native-endian int64 array (handles big-endian FITS columns)."""
    return np.asarray(x).astype(np.int64)


def _out(x: npt.NDArray[Any]) -> Any:
    """Return a 0-d array as a numpy scalar, anything else unchanged."""
    return x[()] if x.ndim == 0 else x


def healpix_index(source_id: npt.ArrayLike, level: int = 12) -> Any:
    """Nested HEALPix index at ``level`` encoded in a ``source_id``.

    Parameters
    ----------
    source_id : int or array-like of int
        *Gaia* source id(s).
    level : int, optional
        HEALPix level, from 0 to 12. Default 12 (``nside = 4096``).

    Returns
    -------
    index : int or `~numpy.ndarray`
        The nested HEALPix index, as ``int64``. A scalar for scalar input.
    """
    if not 0 <= level <= 12:
        msg = f"level must be in [0, 12], got {level}"
        raise ValueError(msg)
    return _out(_as_int64(source_id) >> (35 + 2 * (12 - level)))


def healpix_id_string(source_id: npt.ArrayLike) -> Any:
    """The 13-character level-12 HEALPix id string encoded in a ``source_id``.

    The string is one hex digit for the base pixel (0--B), followed by 12 base-4 digits
    for the nested sub-pixels. DR4 ``region`` names are prefixes of this string, and the
    DR4 table files are partitioned by it.

    .. warning::

        The gaia_source ``healpix_id`` column uses the same format, but disagrees with
        the HEALPix index encoded in ``source_id`` for about 0.5% of rows, sometimes by a
        lot. Locate files with this function (the ``source_id`` encoding), never with
        the ``healpix_id`` column.

    Parameters
    ----------
    source_id : int or array-like of int
        *Gaia* source id(s).

    Returns
    -------
    id_string : str or `~numpy.ndarray`
        The id string(s), as a ``<U13`` array of the input shape, or a `str` for scalar
        input.
    """
    pix = healpix_index(np.atleast_1d(_as_int64(source_id)), 12)
    shape = pix.shape
    pix = pix.ravel()
    chars = np.empty((pix.size, 13), dtype=np.uint8)
    chars[:, 0] = _HEX[pix >> 24]
    shifts = 2 * np.arange(11, -1, -1)
    chars[:, 1:] = ord("0") + ((pix[:, None] >> shifts) & 3)
    out = chars.view("S13").reshape(shape).astype("U13")
    if np.ndim(source_id) == 0:
        return str(out[0])
    return out


def dpc_code(source_id: npt.ArrayLike) -> Any:
    """The 3-bit Data Processing Centre code (bits 33--35) of a ``source_id``.

    Parameters
    ----------
    source_id : int or array-like of int
        *Gaia* source id(s).

    Returns
    -------
    code : int or `~numpy.ndarray`
        The DPC code(s), 0--7. 6 marks the crowded-field (SIF-CF) processing.
    """
    return _out((_as_int64(source_id) >> 32) & 7)


def component_number(source_id: npt.ArrayLike) -> Any:
    """The 7-bit component number (bits 1--7) of a ``source_id``.

    Parameters
    ----------
    source_id : int or array-like of int
        *Gaia* source id(s).

    Returns
    -------
    component : int or `~numpy.ndarray`
        The component number(s), 0--127. Non-zero for SEAPipe environment components.
    """
    return _out(_as_int64(source_id) & 0x7F)


def pipeline_of(source_id: npt.ArrayLike) -> Any:
    """The processing pipeline that created a source, from its ``source_id``.

    The classes are checked in this order, and the first match wins:

    1. ``"SIF-CF"``: the DPC code is 6 (``(source_id >> 32) & 7 == 6``), i.e. the
       source comes from the crowded-field processing;
    2. ``"SEAPipe"``: the component number is non-zero (``source_id & 0x7F != 0``),
       i.e. the id is the parent id plus the component number;
    3. ``"IDU"``: everything else, i.e. ids that are multiples of 128.

    Every id falls into exactly one class, so there is no "unknown" class.

    Parameters
    ----------
    source_id : int or array-like of int
        *Gaia* source id(s).

    Returns
    -------
    pipeline : str or `~numpy.ndarray`
        ``"IDU"``, ``"SEAPipe"`` or ``"SIF-CF"``, as a string array of the input shape,
        or a `str` for scalar input.
    """
    sid = _as_int64(source_id)
    out = np.where(
        ((sid >> 32) & 7) == 6,
        "SIF-CF",
        np.where((sid & 0x7F) != 0, "SEAPipe", "IDU"),
    )
    if out.ndim == 0:
        return str(out)
    return out


def decode_transit_id(transit_id: npt.ArrayLike) -> dict[str, Any]:
    """Decode the fields of ``transit_id`` values from any epoch table.

    Parameters
    ----------
    transit_id : int or array-like of int
        Transit id(s).

    Returns
    -------
    fields : dict
        A dictionary of ``int64`` values (scalars for scalar input) with keys:

        * ``"obmt_ns"``: the on-board mission time of the transit, in ns;
        * ``"fov"``: the field of view, 1 (preceding) or 2 (following); 3 and 4 mark
          virtual objects;
        * ``"ccd_row"``: the CCD row (1--7);
        * ``"ac_pixel"``: the across-scan reference acquisition pixel in AF1.
    """
    tid = _as_int64(transit_id)
    return {
        "obmt_ns": _out(204800 * ((tid >> 17) & 0x3FFFFFFFFFF)),
        "fov": _out(1 + ((tid >> 15) & 3)),
        "ccd_row": _out((tid >> 12) & 7),
        "ac_pixel": _out(tid & 0xFFF),
    }
