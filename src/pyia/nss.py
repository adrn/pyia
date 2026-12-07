"""Non-single-star (NSS) solutions: parameter order, covariances and epoch flags.

Each NSS table row holds one solution of a model given by ``solution_type``. Its
``correlations`` column is the strict upper triangle of the correlation matrix of the
model parameters, in column-major order (see :mod:`pyia.linalg`), and the parameters
come in a fixed order per ``solution_type``. :data:`NSS_PARAMETERS` holds that order,
keyed by data release and then by ``solution_type``.

Tables with a ``bit_index`` column (``nss_two_body_orbit``, ``nss_multiple_orbits``,
``nss_non_linear_spectro`` and their ``_supp`` tables) say which parameters were fitted:
``bit_index`` has N+1 bits, a leading 1 and then one bit per parameter, in the order of
:data:`NSS_PARAMETERS` (1 = fitted, 0 = kept fixed). The correlations of parameters that
were not fitted are NaN. Tables without ``bit_index`` (``nss_acceleration_astro``,
``nss_resolved_pair``, ``nss_vim_fl``) always fit all parameters.

DR4 notes
---------
* The DR4 parameter orders were transcribed from the ``bit_index`` and
  ``solution_type`` descriptions of the DR4 data model, and checked against the
  correlation vector lengths, ``bit_index`` bit counts, NaN patterns of
  ``correlations`` and non-null ``<param>_error`` columns of the real data, in two
  regions. The data model text disagrees with the data in a few places, and the data
  win:

  - ``OrbitalAlternativeJerk`` has 21 parameters (correlation vectors of length 210).
    The data model's text says 19, but its list has 21 names, and its ``bit_index``
    (4194303) has 21 parameter bits.
  - ``AstroSpectroSB2`` has 15 parameters (length 105). The text says 17, but its list
    and ``bit_index`` (65535) have 15.
  - ``Pulsation``, ``PulsationScanAngleK1`` and ``PulsationScanAngleK12`` have 6, 8 and
    10 parameters, one more than the data model lists. Their ``bit_index`` values
    (111, 447 and 1791) have a never-fitted second parameter, like the "internal fixed
    value parameter" in the period slot of ``PulsationSB1`` and
    ``PulsationTrendSB1``, so it is tabulated there.
  - The astrometric acceleration solution type is ``JerkColour``; the data model calls
    it "Jerk".

* The astrometric ``Orbital`` and ``OrbitalPoorlyConstrained`` solutions use Campbell
  elements (``semi_major_axis``, ``arg_periastron``, ``pos_ascending_node``,
  ``inclination``). The ``OrbitalAlternative*`` solutions list both the Thiele-Innes
  elements and the Campbell elements, which are functions of each other, so their
  covariance matrices are singular. This is how the data are; use the subset of
  parameters you need.
* Parameters the data model calls an "internal fixed value parameter" have no table
  column. They are named ``internal_fixed_parameter_<k>`` here (numbered from the left
  within each solution type), and are never fitted.
* In the ``*Trend*`` solution types, the number of parameters N depends on the number of
  velocity derivatives in the model (``subtype`` ``AccelerationTermsX``). The unused
  derivatives (from ``fourth_derivative_velocity`` down) are left out of the parameter
  list, which :func:`nss_parameter_names` does from the ``bit_index`` bit count.
* ``solution_id`` identifies the processing version, not a solution. Key solutions by
  (``source_id``, ``solution_type``, main table or ``_supp`` table).
* ``nss_epoch_flags`` has no rows for the solutions in the ``_supp`` tables. For
  spectroscopic and eclipsing solutions (``SB*``, ``Trend*``, ``Pulsation*``,
  ``Eclipsing*``) it only has rows with ``al_used = False``: the astrometry was not part
  of the model, which doesn't mean that NSS rejected it. See
  :func:`is_astrometric_solution`.

There is no DR3 entry yet: the DR3 data model's ``bit_index`` description does not give
an unambiguous parameter order for all solution types.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, NamedTuple

import numpy as np
import numpy.typing as npt
import pyarrow as pa
import pyarrow.compute as pc
from astropy.table import Row, Table

from pyia._releases import LATEST_RELEASE, _check_release
from pyia.data import GaiaData
from pyia.linalg import cov_from_corr_vector

__all__ = [
    "NSS_PARAMETERS",
    "NSSCovariance",
    "is_astrometric_solution",
    "nss_ccd_mask",
    "nss_covariance",
    "nss_covariances",
    "nss_parameter_names",
]

# ---- DR4 parameter orders ------------------------------------------------------------

_ASTRO5 = ("ra", "dec", "parallax", "pmra", "pmdec")
_CAMPBELL3 = ("semi_major_axis", "arg_periastron", "pos_ascending_node", "inclination")
_TI = ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes")
_ALT_TAIL = (
    "eccentricity",
    "period",
    "t_periastron",
    "semi_major_axis",
    "arg_periastron",
    "pos_ascending_node",
    "inclination",
)
_ACC = ("acceleration_ra", "acceleration_dec")
_JERK = ("derivative_acceleration_ra", "derivative_acceleration_dec")
_DERIVS = (
    "first_derivative_velocity",
    "second_derivative_velocity",
    "third_derivative_velocity",
    "fourth_derivative_velocity",
)
_K1 = ("velocity_scan_angle_cosine1", "velocity_scan_angle_sine1")
_K2 = ("velocity_scan_angle_cosine2", "velocity_scan_angle_sine2")
_SB1 = (
    "center_of_mass_velocity",
    "period",
    "semi_amplitude_primary",
    "eccentricity",
    "arg_periastron",
    "t_periastron",
)
_SB2 = (
    "center_of_mass_velocity",
    "period",
    "semi_amplitude_primary",
    "semi_amplitude_secondary",
    "eccentricity",
    "arg_periastron",
    "t_periastron",
)
_PULS = (
    "center_of_mass_velocity",
    "internal_fixed_parameter_1",
    "semi_amplitude_primary",
    "eccentricity",
    "arg_periastron",
    "t_periastron",
)
_ORBIT2 = (
    "period2",
    "semi_amplitude_primary2",
    "eccentricity2",
    "arg_periastron2",
    "t_periastron2",
)
_RP_BASE = (
    "ra_primary_offset",
    "dec_primary_offset",
    "parallax",
    "pmra_primary",
    "pmdec_primary",
    "ra_offset_diff",
    "dec_offset_diff",
)
_RP_PM = ("pmra_diff", "pmdec_diff")
_RP_ACC = (
    "acceleration_ra_primary",
    "acceleration_dec_primary",
    "acceleration_ra_diff",
    "acceleration_dec_diff",
)
_RP_JERK = (
    "derivative_acceleration_ra_primary",
    "derivative_acceleration_dec_primary",
    "derivative_acceleration_ra_diff",
    "derivative_acceleration_dec_diff",
)
_VIM_BARY = ("d_ra_var_bary", "d_dec_var_bary", "pm_ra_var_bary", "pm_dec_var_bary")


def _eclipsing(spectro: bool) -> tuple[str, ...]:
    """The 20 parameters of the Eclipsing* solution types."""
    third_fourth = (
        ("center_of_mass_velocity", "semi_amplitude_primary")
        if spectro
        else ("internal_fixed_parameter_2", "internal_fixed_parameter_3")
    )
    k = 1 if spectro else 3  # number of internal fixed parameters so far
    return (
        "internal_fixed_parameter_1",
        "t_periastron",
        *third_fourth,
        "mass_ratio",
        "fill_factor_primary",
        "fill_factor_secondary",
        "esinw",
        "inclination",
        "ecosw",
        f"internal_fixed_parameter_{k + 1}",
        f"internal_fixed_parameter_{k + 2}",
        "temperature_primary",
        "temperature_secondary",
        *(f"internal_fixed_parameter_{k + 3 + i}" for i in range(6)),
    )


_DR4: dict[str, tuple[str, ...]] = {
    # nss_two_body_orbit
    "AstroSpectroSB1": (
        *_ASTRO5,
        *_CAMPBELL3,
        "semi_amplitude_primary",
        "center_of_mass_velocity",
        "eccentricity",
        "period",
        "t_periastron",
    ),
    "AstroSpectroSB2": (
        *_ASTRO5,
        *_CAMPBELL3,
        "semi_amplitude_primary",
        "center_of_mass_velocity",
        "semi_amplitude_secondary",
        "eccentricity",
        "period",
        "t_periastron",
    ),
    "EclipsingBinary": _eclipsing(spectro=False),
    "EclipsingSpectroSB1": _eclipsing(spectro=True),
    "EclipsingSpectroSB2": _eclipsing(spectro=True),
    "Orbital": (*_ASTRO5, *_CAMPBELL3, "eccentricity", "period", "t_periastron"),
    "OrbitalPoorlyConstrained": (
        *_ASTRO5,
        *_CAMPBELL3,
        "eccentricity",
        "period",
        "t_periastron",
    ),
    "OrbitalAlternative": (*_ASTRO5, *_TI, *_ALT_TAIL, "astrometric_jitter"),
    "Pulsation": _PULS,
    "PulsationScanAngleK1": (*_PULS, *_K1),
    "PulsationScanAngleK12": (*_PULS, *_K1, *_K2),
    "SB1": _SB1,
    "SB1ScanAngleK1": (*_SB1, *_K1),
    "SB1ScanAngleK12": (*_SB1, *_K1, *_K2),
    "SB2": _SB2,
    "SB2ScanAngleK1": (*_SB2, *_K1),
    "SB2ScanAngleK12": (*_SB2, *_K1, *_K2),
    "VIMO": (
        *_ASTRO5,
        *_CAMPBELL3,
        "eccentricity",
        "period",
        "t_periastron",
        "flux_factor_cms_vim",
    ),
    # nss_multiple_orbits
    "OrbitalAlternativeAcceleration": (
        *_ASTRO5,
        *_ACC,
        *_TI,
        *_ALT_TAIL,
        "astrometric_jitter",
    ),
    "OrbitalAlternativeJerk": (
        *_ASTRO5,
        *_ACC,
        *_JERK,
        *_TI,
        *_ALT_TAIL,
        "astrometric_jitter",
    ),
    "OrbitalAlternativeMultiple": (
        *_ASTRO5,
        *_TI,
        *_ALT_TAIL,
        *(f"{p}2" for p in (*_TI, *_ALT_TAIL)),
        "astrometric_jitter",
    ),
    "PulsationSB1": (*_PULS, *_ORBIT2),
    "PulsationTrendSB1": (*_PULS, *_DERIVS),
    "SB1SB1": (*_SB1, *_ORBIT2),
    "SB1TrendSB1": (*_SB1, *_DERIVS),
    "SB2SB1": (*_SB2, *_ORBIT2),
    "SB2TrendSB1": (*_SB2, *_DERIVS),
    # nss_non_linear_spectro
    "TrendSB1": ("mean_velocity", *_DERIVS),
    "TrendSB1ScanAngleK1": ("mean_velocity", *_DERIVS, *_K1),
    "TrendSB1ScanAngleK12": ("mean_velocity", *_DERIVS, *_K1, *_K2),
    "TrendSB2": (
        "mean_velocity",
        *_DERIVS,
        *(f"internal_fixed_parameter_{i}" for i in range(1, 5)),
    ),
    # nss_acceleration_astro (no bit_index)
    "JerkColour": (*_ASTRO5, "pseudocolour", *_ACC, *_JERK),
    "VIMA2": (*_ASTRO5, *_VIM_BARY, "acceleration_rho", "flux_factor_cms_vim"),
    "VIMA4": (
        *_ASTRO5,
        *_VIM_BARY,
        "derivative_acceleration_ra_var",
        "derivative_acceleration_dec_var",
        "acceleration_rho",
        "flux_factor_cms_vim",
    ),
    # nss_resolved_pair (no bit_index)
    "ResolvedPairFixed": _RP_BASE,
    "ResolvedPairLinear": (*_RP_BASE, *_RP_PM),
    "ResolvedPairAcceleration": (*_RP_BASE, *_RP_PM, *_RP_ACC),
    "DiverseAcceleration": (*_RP_BASE, *_RP_PM, *_RP_ACC),
    "ResolvedPairJerk": (*_RP_BASE, *_RP_PM, *_RP_ACC, *_RP_JERK),
    "DiverseJerk": (*_RP_BASE, *_RP_PM, *_RP_ACC, *_RP_JERK),
    # nss_vim_fl (no bit_index)
    "VIMF": (*_ASTRO5, "vim_d_ra", "vim_d_dec"),
    "VIML": (
        *_ASTRO5,
        "vim_d_ra",
        "vim_d_dec",
        "derivative_vim_d_ra",
        "derivative_vim_d_dec",
    ),
}

#: The ordered parameter (column) names of each NSS model, keyed by data release and
#: then by ``solution_type``: the order of the ``bit_index`` bits and of the rows and
#: columns of the matrix in ``correlations``. For the ``*Trend*`` types, this is the
#: full list of M parameters, of which a solution uses N (see
#: :func:`nss_parameter_names`).
NSS_PARAMETERS: dict[str, dict[str, tuple[str, ...]]] = {"DR4": _DR4}

# Types whose number of parameters N can be less than the M tabulated, and the
# parameters left out first when it is (a solution with N = M - k leaves out the first
# k of these).
_VARIABLE_LENGTH: dict[str, frozenset[str]] = {
    "DR4": frozenset(
        {
            "PulsationTrendSB1",
            "SB1TrendSB1",
            "SB2TrendSB1",
            "TrendSB1",
            "TrendSB1ScanAngleK1",
            "TrendSB1ScanAngleK12",
            "TrendSB2",
        }
    )
}
_OPTIONAL_DERIVS = (
    "fourth_derivative_velocity",
    "third_derivative_velocity",
    "second_derivative_velocity",
)

# Prefixes of solution types whose model doesn't use the epoch astrometry
_NON_ASTROMETRIC = ("SB", "Eclipsing", "Trend", "Pulsation")


# ---- parameter names -----------------------------------------------------------------


def _release_table(release: str) -> dict[str, tuple[str, ...]]:
    rel = _check_release(release)
    if rel not in NSS_PARAMETERS:
        msg = (
            f"No NSS parameter table for {rel}; tabulated releases: "
            f"{', '.join(NSS_PARAMETERS)}"
        )
        raise KeyError(msg)
    return NSS_PARAMETERS[rel]


def _names_for(solution_type: str, nbits: int | None, release: str) -> list[str]:
    """The parameter names of a solution with ``nbits`` parameters (None: all M)."""
    table = _release_table(release)
    try:
        names = list(table[solution_type])
    except KeyError:
        msg = (
            f"Parameter order for solution_type {solution_type!r} is not tabulated "
            f"for {_check_release(release)}"
        )
        raise KeyError(msg) from None
    if nbits is None or nbits == len(names):
        return names
    drop = len(names) - nbits
    optional = [n for n in _OPTIONAL_DERIVS if n in names]
    variable = solution_type in _VARIABLE_LENGTH.get(_check_release(release), ())
    if not variable or not 0 < drop <= len(optional):
        msg = (
            f"bit_index has {nbits} parameter bits, but {solution_type} has "
            f"{len(names)} parameters"
        )
        raise ValueError(msg)
    return [n for n in names if n not in optional[:drop]]


def _nbits(bit_index: int) -> int:
    return int(bit_index).bit_length() - 1


def nss_parameter_names(
    solution_type: str,
    bit_index: int | None = None,
    *,
    release: str = LATEST_RELEASE,
) -> tuple[list[str], npt.NDArray[np.bool_]]:
    """The ordered parameter names of an NSS solution, and which were fitted.

    Parameters
    ----------
    solution_type
        The ``solution_type`` of the solution, e.g. ``"Orbital"``.
    bit_index
        The ``bit_index`` of the solution. If not given (e.g., for tables without a
        ``bit_index`` column), all parameters are taken as fitted, and the
        ``*Trend*`` types get all M parameters.
    release
        The data release, e.g. ``"DR4"`` (the default).

    Returns
    -------
    names : list of str
        The parameter names, in the order of ``correlations`` and ``bit_index``. For the
        ``*Trend*`` types, the velocity derivatives the solution doesn't use are left
        out, so ``len(names)`` is the bit count of ``bit_index``.
    fitted : `~numpy.ndarray`
        A boolean array, `True` for the parameters that were fitted.

    Raises
    ------
    KeyError
        If the solution type (or release) is not tabulated.
    ValueError
        If the number of bits in ``bit_index`` doesn't match the solution type.
    """
    if bit_index is None:
        names = _names_for(solution_type, None, release)
        return names, np.ones(len(names), dtype=bool)
    b = int(bit_index)
    n = _nbits(b)
    names = _names_for(solution_type, n, release)
    fitted = ((b >> np.arange(n - 1, -1, -1)) & 1).astype(bool)
    return names, fitted


def is_astrometric_solution(solution_type: str) -> bool:
    """Whether the model of an NSS solution type uses the epoch astrometry.

    `False` for the spectroscopic and eclipsing-binary types (names starting with
    ``SB``, ``Trend``, ``Pulsation`` or ``Eclipsing``), `True` for all others (e.g.
    ``Orbital*``, ``AstroSpectroSB*``, ``JerkColour``, ``ResolvedPair*``, ``VIM*``).

    For the non-astrometric types, ``nss_epoch_flags`` only has rows with
    ``al_used = False`` (e.g., for SB1/SB2, rows for the RVS transits). That means the
    astrometry was not part of the model, not that NSS rejected it, so
    :func:`nss_ccd_mask` returns `None` for these types. The rule only uses the
    solution type name, so it takes no ``release`` argument.

    Parameters
    ----------
    solution_type
        The ``solution_type`` of the solution.

    Returns
    -------
    bool
    """
    return not str(solution_type).startswith(_NON_ASTROMETRIC)


# ---- column access -------------------------------------------------------------------


def _as_columns(obj: Any) -> tuple[Any, int]:
    """A table-like object (pyarrow Table, astropy Table or Row, GaiaData, or a dict of
    one row's values) as an object indexable by column name, and its number of rows."""
    if isinstance(obj, GaiaData):
        obj = obj.load().data
    if isinstance(obj, Row):
        obj = obj.table[obj.index : obj.index + 1]
    if isinstance(obj, pa.Table | Table):
        return obj, len(obj)
    if isinstance(obj, Mapping):
        return {k: [v] for k, v in obj.items()}, 1
    msg = (
        "Expected a pyarrow Table, an astropy Table or Row, a GaiaData, or a dict, "
        f"got {type(obj).__name__}"
    )
    raise TypeError(msg)


def _colnames(cols: Any) -> set[str]:
    if isinstance(cols, pa.Table):
        return set(cols.column_names)
    if isinstance(cols, Table):
        return set(cols.colnames)
    return set(cols)


def _is_arrow(x: Any) -> bool:
    return isinstance(x, pa.ChunkedArray | pa.Array)


def _floats(x: Any) -> npt.NDArray[np.float64]:
    """A column as a float array, with nulls/masked/None as NaN."""
    if _is_arrow(x):
        return np.asarray(
            pc.cast(x, pa.float64()).to_numpy(zero_copy_only=False), dtype=np.float64
        )
    arr = np.ma.asarray(x)
    if arr.dtype == object:
        flat = [
            np.nan if v is None or v is np.ma.masked else float(v) for v in arr.ravel()
        ]
        return np.array(flat, dtype=np.float64).reshape(arr.shape)
    return np.asarray(np.ma.filled(arr.astype(np.float64), np.nan))


def _ints(x: Any) -> npt.NDArray[np.int64]:
    if _is_arrow(x):
        return np.asarray(
            pc.cast(x, pa.int64()).fill_null(-1).to_numpy(zero_copy_only=False),
            dtype=np.int64,
        )
    arr = np.ma.asarray(x)
    if arr.dtype == object:
        return np.array(
            [-1 if v is None or v is np.ma.masked else int(v) for v in arr.ravel()],
            dtype=np.int64,
        )
    return np.asarray(np.ma.filled(arr, -1)).astype(np.int64)


def _bools(x: Any) -> npt.NDArray[np.bool_]:
    if _is_arrow(x):
        return np.asarray(x.fill_null(False).to_numpy(zero_copy_only=False), dtype=bool)
    arr = np.ma.asarray(x)
    if arr.dtype == object:
        return np.array(
            [False if v is None or v is np.ma.masked else bool(v) for v in arr.ravel()],
            dtype=bool,
        ).reshape(arr.shape)
    return np.asarray(np.ma.filled(arr, False)).astype(bool)


def _strings(x: Any) -> list[str]:
    if _is_arrow(x):
        return [str(s) for s in x.to_pylist()]
    return [str(s) for s in np.asarray(x)]


def _list_rows(x: Any, conv: Any) -> list[Any]:
    """Convert each row of a list column with ``conv``, None for null rows."""
    if _is_arrow(x):
        return [None if v is None else conv(v) for v in x.to_pylist()]
    return [None if v is None or v is np.ma.masked else conv(v) for v in x]


def _stack(x: Any, conv: Any, fill: Any, what: str) -> npt.NDArray[Any]:
    """A list column (pyarrow list, 2D column or object column of arrays) as a 2D array.

    Null rows are filled with ``fill``. All other rows must have the same length.
    """

    def width_of(widths: set[int]) -> int:
        if len(widths) != 1:
            msg = f"Cannot infer the width of {what}: row lengths {sorted(widths)}"
            raise ValueError(msg)
        return widths.pop()

    if _is_arrow(x):
        arr = x.combine_chunks() if isinstance(x, pa.ChunkedArray) else x
        valid = np.asarray(arr.is_valid().to_numpy(zero_copy_only=False), dtype=bool)
        lengths = pc.list_value_length(arr).fill_null(0).to_numpy(zero_copy_only=False)
        width = width_of({int(n) for n in lengths[valid]})
        flat = conv(pc.list_flatten(arr.filter(arr.is_valid())))
        out_arrow = np.full((len(arr), width), fill, dtype=np.asarray(fill).dtype)
        out_arrow[valid] = flat.reshape(-1, width)
        return out_arrow

    arr = np.ma.asarray(x)
    if arr.dtype != object and arr.ndim == 2:
        return np.asarray(conv(arr))
    rows = _list_rows(x, conv)
    width = width_of({len(r) for r in rows if r is not None})
    out = np.full((len(rows), width), fill, dtype=np.asarray(fill).dtype)
    for i, r in enumerate(rows):
        if r is not None:
            out[i] = r
    return out


# ---- covariances ---------------------------------------------------------------------


class NSSCovariance(NamedTuple):
    """The parameters and covariance of NSS solution(s), see :func:`nss_covariance`."""

    #: The parameter names, in the order of the arrays below.
    names: list[str]
    #: Boolean array, `True` for fitted parameters; shape ``(..., n)``.
    fitted: npt.NDArray[np.bool_]
    #: Parameter values (NaN where there is no column or no value); shape ``(..., n)``.
    values: npt.NDArray[np.float64]
    #: Parameter uncertainties from the ``<name>_error`` columns; shape ``(..., n)``.
    errors: npt.NDArray[np.float64]
    #: Covariance matrices; rows and columns of unfitted parameters are NaN; shape
    #: ``(..., n, n)``.
    cov: npt.NDArray[np.float64]


def nss_covariances(tbl: Any, *, release: str = LATEST_RELEASE) -> NSSCovariance:
    """Covariance matrices of many NSS solutions of the same model, vectorized.

    Parameters
    ----------
    tbl : table-like
        Rows of an NSS table (e.g., ``nss_two_body_orbit``), as an astropy
        `~astropy.table.Table`, a `pyarrow.Table` or a `~pyia.GaiaData`. All rows must
        have the same ``solution_type`` and the same number of parameters (for the
        ``*Trend*`` types, the same ``bit_index`` bit count). The table needs
        ``solution_type`` and ``correlations``, and ``bit_index`` if the NSS table has
        one. Value and ``<name>_error`` columns that are missing give NaN.
    release
        The data release, e.g. ``"DR4"`` (the default).

    Returns
    -------
    `NSSCovariance`
        A named tuple ``(names, fitted, values, errors, cov)``, with arrays of shape
        ``(n_rows, n)`` and ``cov`` of shape ``(n_rows, n, n)``. The ``cov`` of
        ``OrbitalAlternative*`` solutions is singular (see :mod:`pyia.nss`).

    Raises
    ------
    ValueError
        If the table is empty, or the rows have different solution types or numbers of
        parameters.
    """
    cols, nrows = _as_columns(tbl)
    if nrows == 0:
        msg = "No rows"
        raise ValueError(msg)
    have = _colnames(cols)

    types = set(_strings(cols["solution_type"]))
    if len(types) != 1:
        msg = f"All rows must have the same solution_type, got {sorted(types)}"
        raise ValueError(msg)
    (solution_type,) = types

    bits = _ints(cols["bit_index"]) if "bit_index" in have else None
    if bits is None or (bits < 0).all():
        names = _names_for(solution_type, None, release)
        fitted = np.ones((nrows, len(names)), dtype=bool)
    else:
        if (bits < 0).any():
            msg = "bit_index is null in some rows but not others"
            raise ValueError(msg)
        nbits = {_nbits(int(b)) for b in bits}
        if len(nbits) != 1:
            msg = (
                f"The rows have different numbers of parameters {sorted(nbits)}: "
                "group them by the bit count of bit_index"
            )
            raise ValueError(msg)
        (n,) = nbits
        names = _names_for(solution_type, n, release)
        fitted = ((bits[:, None] >> np.arange(n - 1, -1, -1)) & 1).astype(bool)

    def column(name: str) -> npt.NDArray[np.float64]:
        if name in have:
            return _floats(cols[name])
        return np.full(nrows, np.nan)

    values = np.stack([column(n) for n in names], axis=-1)
    errors = np.stack([column(f"{n}_error") for n in names], axis=-1)
    corr = _stack(cols["correlations"], _floats, np.nan, "correlations")
    cov = cov_from_corr_vector(np.where(fitted, errors, np.nan), corr)
    return NSSCovariance(names, fitted, values, errors, cov)


def nss_covariance(row: Any, *, release: str = LATEST_RELEASE) -> NSSCovariance:
    """Covariance matrix of one NSS solution.

    Parameters
    ----------
    row : dict, `~astropy.table.Row` or table-like
        One row of an NSS table (e.g., ``nss_two_body_orbit``): a dict (e.g.,
        ``tbl.slice(i, 1).to_pylist()[0]`` for a `pyarrow.Table`), an astropy
        `~astropy.table.Row`, or a one-row astropy `~astropy.table.Table`,
        `pyarrow.Table` or `~pyia.GaiaData`. It needs ``solution_type`` and
        ``correlations``, and ``bit_index`` if the NSS table has one. Value and
        ``<name>_error`` columns that are missing give NaN.
    release
        The data release, e.g. ``"DR4"`` (the default).

    Returns
    -------
    `NSSCovariance`
        A named tuple ``(names, fitted, values, errors, cov)``: the parameter names, a
        boolean mask of the fitted parameters, their values and uncertainties (arrays of
        length ``n``), and the ``(n, n)`` covariance matrix, whose rows and columns for
        unfitted parameters are NaN. The ``cov`` of ``OrbitalAlternative*`` solutions
        is singular, since they list both the Thiele-Innes and the Campbell elements.

    See Also
    --------
    nss_covariances : the same for many rows of the same ``solution_type``.
    """
    _, nrows = _as_columns(row)
    if nrows != 1:
        msg = f"Expected one row, got {nrows}; use nss_covariances() for many rows"
        raise ValueError(msg)
    res = nss_covariances(row, release=release)
    return NSSCovariance(
        res.names, res.fitted[0], res.values[0], res.errors[0], res.cov[0]
    )


# ---- epoch flags ---------------------------------------------------------------------


def nss_ccd_mask(
    nss_flags: Any, transit_ids: npt.ArrayLike
) -> npt.NDArray[np.bool_] | None:
    """The CCDs that an NSS solution used, aligned with a list of transits.

    The result can be passed as ``ccd_mask`` to :meth:`pyia.GaiaData.average_transits`
    for the ``epoch_astrometry`` rows with these ``transit_ids``, to average the same
    CCDs that the NSS processing used.

    Parameters
    ----------
    nss_flags : table-like
        The ``nss_epoch_flags`` rows of one solution, as an astropy
        `~astropy.table.Table`, a `pyarrow.Table` or a `~pyia.GaiaData`, with columns
        ``solution_type``, ``transit_id``, ``al_used`` and ``al_ccd_used``. (Solutions in
        the ``_supp`` tables have no rows in ``nss_epoch_flags``.)
    transit_ids : array-like of int
        The transits to align to, e.g. ``epoch_astrometry["transit_id"]``.

    Returns
    -------
    mask : `~numpy.ndarray` or None
        A boolean array of shape ``(len(transit_ids), n_ccd)``, where ``n_ccd`` is the
        length of the ``al_ccd_used`` arrays (10 in DR4). A row is ``al_ccd_used`` for
        the transits with ``al_used = True``, and all `False` for the other transits,
        including the ones not in ``nss_flags``. `None` if ``nss_flags`` has no rows, or
        if the solution type doesn't use the astrometry (see
        :func:`is_astrometric_solution`).

    Raises
    ------
    ValueError
        If ``nss_flags`` holds more than one solution type, or a used transit more than
        once.
    """
    cols, nrows = _as_columns(nss_flags)
    if nrows == 0:
        return None
    types = set(_strings(cols["solution_type"]))
    if len(types) != 1:
        msg = (
            "nss_flags must hold the rows of one solution, got solution types "
            f"{sorted(types)}"
        )
        raise ValueError(msg)
    if not is_astrometric_solution(types.pop()):
        return None

    ccd = _stack(cols["al_ccd_used"], _bools, False, "al_ccd_used")
    used = _bools(cols["al_used"])
    tid = _ints(cols["transit_id"])[used]
    ccd = ccd[used]
    order = np.argsort(tid, kind="stable")
    tid, ccd = tid[order], ccd[order]
    if tid.size > 1 and (np.diff(tid) == 0).any():
        msg = "nss_flags has more than one used row for some transit_id values"
        raise ValueError(msg)

    q = np.atleast_1d(np.asarray(transit_ids).astype(np.int64))
    out = np.zeros((q.size, ccd.shape[1]), dtype=bool)
    if tid.size == 0:
        return out
    pos = np.searchsorted(tid, q)
    pos_c = np.minimum(pos, tid.size - 1)
    hit = (pos < tid.size) & (tid[pos_c] == q)
    out[hit] = ccd[pos_c[hit]]
    return out
