"""The *Gaia* data releases that pyia knows about.

Release-specific values elsewhere in pyia are dicts keyed by these names (e.g.,
``pyia.REF_EPOCH``), and functions that depend on the release take a
``release=LATEST_RELEASE`` keyword argument. This module has no pyia imports, so any
other module can import from it.
"""

__all__ = ["LATEST_RELEASE", "RELEASES"]

# The known data releases, oldest first
RELEASES: tuple[str, ...] = ("DR2", "EDR3", "DR3", "DR4")

# The default data release
LATEST_RELEASE = "DR4"


def _check_release(release: str) -> str:
    """Normalize a data release name to upper case and check that it is known.

    Parameters
    ----------
    release
        A data release name, in any case, e.g., ``"dr4"`` or ``"DR4"``.

    Returns
    -------
    str
        The upper-case release name, e.g., ``"DR4"``.

    Raises
    ------
    ValueError
        If the release is not one of :data:`RELEASES`.
    """
    name = str(release).strip().upper()
    if name not in RELEASES:
        msg = (
            f"Unknown Gaia data release {release!r}: expected one of "
            f"{', '.join(RELEASES)}"
        )
        raise ValueError(msg)
    return name


# The archive tables that cross-match two consecutive releases, keyed by (older, newer)
# release: (archive table, older release's ID column, newer release's ID column). The
# DR4 table names its DR4 column just "source_id"; EDR3 IDs are named "dr3_source_id".
# DR1 is not a release pyia otherwise knows about, so these names are not checked.
_NEIGHBOURHOOD_TABLES: dict[tuple[str, str], tuple[str, str, str]] = {
    ("DR1", "DR2"): ("gaiadr2.dr1_neighbourhood", "dr1_source_id", "dr2_source_id"),
    ("DR2", "EDR3"): ("gaiaedr3.dr2_neighbourhood", "dr2_source_id", "dr3_source_id"),
    ("DR2", "DR3"): ("gaiadr3.dr2_neighbourhood", "dr2_source_id", "dr3_source_id"),
    ("DR3", "DR4"): ("gaiadr4.dr3_neighbourhood", "dr3_source_id", "source_id"),
}


def _neighbourhood_table(release_a: str, release_b: str) -> tuple[str, str, str]:
    """The archive table that cross-matches two releases, and their ID columns.

    Parameters
    ----------
    release_a, release_b
        Data release names, in any case and in either order, e.g., ``"dr3"`` and
        ``"DR4"``.

    Returns
    -------
    table : str
        The archive table, e.g., ``"gaiadr4.dr3_neighbourhood"``. The part after the
        dot is the table name in the bulk download of the newer release.
    col_a, col_b : str
        The names of the ID columns of ``release_a`` and ``release_b`` in that table.

    Raises
    ------
    KeyError
        If there is no cross-match table for this pair of releases.
    """
    a, b = str(release_a).strip().upper(), str(release_b).strip().upper()
    if (a, b) in _NEIGHBOURHOOD_TABLES:
        return _NEIGHBOURHOOD_TABLES[a, b]
    if (b, a) in _NEIGHBOURHOOD_TABLES:
        table, col_b, col_a = _NEIGHBOURHOOD_TABLES[b, a]
        return table, col_a, col_b
    msg = f"No cross-match table between Gaia {release_a} and {release_b}"
    raise KeyError(msg)
