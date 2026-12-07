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
