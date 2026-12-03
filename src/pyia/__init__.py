"""
Copyright (c) 2023 Adrian Price-Whelan. All rights reserved.

pyia: A Python package for working with data from the Gaia mission
"""

from . import data
from ._version import version as __version__
from .data import REF_EPOCH, RVS_WAVELENGTH, GaiaData, gaia_time
from .io import read_parquet, read_table

__all__ = [
    "REF_EPOCH",
    "RVS_WAVELENGTH",
    "GaiaData",
    "__version__",
    "data",
    "gaia_time",
    "read_parquet",
    "read_table",
]
