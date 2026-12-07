.. _api:

API reference
=============

The main class is :class:`pyia.GaiaData`. The functions for reading parquet files and
*Gaia* DR4 tables are in :mod:`pyia.io`; :func:`~pyia.io.read_parquet` and
:func:`~pyia.io.read_table` can also be imported from :mod:`pyia` directly.

.. automodapi:: pyia
    :no-inheritance-diagram:
    :skip: read_parquet
    :skip: read_table
    :headings: -^

.. automodapi:: pyia.io
    :no-inheritance-diagram:
    :headings: -^

.. automodapi:: pyia.ids
    :no-inheritance-diagram:
    :headings: -^

.. automodapi:: pyia.linalg
    :no-inheritance-diagram:
    :headings: -^

.. automodapi:: pyia.flags
    :no-inheritance-diagram:
    :headings: -^

.. automodapi:: pyia.rv
    :no-inheritance-diagram:
    :headings: -^

.. automodapi:: pyia.epoch
    :no-inheritance-diagram:
    :headings: -^

.. automodapi:: pyia.nss
    :no-inheritance-diagram:
    :headings: -^
