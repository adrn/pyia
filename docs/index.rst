.. _pyia:

###################################################
pyia: a Python package for working with *Gaia* data
###################################################

Source code `on GitHub <https://github.com/adrn/pyia>`_.

:mod:`pyia` provides a class for working with data from the `ESA Gaia mission
<https://www.esa.int/Science_Exploration/Space_Science/Gaia>`_. Here is a short list of
features provided by this package:

* Access to *Gaia* data columns as Astropy :class:`~astropy.units.Quantity` objects with
  units associated (e.g., ``data.parallax`` will have associated units
  ``astropy.units.milliarcsecond``).
* Reconstruct covariance matrices for *Gaia* sources given errors and correlation
  coefficients (:meth:`pyia.GaiaData.get_cov`).
* Generate random samples from the astrometric error distribution for each source (a
  multivariate Gaussian centered on the catalog values)
  (:meth:`pyia.GaiaData.get_error_samples`).
* Create Astropy :class:`~astropy.coordinates.SkyCoord` objects from data
  (:attr:`pyia.GaiaData.skycoord`).
* Execute small remote queries via the *Gaia* science archive and automatically fetch
  the results (:meth:`pyia.GaiaData.from_query`).
* Read *Gaia* DR4 parquet tables from a local copy of the bulk download: look up sources
  by ``source_id`` quickly, select sources from huge tables without loading them, and
  get epoch photometry and radial velocities as Astropy
  :class:`~astropy.timeseries.TimeSeries` and RVS spectra as ``specutils`` spectra (see
  :doc:`dr4`).


Installation
============

Install :mod:`pyia` with ``pip`` or `uv <https://docs.astral.sh/uv/>`_. We recommend
installing the latest version from GitHub directly with::

    pip install git+https://github.com/adrn/pyia

or, with uv, add it to your project with::

    uv add git+https://github.com/adrn/pyia

To install the latest stable version instead, use ``pip install pyia``, ``uv add pyia``,
or ``uv pip install pyia`` (to install into the active environment without a uv
project).

:mod:`pyia` requires Python 3.12 or later. A few features need packages that are not
installed with :mod:`pyia`: ``astroquery`` for queries to the *Gaia* archive
(:meth:`~pyia.GaiaData.from_query` and :meth:`~pyia.GaiaData.from_source_id`), and
``dustmaps`` for extinction (:meth:`~pyia.GaiaData.get_ebv` and the methods that use it).
Install them alongside :mod:`pyia` if you need them, e.g.::

    uv add pyia astroquery dustmaps

``dustmaps`` also needs the dust map files, which it downloads separately (see the
`dustmaps documentation <https://dustmaps.readthedocs.io>`_).

To work on :mod:`pyia` itself, see the `contributing guide
<https://github.com/adrn/pyia/blob/main/.github/CONTRIBUTING.md>`_ (``uv sync
--all-groups`` sets up a development environment).


Quickstart
==========

Load a table of *Gaia* data, here the small subset of *Gaia* DR3 that comes with the
package, and use its columns as Astropy quantities::

    >>> import astropy.units as u
    >>> import pyia
    >>> g = pyia.GaiaData("tests/data/gdr3_sm.fits")
    >>> g
    <GaiaData: 1000 rows>
    >>> g.parallax[:3]  # doctest: +FLOAT_CMP
    <Quantity [1.08492386, 0.85435642, 1.04200764] mas>
    >>> nearby = g.filter(parallax=(1 * u.mas, None), phot_g_mean_mag=(None, 15 * u.mag))
    >>> c = nearby.skycoord  # an astropy SkyCoord with distances and proper motions

See :doc:`gaiadata` for more, and :doc:`dr4` for working with *Gaia* DR4 parquet tables.


.. toctree::
    :maxdepth: 2
    :hidden:

    gaiadata
    dr4
    api
