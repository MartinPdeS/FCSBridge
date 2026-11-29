FCSBridge
=========

.. image:: https://raw.githubusercontent.com/MartinPdeS/FCSBridge/HEAD/docs/images/logo.png
   :alt: FCSBridge logo
   :width: 100%

.. list-table::
   :width: 100%
   :widths: 35 65
   :header-rows: 1

   * - Badge
     - Status
   * - Python versions
     - |mps-python|
   * - Documentation
     - |mps-docs|
   * - Tests
     - |mps-ci| |mps-coverage|
   * - PyPI
     - |mps-pypi| |mps-downloads|
   * - Conda
     - |mps-conda| |mps-conda-downloads| |mps-conda-release|

Read and write flow cytometry event tables with Python

Convert flow cytometry event tables between FCS, pandas, NumPy and CSV.
Keep detector order, marker labels and acquisition metadata with your measurements.

Installation
------------

Requires Python ``>=3.10``.

.. code-block:: console

   $ python -m pip install FCSBridge

Install from the ``martinpdes`` Conda channel:

.. code-block:: console

   $ conda install -c martinpdes fcsbridge

For an editable source installation:

.. code-block:: console

   $ git clone https://github.com/MartinPdeS/FCSBridge.git
   $ cd FCSBridge
   $ python -m pip install -e .

Write a DataFrame as FCS
------------------------

.. code-block:: python

   """Write simulated detector measurements and read the event table back."""

   import pandas as pd
   from FCSBridge import read_fcs, write_fcs

   events = pd.DataFrame({"FSC-A": [240, 310], "FL1-A": [15, 42]})
   write_fcs(path="simulation.fcs", data=events)
   sample = read_fcs(path="simulation.fcs")
   print(sample.to_dataframe())

Documentation
-------------

Use the `FCSBridge documentation <https://martinpdes.github.io/FCSBridge/>`__ to work through
examples and look up the inputs and return values of individual functions.

Contributing
------------

Bug reports, worked examples, and documentation corrections are welcome.
To set up a development checkout and run the tests, follow the `contributing guide <https://github.com/MartinPdeS/FCSBridge/blob/HEAD/CONTRIBUTING.md>`__.

Contact
-------

For questions, contact Martin Poinsinet de Sivry-Houle.

License
-------

FCSBridge is licensed under `MIT <https://github.com/MartinPdeS/FCSBridge/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/fcsbridge.svg
   :alt: Supported Python versions
   :target: https://pypi.org/project/fcsbridge/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/fcsbridge.svg
   :alt: PyPI version
   :target: https://pypi.org/project/fcsbridge/

.. |mps-downloads| image:: https://img.shields.io/pypi/dm/fcsbridge.svg
   :alt: Monthly PyPI downloads
   :target: https://pypistats.org/packages/fcsbridge

.. |mps-docs| image:: https://github.com/MartinPdeS/FCSBridge/actions/workflows/deploy_documentation.yml/badge.svg
   :alt: Documentation
   :target: https://martinpdes.github.io/FCSBridge/

.. |mps-ci| image:: https://github.com/MartinPdeS/FCSBridge/actions/workflows/tests.yml/badge.svg
   :alt: Tests
   :target: https://github.com/MartinPdeS/FCSBridge/actions/workflows/tests.yml

.. |mps-coverage| image:: https://raw.githubusercontent.com/MartinPdeS/FCSBridge/python-coverage-comment-action-data/badge.svg
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/FCSBridge/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://anaconda.org/martinpdes/fcsbridge/badges/version.svg
   :alt: Anaconda version
   :target: https://anaconda.org/martinpdes/fcsbridge

.. |mps-conda-downloads| image:: https://anaconda.org/martinpdes/fcsbridge/badges/downloads.svg
   :alt: Anaconda downloads
   :target: https://anaconda.org/martinpdes/fcsbridge

.. |mps-conda-release| image:: https://anaconda.org/martinpdes/fcsbridge/badges/latest_release_relative_date.svg
   :alt: Latest Anaconda release
   :target: https://anaconda.org/martinpdes/fcsbridge
