FCSBridge
=========

.. image:: https://raw.githubusercontent.com/MartinPdeS/FCSBridge/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: FCSBridge logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/FCSBridge/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: FCSBridge logo
   :width: 100%

Read and write flow cytometry event tables with Python

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

Convert flow cytometry event tables between FCS, pandas, NumPy and CSV.
Keep detector order, marker labels and acquisition metadata with your measurements.

|mps-docs| |mps-python|

Installation
------------

Requires Python ``>=3.10``.

**PyPI**

.. code-block:: bash

   python -m pip install FCSBridge

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes fcsbridge

Write a DataFrame as FCS
------------------------

Write simulated detector measurements and read the event table back.

.. code-block:: python

   import pandas as pd
   from FCSBridge import read_fcs, write_fcs

   events = pd.DataFrame({"FSC-A": [240, 310], "FL1-A": [15, 42]})
   write_fcs(path="simulation.fcs", data=events)
   sample = read_fcs(path="simulation.fcs")
   print(sample.to_dataframe())

`View the example source <https://github.com/MartinPdeS/FCSBridge/blob/HEAD/docs/examples/dataframe_to_fcs.py>`__.

Documentation
-------------

Use the `FCSBridge documentation <https://martinpdes.github.io/FCSBridge/>`__ to work through
examples and look up the inputs and return values of individual functions.

Contributing
------------

|mps-ci| |mps-coverage|

For an editable source installation:

.. code-block:: bash

   git clone https://github.com/MartinPdeS/FCSBridge.git
   cd FCSBridge
   python -m pip install -e .

For development setup, tests, and pull requests, see the `contributing guide <https://github.com/MartinPdeS/FCSBridge/blob/HEAD/CONTRIBUTING.md>`__.

Contact
-------

For questions, contact Martin Poinsinet de Sivry-Houle.

License
-------

FCSBridge is licensed under `MIT <https://github.com/MartinPdeS/FCSBridge/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/fcsbridge.svg?style=flat&labelColor=282D35&logoColor=white&label=Python&logo=python&color=505E70
   :height: 22px
   :alt: Supported Python versions
   :target: https://pypi.org/project/fcsbridge/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/fcsbridge.svg?style=flat&labelColor=282D35&logoColor=white&label=PyPI&logo=pypi&color=23679C
   :width: 110px
   :height: 22px
   :alt: PyPI version
   :target: https://pypi.org/project/fcsbridge/

.. |mps-downloads| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpepy.tech%2Fbadge%2Ffcsbridge&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=23679C
   :width: 165px
   :height: 22px
   :alt: Total PyPI downloads
   :target: https://pepy.tech/projects/fcsbridge

.. |mps-pypi-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpypi.org%2Frss%2Fproject%2Ffcsbridge%2Freleases.xml&query=substring%28%2Frss%2Fchannel%2Fitem%5B1%5D%2FpubDate%2C+6%2C+11%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=pypi&color=23679C
   :width: 167px
   :height: 22px
   :alt: Latest PyPI release date
   :target: https://pypi.org/project/fcsbridge/#history

.. |mps-docs| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/FCSBridge/deploy_documentation.yml?style=flat&labelColor=282D35&logoColor=white&label=Docs&logo=readthedocs
   :height: 22px
   :alt: Documentation
   :target: https://martinpdes.github.io/FCSBridge/

.. |mps-ci| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/FCSBridge/tests.yml?style=flat&labelColor=282D35&logoColor=white&label=Tests&logo=githubactions
   :height: 22px
   :alt: Tests
   :target: https://github.com/MartinPdeS/FCSBridge/actions/workflows/tests.yml

.. |mps-coverage| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FFCSBridge%2Fpython-coverage-comment-action-data%2Fbadge.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Coverage&logo=codecov&color=505E70
   :height: 22px
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/FCSBridge/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://img.shields.io/conda/vn/martinpdes/fcsbridge?style=flat&labelColor=282D35&logoColor=white&label=Conda&logo=anaconda&color=286A50
   :width: 110px
   :height: 22px
   :alt: Conda version
   :target: https://anaconda.org/martinpdes/fcsbridge

.. |mps-conda-downloads| image:: https://img.shields.io/conda/dn/martinpdes/fcsbridge?style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=286A50
   :width: 165px
   :height: 22px
   :alt: Total Conda downloads
   :target: https://anaconda.org/martinpdes/fcsbridge

.. |mps-conda-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fanaconda.org%2Fmartinpdes%2Ffcsbridge%2Fbadges%2Flatest_release_date.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=anaconda&color=286A50
   :width: 167px
   :height: 22px
   :alt: Latest Conda release date
   :target: https://anaconda.org/martinpdes/fcsbridge
