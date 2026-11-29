Python API
==========

Import these functions and types directly from FCSBridge.

Reading and writing FCS
-----------------------

.. autofunction:: FCSBridge.read_fcs

.. autofunction:: FCSBridge.write_fcs

.. autofunction:: FCSBridge.inspect_fcs_export

.. autoclass:: FCSBridge.ExportReport
   :members:

Reading selected channels in blocks
-----------------------------------

.. autoclass:: FCSBridge.FCSReader
   :members:

Working with event tables
-------------------------

.. autoclass:: FCSBridge.FCSDataset
   :members:

.. autoclass:: FCSBridge.Channel
   :members:

CSV exchange
------------

.. autofunction:: FCSBridge.read_csv

.. autofunction:: FCSBridge.write_csv
