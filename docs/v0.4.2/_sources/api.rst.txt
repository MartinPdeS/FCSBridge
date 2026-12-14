Python API
==========

Import these functions and types directly from FCSBridge.

Inspecting acquisitions
-----------------------

.. autofunction:: FCSBridge.inspect_fcs

.. autoclass:: FCSBridge.AcquisitionSummary
   :members:

.. autofunction:: FCSBridge.inspect_fcs_merge

.. autoclass:: FCSBridge.MergeReport
   :members:

.. autoclass:: FCSBridge.MergeFileReport
   :members:

Reading and writing FCS
-----------------------

.. autofunction:: FCSBridge.read_fcs

.. autofunction:: FCSBridge.write_fcs

.. autofunction:: FCSBridge.inspect_fcs_export

.. autoclass:: FCSBridge.ExportReport
   :members:

Reading selected channels in blocks
-----------------------------------

.. autoclass:: FCSBridge.FCSFile
   :members:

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
