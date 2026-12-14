Conversion examples
===================

Run the two scripts below in order from the same writable directory.

Create an acquisition
---------------------

Each DataFrame column supplies a detector name for the FCS file.
Download :download:`dataframe_to_fcs.py <../examples/dataframe_to_fcs.py>`.

.. literalinclude:: ../examples/dataframe_to_fcs.py
   :language: python

Exchange measurements through CSV
---------------------------------

This script reads the first example's ``simulation.fcs``. It writes the numeric
table to ``simulation.csv`` and its channel and acquisition metadata to
``simulation.csv.json``. Keep both files together when moving them. The reader
checks that the sidecar belongs to the exact CSV before restoring the dataset.

.. literalinclude:: ../examples/fcs_to_csv.py
   :language: python

Download :download:`fcs_to_csv.py <../examples/fcs_to_csv.py>`.
To read a CSV that you edited in a spreadsheet, use
``read_csv(path="simulation.csv")`` and supply any required metadata when exporting.
