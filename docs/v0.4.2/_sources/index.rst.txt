FCSBridge documentation
=======================

Read flow cytometry acquisitions into Python and write event tables back to FCS.
FCSBridge keeps detector names and acquisition keywords alongside a NumPy matrix.
Each row is one event and each column is one detector in acquisition order.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Read your first event table
      :link: start
      :link-type: doc

      Install FCSBridge and round-trip two events using pandas.

   .. grid-item-card:: Choose an export format
      :link: guide
      :link-type: doc

      Check FCS revision support, preserve channel precision or stream a large file.

   .. grid-item-card:: Work through examples
      :link: examples
      :link-type: doc

      Convert a simulated acquisition to CSV and recover its detector metadata.

   .. grid-item-card:: Look up the Python API
      :link: api
      :link-type: doc

      Find reader and writer arguments, dataset methods and export reports.

.. toctree::
   :hidden:
   :maxdepth: 2

   Start <start>
   Guide <guide>
   Examples <examples>
   API <api>
