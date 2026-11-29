Using FCSBridge
---------------

Write one event per row and one detector per column. DataFrame columns supply
the detector names. For a NumPy matrix pass an ordered list via
``write_fcs(path=..., data=matrix, channels=["FSC-A", "SSC-A"])``.

.. code-block:: python

    from FCSBridge import read_fcs, write_fcs

    sample = read_fcs(path="acquisition.fcs")
    frame = sample.to_dataframe()
    subset = sample.select_events(mask=frame["FSC-A"] > 100)
    write_fcs(path="subset.fcs", data=subset)

Use ``sample.events`` for the raw NumPy matrix. The reader leaves time ticks,
gain and logarithmic channel encodings in their stored units. The writer
produces single-dataset linear float32 FCS 3.1, warns about rounding and
unsupported keywords, and rejects overflow and log-encoded channels.
Named spillover matrices keep their own detector axis order when event
columns are reordered. FlowIO normalizes keyword case and may strip literal
dollar signs from TEXT. FCSBridge does not reproduce ANALYSIS segments.

Pass ``include_metadata=True`` to both ``write_csv`` and ``read_csv`` to retain
channel descriptors, acquisition keywords and numerical dtype in a checked
JSON sidecar. After editing the CSV, read it as an ordinary event table and
supply any required acquisition metadata explicitly.

FlowCyPy event tables
---------------------

For a FlowCyPy EventDataFrame, select the numeric measurements for the FCS
channels. Column magnitudes are exported in their existing units. Pandas
index labels and the FlowCyPy units dictionary are outside this conversion.

.. code-block:: python

    detector_table = event_frame.loc[:, detector_names]
    write_fcs(path="flowcypy.fcs", data=detector_table)
