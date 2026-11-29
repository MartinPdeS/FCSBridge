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
defaults to single-dataset linear float32 FCS 3.1, warns about rounding and
unsupported keywords, and rejects overflow and log-encoded channels.
Named spillover matrices keep their own detector axis order when event
columns are reordered. The reader normalizes primary TEXT keyword names to
lowercase. ANALYSIS and supplemental TEXT segments are outside this conversion.

Pass ``include_metadata=True`` to both ``write_csv`` and ``read_csv`` to retain
channel descriptors, acquisition keywords and numerical dtype in a checked
JSON sidecar. After editing the CSV, read it as an ordinary event table and
supply any required acquisition metadata explicitly.

FCS version compatibility
-------------------------

Read single-dataset, binary list-mode FCS 2.0, 3.0, 3.1 and 3.2 files.
The reader supports little- and big-endian unsigned 8-, 16-, 32- and 64-bit
integers, IEEE float32 and float64. For FCS 3.2, channel-specific
``$PnDATATYPE`` overrides the dataset type. Mixed records must fit exactly
in a common NumPy dtype. Histogram files, packed bit fields, ASCII event
data, and FCS 1.0 are unsupported. Choose an export revision explicitly when the receiving software requires one:

.. code-block:: python

    write_fcs(path="legacy.fcs", data=subset, version="2.0")
    write_fcs(path="modern.fcs", data=subset, version="3.2", cytometer="CyFlow Cube 8")

By default, all four output revisions store linear float32 measurements. FCS 2.0 and
3.0 exports use ASCII metadata. FCS 2.0 requires DATA offsets to fit in eight
decimal digits. FCS 3.2 requires an instrument identifier from the dataset
metadata or the cytometer argument. FCS 2.0 and 3.2 float exports reject non-unit
channel gains to preserve the meaning of stored values.

For legacy instrument files, an exclusive DATA end offset is accepted when
the event count, record width and available bytes agree. Integer channel
ranges can be written as integral decimals. Values are masked according
to the declared channel range.

FlowCyPy event tables
---------------------

For a FlowCyPy EventDataFrame, select the numeric measurements for the FCS
channels. Column magnitudes are exported in their existing units. Pandas
index labels and the FlowCyPy units dictionary are outside this conversion.

.. code-block:: python

    detector_table = event_frame.loc[:, detector_names]
    write_fcs(path="flowcypy.fcs", data=detector_table)

Inspecting and preserving an acquisition
----------------------------------------

Inspect an export before choosing its target revision. The report contains
lowercase keyword names in three groups. Preserved fields keep their values,
regenerated fields describe the output layout or an override, and omitted
fields are absent from the output. The writer checks event values during export.

.. code-block:: python

    from FCSBridge import FCSReader, inspect_fcs_export, read_fcs, write_fcs

    sample = read_fcs(path="acquisition.fcs")
    options = dict(version="3.1", preserve_dtype=True)
    report = inspect_fcs_export(data=sample, **options)
    print(report.omitted)
    write_fcs(path="subset.fcs", data=sample, **options)

Preservation mode writes the original channel widths, unsigned counts, double
precision values and integer amplification metadata. For array inputs it uses
the NumPy dtype. Mixed integer and floating-point records require version 3.2.
The event matrix must be able to represent the channel values exactly.
The default export remains linear float32.

Named compensation axes retain their order when event columns move. For Apogee
recordings, unambiguous one-based parameter indices are resolved at import.
An instrument-wide identity matrix referring to absent channels is reported
as omitted. An unresolved nonidentity matrix causes export to fail.

For large recordings, process one owned array at a time. Each block contains
at most the requested number of events, in the requested detector order.

.. code-block:: python

    with FCSReader(path="acquisition.fcs") as reader:
        for block in reader.iter_events(channels=["FSC-A", "SSC-A"], chunk_size=50_000):
            print(block.shape)
