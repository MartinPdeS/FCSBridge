Working with acquisitions
=========================

.. include:: ../../USAGE.rst

Inspect and compare acquisitions
--------------------------------

Inspect the file before choosing detector columns. The summary reads the primary
keywords and validates the record layout without decoding event values. Channel
ranges are available as the original FCS parameter strings.

.. code-block:: python

    from FCSBridge import inspect_fcs, inspect_fcs_merge

    summary = inspect_fcs(path="first.fcs")
    print(summary.version, summary.event_count, summary.cytometer)
    for channel in summary.channels:
        print(channel.name, channel.marker, channel.storage_dtype, channel.parameters.get("r"))

    report = inspect_fcs_merge(paths=["first.fcs", "second.fcs"])
    for entry in report.files:
        print(entry.path, entry.column_indices, entry.conflicts)

The first file defines the reference column order. For example, if its channels
are FSC-A and SSC-A and the second file stores SSC-A first, the second mapping is
(1, 0). A mapping can still be available when marker labels or detector settings
conflict. Check the report's compatible flag before using the mapping. The report
only compares recorded metadata and leaves the input files untouched.

Select a subset of detectors
----------------------------

.. code-block:: python

    from FCSBridge import read_fcs, write_fcs

    sample = read_fcs(path="first.fcs")
    selected = sample.select_channels(names=["SSC-A", "FSC-A"])
    write_fcs(path="subset.fcs", data=selected, preserve_dtype=True)

A named spillover matrix retains its own axis order. If the selection removes
an axis required by that matrix, selection raises an error. When an output
without compensation metadata is intended, pass
``drop_spillover=True`` to discard both spillover keywords. This only removes
metadata and leaves the stored measurements in the selected columns unchanged.

Working with an open file
-------------------------

Use :class:`~FCSBridge.FCSFile` when inspecting metadata and making several
reads from one acquisition. Opening the file caches the summary. Calling
``read(channels=...)`` decodes only those detectors and applies the same
spillover rules as :meth:`~FCSBridge.FCSDataset.select_channels`.

To process a large acquisition, consume the iterator inside the context.
Each block is an independent NumPy array in stored units. Its columns follow
the requested order. The last block can contain fewer events than the others.

.. code-block:: python

    from FCSBridge import FCSFile

    with FCSFile(path="simulation.fcs") as acquisition:
        for block in acquisition.iter_events(channels=["FL1-A"], chunk_size=50_000):
            print(block.shape, block[:, 0].max())

Closing the file releases its mapping. Previously returned datasets, blocks
and the cached summary can still be used.
