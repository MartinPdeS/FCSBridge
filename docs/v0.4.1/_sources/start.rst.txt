Getting started
===============

Install FCSBridge in a Python 3.10 or newer environment.

.. code-block:: console

   $ python -m pip install FCSBridge

Write and read two events
-------------------------

Run this script in a writable directory. It creates ``simulation.fcs`` and
prints the measurements read back from the file.

.. literalinclude:: ../examples/dataframe_to_fcs.py
   :language: python
   :start-after: """Write simulated detector measurements and read the event table back."""

The result has shape ``(2, 2)``. The first event contains an FSC-A value of
240 and an FL1-A value of 15. The default writer stores these as 32-bit
floating-point values. To read an instrument file, pass its path to
``read_fcs``. Inspect ``sample.channels`` for detector names and marker labels,
or ``sample.metadata`` for primary acquisition keywords.

Filter the event rows
---------------------

.. code-block:: python

   frame = sample.to_dataframe()
   selected = sample.select_events(mask=frame["FL1-A"] > 20)
   write_fcs(path="selected.fcs", data=selected)

Only the second event meets the threshold. Filtering the dataset keeps its
channel descriptions with the selected measurements.

Inspect and read one detector
-----------------------------

Open the file created above with :class:`~FCSBridge.FCSFile` to inspect its
detectors and copy a single column. The selected dataset remains usable after
the file closes.

.. literalinclude:: ../examples/select_detector.py
   :language: python
   :start-after: """Read one detector from the getting-started acquisition."""

The printed values are 15 and 42 in the original event order.
