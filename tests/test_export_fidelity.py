"""Independent witnesses for export fidelity, metadata handling and bounded reading."""

import struct
import numpy as np
import pytest
from FCSBridge import Channel, FCSDataset, FCSReader, inspect_fcs_export, read_fcs, write_fcs


def test_spillover_positions_are_resolved_before_reordering(tmp_path):
    """Use asymmetric coefficients so a swapped compensation axis is observable."""
    path = tmp_path / "vendor.fcs"
    sample = FCSDataset(
        events=[[4, 5, 6]],
        channels=[Channel(name=n) for n in "ABC"],
        metadata={"cyt": "Micro-PLUS", "spillover": "2,B,C,1,0.125,0.5,1"},
    )
    write_fcs(path=path, data=sample)
    path.write_bytes(path.read_bytes().replace(b"2,B,C,1,0.125,0.5,1", b"2,2,3,1,0.125,0.5,1"))
    reordered = read_fcs(path=path).reorder_channels(names=["C", "A", "B"])
    write_fcs(path=path, data=reordered)
    decoded = read_fcs(path=path)
    assert decoded.metadata["spillover"] == "2,B,C,1,0.125,0.5,1"
    np.testing.assert_array_equal(decoded.events, [[6, 4, 5]])


def test_export_report_agrees_with_written_keywords(tmp_path):
    """An instrument-wide identity matrix can be omitted when its axes are unavailable."""
    sample = FCSDataset(
        events=[[1]],
        channels=[Channel(name="A")],
        metadata={"cyt": "Micro-PLUS", "spillover": "2,3,4,1,0,0,1", "note": "vendor setting"},
    )
    report = inspect_fcs_export(data=sample)
    assert report.omitted == ("note", "spillover")
    assert "cyt" in report.preserved and "begindata" in report.regenerated
    path = tmp_path / "identity.fcs"
    with pytest.warns(UserWarning, match="note, spillover"):
        write_fcs(path=path, data=sample)
    with FCSReader(path=path) as reader:
        actual = {key.lstrip("$").lower() for key in reader.keywords}
    assert actual == set(report.preserved) | set(report.regenerated)
    unresolved = FCSDataset(
        events=sample.events,
        channels=sample.channels,
        metadata={"cyt": "Micro-PLUS", "spillover": "2,3,4,1,0.125,0,1"},
    )
    with pytest.raises(ValueError, match="spillover"):
        write_fcs(path=path, data=unresolved)


def test_preserve_mixed_channel_encoding(tmp_path):
    """Compare DATA to independently packed double and log-encoded uint16 records."""
    path = tmp_path / "mixed.fcs"
    sample = FCSDataset(
        events=[[1 + 2**-42, 301], [2.5, 1023]],
        channels=[
            Channel(name="T", storage_dtype="float64"),
            Channel(name="B", storage_dtype="uint16", parameters={"e": "4,1", "r": "1024"}),
        ],
    )
    write_fcs(path=path, data=sample, preserve_dtype=True, version="3.2", cytometer="Fixture")
    payload = path.read_bytes()
    start, end = (int(payload[i : i + 8]) for i in (26, 34))
    assert payload[start : end + 1] == struct.pack("<dHdH", 1 + 2**-42, 301, 2.5, 1023)
    decoded = read_fcs(path=path)
    assert decoded.channels[1].parameters["e"] == "4,1"
    np.testing.assert_array_equal(decoded.events, sample.events)
    with pytest.raises(ValueError, match="Mixed"):
        write_fcs(path=path, data=decoded, preserve_dtype=True, version="3.1")
    assert path.read_bytes() == payload


def test_uint64_chunks_preserve_exact_counts_and_channel_order(tmp_path):
    """Event blocks retain the final partial block and integers beyond float64 precision."""
    data = np.array([[2**63 + 1, 3], [2**63 + 2, 7], [2**63 + 3, 9]], dtype=np.uint64)
    path = tmp_path / "large_counts.fcs"
    write_fcs(path=path, data=data, channels=["A", "B"], preserve_dtype=True)
    with FCSReader(path=path) as reader:
        chunks = list(reader.iter_events(channels=["B", "A"], chunk_size=2))
        assert [len(c) for c in chunks] == [2, 1]
        with pytest.raises(ValueError, match="positive"):
            list(reader.iter_events(chunk_size=0))
        with pytest.raises(KeyError):
            list(reader.iter_events(channels=["missing"]))
    assert all(c.flags.owndata for c in chunks)
    np.testing.assert_array_equal(np.concatenate(chunks), data[:, ::-1])
    assert read_fcs(path=path).events.dtype == np.uint64
