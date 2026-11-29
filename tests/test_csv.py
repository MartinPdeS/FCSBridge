"""Checked CSV sidecars and ordinary numeric CSV import."""

import numpy as np
import pytest
from FCSBridge import Channel, FCSDataset, read_csv, write_csv


def test_sidecar_round_trip(tmp_path):
    """Mixed labels, detector ranges, and matrix dtype survive CSV export."""
    path = tmp_path / "table.csv"
    sample = FCSDataset(
        events=np.array([[1.1, -3.7]], dtype="float32"),
        channels=[Channel(name="A,1", marker="CD3", parameters={"r": "4096"}), Channel(name="B")],
        metadata={"cyt": "instrument"},
    )
    write_csv(path=path, data=sample, include_metadata=True)
    restored = read_csv(path=path, include_metadata=True)
    np.testing.assert_array_equal(restored.events, sample.events)
    assert restored.events.dtype == sample.events.dtype
    assert restored.channels == sample.channels and restored.metadata == sample.metadata
    path.write_text("A,B\n1,2\n")
    with pytest.raises(ValueError, match="does not match"):
        read_csv(path=path, include_metadata=True)
    assert read_csv(path=path).to_dataframe().to_dict("records") == [{"A": 1, "B": 2}]


def test_duplicate_csv_headers(tmp_path):
    """Pandas column deduplication must not silently rename detectors."""
    path = tmp_path / "table.csv"
    path.write_text("A,A\n1,2\n")
    with pytest.raises(ValueError, match="unique"):
        read_csv(path=path)
