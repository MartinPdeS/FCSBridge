"""Dataset shape, detector identity and selection tests."""

import numpy as np
import pytest
from FCSBridge import Channel, FCSDataset


def test_reorder_and_filter():
    """Detector descriptions follow the selected event columns."""
    channels = [Channel(name="B", marker="CD8"), Channel(name="A", marker="CD3")]
    sample = FCSDataset(events=[[1, 20], [3, 40]], channels=channels)
    selected = sample.select_events(mask=[False, True]).reorder_channels(names=["A", "B"])
    assert selected.channels == tuple(reversed(channels))
    assert selected.to_dataframe().to_dict("records") == [{"A": 40, "B": 3}]
    np.testing.assert_array_equal(sample.events, [[1, 20], [3, 40]])
    with pytest.raises(ValueError):
        sample.reorder_channels(names=["B", "B"])
    with pytest.raises(ValueError):
        sample.select_events(mask=[0, 1])


def test_ambiguous_names():
    """Repeated detector identifiers cannot safely key compensation metadata."""
    with pytest.raises(ValueError, match="unique"):
        FCSDataset(events=[[1, 2]], channels=[Channel(name="A"), Channel(name="A")])
