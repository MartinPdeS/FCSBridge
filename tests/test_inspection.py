from dataclasses import replace
import numpy as np
import pytest
from FCSBridge import Channel, FCSDataset, FCSReader, inspect_fcs, inspect_fcs_merge, read_fcs, write_fcs


@pytest.fixture
def sample():
    """Three distinct unsigned detector columns and an asymmetric spillover matrix."""
    return FCSDataset(
        channels=[Channel(name="X", marker="FITC"), Channel(name="Y"), Channel(name="T")],
        events=np.array([[2, 11, 65], [7, 19, 70]], dtype=np.uint16),
        metadata={"cyt": "Instrument A", "spillover": "2,X,Y,1,.25,.5,1"},
    )


def test_summary_and_merge_are_metadata_only(tmp_path, sample, monkeypatch):
    first, second = tmp_path / "first.fcs", tmp_path / "second.fcs"
    write_fcs(path=first, data=sample, preserve_dtype=True)
    other = sample.reorder_channels(names=["Y", "T", "X"])
    other = replace(other, metadata={"cyt": "Instrument A", "spill": "2,Y,X,1,0.5,0.25,1"})
    write_fcs(path=second, data=other, preserve_dtype=True)

    def reject_event_read(*args, **kwargs):
        pytest.fail("Inspection decoded event values")

    monkeypatch.setattr(FCSReader, "read_events", reject_event_read)
    monkeypatch.setattr(FCSReader, "column_copy", reject_event_read)
    info = inspect_fcs(path=first)
    assert (info.version, info.event_count, info.cytometer) == ("FCS3.1", 2, "Instrument A")
    assert [(c.name, c.marker, c.storage_dtype, c.parameters["r"]) for c in info.channels] == [
        ("X", "FITC", "uint16", "65536"),
        ("Y", "", "uint16", "65536"),
        ("T", "", "uint16", "65536"),
    ]
    report = inspect_fcs_merge(paths=[first, second])
    assert report.compatible
    assert [entry.column_indices for entry in report.files] == [(0, 1, 2), (2, 0, 1)]


def test_select_channels_preserves_values_axes_and_source(tmp_path, sample):
    selected = sample.select_channels(names=["Y", "X"])
    path = tmp_path / "slice.fcs"
    write_fcs(path=path, data=selected, preserve_dtype=True)
    restored = read_fcs(path=path)
    np.testing.assert_array_equal(restored.events, [[11, 2], [19, 7]])
    assert restored.metadata["spillover"] == "2,X,Y,1,.25,.5,1"
    assert [c.name for c in restored.channels] == ["Y", "X"]
    assert restored.channels[1].marker == "FITC"
    with pytest.raises(ValueError, match="drop_spillover"):
        sample.select_channels(names=["X"])
    dropped = sample.select_channels(names=["X"], drop_spillover=True)
    assert dropped.metadata == {"cyt": "Instrument A"}
    assert sample.metadata["spillover"] == "2,X,Y,1,.25,.5,1"
    assert sample.events.shape == (2, 3)


@pytest.mark.parametrize("names", [[], ["X", "X"], ["unknown"], "X"])
def test_invalid_selection(sample, names):
    with pytest.raises(ValueError):
        sample.select_channels(names=names)


def test_merge_reports_conflicts_per_file(tmp_path, sample):
    first, second, third = [tmp_path / f"{i}.fcs" for i in range(3)]
    write_fcs(path=first, data=sample, preserve_dtype=True)
    other = replace(
        sample,
        channels=[Channel(name="X", marker="GFP"), *sample.channels[1:]],
        metadata={"spillover": "2,X,Y,1,.75,.5,1"},
    )
    write_fcs(path=second, data=other)
    write_fcs(path=third, data=sample.select_channels(names=["X"], drop_spillover=True))
    report = inspect_fcs_merge(paths=[first, second, third])
    assert not report.compatible
    assert report.files[0].conflicts == ()
    assert report.files[1].path == second
    issues = " ".join(report.files[1].conflicts)
    for detail in ["FITC", "GFP", "uint16", "float32", "Spillover", "$CYT"]:
        assert detail in issues
    assert report.files[2].column_indices == ()
    assert "missing ['T', 'Y']" in report.files[2].conflicts[0]
    with pytest.raises(ValueError, match="at least two"):
        inspect_fcs_merge(paths=[first])
