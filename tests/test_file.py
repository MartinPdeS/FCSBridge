"""File handle contracts for selective decoding, spillover and ownership."""

import numpy as np
import pytest
from FCSBridge import Channel, FCSDataset, FCSFile, FCSReader, read_fcs, write_fcs


@pytest.fixture
def recording(tmp_path):
    """Store asymmetric measurements and a compensation matrix on nonadjacent axes."""
    path = tmp_path / "three-detectors.fcs"
    sample = FCSDataset(
        events=np.array([[11, 72, 37], [19, 64, 23], [17, 45, 61]], dtype=np.uint16),
        channels=[Channel(name="A", marker="FITC"), Channel(name="B"), Channel(name="C")],
        metadata={"cyt": "Test instrument", "spillover": "2,A,C,1,0.125,0.5,1"},
    )
    write_fcs(path=path, data=sample, preserve_dtype=True)
    return path


def test_selected_read_only_decodes_requested_columns(recording, monkeypatch):
    expected = read_fcs(path=recording).select_channels(names=["C", "A"])
    columns_read = []
    copy_column = FCSReader.column_copy

    def trace_copy(self, *, index, **kwargs):
        columns_read.append(index)
        return copy_column(self, index=index, **kwargs)

    monkeypatch.setattr(FCSReader, "column_copy", trace_copy)
    with FCSFile(path=recording) as acquisition:
        summary = acquisition.summary
        assert summary is acquisition.summary
        assert acquisition.channels is summary.channels
        assert columns_read == []
        with pytest.raises(ValueError, match="drop_spillover"):
            acquisition.read(channels=["A"])
        assert columns_read == []
        selected = acquisition.read(channels=iter(["C", "A"]))
        assert columns_read == [2, 0]
    assert acquisition.summary is summary
    assert selected.metadata == expected.metadata
    assert selected.channels == expected.channels
    assert selected.events.dtype == expected.events.dtype
    np.testing.assert_array_equal(selected.events, [[37, 11], [23, 19], [61, 17]])
    np.testing.assert_array_equal(selected.events, expected.events)


def test_drop_spillover_and_independent_reads(recording):
    with FCSFile(path=recording) as acquisition:
        first = acquisition.read(channels=["A"], drop_spillover=True)
        assert first.metadata == {"cyt": "Test instrument"}
        first.events[0, 0] = 999
        full = acquisition.read()
        assert full.events[0, 0] == 11
        assert "spillover" in full.metadata
        full_without_matrix = acquisition.read(drop_spillover=True)
        assert "spillover" not in full_without_matrix.metadata
        np.testing.assert_array_equal(full_without_matrix.events, full.events)


def test_chunk_lifecycle(recording):
    acquisition = FCSFile(path=recording)
    with pytest.raises(ArithmeticError):
        with acquisition:
            blocks = acquisition.iter_events(channels=["C", "B"], chunk_size=2)
            first = next(blocks)
            raise ArithmeticError
    acquisition.close()
    np.testing.assert_array_equal(first, [[37, 72], [23, 64]])
    with pytest.raises(RuntimeError, match="closed"):
        next(blocks)
    with pytest.raises(RuntimeError, match="closed"):
        acquisition.read()
    with pytest.raises(RuntimeError, match="closed"):
        next(acquisition.iter_events())
    with FCSFile(path=recording) as reopened:
        all_blocks = list(reopened.iter_events(channels=["B"], chunk_size=2))
    assert [block.shape for block in all_blocks] == [(2, 1), (1, 1)]
    np.testing.assert_array_equal(all_blocks[-1], [[45]])


@pytest.mark.parametrize("version", ["2.0", "3.0", "3.1", "3.2"])
def test_empty_selection_shape_and_dtype(tmp_path, version):
    path = tmp_path / "empty.fcs"
    # Independent zero-event fixture: the writer deliberately requires at least one event.
    text = (
        b"|$MODE|L|$BYTEORD|1,2,3,4|$DATATYPE|I|$PAR|2|$TOT|0|"
        b"$P1N|A|$P1B|64|$P1R|1024|$P2N|B|$P2B|64|$P2R|1024|$BEGINDATA|512|$ENDDATA|511|"
    )
    offsets = (58, 57 + len(text), 512, 511, 0, 0)
    header = ("FCS" + version + "    " + "".join(f"{offset:8d}" for offset in offsets)).encode()
    path.write_bytes((header + text).ljust(512, b" "))
    with FCSFile(path=path) as acquisition:
        selected = acquisition.read(channels=["B"])
        assert selected.events.shape == (0, 1)
        assert selected.events.dtype == np.uint64
        assert list(acquisition.iter_events(channels=["B"])) == []
        assert acquisition.summary.event_count == 0


@pytest.mark.parametrize("names", ["A", [], ["X"], ["A", "A"]])
def test_invalid_selective_reads(recording, names):
    with FCSFile(path=recording) as acquisition, pytest.raises(ValueError):
        acquisition.read(channels=names)
