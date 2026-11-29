"""FCS conversion against instrument measurements and independent binary decoding."""

import struct
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from FCSBridge import Channel, FCSDataset, read_fcs, write_fcs
from FCSBridge.fcs import _encode_segments

FIXTURE = Path(__file__).parent / "data" / "cyflow_cube_8.fcs"


def decode_linear_fixture(*, path):
    """Decode the simple little-endian float32 output used by these tests."""
    binary = path.read_bytes()
    assert binary[:6] == b"FCS3.1"
    text_start, text_end, data_start, data_end = [int(binary[i : i + 8]) for i in range(10, 42, 8)]
    text = binary[text_start : text_end + 1].decode()
    tokens = text[1:-1].split(text[0])
    keywords = dict(zip(tokens[::2], tokens[1::2], strict=True))
    assert keywords["$DATATYPE"] == "F" and keywords["$BYTEORD"] == "1,2,3,4"
    assert (data_start, data_end) == (int(keywords["$BEGINDATA"]), int(keywords["$ENDDATA"]))
    events = np.frombuffer(binary[data_start : data_end + 1], dtype="<f4")
    return keywords, events.reshape(int(keywords["$TOT"]), int(keywords["$PAR"]))


def test_instrument_subset(tmp_path):
    """Read the original CyFlow file, select rows and reverse detector order."""
    sample = read_fcs(path=FIXTURE)
    assert sample.events.shape == (725, 10)
    expected = [[8, 7, 15, 15, 5, 8, 7, 6, 23, 0], [6, 7, 13, 14, 6, 9, 10, 4, 23, 0]]
    np.testing.assert_array_equal(sample.events[:2], expected)
    names = [c.name for c in reversed(sample.channels)]
    subset = sample.select_events(mask=np.arange(725) < 2).reorder_channels(names=names)
    with pytest.warns(UserWarning, match="omits unsupported keywords"):
        write_fcs(path=tmp_path / "out.fcs", data=subset)
    metadata, events = decode_linear_fixture(path=tmp_path / "out.fcs")
    np.testing.assert_array_equal(events, np.array(expected)[:, ::-1])
    assert [metadata[f"$P{i}N"] for i in range(1, 11)] == names
    assert metadata["$CYT"] == sample.metadata["cyt"]


def test_named_compensation(tmp_path):
    """Spillover coefficients stay bound to their named axes after reordering."""
    channels = [Channel(name="A", marker="CD3"), Channel(name="B", marker="CD8")]
    sample = FCSDataset(events=[[1, 20]], channels=channels, metadata={"spillover": "2,A,B,1,0.2,0.03,1"})
    write_fcs(path=tmp_path / "out.fcs", data=sample.reorder_channels(names=["B", "A"]))
    metadata, events = decode_linear_fixture(path=tmp_path / "out.fcs")
    assert metadata["$SPILLOVER"] == "2,A,B,1,0.2,0.03,1"
    assert [metadata["$P1S"], metadata["$P2S"]] == ["CD8", "CD3"]
    np.testing.assert_array_equal(events, [[20, 1]])


def test_matrix_and_dataframe_inputs(tmp_path):
    """Array and DataFrame exports agree on names and measurements."""
    path = tmp_path / "sample.fcs"
    for data, channels in [(np.array([[2, 4]]), ["X", "Y"]), (pd.DataFrame({"X": [2], "Y": [4]}), None)]:
        write_fcs(path=path, data=data, channels=channels)
        assert read_fcs(path=path).to_dataframe().to_dict("records") == [{"X": 2, "Y": 4}]
    with pytest.warns(UserWarning, match="float32"):
        write_fcs(path=path, data=[[0.1]], channels=["X"])
    before = path.read_bytes()
    with pytest.raises(ValueError, match="float32"):
        write_fcs(path=path, data=[[1e300]], channels=["X"])
    assert path.read_bytes() == before


def test_log_encoding_rejected(tmp_path):
    """Raw log-encoded counts cannot be relabeled linear."""
    sample = FCSDataset(events=[[1]], channels=[Channel(name="FSC", parameters={"e": "4,1"})])
    with pytest.raises(ValueError, match="Log-encoded"):
        write_fcs(path=tmp_path / "out.fcs", data=sample)


def test_gain_and_time_stay_in_stored_units(tmp_path):
    """Export must not apply acquisition scaling a second time."""
    sample = FCSDataset(
        events=[[40, 75]],
        channels=[Channel(name="FSC", parameters={"g": "4"}), Channel(name="Time")],
        metadata={"timestep": "0.01"},
    )
    path = tmp_path / "scaled.fcs"
    write_fcs(path=path, data=sample)
    restored = read_fcs(path=path)
    np.testing.assert_array_equal(restored.events, [[40, 75]])
    assert restored.channels[0].parameters["g"] == "4"
    assert restored.metadata["timestep"] == "0.01"


def test_native_writer_bytes(tmp_path):
    """Check UTF-8 TEXT boundaries, escaped metadata and event-major IEEE bytes."""

    sample = FCSDataset(
        events=np.array([[1.25, -2.5], [4, 0.125]], dtype=">f4", order="F"),
        channels=[Channel(name="X"), Channel(name="Y", marker="|µ|FITC|")],
        metadata={"spill": "2,X,Y,1,0,0,1"},
    )
    path = tmp_path / "native.fcs"
    write_fcs(path=path, data=sample)
    binary = path.read_bytes()
    text_start, text_end, start, end = (int(binary[i : i + 8]) for i in range(10, 42, 8))
    assert binary[end + 1 :] == b"00000000" and start == text_end + 1
    text = binary[text_start:start]
    assert text[:1] == b"/" and "/$P2S/|µ|FITC|/".encode() in text
    assert b"/SPILL/2,X,Y,1,0,0,1/" in text
    assert binary[start : end + 1] == struct.pack("<4f", 1.25, -2.5, 4, 0.125)
    assert read_fcs(path=path).channels[1].marker == "|µ|FITC|"


def test_large_data_offsets():
    """A DATA end beyond eight digits uses both TEXT offsets and zero HEADER offsets."""
    header, text = _encode_segments(keywords={"$PAR": 1}, data_size=100_000_000, version="3.1")
    assert len(header) == 58
    start = len(header) + len(text)
    assert [int(header[i : i + 8]) for i in (10, 18, 26, 34)] == [58, start - 1, 0, 0]
    assert f"|$BEGINDATA|{start}|$ENDDATA|{start + 99_999_999}|".encode() in text
