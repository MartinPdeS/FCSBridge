"""Build byte-level witnesses independently of the production FCS writer."""

import struct
import numpy as np
import pytest
from FCSBridge import Channel, FCSDataset, FCSReader, read_fcs, write_fcs
from FCSBridge.fcs import _encode_segments


def instrument_bytes(*, signature, order, mixed=False):
    """Encode two asymmetric records with independently specified offsets and byte order."""
    fields = {
        "$CYT": "Fixture cytometer",
        "$TOT": "2",
        "$PAR": "2",
        "$DATATYPE": "F",
        "$NEXTDATA": "0",
        "$BYTEORD": "1,2,3,4" if order == "<" else "4,3,2,1",
        "$P1N": "Scatter",
        "$P1R": "1024",
        "$P1B": "32",
        "$P1E": "0,0",
        "$P2N": "Time",
        "$P2R": "1024",
        "$P2B": "16" if mixed else "32",
        "$P2E": "0,0",
        "$COM": "A||B",
    }
    if mixed:
        fields["$P2DATATYPE"] = "I"
    if signature != "FCS3.2":
        fields["$MODE"] = "L"
    code = order + ("fH" if mixed else "ff")
    payload = struct.pack(code, -1.5, 0xF205 if mixed else 517) + struct.pack(code, 2.25, 3)
    start = 512
    end = start + len(payload) - 1
    if signature != "FCS2.0":
        fields.update({"$BEGINDATA": str(start), "$ENDDATA": str(end)})
    text = ("|" + "|".join(value for pair in fields.items() for value in pair) + "|").encode()
    header = (
        signature + "    " + "".join(f"{value:8}" for value in [58, 57 + len(text), start, end, 0, 0])
    ).encode()
    return (header + text).ljust(start, b" ") + payload


@pytest.mark.parametrize("signature", ["FCS2.0", "FCS3.0", "FCS3.1", "FCS3.2"])
@pytest.mark.parametrize("order", ["<", ">"])
def test_read_revision(tmp_path, signature, order):
    """Preserve raw measurements for both byte orders and the declared FCS revision."""
    path = tmp_path / "revision.fcs"
    path.write_bytes(instrument_bytes(signature=signature, order=order, mixed=signature == "FCS3.2"))
    sample = read_fcs(path=path)
    assert [c.name for c in sample.channels] == ["Scatter", "Time"]
    assert sample.metadata["com"] == "A|B"
    np.testing.assert_array_equal(sample.events, [[-1.5, 517], [2.25, 3]])


def test_malformed_data(tmp_path):
    """Reject an unrecognized revision and a truncated mixed record."""
    path = tmp_path / "broken.fcs"
    path.write_bytes(b"FCS9.9")
    with pytest.raises(ValueError, match="signature"):
        read_fcs(path=path)
    path.write_bytes(instrument_bytes(signature="FCS3.2", order=">", mixed=True)[:-1])
    with pytest.raises(ValueError, match="offsets"):
        read_fcs(path=path)


def test_double_and_uint64_mixed_precision(tmp_path):
    """A mixed dataset must retain both the double mantissa and the integer value."""
    base = instrument_bytes(signature="FCS3.2", order="<", mixed=True)
    header = base[:58]
    primary_end = int(header[18:26])
    text = base[58 : primary_end + 1]
    end = 512 + struct.calcsize("<dQ") * 2 - 1
    text = (
        text.replace(b"$DATATYPE|F|", b"$DATATYPE|D|")
        .replace(b"$P1B|32|", b"$P1B|64|")
        .replace(b"$P2B|16|", b"$P2B|64|")
        .replace(b"$P2R|1024|", b"$P2R|18446744073709551616|")
        .replace(b"$ENDDATA|523|", f"$ENDDATA|{end}|".encode())
    )
    header = header[:18] + f"{57 + len(text):8}".encode() + header[26:34] + f"{end:8}".encode() + header[42:]
    prefix = (header + text).ljust(512, b" ")
    exact = 1.0 + 2.0**-50
    path = tmp_path / "double.fcs"
    path.write_bytes(prefix + struct.pack("<dQdQ", exact, 2**53, -exact, 17))
    np.testing.assert_array_equal(read_fcs(path=path).events, [[exact, 2**53], [-exact, 17]])
    path.write_bytes(prefix + struct.pack("<dQdQ", exact, 2**53 + 1, -exact, 17))
    with pytest.raises(ValueError, match="represented exactly"):
        read_fcs(path=path)


def test_bounded_reader_exposes_raw_metadata_and_owned_columns(tmp_path):
    """Preserve keyword spelling, escaped delimiters and masked integer values after close."""
    path = tmp_path / "bounded.fcs"
    path.write_bytes(instrument_bytes(signature="FCS3.2", order=">", mixed=True))
    with FCSReader(path=path) as reader:
        assert reader.delimiter == "|"
        assert reader.keywords["$COM"] == "A|B"
        assert reader.data_start == 512
        values = reader.column_copy(index=1, count=1)
    assert values.flags.owndata
    np.testing.assert_array_equal(values, [517])
    with pytest.raises(RuntimeError, match="closed"):
        reader.column_copy(index=0)


@pytest.mark.parametrize("version", ["2.0", "3.0", "3.1", "3.2"])
def test_export_layout_for_revision(tmp_path, version):
    """Check revision-specific keywords and inclusive offsets against file bytes."""
    path = tmp_path / "export.fcs"
    write_fcs(path=path, data=[[1.25, -8], [16, 0.5]], channels=["X", "Y"], version=version, cytometer="Cube")
    binary = path.read_bytes()
    assert binary[:10] == f"FCS{version}    ".encode()
    begin_text, end_text, start, end, analysis, analysis_end = [
        int(binary[i : i + 8]) for i in range(10, 58, 8)
    ]
    assert analysis == analysis_end == 0
    tokens = binary[begin_text + 1 : end_text].decode("ascii").split("|")
    keywords = dict(zip(tokens[::2], tokens[1::2], strict=True))
    assert keywords["$CYT"] == "Cube"
    assert keywords["$BYTEORD"] == "1,2,3,4" and keywords["$DATATYPE"] == "F"
    assert keywords["$TOT"] == keywords["$PAR"] == "2"
    assert ("$P1G" in keywords) == (version in {"3.0", "3.1"})
    assert keywords["$MODE"] == "L"
    assert ("$BEGINSTEXT" in keywords) == (version in {"3.0", "3.1"})
    if version == "2.0":
        assert "$BEGINDATA" not in keywords and "$ENDDATA" not in keywords
        assert len(binary) == end + 1
    else:
        assert (int(keywords["$BEGINDATA"]), int(keywords["$ENDDATA"])) == (start, end)
        assert binary[end + 1 :] == b"00000000"
    assert binary[start : end + 1] == struct.pack("<4f", 1.25, -8, 16, 0.5)
    np.testing.assert_array_equal(read_fcs(path=path).events, [[1.25, -8], [16, 0.5]])


@pytest.mark.parametrize(
    ("version", "name", "reason"),
    [("1.0", "X", "version"), ("3.2", "X", "CYT"), ("2.0", "µ", "ASCII"), ("3.0", "µ", "ASCII")],
)
def test_unrepresentable_export_preserves_destination(tmp_path, version, name, reason):
    """Report incompatible export requests before replacing an existing file."""
    path = tmp_path / "existing.fcs"
    path.write_bytes(b"existing")
    with pytest.raises(ValueError, match=reason):
        write_fcs(path=path, data=[[1]], channels=[name], version=version)
    assert path.read_bytes() == b"existing"


def test_legacy_size_limit_and_float_gain(tmp_path):
    """Refuse overflowing FCS 2.0 offsets and incompatible float gain metadata."""
    with pytest.raises(ValueError, match="eight-digit"):
        _encode_segments(version="2.0", keywords={"$PAR": 1}, data_size=100_000_000)
    sample = FCSDataset(
        events=[[1]], channels=[Channel(name="X", parameters={"g": "2"})], metadata={"cyt": "Cube"}
    )
    for version in ("2.0", "3.2"):
        with pytest.raises(ValueError, match="gain"):
            write_fcs(path=tmp_path / "sample.fcs", data=sample, version=version)
