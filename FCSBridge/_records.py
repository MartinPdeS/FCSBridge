"""Read byte-aligned FCS records with channel-specific numerical types."""

import os
import re
from decimal import Decimal
import numpy as np


def _decode_keywords(*, raw):
    """Decode the delimited primary TEXT keywords, including vendor empty fields."""
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    delimiter = text[0]
    end = text.rfind(delimiter)
    if not end or text[end + 1 :].strip(" \r\n\t\0"):
        raise ValueError("Unterminated FCS TEXT")
    body = text[1:end]
    # A doubled delimiter inside a keyword value represents one literal delimiter.
    tokens = re.findall(
        f"(?:{re.escape(delimiter * 2)}|[^{re.escape(delimiter)}])*{re.escape(delimiter)}", body + delimiter
    )
    fields = [token[:-1].replace(delimiter * 2, delimiter) for token in tokens]
    keys = fields[::2]
    if len(fields) % 2 or any(delimiter in key for key in keys):
        # Some Apogee files write empty optional values between standard keywords.
        fields = body.split(delimiter)
        if len(fields) % 2 or not all(key.startswith("$") for key in fields[::2]):
            raise ValueError("Ambiguous FCS TEXT keywords")
    return {
        key.removeprefix("$").lower(): value for key, value in zip(fields[::2], fields[1::2], strict=True)
    }


def read_records(*, stream, version):
    """Decode one binary list-mode DATA segment using the declared record layout.

    Parameters
    ----------
    stream : binary file
        Seekable instrument file positioned anywhere.
    version : bytes
        Validated six-byte FCS signature.

    Returns
    -------
    tuple
        Normalized TEXT keywords and numerical matrix of shape (events, channels).
    """
    stream.seek(0)
    header = stream.read(58)
    text_start, text_end, header_start, header_end = (
        int(header[index : index + 8].strip() or b"0") for index in range(10, 42, 8)
    )
    size = os.fstat(stream.fileno()).st_size
    if not 58 <= text_start <= text_end < size:
        raise ValueError("Invalid FCS TEXT offsets")
    stream.seek(text_start)
    raw = stream.read(text_end - text_start + 1)
    metadata = _decode_keywords(raw=raw)
    if int(metadata.get("nextdata", "0")) or metadata.get("mode", "L").upper() != "L":
        raise ValueError("Expected one list-mode FCS dataset")
    count, channels = int(metadata["tot"]), int(metadata["par"])
    if count < 0 or channels < 1:
        raise ValueError("Invalid FCS event or channel count")
    endian = {"1,2": "<", "1,2,3,4": "<", "2,1": ">", "4,3,2,1": ">"}.get(metadata["byteord"])
    if not endian:
        raise ValueError("Unsupported FCS byte order")
    formats = []
    masks = []
    for index in range(1, channels + 1):
        prefix = f"p{index}"
        kind = metadata["datatype"]
        if version == b"FCS3.2":
            kind = metadata.get(prefix + "datatype", kind)
        kind = kind.upper()
        width = int(metadata[prefix + "b"])
        if kind == "I" and width in {8, 16, 32, 64}:
            limit = Decimal(metadata[prefix + "r"])
            if not limit.is_finite() or not 0 < limit <= 2**width or limit != limit.to_integral_value():
                raise ValueError("Invalid FCS integer channel range")
            masks.append((1 << (int(limit) - 1).bit_length()) - 1)
            code = "u"
        elif (kind, width) in {("F", 32), ("D", 64)}:
            masks.append(None)
            code = "f"
        else:
            raise ValueError(f"Unsupported FCS channel encoding {kind}/{width}")
        formats.append(np.dtype(f"{endian}{code}{width // 8}"))
    record_type = np.dtype([(str(i), fmt) for i, fmt in enumerate(formats)])
    start, stop = (
        (header_start, header_end)
        if version == b"FCS2.0"
        else (int(metadata["begindata"]), int(metadata["enddata"]))
    )
    if version != b"FCS2.0" and (header_start, header_end) not in {(0, 0), (start, stop)}:
        raise ValueError("Conflicting FCS HEADER and TEXT DATA offsets")
    expected_end = start + count * record_type.itemsize
    if start <= text_end or expected_end > size or stop not in (expected_end - 1, expected_end):
        raise ValueError("DATA offsets disagree with the FCS record size and event count")
    stream.seek(start)
    records = np.fromfile(stream, dtype=record_type, count=count)
    if len(records) != count:
        raise ValueError("Truncated FCS DATA")
    # Keep the public float64 matrix convention for earlier revisions.
    matrix_type = np.result_type(*formats) if version == b"FCS3.2" else np.float64
    events = np.empty((count, channels), dtype=matrix_type)
    for index, mask in enumerate(masks):
        values = records[str(index)]
        if mask is not None:
            values = values & mask
        events[:, index] = values
        if mask is not None and values.dtype.itemsize == 8 and events.dtype.kind == "f":
            with np.errstate(invalid="ignore"):
                if not np.array_equal(events[:, index].astype(values.dtype), values):
                    raise ValueError("Mixed FCS record cannot be represented exactly in one numerical matrix")
    return metadata, events
