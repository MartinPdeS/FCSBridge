"""Read byte-aligned FCS records with channel-specific numerical types."""

import mmap
import os
import re
from decimal import Decimal
from operator import index as integer_index
from pathlib import Path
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
    # Split at the end of the keyword first. An escaped delimiter at the
    # beginning of its value then belongs unambiguously to that value.
    separator = re.escape(delimiter)
    pair = re.compile(f"([^{separator}]+){separator}((?:{separator}{separator}|[^{separator}])*){separator}")
    payload = body + delimiter
    position = 0
    fields = []
    while position < len(payload):
        match = pair.match(payload, position)
        if match is None:
            break
        fields.extend((match[1], match[2].replace(delimiter * 2, delimiter)))
        position = match.end()
    if position != len(payload):
        # Some Apogee files write empty optional values between standard keywords.
        fields = body.split(delimiter)
        if len(fields) % 2 or not all(key.startswith("$") for key in fields[::2]):
            raise ValueError("Ambiguous FCS TEXT keywords")
    return delimiter, dict(zip(fields[::2], fields[1::2], strict=True))


class FCSReader:
    """Access raw metadata and bounded event columns from one list-mode file.

    Parameters
    ----------
    path : path-like
        FCS 2.0, 3.0, 3.1 or 3.2 file. Use a context manager to release
        the read-only mapping immediately after the last column read.
    """

    def __init__(self, *, path):
        """Read the primary keywords and validate the binary record layout."""
        with Path(path).open("rb") as stream:
            header = stream.read(58)
            version = header[:6]
            if version not in {b"FCS2.0", b"FCS3.0", b"FCS3.1", b"FCS3.2"}:
                raise ValueError(f"Unsupported FCS signature {version!r}")
            text_start, text_end, header_start, header_end = (
                int(header[index : index + 8].strip() or b"0") for index in range(10, 42, 8)
            )
            size = os.fstat(stream.fileno()).st_size
            if not 58 <= text_start <= text_end < size:
                raise ValueError("Invalid FCS TEXT offsets")
            stream.seek(text_start)
            raw = stream.read(text_end - text_start + 1)
            self.delimiter, self.keywords = _decode_keywords(raw=raw)
            self.version = version.decode("ascii")
            self.text_start, self.text_end = text_start, text_end
            self.data_start, self.data_end = header_start, header_end
            metadata = {key.removeprefix("$").lower(): value for key, value in self.keywords.items()}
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
                    if (
                        not limit.is_finite()
                        or not 0 < limit <= 2**width
                        or limit != limit.to_integral_value()
                    ):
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
            self._mapping = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ)
            self._records = np.ndarray(count, dtype=record_type, buffer=self._mapping, offset=start)
            self.channel_names = tuple(metadata.get(f"p{i}n", f"P{i}") for i in range(1, channels + 1))
            self.storage_dtypes = tuple(dtype.name for dtype in formats)
            self._masks = masks
            self._matrix_dtype = (
                np.result_type(*formats)
                if version == b"FCS3.2" or np.dtype("uint64").name in self.storage_dtypes
                else np.dtype("float64")
            )

    def __enter__(self):
        """Return the open reader."""
        return self

    def __exit__(self, exc_type, exc, traceback):
        """Release the mapping on context exit."""
        self.close()

    def close(self):
        """Release mapped records. Previously returned arrays remain usable."""
        self._records = None
        self._mapping.close()

    def column_copy(self, *, index, start=0, count=None, dtype=None):
        """Copy stored values from a zero-based channel, applying its range mask.

        Parameters
        ----------
        index : int
            Zero-based channel position.
        start : int
            First event, using Python slice indexing.
        count : int, optional
            Slice stop relative to the remaining events.
        dtype : numpy dtype, optional
            Output type. Defaults to the channel's stored type.

        Returns
        -------
        numpy.ndarray
            Owned one-dimensional array in stored channel units.
        """
        if self._records is None:
            raise RuntimeError("File is closed.")
        values = self._records[str(index)][start:][:count]
        mask = self._masks[index]
        if mask is not None:
            values = values & mask
        return np.array(values, dtype=dtype, copy=True)

    def read_events(self):
        """Copy all events into a numerical matrix shaped (events, channels)."""
        return self._read_columns(indices=range(len(self._masks)))

    def _read_columns(self, *, indices):
        """Copy all events for resolved detector indices in one allocation."""
        if self._records is None:
            raise RuntimeError("File is closed.")
        return self._event_block(indices=indices, start=0, count=len(self._records))

    def iter_events(self, *, channels=None, chunk_size=50_000):
        """Yield owned matrices in stored units, in the requested channel order.

        Parameters
        ----------
        channels : sequence of str, optional
            Unique detector names. Defaults to all channels in acquisition order.
        chunk_size : int
            Maximum number of events per block. Must be positive.

        Yields
        ------
        numpy.ndarray
            Shape (events in block, selected channels). Consume inside the reader context.
        """
        if self._records is None:
            raise RuntimeError("File is closed.")
        size = integer_index(chunk_size)
        if size <= 0:
            raise ValueError("chunk_size must be positive")
        if channels is None:
            indices = range(len(self._masks))
        else:
            if isinstance(channels, str):
                raise ValueError("Supply a sequence of detector names")
            names = tuple(channels)
            if not names or len(names) != len(set(names)):
                raise ValueError("Supply one or more distinct detector names")
            positions = {name: i for i, name in enumerate(self.channel_names)}
            if len(positions) != len(self.channel_names):
                raise ValueError("Named reads require unique detector names")
            indices = [positions[name] for name in names]
        total = len(self._records)
        for start in range(0, total, size):
            yield self._event_block(indices=indices, start=start, count=min(size, total - start))

    def _event_block(self, *, indices, start, count):
        """Decode selected records into a common matrix with exact integer checks."""
        events = np.empty((count, len(indices)), dtype=self._matrix_dtype)
        for output_index, index in enumerate(indices):
            mask = self._masks[index]
            values = self.column_copy(index=index, start=start, count=count)
            events[:, output_index] = values
            if mask is not None and values.dtype.itemsize == 8 and events.dtype.kind == "f":
                with np.errstate(invalid="ignore"):
                    if not np.array_equal(events[:, output_index].astype(values.dtype), values):
                        raise ValueError(
                            "Mixed FCS record cannot be represented exactly in one numerical matrix"
                        )
        return events
