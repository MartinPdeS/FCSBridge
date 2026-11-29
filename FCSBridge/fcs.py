"""Read stored event values and write single-dataset binary list-mode FCS files."""

import re
import warnings
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from ._records import FCSReader
from .dataset import Channel, FCSDataset, as_dataset

# The reader exposes these layout fields verbatim through FCSReader.keywords.
_LAYOUT_KEYS = frozenset(
    {
        "beginanalysis",
        "endanalysis",
        "beginstext",
        "endstext",
        "begindata",
        "enddata",
        "byteord",
        "datatype",
        "mode",
        "nextdata",
        "par",
        "tot",
    }
)


def _encode_segments(*, keywords, data_size, version):
    """Encode the fixed HEADER and primary TEXT for a float32 list-mode dataset.

    Parameters
    ----------
    keywords : dict
        On-disk keyword names and values, excluding DATA offsets.
    data_size : int
        Length of the binary DATA segment in bytes.
    version : str
        Target FCS revision.

    Returns
    -------
    header, text : bytes
        Adjacent segments with inclusive file offsets for the following DATA.
    """
    text_start = 58
    starts = {str(value)[:1] for value in keywords.values()}
    delimiter = next(
        (char for char in "|/!;~^:" + "".join(map(chr, range(1, 32))) if char not in starts), None
    )
    if delimiter is None:
        raise ValueError("No available FCS delimiter for these metadata values")
    fields = [delimiter]
    for key, value in keywords.items():
        value = str(value)
        if not value:
            raise ValueError(f"Empty FCS keyword value for {key}")
        fields.extend((key, delimiter, value.replace(delimiter, delimiter * 2), delimiter))
    encoding = "ascii" if version in {"2.0", "3.0"} else "utf-8"
    try:
        prefix = "".join(fields).encode(encoding)
    except UnicodeEncodeError as error:
        raise ValueError(f"FCSBridge exports FCS {version} TEXT in ASCII") from error
    data_start = text_start + len(prefix)
    # The size of the decimal offsets can itself change the start of DATA.
    offsets = b""
    while version != "2.0":
        data_end = data_start + data_size - 1
        offsets = (
            f"$BEGINDATA{delimiter}{data_start}{delimiter}$ENDDATA{delimiter}{data_end}{delimiter}".encode()
        )
        next_start = text_start + len(prefix) + len(offsets)
        if next_start == data_start:
            break
        data_start = next_start
    data_end = data_start + data_size - 1
    if version == "2.0" and data_end > 99_999_999:
        raise ValueError("FCS 2.0 DATA exceeds the eight-digit HEADER offset limit")
    if data_start - 1 > 99_999_999:
        raise ValueError("Primary TEXT exceeds the eight-digit HEADER offset limit")
    header_start, header_end = (data_start, data_end) if data_end <= 99_999_999 else (0, 0)
    bounds = (text_start, data_start - 1, header_start, header_end, 0, 0)
    header = f"FCS{version}    " + "".join(f"{offset:8d}" for offset in bounds)
    return header.encode("ascii"), prefix + offsets


def read_fcs(*, path):
    """Read one FCS dataset.

    Parameters
    ----------
    path : path-like
        Single list-mode dataset in FCS 2.0, 3.0, 3.1 or 3.2 format.

    Returns
    -------
    FCSDataset
        Stored event values without gain, time, log or compensation transforms.
    """
    with FCSReader(path=path) as reader:
        text = {key.removeprefix("$").lower(): value for key, value in reader.keywords.items()}
        events = reader.read_events()
        storage_dtypes = reader.storage_dtypes
    parameters = [{} for _ in range(int(text["par"]))]
    metadata = {}
    for key, value in text.items():
        match = re.fullmatch(r"p([1-9][0-9]*)([a-z]+)", key)
        if match and int(match[1]) <= len(parameters):
            parameters[int(match[1]) - 1][match[2]] = value
        elif key not in _LAYOUT_KEYS:
            metadata[key] = value
    channels = [
        Channel(
            name=item.pop("n", f"P{index + 1}"),
            marker=item.pop("s", ""),
            parameters=item,
            storage_dtype=storage_dtypes[index],
        )
        for index, item in enumerate(parameters)
    ]
    if _apogee(metadata=metadata):
        for key in ("spill", "spillover"):
            if key in metadata:
                metadata[key] = _resolve_apogee_axes(value=metadata[key], names=[c.name for c in channels])
    return FCSDataset(events=events, channels=channels, metadata=metadata)


def _apogee(*, metadata):
    """Identify acquisition software with the one-based numeric spillover convention."""
    instrument = str(metadata.get("cyt", "")).strip().casefold()
    return "apogee" in instrument or instrument == "micro-plus"


def _resolve_apogee_axes(*, value, names):
    """Resolve numeric axes once, before any channel permutation."""
    parts = value.split(",")
    if not parts[0].isdigit():
        return value
    size = int(parts[0])
    axes = parts[1 : size + 1]
    if not axes or any(axis in names for axis in axes):
        return value
    if all(axis.isascii() and axis.isdigit() and 1 <= int(axis) <= len(names) for axis in axes):
        resolved = [names[int(axis) - 1] for axis in axes]
        if all("," not in name for name in resolved):
            return ",".join([parts[0], *resolved, *parts[size + 1 :]])
    return value


@dataclass(frozen=True, kw_only=True)
class ExportReport:
    """Keyword names in normalized lowercase, grouped by their treatment on export."""

    preserved: tuple[str, ...]
    omitted: tuple[str, ...]
    regenerated: tuple[str, ...]


def inspect_fcs_export(*, data, channels=None, version="3.1", cytometer=None, preserve_dtype=False):
    """Preview metadata handling with the same options as write_fcs.

    Returns
    -------
    ExportReport
        Preserved, omitted and regenerated keyword names. Numerical conversion
        is checked when event values are written.
    """
    dataset = as_dataset(data=data, channels=channels)
    _, _, report = _export_layout(
        dataset=dataset, version=version, cytometer=cytometer, preserve_dtype=preserve_dtype
    )
    return report


def _export_layout(*, dataset, version, cytometer, preserve_dtype):
    """Resolve target keyword values and channel storage formats for inspection and writing."""
    if version not in {"2.0", "3.0", "3.1", "3.2"}:
        raise ValueError(f"Unsupported FCS output version {version!r}")
    supported = {
        "abrt",
        "btim",
        "cells",
        "com",
        "cyt",
        "date",
        "etim",
        "exp",
        "fil",
        "inst",
        "lost",
        "op",
        "proj",
        "smno",
        "spill",
        "src",
        "sys",
    }
    suffixes = {"r", "v", "f", "l", "o", "p", "t"}
    if version != "2.0":
        supported.update({"cytsn", "timestep"})
    if version in {"3.1", "3.2"}:
        supported.update({"plateid", "platename", "spillover", "vol", "wellid"})
        suffixes.update({"d", "calibration"})
    if version == "3.2":
        supported.update(
            {"begindatetime", "enddatetime", "carrierid", "carriertype", "locationid", "flowrate"}
        )
        suffixes.update({"det", "type", "feature", "tag", "analyte"})
    metadata = {key: value for key, value in dataset.metadata.items() if key in supported}
    omitted = set(dataset.metadata) - metadata.keys()
    if cytometer is not None:
        if not isinstance(cytometer, str) or not cytometer.strip():
            raise ValueError("cytometer must be a nonempty instrument identifier")
        metadata["cyt"] = cytometer
    if version == "3.2" and not str(metadata.get("cyt") or "").strip():
        raise ValueError("FCS 3.2 requires an instrument identifier ($CYT)")
    names = {channel.name for channel in dataset.channels}
    for key in ("spillover", "spill"):
        if key in metadata:
            parts = metadata[key].split(",")
            size = int(parts[0])
            detectors = parts[1 : 1 + size]
            coefficients = np.asarray(parts[1 + size :], dtype=float)
            if (
                not set(detectors) <= names
                and _apogee(metadata=dataset.metadata)
                and all(axis.isascii() and axis.isdigit() for axis in detectors)
                and len(set(detectors)) == size
                and size > 0
                and coefficients.size == size * size
                and np.array_equal(coefficients.reshape(size, size), np.eye(size))
            ):
                del metadata[key]
                omitted.add(key)
                continue
            if (
                size < 1
                or len(detectors) != len(set(detectors))
                or not set(detectors) <= names
                or len(coefficients) != size * size
                or not np.isfinite(coefficients).all()
            ):
                raise ValueError("Invalid named spillover matrix")
    keywords = {
        "$NEXTDATA": 0,
        "$MODE": "L",  # Also accepted in 3.2 and required by older readers.
        "$BYTEORD": "1,2,3,4",
        "$DATATYPE": "F",
        "$TOT": len(dataset.events),
        "$PAR": len(dataset.channels),
    }
    if version in {"3.0", "3.1"}:
        keywords.update({"$BEGINANALYSIS": 0, "$ENDANALYSIS": 0, "$BEGINSTEXT": 0, "$ENDSTEXT": 0})
    formats = []
    kinds = []
    for index, channel in enumerate(dataset.channels, start=1):
        dtype = np.dtype(channel.storage_dtype or dataset.events.dtype) if preserve_dtype else np.dtype("f4")
        if dtype.kind == "u" and dtype.itemsize in (1, 2, 4, 8):
            kind = "I"
        elif dtype.kind == "f" and dtype.itemsize in (4, 8):
            kind = "F" if dtype.itemsize == 4 else "D"
        else:
            raise ValueError(f"Unsupported FCS storage dtype {dtype} on {channel.name}")
        formats.append(dtype.newbyteorder("<"))
        kinds.append(kind)
        prefix = f"$P{index}"
        keywords.update(
            {
                prefix + "B": dtype.itemsize * 8,
                prefix + "E": "0,0",
                prefix + "R": 2 ** (8 * dtype.itemsize) if kind == "I" else 262144,
                prefix + "N": channel.name,
            }
        )
        gain = channel.parameters.get("g") or "1.0"
        if version in {"3.0", "3.1"} or (version == "3.2" and kind == "I"):
            keywords[prefix + "G"] = gain
        elif float(gain) != 1.0:
            raise ValueError(f"FCS {version} cannot represent gain {gain} on channel {channel.name}")
        if channel.marker:
            keywords[prefix + "S"] = channel.marker
        decades = channel.parameters.get("e", "0,0")
        if kind == "I":
            keywords[prefix + "E"] = decades
        elif any(float(value) != 0 for value in decades.split(",")):
            raise ValueError("Log-encoded raw channels cannot be written as linear float32")
        for suffix, value in channel.parameters.items():
            if suffix in suffixes:
                if value != "":
                    keywords[prefix + suffix.upper()] = value
            elif suffix not in {"b", "e", "g", "n", "s", "datatype"}:
                omitted.add(f"p{index}{suffix}")
    keywords["$DATATYPE"] = kinds[0]
    for index, kind in enumerate(kinds, start=1):
        if kind != kinds[0]:
            if version != "3.2":
                raise ValueError("Mixed channel data types require FCS 3.2")
            keywords[f"$P{index}DATATYPE"] = kind
    for key, value in metadata.items():
        # SPILL is the vendor alias of the standard $SPILLOVER keyword.
        if value != "":
            keywords["SPILL" if key == "spill" else "$" + key.upper()] = value
    source = dict(dataset.metadata)
    for index, channel in enumerate(dataset.channels, start=1):
        prefix = f"p{index}"
        source.update({prefix + suffix: value for suffix, value in channel.parameters.items()})
        source[prefix + "n"] = channel.name
        if channel.marker:
            source[prefix + "s"] = channel.marker
    written = {key.lstrip("$").lower(): str(value) for key, value in keywords.items()}
    preserved = {key for key in source if key in written and str(source[key]) == written[key]}
    generated = set(written) - preserved
    if version != "2.0":
        generated.update({"begindata", "enddata"})
    omitted.update(source.keys() - written.keys())
    return (
        keywords,
        formats,
        ExportReport(
            preserved=tuple(sorted(preserved)),
            omitted=tuple(sorted(omitted)),
            regenerated=tuple(sorted(generated)),
        ),
    )


def write_fcs(*, path, data, channels=None, version="3.1", cytometer=None, preserve_dtype=False):
    """Write stored event values to list-mode FCS using an atomic replacement.

    Parameters
    ----------
    path : path-like
        Destination file.
    data : FCSDataset, pandas.DataFrame or array_like
        Real values shaped (events, channels). Float32 rounding issues a warning.
    channels : sequence of str, optional
        Required detector names for array input. DataFrames use their column names.
    version : {"2.0", "3.0", "3.1", "3.2"}, optional
        Target revision, default "3.1". Legacy exports use ASCII metadata.
    cytometer : str, optional
        Instrument identifier for $CYT. FCS 3.2 requires this argument or a
        nonempty "cyt" entry in the dataset metadata.
    preserve_dtype : bool, optional
        Retain original channel encodings and require exact numerical representation.
    """
    dataset = as_dataset(data=data, channels=channels)
    keywords, formats, report = _export_layout(
        dataset=dataset, version=version, cytometer=cytometer, preserve_dtype=preserve_dtype
    )
    if report.omitted:
        warnings.warn(
            "FCS export omits unsupported keywords: " + ", ".join(report.omitted), UserWarning, stacklevel=2
        )
    if not len(dataset.events):
        raise ValueError("Writing FCS requires at least one event")
    if preserve_dtype:
        record_type = np.dtype([(str(i), dtype) for i, dtype in enumerate(formats)])
        values = np.empty(len(dataset.events), dtype=record_type)
        for index, dtype in enumerate(formats):
            source = dataset.events[:, index]
            with np.errstate(over="ignore", invalid="ignore"):
                stored = source.astype(dtype)
                restored = stored.astype(source.dtype)
            if not np.array_equal(restored, source, equal_nan=True):
                raise ValueError(
                    f"Values cannot be represented exactly in {dtype} for {dataset.channels[index].name}"
                )
            if dtype.kind == "u":
                limit = Decimal(str(keywords[f"$P{index + 1}R"]))
                if (
                    not limit.is_finite()
                    or limit != limit.to_integral_value()
                    or not 0 < limit <= 2 ** (8 * dtype.itemsize)
                    or np.any(source < 0)
                    or int(stored.max()) >= 1 << (int(limit) - 1).bit_length()
                ):
                    raise ValueError(
                        f"Values exceed the declared integer range for {dataset.channels[index].name}"
                    )
            values[str(index)] = stored
    else:
        with np.errstate(over="ignore", invalid="ignore"):
            values = dataset.events.astype("<f4", copy=False)
        if np.any(np.isfinite(dataset.events) & ~np.isfinite(values)):
            raise ValueError("Event value outside the finite float32 range")
        if dataset.events.dtype.kind in "iu":
            with np.errstate(invalid="ignore"):
                rounded = not np.array_equal(values.astype(dataset.events.dtype), dataset.events)
        else:
            rounded = not np.array_equal(values, dataset.events, equal_nan=True)
        if rounded:
            warnings.warn("FCS export rounds event values to float32", UserWarning, stacklevel=2)
    header, text = _encode_segments(keywords=keywords, data_size=values.nbytes, version=version)
    destination = Path(path)
    with TemporaryDirectory(dir=destination.parent) as directory:
        temporary = Path(directory) / "output.fcs"
        with temporary.open("wb") as stream:
            stream.write(header)
            stream.write(text)
            values.tofile(stream)
            if version != "2.0":
                stream.write(b"00000000")  # No CRC computed for this dataset.
        temporary.replace(destination)
