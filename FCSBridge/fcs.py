"""Read stored event values and write single-dataset FCS 3.1 files."""

import re
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory
import flowio
import numpy as np
from flowio.fcs_keywords import FCS_STANDARD_REQUIRED_KEYWORDS
from ._records import read_records
from .dataset import Channel, FCSDataset, as_dataset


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
    with Path(path).open("rb") as stream:
        version = stream.read(6)
        if version not in {b"FCS2.0", b"FCS3.0", b"FCS3.1", b"FCS3.2"}:
            raise ValueError(f"Unsupported FCS signature {version!r}")
        text, events = read_records(stream=stream, version=version)
    parameters = [{} for _ in range(int(text["par"]))]
    metadata = {}
    for key, value in text.items():
        match = re.fullmatch(r"p([1-9][0-9]*)([a-z]+)", key)
        if match and int(match[1]) <= len(parameters):
            parameters[int(match[1]) - 1][match[2]] = value
        elif key not in FCS_STANDARD_REQUIRED_KEYWORDS:
            metadata[key] = value
    channels = [Channel(name=item.pop("n"), marker=item.pop("s", ""), parameters=item) for item in parameters]
    return FCSDataset(events=events, channels=channels, metadata=metadata)


def write_fcs(*, path, data, channels=None):
    """Write raw events as linear float32 FCS 3.1 using an atomic replacement.

    Parameters
    ----------
    path : path-like
        Destination file.
    data : FCSDataset, pandas.DataFrame or array_like
        Real values shaped (events, channels). Float32 rounding issues a warning.
    channels : sequence of str, optional
        Required detector names for array input. DataFrames use their column names.
    """
    dataset = as_dataset(data=data, channels=channels)
    supported = {
        "abrt",
        "btim",
        "cells",
        "com",
        "cyt",
        "cytsn",
        "date",
        "etim",
        "exp",
        "fil",
        "inst",
        "lost",
        "op",
        "plateid",
        "platename",
        "proj",
        "smno",
        "spill",
        "spillover",
        "src",
        "sys",
        "timestep",
        "vol",
        "wellid",
    }
    metadata = {key: value for key, value in dataset.metadata.items() if key in supported}
    omitted = set(dataset.metadata) - metadata.keys()
    names = {channel.name for channel in dataset.channels}
    for key in ("spillover", "spill"):
        if key in metadata:
            parts = metadata[key].split(",")
            size = int(parts[0])
            detectors = parts[1 : 1 + size]
            coefficients = np.asarray(parts[1 + size :], dtype=float)
            if (
                size < 1
                or len(detectors) != len(set(detectors))
                or not set(detectors) <= names
                or len(coefficients) != size * size
                or not np.isfinite(coefficients).all()
            ):
                raise ValueError("Invalid named spillover matrix")
    # Spillover axes are identified by detector name within the keyword itself.
    for index, channel in enumerate(dataset.channels, start=1):
        decades = channel.parameters.get("e", "0,0")
        if any(float(value) != 0 for value in decades.split(",")):
            raise ValueError("Log-encoded raw channels cannot be written as linear float32")
        for suffix, value in channel.parameters.items():
            if suffix in {"g", "r", "v", "f", "l", "o", "p", "t", "d", "calibration"}:
                metadata[f"p{index}{suffix}"] = value
            elif suffix not in {"b", "e", "n", "s"}:
                omitted.add(f"p{index}{suffix}")
    if omitted:
        warnings.warn(
            "FCS export omits unsupported keywords: " + ", ".join(sorted(omitted)), UserWarning, stacklevel=2
        )
    if not len(dataset.events):
        raise ValueError("Writing FCS requires at least one event")
    with np.errstate(over="ignore", invalid="ignore"):
        values = dataset.events.astype(np.float32, copy=False)
    if np.any(np.isfinite(dataset.events) & ~np.isfinite(values)):
        raise ValueError("Event value outside the finite float32 range")
    if dataset.events.dtype.kind in "iu":
        with np.errstate(invalid="ignore"):
            rounded = not np.array_equal(values.astype(dataset.events.dtype), dataset.events)
    else:
        rounded = not np.array_equal(values, dataset.events, equal_nan=True)
    if rounded:
        warnings.warn("FCS export rounds event values to float32", UserWarning, stacklevel=2)
    destination = Path(path)
    with TemporaryDirectory(dir=destination.parent) as directory:
        temporary = Path(directory) / "output.fcs"
        with temporary.open("wb") as stream:
            flowio.create_fcs(
                stream,
                values.ravel(),
                [channel.name for channel in dataset.channels],
                [channel.marker for channel in dataset.channels],
                metadata,
            )
        temporary.replace(destination)
