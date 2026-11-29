"""Exchange event tables with optional metadata stored beside the CSV."""

import csv
import hashlib
import json
from io import TextIOWrapper
from pathlib import Path
from tempfile import TemporaryDirectory
import pandas as pd
from .dataset import Channel, FCSDataset, as_dataset


def _digest(*, stream):
    """Return a SHA-256 digest and rewind the open binary stream."""
    checksum = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        checksum.update(chunk)
    stream.seek(0)
    return checksum.hexdigest()


def write_csv(*, path, data, channels=None, include_metadata=False):
    """Write a UTF-8 event table.

    Parameters
    ----------
    path : path-like
        Destination CSV file.
    data : FCSDataset, pandas.DataFrame or array_like
        Real measurements shaped (events, channels).
    channels : sequence of str, optional
        Detector names for array input.
    include_metadata : bool
        Write a matching <path>.json sidecar with detector and acquisition metadata.
    """
    dataset = as_dataset(data=data, channels=channels)
    destination = Path(path)
    with TemporaryDirectory(dir=destination.parent) as directory:
        table = Path(directory) / "events"
        pd.DataFrame(dataset.events, columns=[c.name for c in dataset.channels]).to_csv(table, index=False)
        if include_metadata:
            with table.open("rb") as stream:
                checksum = _digest(stream=stream)
            manifest = {
                "version": 1,
                "sha256": checksum,
                "dtype": dataset.events.dtype.str,
                "channels": [
                    {
                        "name": channel.name,
                        "marker": channel.marker,
                        "parameters": dict(channel.parameters),
                        "storage_dtype": channel.storage_dtype,
                    }
                    for channel in dataset.channels
                ],
                "metadata": dict(dataset.metadata),
            }
            sidecar = Path(directory) / "metadata"
            sidecar.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
            sidecar.replace(str(destination) + ".json")
        table.replace(destination)


def read_csv(*, path, include_metadata=False):
    """Read a UTF-8 CSV event table.

    Parameters
    ----------
    path : path-like
        Input file with one header per detector.
    include_metadata : bool
        Require and validate the companion <path>.json file.

    Returns
    -------
    FCSDataset
        Numerical event matrix in CSV column order.
    """
    source = Path(path)
    manifest = None
    with source.open("rb") as stream:
        if include_metadata:
            manifest = json.loads(Path(str(source) + ".json").read_text(encoding="utf-8"))
            if manifest["version"] != 1 or manifest["sha256"] != _digest(stream=stream):
                raise ValueError("Metadata sidecar does not match the CSV")
        with TextIOWrapper(stream, encoding="utf-8-sig", newline="") as text:
            names = next(csv.reader(text), [])
            if not names or any(not name.strip() for name in names) or len(names) != len(set(names)):
                raise ValueError("CSV detector names must be nonempty and unique")
            text.seek(0)
            frame = pd.read_csv(
                text, dtype=manifest["dtype"] if manifest else None, float_precision="round_trip"
            )
    if not isinstance(frame.index, pd.RangeIndex):
        raise ValueError("CSV rows contain more fields than the header")  # noqa: TRY004 -- malformed file content
    if manifest is None:
        if frame.empty:
            frame = frame.astype(float)
        return as_dataset(data=frame)
    channels = [Channel(**item) for item in manifest["channels"]]
    if [channel.name for channel in channels] != names:
        raise ValueError("Sidecar detector order differs from CSV headers")
    return FCSDataset(events=frame.to_numpy(), channels=channels, metadata=manifest["metadata"])
