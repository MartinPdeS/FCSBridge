"""Event matrices and ordered FCS channel descriptions."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType
import numpy as np
import pandas as pd


@dataclass(frozen=True, kw_only=True)
class Channel:
    """Describe one event column.

    Parameters
    ----------
    name : str
        Unique detector name ($PnN).
    marker : str
        Optional stain or display label ($PnS).
    parameters : mapping of str to str
        Lowercase FCS parameter suffixes, e.g. 'r' for detector range.
    storage_dtype : str, optional
        Original unsigned or floating NumPy dtype for preservation exports.
    """

    name: str
    marker: str = ""
    parameters: Mapping[str, str] = field(default_factory=dict)
    storage_dtype: str | None = None

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("Detector names must be nonempty strings")
        if not isinstance(self.marker, str):
            raise TypeError("Marker must be a string")
        object.__setattr__(self, "parameters", MappingProxyType(dict(self.parameters)))


@dataclass(frozen=True, kw_only=True)
class FCSDataset:
    """Store raw event values with ordered channels and acquisition metadata.

    Parameters
    ----------
    events : array_like
        Real numerical matrix shaped (events, channels), in stored channel units.
    channels : sequence of Channel
        Detector descriptions in matrix column order.
    metadata : mapping of str to str
        Global FCS TEXT keywords, lowercase and without the dollar prefix.
    """

    events: np.ndarray
    channels: Sequence[Channel]
    metadata: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self):
        events = np.asarray(self.events)
        channels = tuple(self.channels)
        if events.ndim != 2 or not channels or events.shape[1] != len(channels):
            raise ValueError("Expected a 2-D event matrix with one column per channel")
        if events.dtype.kind not in "iuf":
            raise TypeError("Event columns must contain real numerical values")
        if len({channel.name for channel in channels}) != len(channels):
            raise ValueError("Detector names must be unique")
        object.__setattr__(self, "events", events)
        object.__setattr__(self, "channels", channels)
        object.__setattr__(self, "metadata", MappingProxyType(dict(self.metadata)))

    def to_dataframe(self):
        """Copy measurements into a labeled event table.

        Returns
        -------
        pandas.DataFrame
            One column per detector, one row per event.
        """
        return pd.DataFrame(self.events.copy(), columns=[channel.name for channel in self.channels])

    def select_events(self, *, mask):
        """Filter the event axis while retaining acquisition metadata.

        Parameters
        ----------
        mask : array_like of bool
            Positional mask with one entry per event.

        Returns
        -------
        FCSDataset
            Selected events in their original order.
        """
        mask = np.asarray(mask)
        if mask.dtype.kind != "b" or mask.shape != (len(self.events),):
            raise ValueError("Expected one boolean per event")
        return FCSDataset(events=self.events[mask], channels=self.channels, metadata=self.metadata)

    def select_channels(self, *, names, drop_spillover=False):
        """Copy a subset of columns in the requested order, in their stored units.

        Parameters
        ----------
        names : sequence of str
            One or more distinct detector names.
        drop_spillover : bool
            Explicitly discard spill and spillover keywords. By default every
            compensation axis must remain in the selected channels.

        Returns
        -------
        FCSDataset
            All events and the selected detector descriptions in column order.
        """
        indices, metadata = _select_columns(
            channels=self.channels, metadata=self.metadata, names=names, drop_spillover=drop_spillover
        )
        return FCSDataset(
            events=self.events[:, indices], channels=[self.channels[i] for i in indices], metadata=metadata
        )

    def reorder_channels(self, *, names):
        """Reorder measurements and the associated channel descriptions together.

        Parameters
        ----------
        names : sequence of str
            Permutation of all detector names.

        Returns
        -------
        FCSDataset
            Dataset in the requested detector order.
        """
        by_name = {channel.name: index for index, channel in enumerate(self.channels)}
        names = tuple(names)
        if len(names) != len(by_name) or set(names) != set(by_name):
            raise ValueError("Supply every detector name exactly once")
        indices = [by_name[name] for name in names]
        return FCSDataset(
            events=self.events[:, indices],
            channels=[self.channels[i] for i in indices],
            metadata=self.metadata,
        )


def as_dataset(*, data, channels=None):
    """Normalize dataset, DataFrame or matrix input for an export."""
    if isinstance(data, FCSDataset):
        if channels is not None:
            raise ValueError("Dataset already defines its channels")
        return data
    if isinstance(data, pd.DataFrame):
        if channels is not None:
            raise ValueError("DataFrame columns already define detector names")
        channels = data.columns
        data = data.to_numpy()
    if channels is None or isinstance(channels, str):
        raise ValueError("Supply ordered channel names for an array")
    return FCSDataset(events=data, channels=[Channel(name=name) for name in channels])


def _select_columns(*, channels, metadata, names, drop_spillover):
    """Resolve detector indices and compensation metadata before copying event values."""
    if isinstance(names, str):
        raise ValueError("Supply a sequence of detector names")  # noqa: TRY004 - public input-validation contract
    names = tuple(names)
    by_name = {channel.name: i for i, channel in enumerate(channels)}
    if len(by_name) != len(channels):
        raise ValueError("Named reads require unique detector names")
    if not names or len(names) != len(set(names)) or not set(names) <= by_name.keys():
        raise ValueError("Supply one or more distinct existing detector names")
    metadata = dict(metadata)
    for key in ("spill", "spillover"):
        if key in metadata:
            if drop_spillover is True:
                del metadata[key]
            else:
                axes, _ = _named_spillover(value=metadata[key])
                missing = set(axes).difference(names)
                if missing:
                    raise ValueError(
                        f"{key} requires {sorted(missing)}; pass drop_spillover=True to discard"
                    )
    indices = [by_name[name] for name in names]
    return indices, metadata


def _named_spillover(*, value):
    """Decode named axes and finite coefficients in their original axis order."""
    fields = value.split(",")
    size = int(fields[0])
    axes = tuple(fields[1 : size + 1])
    if size < 1 or len(fields) != 1 + size + size**2 or len(set(axes)) != size or "" in axes:
        raise ValueError("Invalid named spillover matrix")
    matrix = np.asarray(fields[size + 1 :], dtype=float).reshape(size, size)
    if not np.isfinite(matrix).all():
        raise ValueError("Invalid named spillover coefficients")
    return axes, matrix
