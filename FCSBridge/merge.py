"""Inspect acquisitions for strict, detector-aligned concatenation."""

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path
from .dataset import _named_spillover
from .fcs import inspect_fcs


@dataclass(frozen=True, kw_only=True)
class MergeFileReport:
    """One input path, zero-based indices into its columns, and detected conflicts.

    The indices map into reference detector order. An empty tuple indicates
    that a complete unambiguous mapping could not be constructed.
    """

    path: Path
    column_indices: tuple[int, ...]
    conflicts: tuple[str, ...]


@dataclass(frozen=True, kw_only=True)
class MergeReport:
    """Input reports in acquisition order, including the reference file."""

    files: tuple[MergeFileReport, ...]

    @property
    def compatible(self):
        """Return whether all compared metadata and detector layouts agree."""
        return all(not entry.conflicts for entry in self.files)


def _compensation(*, summary):
    """Compare coefficients by ordered detector pairs, including both legacy keywords."""
    result = None
    names = {channel.name for channel in summary.channels}
    for key in ("spill", "spillover"):
        if key in summary.metadata:
            axes, matrix = _named_spillover(value=summary.metadata[key])
            if not names.issuperset(axes):
                raise ValueError(f"{key} contains unresolved detector axes")
            coefficients = {(a, b): matrix[i, j] for i, a in enumerate(axes) for j, b in enumerate(axes)}
            if result is not None and result != coefficients:
                raise ValueError("spill and spillover disagree")
            result = coefficients
    return result


def _parameter_value(*, key, value):
    """Normalize decimal spellings of numerical acquisition fields."""
    if key in {"r", "e", "g", "v", "timestep"} and value is not None:
        try:
            return tuple(Decimal(part) for part in value.split(","))
        except InvalidOperation:
            pass
    return value


def _channel_conflicts(*, expected, actual):
    """Describe differences for one aligned pair of detector columns."""
    for field in ("marker", "storage_dtype"):
        before, after = getattr(expected, field), getattr(actual, field)
        if before != after:
            yield f"{expected.name} {field}: {before!r} versus {after!r}"
    for key in sorted(expected.parameters.keys() | actual.parameters.keys()):
        if key in {"b", "datatype"}:
            continue  # The resolved storage dtype already includes both fields.
        default = {"g": "1", "e": "0,0"}.get(key)
        before, after = expected.parameters.get(key, default), actual.parameters.get(key, default)
        if _parameter_value(key=key, value=before) != _parameter_value(key=key, value=after):
            yield f"{expected.name} $Pn{key.upper()}: {before!r} versus {after!r}"


def inspect_fcs_merge(*, paths):
    """Compare file metadata without reading or combining events.

    Parameters
    ----------
    paths : iterable of path-like
        Two or more files. The first defines detector order and reference values.

    Returns
    -------
    MergeReport
        Per-file column mappings and conflicts. Checks detector descriptors,
        instrument identity, time step and compensation. Acquisition dates,
        run identifiers and event counts may differ. Matching reported metadata
        cannot establish identical sample preparation or instrument settings.

    Raises
    ------
    OSError, ValueError
        An input cannot be opened or decoded, or fewer than two files are supplied.
    """
    if isinstance(paths, (str, bytes, Path)):
        raise ValueError("Supply paths to at least two FCS files")  # noqa: TRY004 - public input-validation contract
    paths = tuple(Path(path) for path in paths)
    if len(paths) < 2:
        raise ValueError("Supply paths to at least two FCS files")
    reference = inspect_fcs(path=paths[0])
    reference_names = tuple(channel.name for channel in reference.channels)
    reports = []
    reference_compensation = None
    for index, path in enumerate(paths):
        sample = reference if index == 0 else inspect_fcs(path=path)
        positions = {channel.name: i for i, channel in enumerate(sample.channels)}
        conflicts = []
        indices = ()
        if len(positions) != len(sample.channels) or len(set(reference_names)) != len(reference_names):
            conflicts.append("Duplicate detector names prevent alignment")
        elif set(reference_names) != positions.keys():
            missing = sorted(set(reference_names) - positions.keys())
            extra = sorted(positions.keys() - set(reference_names))
            conflicts.append(f"Detector mismatch: missing {missing}, extra {extra}")
        else:
            indices = tuple(positions[name] for name in reference_names)
            for expected, position in zip(reference.channels, indices, strict=True):
                conflicts.extend(_channel_conflicts(expected=expected, actual=sample.channels[position]))
        for key in ("cyt", "cytsn", "timestep"):
            before, after = reference.metadata.get(key), sample.metadata.get(key)
            if _parameter_value(key=key, value=before) != _parameter_value(key=key, value=after):
                conflicts.append(f"${key.upper()}: {before!r} versus {after!r}")
        try:
            compensation = _compensation(summary=sample)
            if index == 0:
                reference_compensation = compensation
            elif compensation != reference_compensation:
                conflicts.append("Spillover coefficients or axes differ from the reference")
        except ValueError as error:
            conflicts.append(str(error))
        reports.append(MergeFileReport(path=path, column_indices=indices, conflicts=tuple(conflicts)))
    return MergeReport(files=tuple(reports))
