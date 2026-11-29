"""Exchange flow cytometry event tables between FCS, pandas, NumPy and CSV."""

from ._records import FCSReader
from ._version import __version__
from .csv import read_csv, write_csv
from .dataset import Channel, FCSDataset
from .fcs import ExportReport, inspect_fcs_export, read_fcs, write_fcs

__all__ = [
    "Channel",
    "ExportReport",
    "FCSDataset",
    "FCSReader",
    "__version__",
    "inspect_fcs_export",
    "read_csv",
    "read_fcs",
    "write_csv",
    "write_fcs",
]
