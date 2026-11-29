# Contributing to FCSBridge

Install an editable checkout with `python -m pip install -e '.[dev,testing,documentation,release]'`.
Run `make quick` for lint, tests, and distributions, and `make docs` for Sphinx.
Document fixture provenance and the expected units of any transformed data.
Use `make release-check` to validate release metadata.

The instrument regressions in `tests/test_rosettax.py` read six original files
from a sibling RosettaX checkout. Set `ROSETTAX_ROOT` to use another checkout.
The dedicated CI job checks out the pinned RosettaX revision and runs these
tests. The expected digests cover every event in row-major, little-endian
float64 order. They were calculated directly from HEADER offsets, byte order,
channel widths, and integer range masks, independently of FCSBridge.
