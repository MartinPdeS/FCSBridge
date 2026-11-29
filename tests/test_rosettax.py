"""Read original instrument files from the pinned RosettaX regression corpus."""

import hashlib
import os
from pathlib import Path
import numpy as np
import pytest
from FCSBridge import read_fcs


@pytest.mark.parametrize(
    ("filename", "signature", "rows", "detectors", "digest"),
    [
        (
            "cross_device/bd_facscalibur_cal003_2023-02-08.fcs",
            b"FCS2.0",
            86490,
            "FSC-H SSC-H FL1-H",
            "f1122eea6985b855c2adae5b629659acde2fb8e0f72ce9a3e5afdd05e4d74998",
        ),
        (
            "cross_device/bd_facsymphony_a1_cal003_2022-02-11.fcs",
            b"FCS3.0",
            30000,
            "FSC-H SSC-H B530/30-A",
            "3ed1f0da079ff5ef808385f8b7080251e7d25de8ee2b2724523297274e2d9215",
        ),
        (
            "cross_device/cytek_aurora_metves_18r1.fcs",
            b"FCS3.1",
            66745,
            "FSC-H SSC-H B2-A",
            "1867a7ee05bb8f5cccf9d84a10fbfd1d3d200d5c143d659217da1467bd44bcff",
        ),
        (
            "cross_device/apogee_a50_micro_metves_19s1.fcs",
            b"FCS3.0",
            234240,
            "405-SALS(Peak) 405-LALS(Peak) 405-Grn(Peak)",
            "5e5cce35088ea87371bfe0b04e9c37762505e359f196a169860fc7db6793096c",
        ),
        (
            "cross_device/apogee_microplus_metves_07g2.fcs",
            b"FCS3.0",
            86680,
            "SALS(Peak) LALS(Peak) 488Grn(Peak)",
            "f29e7d9e34d0787d6e81077ab0d7993c5710b9c596a0cc6aea164e08e899c74a",
        ),
        (
            "summer_school/northern_lights_rainbow_beads.fcs",
            b"FCS3.1",
            37977,
            "FSC-A FSC-H SSC-A SSC-B-A SSC-B-H SSC-H B2-A B2-H B4-A B4-H R1-A R1-H Time",
            "a9ffbc88b251e17b5789c039ff594da4c7a7e6c1f2a3b96aacac510bc021fefd",
        ),
    ],
)
def test_rosettax_instrument(filename, signature, rows, detectors, digest):
    """Compare every event to a reference digest from independent binary decoding."""
    sibling = Path(__file__).resolve().parents[2] / "RosettaX"
    if "ROSETTAX_ROOT" not in os.environ and not sibling.exists():
        pytest.skip("Set ROSETTAX_ROOT to run the original instrument-file tests")
    root = Path(os.environ.get("ROSETTAX_ROOT", sibling))
    path = root / "RosettaX/assets/sample-files" / filename
    with path.open("rb") as stream:
        assert stream.read(6) == signature
    sample = read_fcs(path=path)
    assert [channel.name for channel in sample.channels] == detectors.split()
    assert sample.events.shape == (rows, len(detectors.split()))
    assert hashlib.sha256(np.asarray(sample.events, dtype="<f8").tobytes()).hexdigest() == digest
