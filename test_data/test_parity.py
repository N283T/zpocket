#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "pytest",
# ]
# ///
"""
zpocket vs patched fpocket: descriptor tests.

Runs an fpocket built with plans/notes/fpocket-verification.patch and zpocket
on each test structure, matches pockets by their alpha spheres (not by rank)
and compares descriptors.

Scores and ranks are not compared. The patched fpocket reports corrected SASA
(patch 1) but scores it with weights fitted on the halved areas, so its
ranking is scrambled; zpocket scales the SASA terms back before scoring
(`scoring.fpocket_sasa_calibration`). To compare rankings, use a build
without the asa.c hunks and scripts/vs_fpocket.py.

Usage:
    FPOCKET_BIN=/path/to/patched/fpocket uv run --script test_data/test_parity.py
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

ZPOCKET_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ZPOCKET_ROOT / "scripts"))
import vs_fpocket  # noqa: E402

TEST_DATA = ZPOCKET_ROOT / "test_data"
MINI_BENCH = TEST_DATA / "mini_bench"
MDPOCKET_BENCH = TEST_DATA / "mdpocket_bench"
ZPOCKET_BIN = ZPOCKET_ROOT / "zig-out" / "bin" / "zpocket"
FPOCKET_BIN = os.environ.get("FPOCKET_BIN", "")

# fpocket computes in f32, zpocket in f64. A SASA test point whose burial
# margin is within rounding can flip, which moves an area by one point:
# 4*pi*(r + probe)^2 / 100, at most about 2.1 A^2 for the atoms seen here.
SASA_POINT_ATOL = 2.2
# Pockets allowed to differ by such a flip, as a fraction of all pockets.
SASA_FLIP_FRACTION = 0.02
DESCRIPTOR_ATOL = 1e-3
CONVEX_HULL_RTOL = 0.01
# fpocket's volume is a time-seeded Monte Carlo estimate; zpocket's default
# is the exact union.
VOLUME_RTOL = 0.10

INT_FIELDS = ["polarity_score", "charge_score"]
SASA_FIELDS = [
    "surf_vdw14",
    "surf_pol_vdw14",
    "surf_apol_vdw14",
    "surf_vdw22",
    "surf_pol_vdw22",
    "surf_apol_vdw22",
]
FLOAT_FIELDS = [
    "mean_alpha_radius",
    "mean_local_hyd_density",
    "mean_asph_solv_access",
    "prop_apolar_alpha",
    "alpha_density",
    "max_alpha_distance",
    "hydrophobicity_score",
    "volume_score",
    "prop_polar_atoms",
    "flexibility",
    "nas_norm",
    "polarity_score_norm",
    "mean_loc_hyd_dens_norm",
    "prop_asapol_norm",
    "as_density_norm",
    "as_max_dst_norm",
]

MINI_BENCH_STRUCTURES = ["tiny", "small", "medium", "large", "huge"]
MDPOCKET_STRUCTURES = [
    "2yex",
    "3ot3",
    "3pa3",
    "3pa4",
    "3tki",
    "4hyi",
    "4rvk",
    "5opb",
    "5opu",
    "5oq5",
]


def run_fpocket(pdb_path: Path, work: Path) -> Path:
    """Run fpocket on a copy of the input and return its `<name>_out` dir."""
    local = work / pdb_path.name
    shutil.copy(pdb_path, local)
    subprocess.run([FPOCKET_BIN, "-f", str(local)], capture_output=True, check=True)
    return work / f"{pdb_path.stem}_out"


def run_zpocket(pdb_path: Path, work: Path) -> Path:
    out = work / f"{pdb_path.stem}.json"
    result = subprocess.run(
        [str(ZPOCKET_BIN), "--json", str(pdb_path)], capture_output=True, text=True
    )
    assert result.returncode == 0, f"zpocket failed: {result.stderr}"
    out.write_text(result.stdout)
    return out


def check_structure(pdb_path: Path):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        fp = vs_fpocket.load_fpocket(run_fpocket(pdb_path, work))
        zp = vs_fpocket.load_zpocket(run_zpocket(pdb_path, work))

    name = pdb_path.stem
    assert len(fp) == len(zp), (
        f"{name}: pocket count fpocket={len(fp)} zpocket={len(zp)}"
    )
    pairs = vs_fpocket.match(fp, zp)
    # f32 vs f64 can change one cluster on very large structures.
    assert len(pairs) >= len(fp) - 1, (
        f"{name}: only {len(pairs)}/{len(fp)} pockets match by spheres"
    )

    fp_by = {p["rank"]: p["desc"] for p in fp}
    zp_by = {p["rank"]: p["desc"] for p in zp}
    flips = 0
    for f, z in pairs.items():
        a, b = fp_by[f], zp_by[z]
        where = f"{name} fpocket rank {f} / zpocket rank {z}"
        for field in INT_FIELDS:
            assert a[field] == b[field], f"{where}: {field} {a[field]} != {b[field]}"
        for field in FLOAT_FIELDS:
            if a[field] != a[field]:  # nan
                continue
            assert abs(a[field] - b[field]) < DESCRIPTOR_ATOL, (
                f"{where}: {field} {a[field]} != {b[field]}"
            )
        sasa_diff = max(abs(a[field] - b[field]) for field in SASA_FIELDS)
        assert sasa_diff < SASA_POINT_ATOL, f"{where}: SASA differs by {sasa_diff}"
        if sasa_diff > DESCRIPTOR_ATOL:
            flips += 1
        if a["convex_hull_volume"] > 0:
            rel = (
                abs(a["convex_hull_volume"] - b["convex_hull_volume"])
                / a["convex_hull_volume"]
            )
            assert rel < CONVEX_HULL_RTOL, (
                f"{where}: convex_hull_volume rel diff {rel:.1%}"
            )
        if a["volume"] > 0:
            rel = abs(a["volume"] - b["volume"]) / a["volume"]
            assert rel < VOLUME_RTOL, f"{where}: volume rel diff {rel:.1%}"
    assert flips <= max(1, SASA_FLIP_FRACTION * len(pairs)), (
        f"{name}: {flips} pockets with a SASA flip"
    )


@pytest.fixture(scope="session", autouse=True)
def binaries():
    if not FPOCKET_BIN or not Path(FPOCKET_BIN).exists():
        pytest.skip(
            "set FPOCKET_BIN to an fpocket built with plans/notes/fpocket-verification.patch"
        )
    assert ZPOCKET_BIN.exists(), "run `zig build -Doptimize=ReleaseFast` first"


@pytest.mark.parametrize("structure", MINI_BENCH_STRUCTURES)
def test_mini_bench(structure: str):
    check_structure(MINI_BENCH / f"{structure}.pdb")


@pytest.mark.parametrize("structure", MDPOCKET_STRUCTURES)
def test_mdpocket_bench(structure: str):
    check_structure(MDPOCKET_BENCH / f"{structure}.pdb")


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v", "--tb=short"]))
