#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "pytest",
# ]
# ///
"""
zpocket vs fpocket parity tests.

Compares zpocket JSON output against fpocket JSON output for all test structures.
Requires patched fpocket binary (with JSON output) at the path specified by
FPOCKET_BIN env var or the default ghq location.

Usage:
    uv run --script test_data/test_parity.py          # run via pytest
    FPOCKET_BIN=/path/to/fpocket uv run --script test_data/test_parity.py
"""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

ZPOCKET_ROOT = Path(__file__).resolve().parent.parent
TEST_DATA = ZPOCKET_ROOT / "test_data"
MINI_BENCH = TEST_DATA / "mini_bench"
MDPOCKET_BENCH = TEST_DATA / "mdpocket_bench"

FPOCKET_BIN = os.environ.get(
    "FPOCKET_BIN",
    str(
        Path.home() / "ghq" / "github.com" / "Discngine" / "fpocket" / "bin" / "fpocket"
    ),
)

# Tolerances
SCORE_ATOL = 1e-3  # scores match within ±0.001 (f32 rounding)
DESCRIPTOR_ATOL = 1e-3  # descriptors match within ±0.001
VOLUME_RTOL = 0.10  # MC volume: ±10% (different RNG)

# Fields to compare
EXACT_INT_FIELDS = ["polarity_score", "charge_score", "n_abpa"]
CONVEX_HULL_RTOL = 0.01  # convex hull volume: ±1% (different algorithms)

FLOAT_FIELDS = [
    "surf_vdw14",
    "surf_pol_vdw14",
    "surf_apol_vdw14",
    "surf_vdw22",
    "surf_pol_vdw22",
    "surf_apol_vdw22",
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
]
NORM_FIELDS = [
    "nas_norm",
    "polarity_score_norm",
    "mean_loc_hyd_dens_norm",
    "prop_asapol_norm",
    "as_density_norm",
    "as_max_dst_norm",
]
VOLUME_FIELD = "volume"  # compared with relaxed tolerance


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def run_fpocket(pdb_path: Path) -> dict:
    """Run fpocket on a PDB file and return parsed JSON output."""
    subprocess.run(
        [FPOCKET_BIN, "-f", str(pdb_path)],
        capture_output=True,
        check=True,
    )
    out_dir = pdb_path.parent / f"{pdb_path.stem}_out"
    json_path = out_dir / f"{pdb_path.stem}_pockets.json"
    assert json_path.exists(), f"fpocket did not produce {json_path}"
    data = json.loads(json_path.read_text())
    # Clean up fpocket output directory
    shutil.rmtree(out_dir)
    return data


def run_zpocket(pdb_path: Path) -> dict:
    """Run zpocket on a PDB file and return parsed JSON output.

    --no-energy: parity tests compare pocket detection against fpocket,
    which does not compute energy grids. Energy adds runtime without
    affecting the descriptor values under test.
    """
    result = subprocess.run(
        ["zig", "build", "run", "--", "--json", "--no-energy", str(pdb_path)],
        capture_output=True,
        text=True,
        cwd=str(ZPOCKET_ROOT),
    )
    assert result.returncode == 0, f"zpocket failed: {result.stderr}"
    return json.loads(result.stdout)


def assert_pocket_match(
    fp_pocket: dict,
    zp_pocket: dict,
    name: str,
    rank: int,
):
    """Assert that a single pocket's descriptors match between fpocket and zpocket."""
    fp_desc = fp_pocket["descriptors"]
    zp_desc = zp_pocket["descriptors"]

    # Score
    assert abs(fp_pocket["score"] - zp_pocket["score"]) < SCORE_ATOL, (
        f"{name} P{rank}: score mismatch: "
        f"fpocket={fp_pocket['score']}, zpocket={zp_pocket['score']}"
    )

    # Integer fields
    for field in EXACT_INT_FIELDS:
        if field in fp_desc and field in zp_desc:
            assert fp_desc[field] == zp_desc[field], (
                f"{name} P{rank}: {field} mismatch: "
                f"fpocket={fp_desc[field]}, zpocket={zp_desc[field]}"
            )

    # Float descriptor fields
    for field in FLOAT_FIELDS:
        if field not in fp_desc or field not in zp_desc:
            continue
        fp_val = fp_desc[field]
        zp_val = zp_desc[field]
        assert abs(fp_val - zp_val) < DESCRIPTOR_ATOL, (
            f"{name} P{rank}: {field} mismatch: "
            f"fpocket={fp_val}, zpocket={zp_val}, diff={abs(fp_val - zp_val)}"
        )

    # Normalized fields
    for field in NORM_FIELDS:
        if field not in fp_desc or field not in zp_desc:
            continue
        fp_val = fp_desc[field]
        zp_val = zp_desc[field]
        # Skip NaN comparisons (fpocket as_density_norm bug)
        if isinstance(fp_val, float) and fp_val != fp_val:
            continue
        assert abs(fp_val - zp_val) < DESCRIPTOR_ATOL, (
            f"{name} P{rank}: {field} mismatch: "
            f"fpocket={fp_val}, zpocket={zp_val}, diff={abs(fp_val - zp_val)}"
        )

    # Convex hull volume (different algorithms: qconvex vs quickhull3d)
    if "convex_hull_volume" in fp_desc and "convex_hull_volume" in zp_desc:
        fp_chv = fp_desc["convex_hull_volume"]
        zp_chv = zp_desc["convex_hull_volume"]
        if fp_chv > 0:
            rel_diff = abs(fp_chv - zp_chv) / fp_chv
            assert rel_diff < CONVEX_HULL_RTOL, (
                f"{name} P{rank}: convex_hull_volume mismatch: "
                f"fpocket={fp_chv}, zpocket={zp_chv}, "
                f"rel_diff={rel_diff:.1%}"
            )

    # Volume (relaxed tolerance)
    if VOLUME_FIELD in fp_desc and VOLUME_FIELD in zp_desc:
        fp_vol = fp_desc[VOLUME_FIELD]
        zp_vol = zp_desc[VOLUME_FIELD]
        if fp_vol > 0:
            rel_diff = abs(fp_vol - zp_vol) / fp_vol
            assert rel_diff < VOLUME_RTOL, (
                f"{name} P{rank}: volume mismatch: "
                f"fpocket={fp_vol}, zpocket={zp_vol}, "
                f"rel_diff={rel_diff:.1%}"
            )


# ---------------------------------------------------------------------------
# Test cases
# ---------------------------------------------------------------------------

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


@pytest.fixture(scope="session")
def check_fpocket():
    """Verify fpocket binary exists and has JSON output support."""
    assert Path(FPOCKET_BIN).exists(), (
        f"fpocket binary not found at {FPOCKET_BIN}. "
        "Set FPOCKET_BIN env var or rebuild with JSON patch."
    )


@pytest.mark.parametrize("structure", MINI_BENCH_STRUCTURES)
def test_mini_bench_parity(structure: str, check_fpocket):
    """Test zpocket matches fpocket on mini_bench structures."""
    pdb_path = MINI_BENCH / f"{structure}.pdb"
    assert pdb_path.exists(), f"Test file not found: {pdb_path}"

    fp_data = run_fpocket(pdb_path)
    zp_data = run_zpocket(pdb_path)

    fp_pockets = fp_data["pockets"]
    zp_pockets = zp_data["pockets"]

    assert len(fp_pockets) == len(zp_pockets), (
        f"{structure}: pocket count mismatch: "
        f"fpocket={len(fp_pockets)}, zpocket={len(zp_pockets)}"
    )

    for fp_p, zp_p in zip(fp_pockets, zp_pockets):
        assert_pocket_match(fp_p, zp_p, structure, fp_p["rank"])


@pytest.mark.parametrize("structure", MDPOCKET_STRUCTURES)
def test_mdpocket_bench_parity(structure: str, check_fpocket):
    """Test zpocket matches fpocket on mdpocket_bench structures."""
    pdb_path = MDPOCKET_BENCH / f"{structure}.pdb"
    assert pdb_path.exists(), f"Test file not found: {pdb_path}"

    fp_data = run_fpocket(pdb_path)
    zp_data = run_zpocket(pdb_path)

    fp_pockets = fp_data["pockets"]
    zp_pockets = zp_data["pockets"]

    assert len(fp_pockets) == len(zp_pockets), (
        f"{structure}: pocket count mismatch: "
        f"fpocket={len(fp_pockets)}, zpocket={len(zp_pockets)}"
    )

    for fp_p, zp_p in zip(fp_pockets, zp_pockets):
        assert_pocket_match(fp_p, zp_p, structure, fp_p["rank"])


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v", "--tb=short"]))
