#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Compare zpocket JSON output against fpocket pocket info files.

Parses fpocket's *_info.txt files and zpocket's JSON output, then
compares descriptor values side-by-side for the top pocket of each
test structure.

Known differences between fpocket and zpocket:
- SASA: fpocket _info.txt reports surf_vdw14 (probe 1.4 A), zpocket reports
  surf_vdw22 (probe 2.2 A). These are different probe radii and are expected
  to differ. The drug_score formula uses surf_pol_vdw22.
- Flexibility: fpocket min-max normalizes flex across all pockets (0-1 range);
  zpocket reports raw mean B-factor. When only 1 pocket exists, fpocket sets
  flex=0.
- Pocket ordering: pockets may differ between fpocket and zpocket for larger
  structures due to Delaunay implementation differences (Bowyer-Watson vs qhull).
"""

import json
import re
import subprocess
import sys
from pathlib import Path

STRUCTURES = ["tiny", "small", "medium", "large", "huge"]
BENCH_DIR = Path(__file__).parent.joinpath("mini_bench")
ZPOCKET = Path(__file__).parent.parent.joinpath("zig-out", "bin", "zpocket")


def parse_fpocket_info(info_path: Path) -> list[dict]:
    """Parse fpocket *_info.txt into a list of pocket descriptor dicts."""
    pockets: list[dict] = []
    current: dict = {}

    label_map = {
        "Druggability Score": "drug_score",
        "Number of Alpha Spheres": "n_alpha_spheres",
        "Total SASA": "total_sasa",
        "Polar SASA": "polar_sasa",
        "Apolar SASA": "apolar_sasa",
        "Volume": "volume",
        "Mean local hydrophobic density": "mean_local_hyd_density",
        "Mean alpha sphere radius": "mean_alpha_radius",
        "Mean alp. sph. solvent access": "mean_alp_sph_solvent_access",
        "Apolar alpha sphere proportion": "prop_apolar_alpha",
        "Hydrophobicity score": "hydrophobicity_score",
        "Volume score": "volume_score",
        "Polarity score": "polarity_score",
        "Charge score": "charge_score",
        "Proportion of polar atoms": "prop_polar_atoms",
        "Alpha sphere density": "alpha_density",
        "Cent. of mass - Alpha Sphere max dist": "max_alpha_distance",
        "Flexibility": "flexibility",
        "Score": "score",
    }

    text = info_path.read_text()
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        m = re.match(r"Pocket (\d+)\s*:", line)
        if m:
            if current:
                pockets.append(current)
            current = {"pocket_rank": int(m.group(1))}
            continue
        for label, key in label_map.items():
            if label in line:
                val_str = line.split(":")[-1].strip()
                try:
                    if key in ("n_alpha_spheres", "polarity_score", "charge_score"):
                        current[key] = int(float(val_str))
                    else:
                        current[key] = float(val_str)
                except ValueError:
                    pass
                break

    if current:
        pockets.append(current)
    return pockets


def run_zpocket(pdb_path: Path) -> dict:
    """Run zpocket and parse JSON output."""
    result = subprocess.run(
        [str(ZPOCKET), str(pdb_path)], capture_output=True, text=True
    )
    if result.returncode != 0:
        print(f"  zpocket error: {result.stderr[:200]}", file=sys.stderr)
        return {"pockets": []}
    return json.loads(result.stdout)


def fmt(val) -> str:
    """Format a value for display."""
    if val is None:
        return "N/A"
    if isinstance(val, float):
        return f"{val:.4f}"
    return str(val)


def compare_value(fp_val, zp_val, tolerance: float = 0.15) -> str:
    """Compare two numeric values with a relative tolerance."""
    if fp_val is None or zp_val is None:
        return "SKIP"
    if fp_val == 0 and zp_val == 0:
        return "OK"
    if fp_val == 0:
        return f"DIFF"
    rel_err = abs(zp_val - fp_val) / max(abs(fp_val), 1e-10)
    if rel_err <= tolerance:
        return "OK"
    return f"DIFF ({rel_err:.0%})"


def main() -> int:
    if not ZPOCKET.exists():
        print(f"ERROR: zpocket binary not found at {ZPOCKET}", file=sys.stderr)
        print("Run: zig build -Doptimize=ReleaseFast", file=sys.stderr)
        return 1

    print("=" * 72)
    print("  zpocket descriptor cross-validation against fpocket")
    print("=" * 72)
    print()
    print("  NOTE: fpocket _info.txt reports surf_vdw14 (probe 1.4 A),")
    print("  while zpocket computes surf_vdw22 (probe 2.2 A).")
    print("  SASA values are expected to differ due to different probes.")
    print("  Flexibility differs because fpocket normalizes to [0,1].")

    for name in STRUCTURES:
        pdb_path = BENCH_DIR.joinpath(f"{name}.pdb")
        info_path = BENCH_DIR.joinpath(f"{name}_out", f"{name}_info.txt")

        if not pdb_path.exists():
            print(f"\nSKIP {name}: {pdb_path} not found")
            continue

        zp_data = run_zpocket(pdb_path)
        zp_pockets = zp_data.get("pockets", [])

        if info_path.exists():
            fp_pockets = parse_fpocket_info(info_path)
        else:
            fp_pockets = []

        print(f"\n{'=' * 72}")
        print(
            f"  {name.upper()}: zpocket={len(zp_pockets)}, fpocket={len(fp_pockets)} pockets"
        )
        print(f"{'=' * 72}")

        # Compare pocket 1 only (pocket ordering may differ for larger structures)
        if len(zp_pockets) == 0:
            print("  zpocket: 0 pockets (unexpected)")
            continue

        zp = zp_pockets[0]
        zd = zp.get("descriptors", {})
        fp = fp_pockets[0] if fp_pockets else {}

        # Comparable descriptors (same definition in both)
        print(f"\n  Comparable descriptors (pocket 1):")
        print(f"  {'Descriptor':<30} {'fpocket':>12} {'zpocket':>12} {'status':>12}")
        print(f"  {'-' * 30} {'-' * 12} {'-' * 12} {'-' * 12}")

        comparable = [
            ("n_alpha_spheres", fp.get("n_alpha_spheres"), zp.get("n_alpha_spheres")),
            (
                "mean_alpha_radius",
                fp.get("mean_alpha_radius"),
                zd.get("mean_alpha_radius"),
            ),
            ("alpha_density", fp.get("alpha_density"), zd.get("alpha_density")),
            (
                "max_alpha_distance",
                fp.get("max_alpha_distance"),
                zd.get("max_alpha_distance"),
            ),
            (
                "prop_apolar_alpha",
                fp.get("prop_apolar_alpha"),
                zd.get("prop_apolar_alpha"),
            ),
            (
                "hydrophobicity_score",
                fp.get("hydrophobicity_score"),
                zd.get("hydrophobicity_score"),
            ),
            ("polarity_score", fp.get("polarity_score"), zd.get("polarity_score")),
            ("charge_score", fp.get("charge_score"), zd.get("charge_score")),
            (
                "prop_polar_atoms",
                fp.get("prop_polar_atoms"),
                zd.get("prop_polar_atoms"),
            ),
            (
                "mean_local_hyd_density",
                fp.get("mean_local_hyd_density"),
                zd.get("mean_local_hyd_density"),
            ),
        ]

        for label, fp_val, zp_val in comparable:
            status = compare_value(fp_val, zp_val)
            print(f"  {label:<30} {fmt(fp_val):>12} {fmt(zp_val):>12} {status:>12}")

        # SASA and drug_score (different definitions, show raw values)
        print(f"\n  SASA values (different probes: fpocket=1.4A, zpocket=2.2A):")
        print(f"  {'Descriptor':<30} {'fpocket':>12} {'zpocket':>12}")
        print(f"  {'-' * 30} {'-' * 12} {'-' * 12}")
        sasa_rows = [
            ("total_sasa / surf_vdw22", fp.get("total_sasa"), zd.get("surf_vdw22")),
            (
                "polar_sasa / surf_pol_vdw22",
                fp.get("polar_sasa"),
                zd.get("surf_pol_vdw22"),
            ),
            (
                "apolar_sasa / surf_apol_vdw22",
                fp.get("apolar_sasa"),
                zd.get("surf_apol_vdw22"),
            ),
        ]
        for label, fp_val, zp_val in sasa_rows:
            print(f"  {label:<30} {fmt(fp_val):>12} {fmt(zp_val):>12}")

        print(f"\n  Scoring (affected by SASA and normalization):")
        print(f"  {'Descriptor':<30} {'fpocket':>12} {'zpocket':>12}")
        print(f"  {'-' * 30} {'-' * 12} {'-' * 12}")
        print(
            f"  {'drug_score':<30} {fmt(fp.get('drug_score')):>12} {fmt(zp.get('drug_score')):>12}"
        )
        print(
            f"  {'flexibility (norm vs raw)':<30} {fmt(fp.get('flexibility')):>12} {fmt(zd.get('flexibility')):>12}"
        )
        print(
            f"  {'volume_score':<30} {fmt(fp.get('volume_score')):>12} {fmt(zd.get('volume_score')):>12}"
        )

    # Summary: non-zero check
    print(f"\n{'=' * 72}")
    print("  NON-ZERO DESCRIPTOR CHECK")
    print(f"{'=' * 72}")
    all_nonzero = True
    for name in STRUCTURES:
        pdb_path = BENCH_DIR.joinpath(f"{name}.pdb")
        if not pdb_path.exists():
            continue
        zp_data = run_zpocket(pdb_path)
        zp_pockets = zp_data.get("pockets", [])
        if not zp_pockets:
            print(f"  {name}: FAIL (0 pockets)")
            all_nonzero = False
            continue
        top = zp_pockets[0]
        d = top.get("descriptors", {})
        ds = top.get("drug_score", 0)
        sp = d.get("surf_pol_vdw22", 0)
        sa = d.get("surf_apol_vdw22", 0)
        st = d.get("surf_vdw22", 0)
        vs = d.get("volume_score", 0)
        # Check for strictly positive values (> 0, not just > threshold)
        checks = {
            "drug_score": ds > 0,
            "surf_pol_vdw22": sp > 0,
            "surf_apol_vdw22": sa > 0,
            "surf_vdw22": st > 0,
            "volume_score": vs > 0,
        }
        failed = [k for k, v in checks.items() if not v]
        if failed:
            print(f"  {name}: FAIL -- zero values: {', '.join(failed)}")
            print(
                f"         drug_score={ds:.2e}, surf_pol={sp:.1f}, "
                f"surf_apol={sa:.1f}, surf_vdw22={st:.1f}, vol_score={vs:.2f}"
            )
            all_nonzero = False
        else:
            print(
                f"  {name}: OK -- drug_score={ds:.2e}, surf_pol={sp:.1f}, "
                f"surf_apol={sa:.1f}, surf_vdw22={st:.1f}, vol_score={vs:.2f}"
            )

    print(f"\n{'=' * 72}")
    if all_nonzero:
        print("  RESULT: All structures produce non-zero drug_score and SASA values")
        print()
        print("  KNOWN ISSUE: drug_score values are very small because surf_pol_vdw22")
        print("  values are ~10x larger than fpocket's. The SASA calculation sums")
        print("  per-atom SASA for all atoms contacting the pocket, whereas fpocket")
        print("  may use a different subset. This causes the -0.047 * surf_pol_vdw22")
        print("  term in the drug_score logistic to dominate, pushing scores near 0.")
    else:
        print("  RESULT: Some structures have zero values (see above)")
    print(f"{'=' * 72}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
