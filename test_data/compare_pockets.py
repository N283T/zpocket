#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Compare fpocket and zpocket JSON pocket outputs.

Usage:
    compare_pockets.py <fpocket_json> <zpocket_json> [--tol=1e-3]

Matches pockets by rank and prints per-field absolute/relative differences.
Flags fields exceeding the tolerance.
"""

import json
import sys


def compare_values(key: str, fp_val, zp_val, tol: float) -> tuple[str, bool]:
    """Compare two values and return (description, passed)."""
    if isinstance(fp_val, (int, float)) and isinstance(zp_val, (int, float)):
        diff = abs(fp_val - zp_val)
        denom = max(abs(fp_val), abs(zp_val), 1e-30)
        rel = diff / denom
        ok = diff <= tol or rel <= tol
        mark = "  " if ok else "!!"
        return f"{mark} {key:30s}  fp={fp_val:<22.15g}  zp={zp_val:<22.15g}  diff={diff:.6g}  rel={rel:.6g}", ok
    elif isinstance(fp_val, list) and isinstance(zp_val, list):
        if len(fp_val) != len(zp_val):
            return f"!! {key:30s}  length mismatch: fp={len(fp_val)} zp={len(zp_val)}", False
        all_ok = True
        lines = []
        for i, (f, z) in enumerate(zip(fp_val, zp_val)):
            line, ok = compare_values(f"{key}[{i}]", f, z, tol)
            lines.append(line)
            if not ok:
                all_ok = False
        return "\n".join(lines), all_ok
    else:
        eq = fp_val == zp_val
        mark = "  " if eq else "!!"
        return f"{mark} {key:30s}  fp={fp_val}  zp={zp_val}", eq


def compare_pockets(fp_path: str, zp_path: str, tol: float = 1e-3) -> int:
    with open(fp_path) as f:
        fp_data = json.load(f)
    with open(zp_path) as f:
        zp_data = json.load(f)

    fp_pockets = fp_data["pockets"]
    zp_pockets = zp_data["pockets"]

    print(f"fpocket: {len(fp_pockets)} pockets  |  zpocket: {len(zp_pockets)} pockets")
    print(f"tolerance: {tol}")
    print()

    n_pockets = min(len(fp_pockets), len(zp_pockets))
    if len(fp_pockets) != len(zp_pockets):
        print(f"!! Pocket count mismatch: {len(fp_pockets)} vs {len(zp_pockets)}")

    total_fails = 0

    for i in range(n_pockets):
        fp = fp_pockets[i]
        zp = zp_pockets[i]
        rank = fp.get("rank", i + 1)
        print(f"--- Pocket {rank} ---")
        fails = 0

        # Compare top-level fields
        for key in ["score", "drug_score", "center", "n_alpha_spheres", "n_alpha_apol", "n_alpha_pol"]:
            if key in fp and key in zp:
                desc, ok = compare_values(key, fp[key], zp[key], tol)
                print(desc)
                if not ok:
                    fails += 1

        # Compare descriptors
        fp_desc = fp.get("descriptors", {})
        zp_desc = zp.get("descriptors", {})
        if fp_desc and zp_desc:
            all_keys = sorted(set(list(fp_desc.keys()) + list(zp_desc.keys())))
            for key in all_keys:
                if key in fp_desc and key in zp_desc:
                    desc, ok = compare_values(key, fp_desc[key], zp_desc[key], tol)
                    print(desc)
                    if not ok:
                        fails += 1
                elif key in fp_desc:
                    print(f"!! {key:30s}  only in fpocket: {fp_desc[key]}")
                    fails += 1
                else:
                    print(f"!! {key:30s}  only in zpocket: {zp_desc[key]}")
                    fails += 1

        if fails > 0:
            print(f"  ** {fails} field(s) exceed tolerance **")
        total_fails += fails
        print()

    if total_fails == 0:
        print("ALL FIELDS MATCH within tolerance.")
    else:
        print(f"TOTAL: {total_fails} field(s) exceed tolerance across {n_pockets} pockets.")

    return 0 if total_fails == 0 else 1


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)

    tol = 1e-3
    for arg in sys.argv[3:]:
        if arg.startswith("--tol="):
            tol = float(arg.split("=", 1)[1])

    sys.exit(compare_pockets(sys.argv[1], sys.argv[2], tol))
