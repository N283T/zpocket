#!/usr/bin/env python3
"""Compare zpocket output with a patched fpocket run on the same structure.

Usage:
    vs_fpocket.py FPOCKET_OUT_DIR ZPOCKET_JSON [--top N] [--tol T]

FPOCKET_OUT_DIR is fpocket's `<name>_out` directory produced by an fpocket
built with plans/notes/fpocket-verification.patch, which adds
`<name>_pockets.json` with full-precision descriptors. ZPOCKET_JSON is
`zpocket --json <input>`.

Pockets are matched by content, not rank: each fpocket alpha sphere (from
pockets/pocket<N>_vert.pqr, 3 decimals) is paired with the zpocket sphere at
the same centre, and two pockets match when all their spheres pair up. The
report gives pocket counts, matched pockets, rank agreement and, for every
descriptor, the largest difference on matched pockets with the pockets it
occurs on.

Only the standard library is used.
"""

import argparse
import json
import math
import sys
from pathlib import Path

# Descriptors present in both outputs (fpocket name -> zpocket name).
FIELDS = {
    "volume": "volume",
    "convex_hull_volume": "convex_hull_volume",
    "surf_vdw14": "surf_vdw14",
    "surf_pol_vdw14": "surf_pol_vdw14",
    "surf_apol_vdw14": "surf_apol_vdw14",
    "surf_vdw22": "surf_vdw22",
    "surf_pol_vdw22": "surf_pol_vdw22",
    "surf_apol_vdw22": "surf_apol_vdw22",
    "mean_alpha_radius": "mean_alpha_radius",
    "mean_local_hyd_density": "mean_local_hyd_density",
    "mean_asph_solv_access": "mean_asph_solv_access",
    "prop_apolar_alpha": "prop_apolar_alpha",
    "alpha_density": "alpha_density",
    "max_alpha_distance": "max_alpha_distance",
    "hydrophobicity_score": "hydrophobicity_score",
    "volume_score": "volume_score",
    "polarity_score": "polarity_score",
    "charge_score": "charge_score",
    "prop_polar_atoms": "prop_polar_atoms",
    "flexibility": "flexibility",
    "nas_norm": "nas_norm",
    "polarity_score_norm": "polarity_score_norm",
    "mean_loc_hyd_dens_norm": "mean_loc_hyd_dens_norm",
    "prop_asapol_norm": "prop_asapol_norm",
    "as_density_norm": "as_density_norm",
    "as_max_dst_norm": "as_max_dst_norm",
}

CENTRE_TOL = 0.0015  # fpocket writes centres with 3 decimals


def load_fpocket(out_dir: Path):
    name = out_dir.name.removesuffix("_out")
    data = json.loads((out_dir / f"{name}_pockets.json").read_text())
    pockets = []
    for p in data["pockets"]:
        rank = p["rank"]
        centres = []
        for line in (
            (out_dir / "pockets" / f"pocket{rank}_vert.pqr").read_text().splitlines()
        ):
            if line.startswith("ATOM"):
                centres.append(
                    (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                )
        d = dict(p["descriptors"])
        d["score"] = p["score"]
        d["drug_score"] = p["drug_score"]
        pockets.append({"rank": rank, "centres": centres, "desc": d})
    return pockets


def load_zpocket(path: Path):
    data = json.loads(path.read_text())
    pockets = []
    for p in data["pockets"]:
        d = dict(p["descriptors"])
        d["score"] = p["score"]
        d["drug_score"] = p["drug_score"]
        centres = [tuple(s["center"]) for s in p["alpha_spheres"]]
        pockets.append({"rank": p["rank"], "centres": centres, "desc": d})
    return pockets


def match(fp, zp):
    """Map fpocket rank -> zpocket rank for pockets with identical spheres."""
    cell = 0.1
    buckets = {}
    for zpk in zp:
        for c in zpk["centres"]:
            k = tuple(math.floor(x / cell) for x in c)
            buckets.setdefault(k, []).append((c, zpk["rank"]))
    sizes = {zpk["rank"]: len(zpk["centres"]) for zpk in zp}

    def find(c):
        k = tuple(math.floor(x / cell) for x in c)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for zc, r in buckets.get((k[0] + dx, k[1] + dy, k[2] + dz), ()):
                        if all(abs(a - b) <= CENTRE_TOL for a, b in zip(c, zc)):
                            return r
        return None

    pairs = {}
    for fpk in fp:
        ranks = {find(c) for c in fpk["centres"]}
        if len(ranks) == 1:
            r = ranks.pop()
            if r is not None and sizes[r] == len(fpk["centres"]):
                pairs[fpk["rank"]] = r
    return pairs


def spearman(xs, ys):
    n = len(xs)
    if n < 2:
        return 1.0
    rx = {v: i for i, v in enumerate(sorted(xs))}
    ry = {v: i for i, v in enumerate(sorted(ys))}
    d2 = sum((rx[a] - ry[b]) ** 2 for a, b in zip(xs, ys))
    return 1.0 - 6.0 * d2 / (n * (n * n - 1))


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("fpocket_out_dir", type=Path)
    ap.add_argument("zpocket_json", type=Path)
    ap.add_argument(
        "--top", type=int, default=3, help="pockets listed per descriptor (default 3)"
    )
    ap.add_argument(
        "--tol",
        type=float,
        default=1e-4,
        help="relative difference counted as a mismatch",
    )
    args = ap.parse_args()

    fp = load_fpocket(args.fpocket_out_dir)
    zp = load_zpocket(args.zpocket_json)
    pairs = match(fp, zp)
    fp_by = {p["rank"]: p for p in fp}
    zp_by = {p["rank"]: p for p in zp}

    same_rank = sum(1 for f, z in pairs.items() if f == z)
    print(f"pockets: fpocket {len(fp)}, zpocket {len(zp)}")
    print(f"matched by spheres: {len(pairs)} (same rank: {same_rank})")
    unmatched_fp = sorted(set(fp_by) - set(pairs))
    unmatched_zp = sorted(set(zp_by) - set(pairs.values()))
    if unmatched_fp or unmatched_zp:
        print(
            f"  fpocket only (ranks): {unmatched_fp[:20]}{' ...' if len(unmatched_fp) > 20 else ''}"
        )
        print(
            f"  zpocket only (ranks): {unmatched_zp[:20]}{' ...' if len(unmatched_zp) > 20 else ''}"
        )
    if pairs:
        fr = sorted(pairs)
        print(
            f"rank Spearman on matched pockets: {spearman(fr, [pairs[r] for r in fr]):.4f}"
        )
        top1 = pairs.get(1)
        print(f"fpocket top-1 is zpocket rank {top1}")

    print(f"\ndescriptor differences on matched pockets (relative tol {args.tol:g}):")
    print(
        f"  {'field':24} {'n>tol':>6} {'max abs':>12} {'max rel':>10}  worst (fp rank/zp rank: fp -> zp)"
    )
    for fk, zk in list(FIELDS.items()) + [
        ("score", "score"),
        ("drug_score", "drug_score"),
    ]:
        rows = []
        for f, z in pairs.items():
            a = fp_by[f]["desc"].get(fk)
            b = zp_by[z]["desc"].get(zk)
            if a is None or b is None:
                continue
            diff = abs(a - b)
            rel = diff / max(abs(a), abs(b), 1e-12)
            rows.append((rel, diff, f, z, a, b))
        if not rows:
            continue
        rows.sort(reverse=True)
        n_bad = sum(1 for r in rows if r[0] > args.tol)
        worst = "; ".join(
            f"{f}/{z}: {a:.6g} -> {b:.6g}"
            for _, _, f, z, a, b in rows[: args.top]
            if _ > args.tol
        )
        print(
            f"  {fk:24} {n_bad:6d} {max(r[1] for r in rows):12.6g} {rows[0][0]:10.3g}  {worst}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
