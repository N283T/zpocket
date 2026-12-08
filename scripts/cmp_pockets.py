#!/usr/bin/env python3
"""Compare two zpocket --json outputs.

Usage: cmp_pockets.py BASE.json NEW.json [--tol 1e-9] [-v]
       cmp_pockets.py BASE_DIR NEW_DIR [names...]   (compares <name>.json pairs)

Reports, per structure:
  * pocket count, total alpha spheres inside pockets
  * whether the files are byte-identical
  * rank-aligned comparison: score, drug_score, every descriptor
    (abs/rel diff above --tol), sphere set equality
  * content matching: pockets are also matched by their alpha-sphere set
    (center rounded to 1e-4, radius, sorted neighbor atoms) so that a pure
    re-ranking is distinguished from a geometric change.
Neighbor lists are compared as sets (their order is not meaningful).
Exit status 0 if everything is equal within tolerance, 1 otherwise.
"""

import json
import math
import os
import sys


def sphere_key(s):
    c = tuple(round(x, 4) for x in s["center"])
    return (c, round(s["radius"], 4), tuple(sorted(s["neighbors"])), s["is_apolar"])


def pocket_key(p):
    # A sphere is identified by its tetrahedron (sorted neighbor atoms).
    return frozenset(tuple(sorted(s["neighbors"])) for s in p["alpha_spheres"])


def sphere_geom_diff(pa, pb):
    """Max |center| and |radius| difference over spheres matched by tetrahedron."""
    gb = {tuple(sorted(s["neighbors"])): s for s in pb["alpha_spheres"]}
    dc = dr = 0.0
    apol = 0
    for s in pa["alpha_spheres"]:
        t = gb.get(tuple(sorted(s["neighbors"])))
        if t is None:
            continue
        dc = max(dc, max(abs(x - y) for x, y in zip(s["center"], t["center"])))
        dr = max(dr, abs(s["radius"] - t["radius"]))
        apol += s["is_apolar"] != t["is_apolar"]
    return dc, dr, apol


def num_diff(a, b, tol):
    if isinstance(a, list):
        if len(a) != len(b):
            return True
        return any(num_diff(x, y, tol) for x, y in zip(a, b))
    if a == b:
        return False
    if isinstance(a, float) or isinstance(b, float):
        if math.isnan(a) and math.isnan(b):
            return False
        return abs(a - b) > tol * max(1.0, abs(a), abs(b))
    return True


def compare(base_path, new_path, tol, verbose):
    raw_a = open(base_path, "rb").read()
    raw_b = open(new_path, "rb").read()
    a = json.loads(raw_a)["pockets"]
    b = json.loads(raw_b)["pockets"]
    ok = True
    name = os.path.basename(base_path)
    nsph_a = sum(len(p["alpha_spheres"]) for p in a)
    nsph_b = sum(len(p["alpha_spheres"]) for p in b)
    print(
        f"== {name}: pockets {len(a)} -> {len(b)}, spheres in pockets {nsph_a} -> {nsph_b}, "
        f"bytes identical: {raw_a == raw_b}"
    )
    if raw_a == raw_b:
        return True
    if len(a) != len(b) or nsph_a != nsph_b:
        ok = False

    # Rank-aligned comparison.
    n_desc_diff = 0
    n_sphere_diff = 0
    n_order_only = 0
    max_dc = max_dr = 0.0
    n_apol = 0
    for i, (pa, pb) in enumerate(zip(a, b)):
        diffs = []
        for k in (
            "score",
            "drug_score",
            "center",
            "n_alpha_spheres",
            "n_alpha_apol",
            "n_alpha_pol",
        ):
            if num_diff(pa[k], pb[k], tol):
                diffs.append((k, pa[k], pb[k]))
        for k, va in pa["descriptors"].items():
            vb = pb["descriptors"].get(k)
            if vb is None or num_diff(va, vb, tol):
                diffs.append((k, va, vb))
        same_set = pocket_key(pa) == pocket_key(pb)
        same_list = [sphere_key(s) for s in pa["alpha_spheres"]] == [
            sphere_key(s) for s in pb["alpha_spheres"]
        ]
        neigh_order = any(
            sa["neighbors"] != sb["neighbors"]
            for sa, sb in zip(pa["alpha_spheres"], pb["alpha_spheres"])
        )
        if same_set:
            dc, dr, apol = sphere_geom_diff(pa, pb)
            max_dc = max(max_dc, dc)
            max_dr = max(max_dr, dr)
            n_apol += apol
        if diffs:
            n_desc_diff += 1
            ok = False
        if not same_set:
            n_sphere_diff += 1
            ok = False
        elif not same_list or neigh_order:
            n_order_only += 1
        if verbose or diffs or not same_set:
            if diffs or not same_set:
                print(
                    f"  rank {i + 1}: sphere set {'same' if same_set else 'DIFFERENT'}"
                    f" ({len(pa['alpha_spheres'])} vs {len(pb['alpha_spheres'])})"
                )
                for k, va, vb in diffs[: (None if verbose else 8)]:
                    print(f"     {k}: {va} -> {vb}")
                if not verbose and len(diffs) > 8:
                    print(f"     ... {len(diffs) - 8} more")
    print(
        f"  rank-aligned: {n_desc_diff} pockets with descriptor/score diffs, "
        f"{n_sphere_diff} with different sphere sets, "
        f"{n_order_only} with same set but different sphere/neighbor order"
    )
    print(
        f"  spheres matched by tetrahedron: max |d center| {max_dc:.3g}, "
        f"max |d radius| {max_dr:.3g}, polarity flips {n_apol}"
    )
    # Largest relative change per descriptor over rank-aligned pockets.
    worst = {}
    for pa, pb in zip(a, b):
        items = [(k, pa[k], pb[k]) for k in ("score", "drug_score")]
        items += [(k, v, pb["descriptors"].get(k)) for k, v in pa["descriptors"].items()]
        for k, va, vb in items:
            if isinstance(va, (int, float)) and isinstance(vb, (int, float)):
                r = abs(va - vb) / max(1e-300, abs(va), abs(vb)) if va != vb else 0.0
                worst[k] = max(worst.get(k, 0.0), r)
    changed = {k: v for k, v in worst.items() if v > 0}
    if changed:
        print("  max relative change: " + ", ".join(f"{k} {v:.2g}" for k, v in sorted(changed.items(), key=lambda x: -x[1])))

    # Content matching (detects re-ranking and changed pockets).
    keys_a = {pocket_key(p): i for i, p in enumerate(a)}
    keys_b = {pocket_key(p): i for i, p in enumerate(b)}
    only_a = [i + 1 for k, i in keys_a.items() if k not in keys_b]
    only_b = [i + 1 for k, i in keys_b.items() if k not in keys_a]
    moved = [
        (i + 1, keys_b[k] + 1)
        for k, i in keys_a.items()
        if k in keys_b and keys_b[k] != i
    ]
    print(
        f"  by content: {len(keys_a) - len(only_a)} pockets matched, "
        f"{len(only_a)} only in base (ranks {only_a[:20]}), {len(only_b)} only in new (ranks {only_b[:20]}), "
        f"{len(moved)} re-ranked {moved[:20]}"
    )
    if only_a or only_b or moved:
        ok = False
    if only_a and only_b:
        # Sphere-level diff between unmatched pockets, pooled.
        sa = set().union(*(pocket_key(a[i - 1]) for i in only_a))
        sb = set().union(*(pocket_key(b[i - 1]) for i in only_b))
        print(
            f"  unmatched pockets: {len(sa - sb)} spheres only in base, {len(sb - sa)} only in new, {len(sa & sb)} shared"
        )
    return ok


def main():
    args = [x for x in sys.argv[1:] if not x.startswith("-")]
    verbose = "-v" in sys.argv
    tol = 1e-9
    if "--tol" in sys.argv:
        tol = float(sys.argv[sys.argv.index("--tol") + 1])
        args.remove(sys.argv[sys.argv.index("--tol") + 1])
    if len(args) < 2:
        print(__doc__)
        sys.exit(2)
    if os.path.isdir(args[0]):
        names = args[2:] or ["tiny", "small", "medium", "large", "huge"]
        pairs = [
            (os.path.join(args[0], n + ".json"), os.path.join(args[1], n + ".json"))
            for n in names
        ]
    else:
        pairs = [(args[0], args[1])]
    ok = all([compare(x, y, tol, verbose) for x, y in pairs])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
