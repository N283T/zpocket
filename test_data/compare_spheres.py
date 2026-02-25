#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Compare alpha sphere dumps from zpocket and fpocket.

Usage:
    uv run test_data/compare_spheres.py /tmp/zp_spheres.txt /tmp/fp_spheres.txt

Parses SPHERE lines from both files, matches by (center, radius) with
configurable tolerance, and reports differences.
"""

import re
import sys
from dataclasses import dataclass

SPHERE_RE = re.compile(
    r"SPHERE\s+(\d+)\s+"
    r"center=([-\d.]+),([-\d.]+),([-\d.]+)\s+"
    r"radius=([-\d.]+)\s+"
    r"neighbors=([-\d]+),([-\d]+),([-\d]+),([-\d]+)\s+"
    r"apolar=(\d+)"
)


@dataclass(frozen=True)
class Sphere:
    idx: int
    cx: float
    cy: float
    cz: float
    radius: float
    neighbors: tuple[int, int, int, int]
    apolar: int


def parse_spheres(path: str) -> list[Sphere]:
    spheres = []
    with open(path) as f:
        for line in f:
            m = SPHERE_RE.match(line.strip())
            if m:
                spheres.append(
                    Sphere(
                        idx=int(m.group(1)),
                        cx=float(m.group(2)),
                        cy=float(m.group(3)),
                        cz=float(m.group(4)),
                        radius=float(m.group(5)),
                        neighbors=(
                            int(m.group(6)),
                            int(m.group(7)),
                            int(m.group(8)),
                            int(m.group(9)),
                        ),
                        apolar=int(m.group(10)),
                    )
                )
    return spheres


def match_spheres(
    zp: list[Sphere],
    fp: list[Sphere],
    center_tol: float = 1e-4,
    radius_tol: float = 1e-4,
) -> tuple[list[tuple[Sphere, Sphere]], list[Sphere], list[Sphere]]:
    """Match spheres by center + radius within tolerance.

    Returns (matched_pairs, zp_only, fp_only).
    """
    fp_used: set[int] = set()
    matched: list[tuple[Sphere, Sphere]] = []
    zp_only: list[Sphere] = []

    for zs in zp:
        best_j = -1
        best_dist = float("inf")
        for j, fs in enumerate(fp):
            if j in fp_used:
                continue
            dx = abs(zs.cx - fs.cx)
            dy = abs(zs.cy - fs.cy)
            dz = abs(zs.cz - fs.cz)
            dr = abs(zs.radius - fs.radius)
            if dx < center_tol and dy < center_tol and dz < center_tol and dr < radius_tol:
                dist = dx + dy + dz + dr
                if dist < best_dist:
                    best_dist = dist
                    best_j = j
        if best_j >= 0:
            matched.append((zs, fp[best_j]))
            fp_used.add(best_j)
        else:
            zp_only.append(zs)

    fp_only = [fs for j, fs in enumerate(fp) if j not in fp_used]
    return matched, zp_only, fp_only


def main() -> None:
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <zpocket_spheres> <fpocket_spheres> [center_tol] [radius_tol]")
        sys.exit(1)

    zp_path = sys.argv[1]
    fp_path = sys.argv[2]
    center_tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-4
    radius_tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-4

    zp = parse_spheres(zp_path)
    fp = parse_spheres(fp_path)

    print(f"zpocket spheres: {len(zp)}")
    print(f"fpocket spheres: {len(fp)}")
    print(f"Matching tolerance: center={center_tol}, radius={radius_tol}")
    print()

    matched, zp_only, fp_only = match_spheres(zp, fp, center_tol, radius_tol)

    print(f"Matched:          {len(matched)}")
    print(f"zpocket-only:     {len(zp_only)}")
    print(f"fpocket-only:     {len(fp_only)}")
    print()

    # Check for polarity mismatches in matched pairs
    polarity_mismatches = [(z, f) for z, f in matched if z.apolar != f.apolar]
    if polarity_mismatches:
        print(f"Polarity mismatches in matched spheres: {len(polarity_mismatches)}")
        for z, f in polarity_mismatches:
            print(f"  zp[{z.idx}] apolar={z.apolar}  fp[{f.idx}] apolar={f.apolar}")
            print(f"    center=({z.cx:.6f},{z.cy:.6f},{z.cz:.6f}) r={z.radius:.6f}")
        print()

    # Check for neighbor mismatches in matched pairs
    neighbor_mismatches = [
        (z, f) for z, f in matched if sorted(z.neighbors) != sorted(f.neighbors)
    ]
    if neighbor_mismatches:
        print(f"Neighbor mismatches in matched spheres: {len(neighbor_mismatches)}")
        for z, f in neighbor_mismatches[:10]:
            print(f"  zp[{z.idx}] neighbors={z.neighbors}  fp[{f.idx}] neighbors={f.neighbors}")
            print(f"    center=({z.cx:.6f},{z.cy:.6f},{z.cz:.6f}) r={z.radius:.6f}")
        if len(neighbor_mismatches) > 10:
            print(f"  ... and {len(neighbor_mismatches) - 10} more")
        print()

    if zp_only:
        print("=== Spheres in zpocket ONLY ===")
        for s in zp_only:
            print(
                f"  [{s.idx}] center=({s.cx:.6f},{s.cy:.6f},{s.cz:.6f}) "
                f"r={s.radius:.6f} neighbors={s.neighbors} apolar={s.apolar}"
            )
        print()

    if fp_only:
        print("=== Spheres in fpocket ONLY ===")
        for s in fp_only:
            print(
                f"  [{s.idx}] center=({s.cx:.6f},{s.cy:.6f},{s.cz:.6f}) "
                f"r={s.radius:.6f} neighbors={s.neighbors} apolar={s.apolar}"
            )
        print()

    # Try matching with wider tolerance for near-misses
    if zp_only or fp_only:
        print("=== Near-miss analysis (tolerance 0.01) ===")
        near_matched, still_zp, still_fp = match_spheres(zp_only, fp_only, 0.01, 0.01)
        if near_matched:
            print(f"Near-matches found: {len(near_matched)}")
            for z, f in near_matched:
                dx = z.cx - f.cx
                dy = z.cy - f.cy
                dz = z.cz - f.cz
                dr = z.radius - f.radius
                print(
                    f"  zp[{z.idx}] vs fp[{f.idx}]: "
                    f"delta_center=({dx:.6f},{dy:.6f},{dz:.6f}) delta_r={dr:.6f}"
                )
                print(f"    zp neighbors={z.neighbors}  fp neighbors={f.neighbors}")
        else:
            print("No near-matches found")

        if still_zp:
            print(f"\nStill unmatched (zpocket-only): {len(still_zp)}")
            for s in still_zp:
                print(
                    f"  [{s.idx}] center=({s.cx:.6f},{s.cy:.6f},{s.cz:.6f}) "
                    f"r={s.radius:.6f} neighbors={s.neighbors}"
                )

        if still_fp:
            print(f"\nStill unmatched (fpocket-only): {len(still_fp)}")
            for s in still_fp:
                print(
                    f"  [{s.idx}] center=({s.cx:.6f},{s.cy:.6f},{s.cz:.6f}) "
                    f"r={s.radius:.6f} neighbors={s.neighbors}"
                )

    if not zp_only and not fp_only:
        print("PERFECT MATCH: All spheres matched between zpocket and fpocket.")


if __name__ == "__main__":
    main()
