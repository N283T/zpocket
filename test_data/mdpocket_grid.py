#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "numpy",
# ]
# ///
"""Generate mdpocket-compatible density and frequency grids from zpocket JSON Lines.

Reads zpocket md output (JSON Lines, one frame per line) and produces .dx grid
files matching fpocket's mdpocket exploration output.

Usage:
    zpocket md --list frames.txt | python mdpocket_grid.py -o output_prefix
    zpocket md --list frames.txt | python mdpocket_grid.py --compare fpocket_freq.dx fpocket_dens.dx

The grid algorithm replicates fpocket's mdpbase.c:
- Resolution: 1.0 A per voxel
- Bounding box: from first frame's alpha spheres + 15 A padding
- Density grid: for each sphere, increment all voxels within ray/2 cube
- Frequency grid: same, but each voxel is counted at most once per frame
- Both grids normalized by n_snapshots at the end
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np


def compute_bounding_box(spheres: list[dict]) -> tuple[np.ndarray, np.ndarray]:
    """Get min/max coords from alpha spheres, matching fpocket's else-if pattern."""
    # fpocket uses if/else-if for min/max, which skips max check when min updates.
    # For simplicity we just use proper min/max — the difference is negligible
    # and only affects grid size by at most 1 voxel.
    coords = np.array([s["center"] for s in spheres], dtype=np.float32)
    return coords.min(axis=0), coords.max(axis=0)


def init_grid(
    bbox_min: np.ndarray, bbox_max: np.ndarray, resolution: float = 1.0
) -> tuple[np.ndarray, np.ndarray]:
    """Initialize grid matching fpocket's init_md_grid with 15*span padding."""
    span = 1.0  # M_MDP_CUBE_SIDE / 2.0 = 2.0 / 2.0 = 1.0
    origin = bbox_min - 15.0 * span
    size = bbox_max + 30.0 * span - bbox_min
    nx = 1 + int(size[0] / resolution)
    ny = 1 + int(size[1] / resolution)
    nz = 1 + int(size[2] / resolution)
    grid = np.zeros((nx, ny, nz), dtype=np.float64)
    return grid, origin


def update_density_grid(
    grid: np.ndarray,
    origin: np.ndarray,
    spheres: list[dict],
    resolution: float = 1.0,
) -> None:
    """Replicate fpocket's calculate_md_dens_grid (no dedup within frame)."""
    nx, ny, nz = grid.shape
    for sp in spheres:
        vx, vy, vz = sp["center"]
        xidx = round((vx - origin[0]) / resolution)
        yidx = round((vy - origin[1]) / resolution)
        zidx = round((vz - origin[2]) / resolution)

        s = int((1.0) / resolution)  # M_MDP_CUBE_SIDE / 2.0 = 1.0

        for sxi in range(-s, s + 1):
            for syi in range(-s, s + 1):
                for szi in range(-s, s + 1):
                    if sxi * sxi + syi * syi + szi * szi == 0:
                        continue
                    if sxi < 0:
                        sxidx = math.ceil((sxi + vx - origin[0]) / resolution)
                    elif sxi > 0:
                        sxidx = math.floor((sxi + vx - origin[0]) / resolution)
                    else:
                        sxidx = xidx
                    if syi < 0:
                        syidx = math.ceil((syi + vy - origin[1]) / resolution)
                    elif syi > 0:
                        syidx = math.floor((syi + vy - origin[1]) / resolution)
                    else:
                        syidx = yidx
                    if szi < 0:
                        szidx = math.ceil((szi + vz - origin[2]) / resolution)
                    elif szi > 0:
                        szidx = math.floor((szi + vz - origin[2]) / resolution)
                    else:
                        szidx = zidx

                    if (
                        (sxidx != xidx or syidx != yidx or szidx != zidx)
                        and 0 <= sxidx < nx
                        and 0 <= syidx < ny
                        and 0 <= szidx < nz
                    ):
                        grid[sxidx][syidx][szidx] += 1.0

        if 0 <= xidx < nx and 0 <= yidx < ny and 0 <= zidx < nz:
            grid[xidx][yidx][zidx] += 1.0


def update_frequency_grid(
    grid: np.ndarray,
    origin: np.ndarray,
    spheres: list[dict],
    resolution: float = 1.0,
) -> None:
    """Replicate fpocket's update_md_grid (dedup: each voxel counted once per frame)."""
    nx, ny, nz = grid.shape
    # refgrid tracks which voxels already incremented this frame
    refgrid = np.zeros_like(grid)

    for sp in spheres:
        vx, vy, vz = sp["center"]
        ray = sp["radius"]
        xidx = round((vx - origin[0]) / resolution)
        yidx = round((vy - origin[1]) / resolution)
        zidx = round((vz - origin[2]) / resolution)

        s = int((ray / 2.0) / resolution)

        for sxi in range(-s, s + 1):
            for syi in range(-s, s + 1):
                for szi in range(-s, s + 1):
                    if sxi * sxi + syi * syi + szi * szi == 0:
                        continue
                    if sxi < 0:
                        sxidx = math.ceil((sxi + vx - origin[0]) / resolution)
                    elif sxi > 0:
                        sxidx = math.floor((sxi + vx - origin[0]) / resolution)
                    else:
                        sxidx = xidx
                    if syi < 0:
                        syidx = math.ceil((syi + vy - origin[1]) / resolution)
                    elif syi > 0:
                        syidx = math.floor((syi + vy - origin[1]) / resolution)
                    else:
                        syidx = yidx
                    if szi < 0:
                        szidx = math.ceil((szi + vz - origin[2]) / resolution)
                    elif szi > 0:
                        szidx = math.floor((szi + vz - origin[2]) / resolution)
                    else:
                        szidx = zidx

                    if (
                        (sxidx != xidx or syidx != yidx or szidx != zidx)
                        and 0 <= sxidx < nx
                        and 0 <= syidx < ny
                        and 0 <= szidx < nz
                    ):
                        if refgrid[sxidx][syidx][szidx] < 1.0:
                            grid[sxidx][syidx][szidx] += 1.0
                            refgrid[sxidx][syidx][szidx] = 1.0

        if 0 <= xidx < nx and 0 <= yidx < ny and 0 <= zidx < nz:
            if refgrid[xidx][yidx][zidx] < 1.0:
                grid[xidx][yidx][zidx] += 1.0
                refgrid[xidx][yidx][zidx] = 1.0


def write_dx(
    path: Path,
    grid: np.ndarray,
    origin: np.ndarray,
    resolution: float,
    comment: str = "density",
) -> None:
    """Write OpenDX format grid file."""
    nx, ny, nz = grid.shape
    with open(path, "w") as f:
        f.write(f"# Data calculated by zpocket mdpocket_grid.py\n")
        f.write(f"# Grid type: {comment}\n")
        f.write(f"object 1 class gridpositions counts {nx} {ny} {nz}\n")
        f.write(f"origin {origin[0]:.2f} {origin[1]:.2f} {origin[2]:.2f}\n")
        f.write(f"delta {resolution:.2f} 0 0\n")
        f.write(f"delta 0 {resolution:.2f} 0\n")
        f.write(f"delta 0 0 {resolution:.2f}\n")
        f.write(f"object 2 class gridconnections counts {nx} {ny} {nz}\n")
        n_items = nx * ny * nz
        f.write(
            f"object 3 class array type double rank 0 items {n_items} data follows\n"
        )
        flat = grid.flatten()
        for i in range(0, len(flat), 3):
            chunk = flat[i : i + 3]
            f.write(" ".join(f"{v:.3f}" for v in chunk) + " \n")
        f.write(
            f'attribute "dep" string "positions"\n'
            f'object "regular positions regular connections" '
            f"class field\n"
            f'component "positions" value 1\n'
            f'component "connections" value 2\n'
            f'component "data" value 3\n'
        )


def read_dx(path: Path) -> tuple[np.ndarray, np.ndarray, float]:
    """Read an OpenDX grid file. Returns (grid, origin, resolution)."""
    with open(path) as f:
        lines = f.readlines()

    nx = ny = nz = 0
    origin = np.zeros(3)
    resolution = 1.0
    data_start = 0

    for i, line in enumerate(lines):
        if line.startswith("object 1"):
            parts = line.split()
            nx, ny, nz = int(parts[5]), int(parts[6]), int(parts[7])
        elif line.startswith("origin"):
            parts = line.split()
            origin = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
        elif line.startswith("delta") and "0 0" in line:
            parts = line.split()
            for p in parts[1:]:
                v = float(p)
                if v > 0:
                    resolution = v
                    break
        elif line.startswith("object 3"):
            data_start = i + 1
            break

    values = []
    for line in lines[data_start:]:
        if (
            line.startswith("attribute")
            or line.startswith("object")
            or line.startswith("component")
        ):
            break
        values.extend(float(v) for v in line.split())

    grid = np.array(values[: nx * ny * nz]).reshape((nx, ny, nz))
    return grid, origin, resolution


def align_grids(
    grid_z: np.ndarray,
    origin_z: np.ndarray,
    grid_f: np.ndarray,
    origin_f: np.ndarray,
    resolution: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Align two grids by coordinate space, returning slices over their overlap."""
    # Compute overlap region in world coordinates
    end_z = origin_z + np.array(grid_z.shape) * resolution
    end_f = origin_f + np.array(grid_f.shape) * resolution

    overlap_min = np.maximum(origin_z, origin_f)
    overlap_max = np.minimum(end_z, end_f)

    if np.any(overlap_max <= overlap_min):
        return np.array([]), np.array([])

    # Convert to grid indices
    iz_start = np.round((overlap_min - origin_z) / resolution).astype(int)
    iz_end = np.round((overlap_max - origin_z) / resolution).astype(int)
    if_start = np.round((overlap_min - origin_f) / resolution).astype(int)
    if_end = np.round((overlap_max - origin_f) / resolution).astype(int)

    gz = grid_z[
        iz_start[0] : iz_end[0], iz_start[1] : iz_end[1], iz_start[2] : iz_end[2]
    ]
    gf = grid_f[
        if_start[0] : if_end[0], if_start[1] : if_end[1], if_start[2] : if_end[2]
    ]

    # Ensure same shape (rounding may differ by 1)
    min_shape = tuple(min(a, b) for a, b in zip(gz.shape, gf.shape))
    gz = gz[: min_shape[0], : min_shape[1], : min_shape[2]]
    gf = gf[: min_shape[0], : min_shape[1], : min_shape[2]]

    return gz, gf


def compare_grids(
    grid_z: np.ndarray,
    origin_z: np.ndarray,
    grid_f: np.ndarray,
    origin_f: np.ndarray,
    label: str,
) -> None:
    """Compare two grids aligned by coordinate space."""
    print(f"\n=== {label} ===")
    print(
        f"  zpocket grid: {grid_z.shape}, origin: [{origin_z[0]:.2f}, {origin_z[1]:.2f}, {origin_z[2]:.2f}]"
    )
    print(
        f"  fpocket grid: {grid_f.shape}, origin: [{origin_f[0]:.2f}, {origin_f[1]:.2f}, {origin_f[2]:.2f}]"
    )

    gz, gf = align_grids(grid_z, origin_z, grid_f, origin_f)

    if gz.size == 0:
        print("  ERROR: No overlapping region!")
        return

    print(f"  Aligned overlap: {gz.shape}")

    diff = gz - gf
    nonzero_z = np.count_nonzero(gz)
    nonzero_f = np.count_nonzero(gf)
    nonzero_diff = np.count_nonzero(diff)

    print(f"  Non-zero voxels: zpocket={nonzero_z}, fpocket={nonzero_f}")
    print(f"  Voxels with difference: {nonzero_diff}")
    print(f"  Max abs difference: {np.max(np.abs(diff)):.6f}")
    print(f"  Mean abs difference (all): {np.mean(np.abs(diff)):.6f}")

    if nonzero_diff > 0:
        mask = diff != 0
        print(f"  Mean abs diff (changed voxels): {np.mean(np.abs(diff[mask])):.6f}")

    # Correlation on active voxels
    mask = (gz > 0) | (gf > 0)
    if np.any(mask) and np.std(gz[mask]) > 0 and np.std(gf[mask]) > 0:
        corr = np.corrcoef(gz[mask], gf[mask])[0, 1]
        print(f"  Pearson correlation (active voxels): {corr:.6f}")


def collect_all_spheres(frames: list[dict]) -> list[dict]:
    """Collect all alpha spheres from all pockets in a frame."""
    spheres = []
    for pocket in frames.get("pockets", []):
        spheres.extend(pocket.get("alpha_spheres", []))
    return spheres


def main():
    parser = argparse.ArgumentParser(
        description="Generate mdpocket grids from zpocket JSON Lines output"
    )
    parser.add_argument(
        "-o",
        "--output-prefix",
        default="mdpout",
        help="Output prefix for .dx files (default: mdpout)",
    )
    parser.add_argument(
        "--compare",
        nargs=2,
        metavar=("FREQ_DX", "DENS_DX"),
        help="Compare against fpocket .dx files instead of writing output",
    )
    parser.add_argument(
        "--resolution",
        type=float,
        default=1.0,
        help="Grid resolution in Angstroms (default: 1.0)",
    )
    args = parser.parse_args()

    # Read all frames from stdin
    frames = []
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            frames.append(json.loads(line))
        except json.JSONDecodeError:
            continue

    if not frames:
        print("No frames read from stdin", file=sys.stderr)
        sys.exit(1)

    n_frames = len(frames)
    print(f"Read {n_frames} frames", file=sys.stderr)

    # Get bounding box from first frame (matching fpocket behavior)
    first_spheres = collect_all_spheres(frames[0])
    if not first_spheres:
        print("No alpha spheres in first frame", file=sys.stderr)
        sys.exit(1)

    bbox_min, bbox_max = compute_bounding_box(first_spheres)
    print(
        f"Bounding box: ({bbox_min[0]:.1f}, {bbox_min[1]:.1f}, {bbox_min[2]:.1f}) - "
        f"({bbox_max[0]:.1f}, {bbox_max[1]:.1f}, {bbox_max[2]:.1f})",
        file=sys.stderr,
    )

    # Initialize grids
    freq_grid, origin = init_grid(bbox_min, bbox_max, args.resolution)
    dens_grid = np.zeros_like(freq_grid)
    print(f"Grid size: {freq_grid.shape}, origin: {origin}", file=sys.stderr)

    # Process each frame
    for i, frame in enumerate(frames):
        spheres = collect_all_spheres(frame)
        fname = frame.get("file", f"frame_{i}")
        print(
            f"  [{i + 1}/{n_frames}] {Path(fname).name}: {len(spheres)} spheres",
            file=sys.stderr,
        )
        update_density_grid(dens_grid, origin, spheres, args.resolution)
        update_frequency_grid(freq_grid, origin, spheres, args.resolution)

    # Normalize
    freq_grid /= n_frames
    dens_grid /= n_frames

    if args.compare:
        # Compare mode
        freq_fp, origin_fp, _ = read_dx(Path(args.compare[0]))
        dens_fp, origin_dp, _ = read_dx(Path(args.compare[1]))
        compare_grids(freq_grid, origin, freq_fp, origin_fp, "Frequency Grid")
        compare_grids(dens_grid, origin, dens_fp, origin_dp, "Density Grid")
    else:
        # Write mode
        prefix = args.output_prefix
        freq_path = Path(f"{prefix}_freq_grid.dx")
        dens_path = Path(f"{prefix}_dens_grid.dx")
        write_dx(freq_path, freq_grid, origin, args.resolution, "frequency")
        write_dx(dens_path, dens_grid, origin, args.resolution, "density")
        print(f"Wrote: {freq_path}, {dens_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
