# zpocket

Pure Zig port of fpocket protein pocket detection.

## Build Commands

```bash
zig build          # Build the project
zig build test     # Run all tests
zig build run      # Run the executable

# Batch mode (JSON Lines output)
zig build run -- batch file1.pdb file2.pdb          # positional files
zig build run -- batch --dir test_data/mini_bench/   # all PDB/mmCIF in dir
zig build run -- batch --list files.txt              # file paths from list

# MD trajectory mode (JSON Lines + optional CSV)
zig build run -- md -t traj.xtc topology.pdb               # XTC trajectory
zig build run -- md -t traj.dcd topology.pdb --csv out.csv  # DCD + CSV output
zig build run -- md --list frames.txt                       # PDB file list
zig build run -- md -t traj.xtc topology.pdb --stride 10    # every 10th frame
```

## Zig Version

0.15.2

## Reference Projects

- fpocket (upstream): `$(ghq root)/github.com/Discngine/fpocket/`
  - Fork of `Discngine/fpocket` with `upstream` remote tracking original
  - Keep clean (no local modifications); apply `plans/notes/fpocket-verification.patch` when verifying
  - Build: `make ARCH=MACOSXARM64`
- zsasa: `../freesasa-zig/`

## Code Style

- **SoA data layout**: Use Structure-of-Arrays for atom and geometry data
- **Comptime generics**: Prefer comptime type parameters for zero-cost abstractions
- **FixedString types**: Use `FixedString4` and `FixedString5` for atom/residue names (no per-atom allocations)
- **Immutable patterns**: Create new values, do not mutate in place
- **Explicit allocators**: Pass allocators explicitly; no hidden allocations
- **defer/errdefer**: Always use defer for cleanup, errdefer for error-path cleanup
- **English**: All code, comments, and commit messages in English

## Parity Status

Pocket counts match fpocket exactly across all 15 test structures:
- 5 mini_bench: 1, 4, 15, 52, 151
- 10 fpocket mdpocket test: 14, 18, 20, 23, 21, 18, 18, 17, 15, 18

All non-volume descriptors match within 0.001 on rank-aligned pockets.
Normalized descriptors match (5/7 exact, 2/7 affected by fpocket bugs).

Known remaining gaps (documented in `plans/notes/2026-02-25-remaining-parity-gaps.md`):
- Pre-normalization pocket count differs by 1-2 (fpocket stdio buffer flush bug loses ~126 Delaunay facets; zpocket matches standalone qhull exactly) -> rank swaps at rank ~16+
- MC Volume ~1-5% noise (different RNG, no impact on ranking)
- `as_density_norm`: fpocket=nan due to missing nvert<=1 guard (0/0); zpocket correct
- `as_max_dst_norm`: ~2.5% off due to fpocket sentinel -1 from 1-sphere pocket

fpocket bugs replicated for compatibility:
- `min_bfactor = 0.0` initialization (rpdb.c): inflates bf_range_quarter, fewer bfactor rejections
- `dropSmallNpolarPockets` C-precedence bug: `||` produces 0/1 in comparison

fpocket verification patches: `plans/notes/fpocket-verification.patch`
Verification guide: `plans/notes/fpocket-verification-guide.md`
