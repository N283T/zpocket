# zpocket

Pure Zig port of fpocket protein pocket detection.

## Build Commands

```bash
zig build          # Build the project
zig build test     # Run all tests
zig build run      # Run the executable (fpocket-compatible directory output)

# Single-file mode options
zig build run -- input.pdb                         # default: creates input_out/ directory
zig build run -- --json input.pdb                  # JSON-only output to stdout
zig build run -- --stp input.pdb                   # use STP residue name (fpocket compat)
zig build run -- -o custom_out input.pdb           # custom output directory
zig build run -- -e input.pdb                      # enable energy grids (built-in ff14SB)
zig build run -- -y topology.prmtop input.pdb      # energy grids with explicit AMBER prmtop

# Batch mode (JSON Lines output)
zig build run -- batch file1.pdb file2.pdb          # positional files
zig build run -- batch --dir test_data/mini_bench/   # all PDB/mmCIF in dir
zig build run -- batch --list files.txt              # file paths from list
zig build run -- batch --threads 4 --dir data/       # parallel with 4 threads

# MD trajectory mode (JSON Lines + optional CSV)
zig build run -- md -t traj.xtc topology.pdb               # XTC trajectory
zig build run -- md -t traj.dcd topology.pdb --csv out.csv  # DCD + CSV output
zig build run -- md --list frames.txt                       # PDB file list
zig build run -- md -t traj.xtc topology.pdb --stride 10    # every 10th frame
zig build run -- md --threads 4 --list frames.txt           # parallel with 4 threads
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

Pocket counts, scores, and all descriptors match patched fpocket across all 15 test structures:
- 5 mini_bench: 1, 4, 15, 52, 151
- 10 fpocket mdpocket test: 14, 18, 20, 22, 21, 18, 18, 17, 14, 18

All descriptors match within ±0.001 (fprintf rounding only) on rank-aligned pockets.
Scores match exactly (3 decimal places). Normalized descriptors all match with patched fpocket.

Only known difference: MC Volume ~1-5% (different RNG seed, not used in scoring).

fpocket verification patches (3 bug fixes): `plans/notes/fpocket-verification.patch`
Patch README (philosophy + details): `plans/notes/fpocket-verification-patches-README.md`
Verification guide: `plans/notes/fpocket-verification-guide.md`

Design principle: zpocket implements biologically correct behavior. fpocket bugs
are fixed in verification patches, not replicated in zpocket. Exception:
`dropSmallNpolarPockets` C-precedence bug (`||` produces 0/1) is replicated
because it is part of fpocket's intentional (if accidental) filtering logic.

## Output

Default single-file mode writes fpocket-compatible directory output:
```
<pdb_code>_out/
├── <pdb_code>_out.pdb          # protein + alpha sphere HETATM records
├── <pdb_code>_out.cif          # mmCIF format
├── <pdb_code>_info.txt         # pocket descriptor text report
├── <pdb_code>_pockets.pqr      # all alpha spheres (PQR format)
├── <pdb_code>_pockets.json     # JSON descriptor output
├── <pdb_code>.pml              # PyMOL visualization script
├── <pdb_code>_PYMOL.sh         # PyMOL launcher
├── <pdb_code>.tcl              # VMD Tcl script
├── <pdb_code>_VMD.sh           # VMD launcher
└── pockets/
    ├── pocket<N>_atm.pdb       # contacted atoms per pocket
    └── pocket<N>_vert.pqr      # alpha spheres per pocket
```

Alpha sphere residue name: `01` (wwPDB reserved ID, default) or `STP` (`--stp` flag).
Use `--json` for JSON-only stdout output (backwards-compatible).

## Energy Grids

Electrostatic energy grid calculation for ACC/DON alpha sphere classification.
Opt-in via `--energy` or `-y/--topology`:

```bash
zpocket -e input.pdb                     # built-in ff14SB charges (no external tools needed)
zpocket -y topology.prmtop input.pdb     # explicit AMBER prmtop (overrides built-in)
```

- **Built-in charges** (`-e`): AMBER ff14SB partial charges from amino12.lib (1282 entries,
  28 residues + N/C-terminal variants). Verified identical to tleap-generated prmtop.
- **Explicit topology** (`-y`): AMBER prmtop file for custom charge assignments.
  Atom count must match PDB (heavy atoms only, no hydrogens).
- LJ 12-6 VdW + sigmoidal dielectric electrostatic energy at 0.3 Å resolution.
- ACC (≤-0.05) / DON (≥+0.05) / neutral classification per alpha sphere.
- OpenDX (.dx) output per pocket for VMD visualization (directory mode only).

Key modules: `ff_params.zig`, `residue_charges.zig`, `topology.zig`,
`coord_grid.zig`, `energy.zig`, `dx_writer.zig`.

## Performance

- **SIMD vectorization**: Batch distance calculations in clustering and descriptors (`src/simd.zig`)
- **Multi-threaded batch**: File-level parallelism via `--threads N` (default: auto-detect CPU count)
- **Multi-threaded MD**: Frame-level parallelism via `--threads N` (default: auto-detect CPU count)
- **Thread pool**: Generic `ThreadPool(Context, Result)` with atomic chunk claiming (`src/thread_pool.zig`)

## Tools

- **zigdoc**: CLI for Zig standard library documentation lookup. Installed at `~/.local/bin/zigdoc`.
  - Usage: `zigdoc std.Thread.spawn`, `zigdoc std.mem.Allocator`
  - Source: `$(ghq root)/github.com/rockorager/zigdoc`
  - Build: `cd $(ghq root)/github.com/rockorager/zigdoc && zig build -Doptimize=ReleaseFast --prefix ~/.local`
  - Skills `/reference-zig` and `/improve-zig` use zigdoc internally
