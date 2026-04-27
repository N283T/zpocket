# zpocket

Pure Zig port of [fpocket](https://github.com/Discngine/fpocket) protein pocket detection. No C dependencies.

## Features

- 4D Quickhull Delaunay triangulation
- Voronoi vertex extraction and alpha sphere generation
- Single-linkage hierarchical clustering (SIMD-accelerated)
- Pocket assignment, filtering, and refinement
- Descriptor calculation (dpocket equivalent, SIMD-accelerated)
- Drug score and pocket ranking
- Multi-threaded batch and MD trajectory processing
- Native PDB and mmCIF file reading (no external dependencies)
- XTC and DCD trajectory reading
- JSON input/output, JSON Lines for batch/MD modes
- CSV descriptor output for MD mode

## Requirements

- Zig 0.16.0

## Build

```bash
zig build          # Build the executable
zig build test     # Run all tests
zig build bench    # Run benchmarks (requires input file)
```

## Usage

### Single file

```bash
# PDB files
zig build run -- protein.pdb
zig build run -- protein.pdb -o pockets.json

# mmCIF files
zig build run -- structure.cif
zig build run -- structure.cif -o pockets.json

# JSON files (SoA format)
zig build run -- atoms.json
```

Input format is auto-detected from file extension (`.pdb`, `.cif`, or `.json`).

### Batch mode

Process multiple files in one run. Output is JSON Lines (one JSON object per file).

```bash
zig build run -- batch file1.pdb file2.pdb          # positional files
zig build run -- batch --dir test_data/mini_bench/   # all PDB/mmCIF in dir
zig build run -- batch --list files.txt              # file paths from list
zig build run -- batch --threads 4 --dir data/       # parallel processing
```

### MD trajectory mode

Process MD trajectory frames or a list of per-frame PDB files. Output is JSON Lines with optional CSV summary.

```bash
zig build run -- md -t traj.xtc topology.pdb               # XTC trajectory
zig build run -- md -t traj.dcd topology.pdb --csv out.csv  # DCD + CSV output
zig build run -- md --list frames.txt                       # PDB file list
zig build run -- md -t traj.xtc topology.pdb --stride 10    # every 10th frame
zig build run -- md --threads 4 --list frames.txt           # parallel processing
```

### Options

Single mode:
```
-o, --output <path>     Output JSON file (default: stdout)
-m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
-M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
-d, --distance <f64>    Clustering distance (default: 2.4)
-n, --min-spheres <u32> Min spheres per pocket (default: 15)
-h, --help              Show help message
-v, --version           Show version
```

Batch/MD shared options:
```
--threads <N>           Number of threads (default: auto-detect CPU count)
-o, --output <path>     Output file (default: stdout)
```

MD-specific options:
```
-t, --trajectory <path> Trajectory file (XTC or DCD)
--csv <path>            CSV descriptor output
--stride <N>            Process every Nth frame
--start <N>             First frame index
--end <N>               Last frame index
```

### Benchmarks

```bash
zig build bench -- test_data/fixtures/1ATP.json 5
```

## Algorithm

1. **Delaunay triangulation** of atom centers (4D Quickhull with paraboloid lift)
2. **Voronoi dual** extraction — circumspheres become alpha spheres
3. **Radius filtering** — keep spheres within [3.4, 6.2] Angstrom
4. **Single-linkage clustering** — group nearby alpha spheres
5. **Pocket assignment** — filter small clusters, refine boundaries
6. **Descriptor calculation** — hydrophobicity, polarity, volume, amino acid composition
7. **Drug scoring** — rank pockets by druggability

## Performance

- **SIMD vectorization**: Batch distance calculations in clustering and descriptor computation
- **Multi-threaded batch**: File-level parallelism with atomic chunk claiming
- **Multi-threaded MD**: Frame-level parallelism (pre-read all frames, process in parallel, write in order)
- **Thread pool**: Generic `ThreadPool(Context, Result)` with zero-contention work distribution

## Project Structure

```
src/
├── main.zig           # CLI entry point
├── pipeline.zig       # Pipeline orchestration
├── types.zig          # Core data types (SoA layout)
├── geometry.zig       # SIMD Vec3, distance calculations
├── simd.zig           # Batch SIMD distance operations
├── predicates.zig     # Robust geometric predicates (orient3d, insphere)
├── quickhull4d.zig    # 4D Quickhull convex hull engine
├── delaunay.zig       # 3D Delaunay triangulation
├── voronoi.zig        # Alpha sphere extraction
├── neighbor.zig       # Spatial hash grid for O(1) neighbor queries
├── clustering.zig     # Single-linkage hierarchical clustering
├── pocket.zig         # Pocket assignment and refinement
├── amino_acid.zig     # Amino acid properties lookup
├── descriptors.zig    # Pocket descriptor calculation
├── sasa.zig           # Solvent accessible surface area
├── convex_hull.zig    # 3D convex hull for volume estimation
├── scoring.zig        # Drug score and ranking
├── pdb_reader.zig     # PDB file parser
├── mmcif_reader.zig   # mmCIF file parser
├── cif_tokenizer.zig  # CIF format tokenizer
├── json_reader.zig    # JSON input parser
├── json_writer.zig    # JSON output writer
├── csv_writer.zig     # CSV descriptor output
├── xtc.zig            # XTC trajectory reader
├── dcd.zig            # DCD trajectory reader
├── batch.zig          # Batch file processing mode
├── mdpocket.zig       # MD trajectory processing mode
├── thread_pool.zig    # Generic thread pool with atomic work distribution
├── cli.zig            # CLI argument parsing utilities
├── periodic_table.zig # Element properties (vdW radii, electronegativity)
├── allocators.zig     # Arena allocator utilities
└── root.zig           # Library root (public API)
bench/
└── main.zig           # Benchmark harness
scripts/
└── pdb_to_json.py     # PDB/mmCIF to JSON converter (Python/gemmi)
```

## Parity with fpocket

Pocket counts match patched fpocket exactly across all 15 test structures. All non-volume descriptors match within 0.001 on rank-aligned pockets. See `CLAUDE.md` for details.

## License

MIT
