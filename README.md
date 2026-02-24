# zpocket

Pure Zig port of [fpocket](https://github.com/Discngine/fpocket) protein pocket detection. No C dependencies.

## Features

- 3D Delaunay triangulation (Bowyer-Watson algorithm)
- Voronoi vertex extraction and alpha sphere generation
- Single-linkage hierarchical clustering
- Pocket assignment, filtering, and refinement
- Descriptor calculation (dpocket equivalent)
- Drug score and pocket ranking
- SIMD-optimized distance calculations
- Native PDB file reading (no external dependencies)
- JSON input/output
- Python mmCIF preprocessing script (via gemmi)

## Requirements

- Zig 0.15.2
- Python 3.12+ with [uv](https://github.com/astral-sh/uv) (only for mmCIF preprocessing)

## Build

```bash
zig build          # Build the executable
zig build test     # Run all tests
zig build bench    # Run benchmarks (requires input file)
```

## Usage

### Run pocket detection

```bash
# PDB files — read directly (no preprocessing needed)
zig build run -- protein.pdb
zig build run -- protein.pdb -o pockets.json

# JSON files — SoA format
zig build run -- atoms.json
zig build run -- atoms.json -o pockets.json
```

Input format is auto-detected from file extension (`.pdb` or `.json`).

### mmCIF preprocessing

For mmCIF (`.cif`) files, use the Python script to convert to JSON first:

```bash
./scripts/pdb_to_json.py input.cif > atoms.json
zig build run -- atoms.json
```

The script uses [gemmi](https://gemmi.readthedocs.io/) to parse structure files, extracts heavy atoms (no hydrogens, no waters), and outputs zpocket's SoA JSON format.

### Options

```
-o, --output <path>     Output JSON file (default: stdout)
-m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
-M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
-d, --distance <f64>    Clustering distance (default: 2.4)
-n, --min-spheres <u32> Min spheres per pocket (default: 15)
-h, --help              Show help message
-v, --version           Show version
```

### 3. Benchmarks

```bash
zig build bench -- test_data/fixtures/1ATP.json 5
```

## Algorithm

1. **Delaunay triangulation** of atom centers (Bowyer-Watson)
2. **Voronoi dual** extraction — circumspheres become alpha spheres
3. **Radius filtering** — keep spheres within [3.4, 6.2] Angstrom
4. **Single-linkage clustering** — group nearby alpha spheres
5. **Pocket assignment** — filter small clusters, refine boundaries
6. **Descriptor calculation** — hydrophobicity, polarity, amino acid composition (some fields pending)
7. **Drug scoring** — rank pockets by druggability

## Project Structure

```
src/
├── main.zig          # CLI entry point
├── pipeline.zig      # Pipeline orchestration
├── types.zig         # Core data types (SoA layout)
├── geometry.zig      # SIMD Vec3, distance calculations
├── predicates.zig    # Robust geometric predicates (orient3d, insphere)
├── delaunay.zig      # 3D Delaunay triangulation
├── voronoi.zig       # Alpha sphere extraction
├── neighbor.zig      # Spatial hash grid for O(1) neighbor queries
├── clustering.zig    # Single-linkage hierarchical clustering
├── pocket.zig        # Pocket assignment and refinement
├── amino_acid.zig    # Amino acid properties lookup
├── descriptors.zig   # Pocket descriptor calculation
├── scoring.zig       # Drug score and ranking
├── pdb_reader.zig    # PDB file parser
├── json_reader.zig   # JSON input parser
├── json_writer.zig   # JSON output writer
├── periodic_table.zig # Element properties (vdW radii, electronegativity)
├── allocators.zig    # Arena allocator utilities
└── root.zig          # Library root (public API)
bench/
└── main.zig          # Benchmark harness
scripts/
└── pdb_to_json.py    # PDB/mmCIF to JSON converter
```

## License

MIT
