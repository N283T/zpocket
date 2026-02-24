# Changelog

## [Unreleased]

### Added
- Native PDB file reader (`pdb_reader.zig`) — read PDB files directly without Python preprocessing
- Element symbol-to-atomic-number lookup (`atomicNumberFromSymbol`) covering ~50 elements
- Auto-detect input format from file extension (`.pdb` or `.json`) in CLI

## [0.0.1] - 2026-02-24

### Added
- Core pocket detection pipeline (Voronoi -> clustering -> pockets)
- Pure Zig 3D Delaunay triangulation (Bowyer-Watson, no C dependencies)
- Robust geometric predicates (orient3d, insphere)
- SIMD-optimized distance calculations
- Spatial hash grid for O(1) neighbor queries
- Single-linkage hierarchical clustering
- Pocket descriptor calculation (partial dpocket subset; see descriptors.zig for pending fields)
- Drug score and pocket ranking
- JSON input/output (SoA format)
- Python PDB/mmCIF preprocessing script (gemmi)
- CLI with configurable parameters
- Benchmark harness (ReleaseFast)
