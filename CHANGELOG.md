# Changelog

## [Unreleased]

### Added
- Native PDB file reader (`pdb_reader.zig`) — read PDB files directly without Python preprocessing
- Element symbol-to-atomic-number lookup (`atomicNumberFromSymbol`) covering ~50 elements
- Auto-detect input format from file extension (`.pdb` or `.json`) in CLI
- Descriptor: `alpha_density` — mean pairwise distance between alpha sphere centers
- Descriptor: `max_alpha_distance` — maximum pairwise distance between sphere centers
- Descriptor: `mean_local_hyd_density` — mean apolar overlap count per apolar sphere
- Descriptor: `flexibility` — mean B-factor of contacted atoms (deduplicated)
- Descriptor: `prop_polar_atoms` — percentage of polar atoms among contacted atoms
- Post-descriptor quality filter (`dropLowQualityPockets`) matching fpocket's `dropSmallNpolarPockets()`
- Voronoi filtering: equidistance check, B-factor filter, barycenter distance filter (matching fpocket's testVvertice)

### Fixed
- **Union-find cluster ID normalization bug** — the normalization pass overwrote parent pointers with cluster IDs before all find() calls completed, corrupting the union-find structure and merging unrelated clusters into a single giant cluster. Fixed by resolving all roots first, then assigning contiguous IDs in a second pass.
- **Float precision mismatch** — atom coordinates and circumsphere centers are now truncated to f32 precision to match fpocket's C `float` storage. This ensures the Delaunay triangulation operates on the same precision inputs as fpocket's qvoronoi, producing correct clustering at the 2.4 Å threshold.

### Changed
- Pocket assignment no longer merges pockets by barycenter distance (aligns with fpocket, which has no such step)

### Removed
- `refinePockets()` and `mergePocketInto()` from pocket.zig (fpocket does not merge by barycenter)
- `refine_distance` parameter from PipelineParams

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
