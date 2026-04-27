# Changelog

## [Unreleased]

### Changed
- **Migrated to Zig 0.16.0** (#41). Bumps `minimum_zig_version` from 0.15.2 to 0.16.0. Threads `std.Io` through the entire call graph via `std.process.Init`-style `main` entry. All `std.fs.*` operations migrated to `std.Io.{Dir,File}`; all `std.io.{Reader,Writer}` migrated to `std.Io.{Reader,Writer}` (Writergate). `std.mem.indexOf*` renamed to `std.mem.find*` (124 sites). `std.AutoHashMap` and `ArrayListUnmanaged` migrated to `.empty` init pattern. Upgraded `zxdrfile` dependency from v0.1.1 to v0.4.0 for Zig 0.16 compatibility. Pocket counts and descriptors verified identical on all 15 test structures.

### Added
- Electrostatic energy grid calculation (`energy.zig`) — LJ 12-6 VdW + sigmoidal dielectric electrostatics at 0.3 Å resolution with ACC/DON/neutral alpha sphere classification
- Built-in AMBER ff14SB partial charges (`residue_charges.zig`) — 1282 charge entries from amino12.lib (28 residues + N/C-terminal variants), enabling energy grids without external tools
- AMBER prmtop topology parser (`topology.zig`) — parse CHARGE, AMBER_ATOM_TYPE, RADII sections for explicit topology support
- Force field parameter table (`ff_params.zig`) — 43 AMBER atom types with VdW radius and well depth (ff99SBildn + ff14SB additions)
- Spatial coordinate grid (`coord_grid.zig`) — 1.0 Å resolution grid for fast 3×3×3 neighbor atom lookup during energy calculation
- OpenDX writer (`dx_writer.zig`) — per-pocket .dx file output for VMD visualization
- CLI: `-e/--energy` flag to enable energy grid calculation with built-in charges
- CLI: `-y/--topology <prmtop>` flag for explicit AMBER topology (implies `--energy`)
- Native PDB file reader (`pdb_reader.zig`) — read PDB files directly without Python preprocessing
- mmCIF reader (`mmcif_reader.zig`) — parse _atom_site records from .cif/.mmcif files
- CIF tokenizer (`cif_tokenizer.zig`) — streaming lexer for CIF/mmCIF format
- SASA module (`sasa.zig`) — Shrake-Rupley solvent-accessible surface area calculation
- Element symbol-to-atomic-number lookup (`atomicNumberFromSymbol`) covering ~50 elements
- Auto-detect input format from file extension (`.pdb`, `.cif`, `.mmcif`, or `.json`) in CLI
- Descriptor: `volume_score` — mean amino acid volume score for unique surrounding residues
- Descriptor: `surf_pol_vdw22` — polar SASA using 2.2 Å probe radius
- Descriptor: `surf_apol_vdw22` — apolar SASA using 2.2 Å probe radius
- Descriptor: `surf_vdw22` — total SASA (polar + apolar)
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
- **SASA neighbor occlusion** — pocket SASA now uses all nearby protein atoms (within 8.4 Å cutoff) as occlusion neighbors, not just pocket atoms. Fixes drug_score being 1000x too small.
- **Missing errdefer** — added errdefer on final toOwnedSlice in pdb_reader and mmcif_reader

### Changed
- Pocket assignment no longer merges pockets by barycenter distance (aligns with fpocket, which has no such step)
- Quickhull4d: hoisted visited allocation out of main loop for performance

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
