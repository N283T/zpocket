# zpocket Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build a pure Zig port of fpocket protein pocket detection with JSON I/O, targeting fpocket-equivalent accuracy and better performance.

**Architecture:** Bottom-up module build — geometry primitives → Delaunay → Voronoi → clustering → pocket detection → descriptors → scoring → CLI. Each module is independently testable. SoA data layout with SIMD-optimized distance calculations. Arena allocators for memory management.

**Tech Stack:** Zig 0.15.2, no C dependencies, std.json for I/O, std.Thread.Pool for parallelism, @Vector for SIMD.

**Reference:** fpocket source at `$(ghq root)/github.com/Discngine/fpocket/`, zsasa at `../freesasa-zig/`

---

## Task 1: Project Setup & Core Types

**Files:**
- Modify: `build.zig`
- Create: `src/types.zig`
- Modify: `src/root.zig`
- Create: `.gitignore`
- Create: `CLAUDE.md`

**Step 1: Create .gitignore**

```gitignore
zig-out/
zig-cache/
.zig-cache/
```

**Step 2: Create CLAUDE.md with project-specific instructions**

Content should include:
- Project description (Zig port of fpocket)
- Build commands: `zig build`, `zig build test`, `zig build run`
- Zig version: 0.15.2
- Reference: fpocket source location, zsasa location
- Code style: follow zsasa patterns (SoA, comptime generics, FixedString)

**Step 3: Write types.zig with core data structures**

Implement these types following zsasa's types.zig pattern:
- `FixedString4` and `FixedString5` (copy from zsasa or reimplement)
- `AtomData` struct (SoA layout: x, y, z, vdw_radius, bfactor, atom_name, residue_name, chain_id, residue_num, element, is_polar)
- `AlphaSphere` struct (center: [3]f64, radius: f64, neighbor_atoms: [4]u32, is_apolar: bool)
- `Pocket` struct (spheres: []u32, score: f64, center: [3]f64, descriptors: ?Descriptors)
- `Descriptors` struct (volume, surface_area, mean_alpha_radius, hydrophobicity_score, polarity_score, charge_score, drug_score, aa_composition: [20]u32, plus all fpocket descriptor fields)
- `PipelineParams` struct with fpocket default constants:
  - min_alpha_sphere_radius = 3.4
  - max_alpha_sphere_radius = 6.2
  - clustering_distance = 2.4
  - refine_distance = 4.5
  - min_spheres_per_pocket = 15
  - min_apolar_neighbors = 3
  - mc_iterations = 300
- Unit tests for default values and struct initialization

**Step 4: Update root.zig to export types**

```zig
pub const types = @import("types.zig");
```

**Step 5: Run tests**

Run: `zig build test`
Expected: PASS

**Step 6: Commit**

```
feat: add core type definitions and project setup
```

---

## Task 2: Geometry Module (SIMD)

**Files:**
- Create: `src/geometry.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests for distance calculations**

Tests for:
- `distSq(a, b)` — squared Euclidean distance between two points
- `dist(a, b)` — Euclidean distance
- `distSq` with known values (e.g., (0,0,0) to (3,4,0) → 25.0)
- `pairwiseDistSqMatrix` — symmetry, diagonal zeros, known distances
- Edge cases: same point → 0, large coordinates

**Step 2: Run tests — they should fail**

Run: `zig build test`
Expected: FAIL (functions not defined)

**Step 3: Implement geometry.zig**

Core functions:
- `pub const Vec3 = @Vector(4, f64)` (4-wide, lane 3 = 0 for SIMD alignment)
- `pub inline fn vec3(x: f64, y: f64, z: f64) Vec3`
- `pub inline fn distSq(a: Vec3, b: Vec3) f64` — `d*d` horizontal sum of first 3 lanes
- `pub inline fn dist(a: Vec3, b: Vec3) f64` — sqrt of distSq
- `pub fn circumsphere(a: Vec3, b: Vec3, c: Vec3, d: Vec3) struct { center: Vec3, radius_sq: f64 }` — for Delaunay
- `pub fn pairwiseDistMatrix(points: []const Vec3, out: []f64) void` — 4-wide SIMD inner loop

Follow the SIMD patterns from the zig-expert analysis. Use `@Vector(4, f64)` for NEON/SSE alignment.

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add SIMD geometry module with Vec3 and distance calculations
```

---

## Task 3: Robust Geometric Predicates

**Files:**
- Create: `src/predicates.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests for orient3d and insphere**

Tests for:
- `orient3d(a, b, c, d)` — positive for CCW, negative for CW, zero for coplanar
  - Known tetrahedron with expected sign
  - Coplanar 4 points → ~0
- `insphere(a, b, c, d, e)` — positive if e is inside circumsphere of (a,b,c,d)
  - Point clearly inside → positive
  - Point clearly outside → negative
  - Point on sphere → ~0

Use analytically computed test cases.

**Step 2: Run tests — they should fail**

**Step 3: Implement predicates.zig**

Port Shewchuk's adaptive precision predicates to Zig:
- `orient3d` — 4×4 determinant sign for point orientation
- `insphere` — 5×5 determinant sign for circumsphere test
- Start with simple (non-adaptive) implementation using f64
- Add adaptive precision (error-free transformations) for borderline cases
- Use `@mulAdd` for fused multiply-add where beneficial

Reference: Shewchuk "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates" (1997)

Key: The naive f64 version works for most protein geometry cases. Adaptive precision handles degenerate configurations (coplanar atoms, etc.)

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add robust geometric predicates (orient3d, insphere)
```

---

## Task 4: 3D Delaunay Triangulation (Bowyer-Watson)

**Files:**
- Create: `src/delaunay.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests for:
- 4 points forming a single tetrahedron → 1 tetrahedron output
- 5 points (tetrahedron + center) → 4 tetrahedra
- 8 points (cube vertices) → known Delaunay triangulation
- Delaunay property check: for each tetrahedron, no other point lies inside its circumsphere

**Step 2: Run tests — they should fail**

**Step 3: Implement delaunay.zig**

Bowyer-Watson algorithm:

```
pub const Tetrahedron = struct {
    vertices: [4]u32,    // indices into point array
};

pub const DelaunayResult = struct {
    tetrahedra: []Tetrahedron,
    allocator: std.mem.Allocator,
    pub fn deinit(self: *DelaunayResult) void { ... }
};

pub fn triangulate(
    allocator: std.mem.Allocator,
    points: []const geometry.Vec3,
) !DelaunayResult
```

Algorithm steps:
1. Compute bounding box, create super-tetrahedron (4 ghost points)
2. Maintain a list of tetrahedra (use ArrayList)
3. For each point p:
   a. Find all "bad" tetrahedra (circumsphere contains p) using `insphere`
   b. Find boundary faces of the bad region (faces shared with exactly 1 bad tet)
   c. Remove bad tetrahedra
   d. Create new tetrahedra from boundary faces + p
4. Remove all tetrahedra connected to super-tetrahedron vertices
5. Return remaining tetrahedra

Use `predicates.insphere` for numerical robustness.

Performance note: For n=1000-5000 atoms, a simple O(n²) scan for bad tetrahedra is acceptable initially. Can optimize with spatial hashing later.

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Add Delaunay property verification test**

Fuzz-style test: generate random point sets, verify that for every tetrahedron, no other point lies inside its circumsphere.

**Step 6: Run all tests**

Run: `zig build test`
Expected: PASS

**Step 7: Commit**

```
feat: add 3D Delaunay triangulation (Bowyer-Watson)
```

---

## Task 5: Voronoi Vertex Extraction (Alpha Spheres)

**Files:**
- Create: `src/voronoi.zig`
- Create: `src/periodic_table.zig`
- Modify: `src/root.zig`

**Step 1: Write periodic_table.zig**

Lookup table for element properties:
- `pub fn vdwRadius(atomic_number: u8) f64` — van der Waals radius
- `pub fn electronegativity(atomic_number: u8) f64` — Pauling scale
- Key values: H=1.2/2.1, C=1.7/2.5, N=1.55/3.0, O=1.52/3.5, S=1.8/2.5, P=1.8/2.1

**Step 2: Write failing tests for voronoi.zig**

Tests:
- From a known Delaunay tetrahedron, compute circumcenter and radius
- Verify alpha sphere filtering (3.4 ≤ r ≤ 6.2)
- Verify apolar classification: sphere with ≥3 apolar neighbors (electroneg < 2.8) → apolar
- 4 carbon atoms → apolar sphere
- 3 oxygens + 1 carbon → polar sphere

**Step 3: Run tests — they should fail**

**Step 4: Implement voronoi.zig**

```
pub fn extractAlphaSpheres(
    allocator: std.mem.Allocator,
    delaunay: DelaunayResult,
    atoms: types.AtomData,
    params: types.PipelineParams,
) ![]types.AlphaSphere
```

For each Delaunay tetrahedron:
1. Compute circumcenter (center of circumscribed sphere)
2. Compute circumradius
3. Filter: `params.min_alpha_sphere_radius ≤ radius ≤ params.max_alpha_sphere_radius`
4. Classify as apolar/polar:
   - Count atoms with `electronegativity(element) < 2.8`
   - If count ≥ `params.min_apolar_neighbors` → apolar
5. Store as AlphaSphere

Circumcenter calculation: solve the system of equations for the point equidistant from all 4 vertices.

**Step 5: Run tests**

Run: `zig build test`
Expected: PASS

**Step 6: Commit**

```
feat: add Voronoi vertex extraction and alpha sphere generation
```

---

## Task 6: Spatial Neighbor Search

**Files:**
- Create: `src/neighbor.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests:
- Grid-based neighbor search: points on a grid, find all pairs within distance d
- Compare brute-force O(n²) result with grid result
- Edge cases: all points in same cell, single point

**Step 2: Run tests — they should fail**

**Step 3: Implement neighbor.zig**

Spatial grid/hash for efficient neighbor queries (used by clustering and pocket refinement):

```
pub const SpatialGrid = struct {
    // Fixed-size grid cells covering the bounding box
    // Cell size = query_distance for O(1) expected neighbor lookup

    pub fn init(allocator: Allocator, points: []const Vec3, cell_size: f64) !SpatialGrid
    pub fn deinit(self: *SpatialGrid) void
    pub fn neighborsWithinDistance(self: *const SpatialGrid, point_idx: u32, distance: f64) NeighborIterator
};
```

This replaces fpocket's neighbor.c spatial grid.

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add spatial grid neighbor search
```

---

## Task 7: Hierarchical Clustering (Single Linkage)

**Files:**
- Create: `src/clustering.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests:
- 3 points: 2 close together, 1 far → 2 clusters at small threshold
- Known cluster assignments from simple point configurations
- Threshold = 0 → every point is its own cluster
- Threshold = infinity → all points in one cluster

**Step 2: Run tests — they should fail**

**Step 3: Implement clustering.zig**

Single-linkage hierarchical clustering (fpocket's default):

```
pub fn singleLinkageClustering(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    max_distance: f64,
) ![]u32  // cluster_id for each sphere
```

Algorithm:
1. Build pairwise distance matrix using `geometry.pairwiseDistMatrix` (SIMD)
   - Use std.Thread.Pool for parallel row computation when n > 64
2. Initialize union-find structure (each point = own cluster)
3. Sort all pairs by distance (or use greedy scan)
4. For each pair (i,j) with distance ≤ threshold: merge clusters
5. Return cluster assignments

Alternative (matching fpocket more closely): use the same O(n²) agglomerative approach from clusterlib.c — build dendrogram, then cut at threshold.

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add single-linkage hierarchical clustering
```

---

## Task 8: Pocket Assignment & Refinement

**Files:**
- Create: `src/pocket.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests:
- From known cluster assignments, verify pocket creation
- Filter test: pocket with < 15 spheres → removed
- Pocket center (barycenter) calculation
- Pocket merging at refinement distance (4.5 Å)

**Step 2: Run tests — they should fail**

**Step 3: Implement pocket.zig**

```
pub fn assignPockets(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    cluster_ids: []const u32,
    params: types.PipelineParams,
) ![]types.Pocket
```

Steps (matching fpocket's pocket.c):
1. Group alpha spheres by cluster ID
2. Create one Pocket per cluster
3. Calculate barycenter (center) for each pocket
4. Filter: remove pockets with < `min_spheres_per_pocket` spheres
5. Second-pass refinement: merge pockets within `refine_distance` (4.5 Å)
   - Use spatial grid from neighbor.zig for efficient proximity check
6. Recalculate centers after merging

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add pocket assignment and refinement
```

---

## Task 9: Amino Acid Properties

**Files:**
- Create: `src/amino_acid.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests:
- `getProperties("ALA")` → hydrophobicity=41.0, charge=0, polarity=0
- `getProperties("ARG")` → hydrophobicity=-14.0, charge=1, polarity=1
- Unknown residue → null or default
- Single-letter code lookup: `fromCode('A')` → ALA properties

**Step 2: Run tests — they should fail**

**Step 3: Implement amino_acid.zig**

Lookup table of 20 standard amino acids with fpocket's exact values:

```zig
pub const AminoAcidProperties = struct {
    name: [3]u8,           // "ALA", "ARG", etc.
    code: u8,              // 'A', 'R', etc.
    molecular_weight: f64,
    volume_score: f64,
    hydrophobicity: f64,   // Monera scale
    charge: i8,            // -1, 0, 1
    polarity: u8,          // 0=apolar, 1=polar
    func_group: u8,        // 1-6
};

pub fn getByName(name: []const u8) ?AminoAcidProperties
pub fn getByCode(code: u8) ?AminoAcidProperties
pub fn getIndex(name: []const u8) ?u5  // 0-19 index for aa_composition
```

Values from fpocket's aa.c (exact table above in algorithm constants).

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add amino acid properties lookup table
```

---

## Task 10: Descriptor Calculation (dpocket)

**Files:**
- Create: `src/descriptors.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests for each descriptor with hand-calculated values:
- `meanAlphaRadius` — average of known radii
- `alphaDensity` — mean pairwise distance for known sphere positions
- `hydrophobicityScore` — from known residue composition
- `polarityScore` — count of polar residues
- `chargeScore` — sum of charges
- `volume` (Monte Carlo) — approximate known volume (loose tolerance)
- `aaComposition` — count each amino acid type

**Step 2: Run tests — they should fail**

**Step 3: Implement descriptors.zig**

```
pub fn calculate(
    allocator: std.mem.Allocator,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    atoms: types.AtomData,
    params: types.PipelineParams,
) !types.Descriptors
```

Implement each descriptor following fpocket's descriptors.c formulas:

1. **Mean alpha sphere radius**: `sum(radius) / n_spheres`
2. **Alpha sphere density**: `sum_pairwise_dist / (n*(n-1)/2)`
3. **Max distance between spheres**: `max(dist(i,j))`
4. **Mean local hydrophobic density**: for each apolar sphere, count apolar neighbors within touching distance
5. **Proportion polar atoms**: `count(electroneg > 2.7) / n_atoms * 100.0`
6. **Hydrophobicity score**: `sum(aa_hydrophobicity) / n_unique_residues`
7. **Polarity score**: count of polar residues
8. **Charge score**: sum of residue charges
9. **AA composition**: count each of 20 amino acids
10. **Volume (Monte Carlo)**: random points in bounding box, count inside spheres

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add pocket descriptor calculation (dpocket equivalent)
```

---

## Task 11: Scoring & Ranking

**Files:**
- Create: `src/scoring.zig`
- Modify: `src/root.zig`

**Step 1: Write failing tests**

Tests:
- Known descriptor values → known drug score (using fpocket's formula)
- Ranking: 3 pockets with known scores → correct order
- Drug score logistic regression output range [0, 1]

**Step 2: Run tests — they should fail**

**Step 3: Implement scoring.zig**

fpocket's exact scoring formulas:

```zig
// Pocket binding score (PLS model)
pub fn pocketScore(d: types.Descriptors, norms: NormParams) f64 {
    return -0.65784
        + 29.78270 * norms.nas_norm
        - 4.06632 * norms.prop_asapol_norm
        + 11.72346 * norms.mean_loc_hyd_dens_norm
        + 1.16349 * @as(f64, @floatFromInt(d.polarity_score))
        - 2.06835 * d.alpha_density;
}

// Drug score (logistic regression)
pub fn drugScore(d: types.Descriptors, norms: NormParams) f64 {
    const z = -9.5698768
        + 7.479844 * norms.mean_loc_hyd_dens_norm
        + 0.3696134 * d.max_alpha_distance
        - 0.04671833 * d.surf_pol_vdw22;
    return 1.0 / (1.0 + @exp(-z));
}

// Normalize descriptors across all pockets
pub fn normalizeDescriptors(pockets: []types.Pocket) NormParams { ... }
```

Normalization: for each descriptor, compute min/max across all pockets, then `(val - min) / (max - min)`.

Sort pockets by drug score descending.

**Step 4: Run tests**

Run: `zig build test`
Expected: PASS

**Step 5: Commit**

```
feat: add pocket scoring and ranking (drug score)
```

---

## Task 12: JSON I/O

**Files:**
- Create: `src/io/json_reader.zig`
- Create: `src/io/json_writer.zig`
- Modify: `src/root.zig`

**Step 1: Write test JSON fixture**

Create `test_data/fixtures/small_test.json` with a minimal valid input (e.g., 10 atoms).

**Step 2: Write failing tests**

Tests for json_reader:
- Parse valid JSON → AtomData with correct field values
- Parse invalid JSON → proper error
- Validate: NaN/Inf coordinates → error

Tests for json_writer:
- Write known Pocket[] → valid JSON string
- Round-trip: write → parse → compare

**Step 3: Run tests — they should fail**

**Step 4: Implement json_reader.zig**

Using `std.json`:
```zig
pub fn parseAtomData(allocator: std.mem.Allocator, json_bytes: []const u8) !types.AtomData
```

Parse the JSON format defined in the design doc. Validate all coordinates are finite.

**Step 5: Implement json_writer.zig**

```zig
pub fn writePockets(writer: anytype, pockets: []const types.Pocket) !void
```

Output format:
```json
{
  "pockets": [
    {
      "rank": 1,
      "score": 0.85,
      "drug_score": 0.92,
      "center": [12.3, 45.1, 22.7],
      "n_alpha_spheres": 42,
      "descriptors": { ... },
      "alpha_spheres": [
        {"center": [x, y, z], "radius": r, "is_apolar": true},
        ...
      ]
    }
  ]
}
```

**Step 6: Run tests**

Run: `zig build test`
Expected: PASS

**Step 7: Commit**

```
feat: add JSON reader and writer for atom data and pocket output
```

---

## Task 13: Pipeline Orchestration

**Files:**
- Create: `src/pipeline.zig`
- Create: `src/allocators.zig`
- Modify: `src/root.zig`

**Step 1: Write allocators.zig**

```zig
pub const RunAllocators = struct {
    _debug: std.heap.DebugAllocator(.{}),
    run_arena: std.heap.ArenaAllocator,
    pocket_arena: std.heap.ArenaAllocator,

    pub fn init() RunAllocators { ... }
    pub fn deinit(self: *RunAllocators) void { ... }
    pub fn run(self: *RunAllocators) std.mem.Allocator { ... }
    pub fn pocket(self: *RunAllocators) std.mem.Allocator { ... }
    pub fn resetPocket(self: *RunAllocators) void { ... }
};
```

**Step 2: Write failing integration test**

Test with a small JSON fixture (test_data/fixtures/small_test.json):
- Parse JSON → run pipeline → get pockets → verify output is valid JSON

**Step 3: Run tests — they should fail**

**Step 4: Implement pipeline.zig**

```zig
pub fn detectPockets(
    allocator: std.mem.Allocator,
    atoms: types.AtomData,
    params: types.PipelineParams,
) ![]types.Pocket {
    // 1. Convert atom coordinates to Vec3 array
    // 2. Delaunay triangulation
    // 3. Extract alpha spheres (Voronoi dual)
    // 4. Cluster alpha spheres
    // 5. Assign pockets
    // 6. Calculate descriptors for each pocket
    // 7. Score and rank pockets
    // 8. Return sorted pockets
}
```

**Step 5: Run tests**

Run: `zig build test`
Expected: PASS

**Step 6: Commit**

```
feat: add pipeline orchestration and allocator management
```

---

## Task 14: CLI Entry Point

**Files:**
- Modify: `src/main.zig`

**Step 1: Implement CLI**

Using `std.process.args()`:

```
Usage: zpocket [options] <input.json>

Options:
  -o, --output <path>     Output JSON file (default: stdout)
  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
  -d, --distance <f64>    Clustering distance (default: 2.4)
  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
  -h, --help              Show help
  -v, --version           Show version
```

Flow:
1. Parse arguments
2. Read input JSON file
3. Parse AtomData
4. Run pipeline
5. Write output JSON

**Step 2: Test manually with fixture**

Run: `zig build run -- test_data/fixtures/small_test.json`
Expected: JSON output to stdout

**Step 3: Commit**

```
feat: add CLI entry point with argument parsing
```

---

## Task 15: Python Preprocessing Script

**Files:**
- Create: `scripts/pdb_to_json.py`

**Step 1: Implement PDB/mmCIF → JSON converter**

```python
#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["gemmi"]
# ///
"""Convert PDB/mmCIF to zpocket JSON input format."""
```

Using gemmi to:
1. Read PDB or mmCIF file
2. Extract heavy atoms (skip hydrogens)
3. Look up vdW radii from element
4. Output JSON matching zpocket's input format

Usage: `./scripts/pdb_to_json.py input.pdb > atoms.json`

**Step 2: Test with 1tqn.pdb**

Run: `./scripts/pdb_to_json.py $(ghq root)/github.com/Discngine/fpocket/data/sample/1tqn.pdb > test_data/fixtures/1tqn.json`

Verify JSON is valid and contains expected number of atoms.

**Step 3: Commit**

```
feat: add Python PDB/mmCIF to JSON converter script
```

---

## Task 16: Cross-Validation with fpocket

**Files:**
- Create: `test_data/reference/` (fpocket reference outputs)
- Create: `scripts/generate_reference.sh`

**Step 1: Generate fpocket reference data**

Run fpocket on 1tqn.pdb and save:
- Pocket positions (centers)
- Pocket scores
- Number of alpha spheres per pocket
- Top 5 pocket ranking

**Step 2: Write integration test**

```zig
test "1tqn pocket detection matches fpocket reference" {
    // Parse 1tqn.json
    // Run pipeline
    // Compare top-5 pockets with fpocket reference
    // Tolerance: 2.0 Å for center position, 20% for scores
}
```

**Step 3: Run test and iterate**

Adjust algorithm parameters/implementation until cross-validation passes.

**Step 4: Commit**

```
test: add fpocket cross-validation for 1tqn
```

---

## Task 17: Benchmarks

**Files:**
- Create: `bench/main.zig`
- Modify: `build.zig` (add bench step)

**Step 1: Update build.zig with bench step**

Add a `bench` step that compiles with ReleaseFast and native CPU features.

**Step 2: Implement bench/main.zig**

Benchmark:
- Delaunay triangulation time
- Clustering time
- Full pipeline time
- Compare with fpocket (run fpocket via shell and compare wall time)

**Step 3: Run benchmarks**

Run: `zig build bench`

**Step 4: Commit**

```
perf: add benchmark harness
```

---

## Task 18: Documentation & Cleanup

**Files:**
- Modify: `README.md`
- Create: `CHANGELOG.md`
- Modify: `build.zig.zon` (update version to 0.1.0)
- Modify: `docs/plans/2026-02-23-zpocket-design.md` (mark DONE)

**Step 1: Write README.md**

Include:
- Project description
- Installation / build instructions
- Usage (CLI + Python preprocessing)
- Algorithm overview
- Performance comparison with fpocket
- License

**Step 2: Write CHANGELOG.md**

```markdown
# Changelog

## [0.1.0] - 2026-XX-XX

### Added
- Core pocket detection pipeline (Voronoi → clustering → pockets)
- Descriptor calculation (dpocket equivalent)
- Drug score and pocket ranking
- JSON input/output
- Python PDB/mmCIF preprocessing script
- SIMD-optimized distance calculations
- Parallel distance matrix computation
- Pure Zig 3D Delaunay triangulation (no C dependencies)
```

**Step 3: Mark design doc as DONE**

**Step 4: Commit**

```
docs: add README, CHANGELOG, and mark v0.1.0
```

---

## Implementation Order Summary

| Task | Module | Depends On | Estimated Complexity |
|------|--------|-----------|---------------------|
| 1 | Project setup + types | — | Low |
| 2 | geometry.zig (SIMD) | 1 | Low |
| 3 | predicates.zig | 2 | Medium |
| 4 | delaunay.zig | 2, 3 | High |
| 5 | voronoi.zig + periodic_table | 4, 1 | Medium |
| 6 | neighbor.zig | 2 | Low |
| 7 | clustering.zig | 2, 6 | Medium |
| 8 | pocket.zig | 5, 7, 6 | Medium |
| 9 | amino_acid.zig | 1 | Low |
| 10 | descriptors.zig | 8, 9 | Medium |
| 11 | scoring.zig | 10 | Low |
| 12 | JSON I/O | 1 | Low |
| 13 | pipeline.zig + allocators | all above | Medium |
| 14 | CLI (main.zig) | 12, 13 | Low |
| 15 | Python script | — | Low |
| 16 | Cross-validation | 13, 15 | Medium |
| 17 | Benchmarks | 13 | Low |
| 18 | Docs & cleanup | all | Low |

**Critical path:** Tasks 1 → 2 → 3 → 4 → 5 → 7 → 8 → 10 → 11 → 13

**Parallelizable:** Tasks 6, 9, 12 can be done alongside the critical path.

---
- [x] **DONE** - Implementation complete (v0.0.1, Tasks 1-15, 17-18 done; Task 16 pending fpocket install)
