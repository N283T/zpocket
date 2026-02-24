# zpocket Design Document

Date: 2026-02-23

## Overview

zpocket is a pure Zig port of fpocket — a protein pocket detection tool. The goal is to create a high-performance, cross-compilable alternative with zero C dependencies, leveraging Zig's SIMD support, comptime generics, and explicit memory management.

## Goals

- **Performance**: Match or exceed fpocket speed via SIMD and parallel computation
- **Portability**: Pure Zig with no C dependencies; cross-compile to any target
- **Python binding ready**: Library-first design enabling future Python binding via C ABI
- **Accuracy**: Reproduce fpocket's pocket detection results within acceptable tolerances

## Scope (v1)

### In Scope
- fpocket core: Voronoi → alpha spheres → clustering → pocket detection → ranking
- dpocket: Descriptor extraction (volume, hydrophobicity, druggability score, etc.)
- JSON input/output (Python preprocessing for PDB/mmCIF → JSON)
- CLI interface

### Out of Scope (v2+)
- mdpocket (trajectory analysis) — zsasa's XTC support can be leveraged later
- tpocket (test framework)
- Native PDB/mmCIF parser (use Python + gemmi for preprocessing)
- PDB/mmCIF output format (JSON only for v1)

## Architecture

```
Input (JSON)      Output (JSON)
    │                   ▲
    ▼                   │
┌─────────┐      ┌───────────┐
│ json_io  │      │  json_io   │
└────┬─────┘      └─────┬─────┘
     │                  │
     ▼                  │
┌─────────────────────────────┐
│         pipeline.zig         │  ← Orchestrates the full flow
├─────────────────────────────┤
│                             │
│  1. geometry.zig            │  ← SIMD Vec3, distances
│  2. predicates.zig          │  ← Robust geometric predicates
│  3. delaunay.zig            │  ← Bowyer-Watson 3D Delaunay
│  4. voronoi.zig             │  ← Dual: Delaunay → alpha spheres
│  5. clustering.zig          │  ← Hierarchical single-linkage
│  6. pocket.zig              │  ← Pocket assignment & refinement
│  7. descriptors.zig         │  ← Volume, hydrophobicity, etc.
│  8. scoring.zig             │  ← Drug score & ranking
│                             │
└─────────────────────────────┘
         │
    allocators.zig  ← Arena + MemoryPool
```

### Approach: Bottom-Up Module Build

Build and test each module independently from the bottom up, following the zsasa pattern.

### Key Design Decisions

1. **SoA (Struct of Arrays)** for atom data — SIMD-efficient memory layout
2. **comptime generics** for f32/f64 precision switching
3. **Arena allocators** for run lifetime + pocket arena for temp computation
4. **No global state** — all state is passed explicitly
5. **Pure Zig Delaunay** — Bowyer-Watson 3D with Shewchuk robust predicates
6. **JSON I/O** — Python preprocessing with gemmi for PDB/mmCIF

## Data Structures

### AtomData (SoA layout)

```zig
pub const AtomData = struct {
    x: []f64,
    y: []f64,
    z: []f64,
    vdw_radius: []f64,
    bfactor: []f64,
    atom_name: []FixedString4,
    residue_name: []FixedString5,
    chain_id: []FixedString4,
    residue_num: []i32,
    element: []u8,           // atomic number
    is_polar: []bool,
};
```

### AlphaSphere

```zig
pub const AlphaSphere = struct {
    center: [3]f64,          // Voronoi vertex coordinates
    radius: f64,             // sphere radius
    neighbor_atoms: [4]u32,  // indices of 4 contacting atoms
    is_apolar: bool,
};
```

### Pocket

```zig
pub const Pocket = struct {
    spheres: []u32,          // AlphaSphere indices
    score: f64,
    center: [3]f64,
    descriptors: ?Descriptors,
};
```

### Descriptors (dpocket)

```zig
pub const Descriptors = struct {
    volume: f64,
    surface_area: f64,
    mean_alpha_radius: f64,
    hydrophobicity_score: f64,
    polarity_score: f64,
    charge_score: i32,
    drug_score: f64,
    aa_composition: [20]u32,
};
```

### JSON Input Format

```json
{
  "atoms": {
    "x": [1.23, 4.56],
    "y": [7.89, 0.12],
    "z": [3.45, 6.78],
    "vdw_radius": [1.7, 1.55],
    "bfactor": [15.2, 22.1],
    "atom_name": ["CA", "CB"],
    "residue_name": ["ALA", "GLY"],
    "chain_id": ["A", "A"],
    "residue_num": [1, 1],
    "element": [6, 6]
  }
}
```

## Module Responsibilities

| Module | Input | Output | fpocket equivalent |
|--------|-------|--------|--------------------|
| `geometry.zig` | Vec3 pairs | distances, SIMD ops | calc.c |
| `predicates.zig` | point coordinates | orientation/insphere tests | (QHull internal) |
| `delaunay.zig` | atom coords | tetrahedra list | qhull (replaced) |
| `voronoi.zig` | tetrahedra + atoms | AlphaSphere[] | voronoi.c |
| `neighbor.zig` | atom coords | spatial index | neighbor.c |
| `clustering.zig` | AlphaSphere[] | cluster assignments | clusterlib.c |
| `pocket.zig` | clusters + spheres | Pocket[] | pocket.c, cluster.c |
| `descriptors.zig` | Pocket + atoms | Descriptors | descriptors.c |
| `scoring.zig` | Descriptors | ranked Pocket[] | pscoring.c |
| `amino_acid.zig` | residue name | properties | aa.c |
| `periodic_table.zig` | element | vdW radius, etc. | pertable.c |
| `pipeline.zig` | AtomData | ranked Pocket[] | fpocket.c |
| `io/json_reader.zig` | JSON bytes | AtomData | rpdb.c (replaced) |
| `io/json_writer.zig` | Pocket[] | JSON bytes | fpout.c (replaced) |

## Core Algorithms

### Delaunay Triangulation (Bowyer-Watson 3D)

1. Create super-tetrahedron encompassing all points
2. Insert points one by one:
   - Find tetrahedra whose circumsphere contains the new point
   - Remove them, creating a "cavity"
   - Connect cavity boundary triangles to new point
3. Remove tetrahedra connected to super-tetrahedron vertices

**Numerical stability**: Use Shewchuk's exact arithmetic predicates for orient3d and insphere tests. Port to Zig with adaptive precision.

**Expected scale**: 1000-5000 atoms → 6000-35000 tetrahedra.

### Voronoi Vertex Extraction

Dual of Delaunay:
- Circumcenter of each tetrahedron = Voronoi vertex
- Circumradius = alpha sphere radius
- Filter: 3.4 Å ≤ radius ≤ 6.2 Å (fpocket defaults)
- Polarity: apolar if ≥3 of 4 contacting atoms are apolar

### Hierarchical Clustering (Single Linkage)

- Compute pairwise distance matrix (SIMD-parallelized)
- Agglomerative clustering with threshold 2.4 Å
- O(n²) distance matrix + O(n²) merge loop
- n = 500-2000 alpha spheres (typical protein)

### Volume Calculation (Monte Carlo)

- Random sampling within pocket bounding box
- Count points inside alpha sphere union
- 300 iterations (fpocket default), Zig PRNG

### Drug Score

Linear combination of normalized descriptors:
- Hydrophobicity (+), Polarity (-), Size (+), Density (+), Flexibility (-)

## Memory Management

| Data | Allocator | Rationale |
|------|-----------|-----------|
| Parsed atom data | run arena | Lives entire run |
| Alpha spheres | run arena or MemoryPool | Same-size objects |
| Pocket candidates | run arena | Needed for output |
| Distance matrix | pocket arena | O(n²), reset between passes |
| MC sample points | pocket arena | Temporary, large |
| String temporaries | FixedBufferAllocator | Bounded size, stack |

Debug builds use DebugAllocator for leak detection.

## SIMD Strategy

- `@Vector(4, f64)` for 3D coordinates (4th lane = padding)
- 4-wide batched distance calculations in clustering inner loops
- `inline` on all distance primitives
- Parallel distance matrix construction via `std.Thread.Pool`

## Build Phases (Implementation Order)

| Phase | Module | Testability |
|-------|--------|-------------|
| 1 | `types.zig` + `geometry.zig` | Unit: distance accuracy |
| 2 | `predicates.zig` | Unit: robust predicate correctness |
| 3 | `delaunay.zig` | Test: known point sets |
| 4 | `voronoi.zig` | Test: compare with fpocket output |
| 5 | `clustering.zig` | Test: known cluster reproduction |
| 6 | `pocket.zig` + `neighbor.zig` | Test: compare with fpocket |
| 7 | `descriptors.zig` + `scoring.zig` | Test: compare with fpocket |
| 8 | `io/` + `pipeline.zig` + `main.zig` | E2E: JSON → pipeline → JSON |

## Testing Strategy

### Layer 1: Unit Tests
- Analytic results for small inputs
- SIMD vs scalar consistency
- Robust predicate sign correctness

### Layer 2: Cross-validation with fpocket
- Run fpocket on reference PDB files, save intermediate results
- Compare zpocket output at each stage
- Top 3-5 pocket ranking agreement

### Layer 3: Fuzz Tests
- Distance matrix symmetry with random coordinates
- Delaunay empty-sphere property
- Clustering symmetry and idempotency

### Benchmarks
- Standard benchmark: 1tqn.pdb (225 residues)
- fpocket execution time comparison
- SIMD on/off comparison
- Thread scaling

## Project Structure

```
zpocket/
├── build.zig
├── build.zig.zon
├── src/
│   ├── root.zig
│   ├── main.zig
│   ├── types.zig
│   ├── geometry.zig
│   ├── predicates.zig
│   ├── delaunay.zig
│   ├── voronoi.zig
│   ├── neighbor.zig
│   ├── clustering.zig
│   ├── pocket.zig
│   ├── descriptors.zig
│   ├── scoring.zig
│   ├── amino_acid.zig
│   ├── periodic_table.zig
│   ├── pipeline.zig
│   ├── allocators.zig
│   └── io/
│       ├── json_reader.zig
│       └── json_writer.zig
├── bench/
│   └── main.zig
├── scripts/
│   └── pdb_to_json.py
├── test_data/
│   ├── fixtures/
│   └── reference/
├── plans/
├── docs/
│   └── plans/
├── CLAUDE.md
├── README.md
└── CHANGELOG.md
```

## References

- fpocket source: github.com/Discngine/fpocket
- zsasa (sister project): ../freesasa-zig
- Bowyer-Watson algorithm: Bowyer (1981), Watson (1981)
- Shewchuk predicates: "Adaptive Precision Floating-Point Arithmetic" (1997)
- fpocket paper: Le Guilloux et al., BMC Bioinformatics (2009)

---
- [x] **DONE** - Design approved and implemented (v0.1.0)
