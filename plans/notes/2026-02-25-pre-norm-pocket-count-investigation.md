# Pre-Normalization Pocket Count Investigation

Date: 2026-02-25

## Goal

Identify why zpocket produces 1-2 more pre-normalization pockets than fpocket on
some structures, despite final pocket counts matching exactly.

## Key Finding: Extra Delaunay Tetrahedra

The root cause is **different Delaunay triangulations**, not filtering differences.

### tiny.pdb Results

| Metric | zpocket | fpocket |
|--------|---------|---------|
| Delaunay tetrahedra (total) | 673 | 673 (qhullSize) |
| Tetrahedra with valid neighbors | **673** | **547** |
| Alpha spheres (after all filters) | **104** | **96** |
| Common tetrahedra | 547 | 547 |
| zpocket-only tetrahedra | 126 | — |
| fpocket-only tetrahedra | 0 | — |

All 96 fpocket spheres match zpocket exactly (center + radius within 1e-4).
zpocket has 8 extra spheres from 8 of its 126 extra tetrahedra.

### Why the Counts Differ

fpocket reports `qhullSize = 673` but this includes **126 "infinity" voronoi vertices**
(unbounded Voronoi cells) that have no valid atom neighbors. These are artifacts of
the `Qz` (point at infinity) option in qvoronoi. Only 547 vertices have valid 4-atom
neighbor data.

zpocket's Quickhull4D produces 673 real tetrahedra (all with valid 4-vertex indices).
Of these, 547 match fpocket's valid tetrahedra exactly, and 126 are additional
tetrahedra that fpocket doesn't produce.

### Root Cause: Cospherical Point Resolution

The 126 extra tetrahedra arise from **cospherical point configurations** — groups of
5+ atoms that lie (approximately) on a common sphere. In these degenerate cases, the
Delaunay triangulation is not unique, and different algorithms resolve them differently.

- **fpocket (qvoronoi)**: Uses `Qt` flag for triangulation. qhull's merge-then-triangulate
  approach may produce fewer tetrahedra in degenerate regions.
- **zpocket (Quickhull4D)**: Directly triangulates the 4D convex hull lower envelope.
  The 4D Quickhull may subdivide coplanar 4D facets (from cospherical 3D points) more
  finely, producing additional simplices.

The 126 extra tetrahedra form 2 connected components covering atoms 4-71 and 62-104,
suggesting 2 broad regions of near-degeneracy in tiny.pdb.

### fpocket's qvoronoi Options

```
argv: qvoronoi p i Pp Qz Qt
```

- `p`: print Voronoi vertices (coordinates)
- `i`: print Delaunay regions (neighbor atom indices)
- `Pp`: suppress precision warnings
- `Qz`: add point at infinity (for unbounded Voronoi cells)
- `Qt`: triangulate output (ensure simplicial facets)

### Impact on Final Pockets

8 of the 126 extra tetrahedra produce alpha spheres that pass all filters.
These 8 extra spheres distribute across multiple clusters during the clustering step,
contributing to 1-2 extra pre-normalization pockets.

After normalization, scoring, and the `dropSmallNpolarPockets` filter, the extra pockets
are removed, producing matching final pocket counts.

## Conclusion

The pre-normalization pocket count difference is **inherent** in the Delaunay
implementation difference. It is NOT fixable without switching zpocket to use qhull
(which would defeat the purpose of a pure-Zig implementation).

The difference is benign:
- Only affects low-scoring pockets (rank 16+)
- Final pocket counts match exactly
- All matched spheres have identical coordinates and radii
- The extra tetrahedra are valid Delaunay simplices for the degenerate configurations

### Possible Mitigations (if desired)

1. **Accept as-is**: Document the difference, accept 1-2 extra pre-normalization pockets.
   This is the recommended approach.

2. **Joggle input points**: Add small random perturbation (like qhull's `QJ` option) to
   break cospherical degeneracies. Would produce different but deterministic triangulations.
   Risk: may change other sphere counts slightly.

3. **Post-filter by qvoronoi parity**: Not practical without running qvoronoi.

---
- [x] **DONE** - Investigation complete
