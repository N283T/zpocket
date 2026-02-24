# Replace Bowyer-Watson Delaunay with 4D Quickhull

## Context

After fixing the union-find bug and f32 precision mismatch, zpocket matches fpocket exactly on 4/5 test structures. The remaining difference (huge.pdb: 152 vs 151 pockets) is caused by zpocket's Bowyer-Watson Delaunay producing a different triangulation than qhull for degenerate cases (5+ co-spherical points). The user requested a pure Zig reimplementation of qhull's Quickhull algorithm to eliminate this difference.

**Goal**: Replace `src/delaunay.zig` (Bowyer-Watson) with a 4D Quickhull approach that matches qhull's Delaunay output, achieving huge.pdb = 151 pockets (exact match with fpocket).

**Approach**: 3D Delaunay via 4D convex hull — lift points to paraboloid `(x,y,z) -> (x,y,z, x^2+y^2+z^2)`, compute 4D convex hull with Quickhull, extract lower envelope as Delaunay tetrahedra.

---

## File Structure

| File | Action | Purpose |
|------|--------|---------|
| `src/quickhull4d.zig` | **Create** (~800-1200 lines) | Core 4D Quickhull convex hull engine |
| `src/delaunay.zig` | **Replace** (~300-400 lines) | 4D lift + lower-envelope extraction wrapper |
| `src/root.zig` | **Modify** (1 line) | Add `quickhull4d` module export |

**Unchanged**: `geometry.zig`, `voronoi.zig`, `pipeline.zig`, `types.zig` — the `DelaunayResult` interface is preserved.

---

## Phase 1: Core 4D Quickhull Engine (`src/quickhull4d.zig`)

### Data Structures

```zig
const Vec4 = [4]f64;

const Facet = struct {
    vertices: [4]u32,        // 4 vertex indices (simplex in 4D)
    normal: Vec4,            // outward-pointing normal
    offset: f64,             // hyperplane: dot(normal, x) + offset = 0
    neighbors: [4]u32,       // neighbor facet across each ridge
    furthest_point: u32,     // furthest outside point (or NO_INDEX)
    furthest_dist: f64,      // distance to furthest point
    outside_count: u32,      // number of points in outside set
    outside_start: u32,      // start index in shared outside buffer
    visible: bool,           // marked visible during addpoint
    deleted: bool,           // marked for deletion
    is_simplicial: bool,     // true if exactly 4 vertices (not merged)
};
```

Key: Ridges are implicit — `facet.neighbors[i]` is the facet across the ridge formed by all vertices except `vertices[i]`.

### Algorithm Steps

**1. Initial Simplex** (`buildInitialSimplex`)
- Find extreme points along each of 4 axes (up to 8 candidates)
- Select 5 points maximizing volume: v0-v1 (max distance), v2 (furthest from line), v3 (furthest from plane), v4 (furthest from hyperplane)
- Build 5 initial facets (faces of the 4-simplex)
- Orient normals outward (away from centroid)

**2. Partition Points** (`partitionAll`)
- For each non-vertex point, compute `dist = dot(normal, point) + offset` for each active facet
- Assign to facet with maximum positive distance (above the facet)
- Track furthest point per facet

**3. Main Loop** (`buildHull`)
```
while (nextFacetWithOutsidePoints()) |facet| {
    point = facet.furthest_point;
    visible_set = findVisibleFacets(facet, point);  // BFS
    horizon = findHorizon(visible_set);              // boundary ridges
    new_facets = buildCone(point, horizon);          // connect point to horizon
    redistributeOutside(visible_set, new_facets);    // reassign outside points
    markDeleted(visible_set);
}
```

**4. Hyperplane Computation** (`computeHyperplane`)
- Given 4 points in 4D, compute normal via 3x4 matrix cofactor expansion
- Offset = -dot(normal, v0)
- Orient: if dot(normal, interior_point) + offset > 0, flip normal

**5. Visible Facet Search** (`findVisibleFacets`)
- BFS from starting facet
- A facet is visible if `dot(normal, point) + offset > -tolerance`
- Follow neighbors, stop at non-visible boundary

**6. Horizon Detection** (`findHorizon`)
- For each visible facet, check each neighbor
- If neighbor is NOT visible, the shared ridge is a horizon ridge
- Collect as (visible_facet_idx, ridge_position) pairs

**7. Cone Construction** (`buildCone`)
- For each horizon ridge: create new facet from ridge vertices + new point
- Connect new facets to their non-visible neighbors
- Connect new facets to each other along shared ridges

### Precision Constants

Match qhull's model:
```zig
const EPSILON = std.math.floatEps(f64);  // 2^-52
fn distRound(max_coord: f64) f64 {
    return EPSILON * 4.0 * max_coord;  // dim=4
}
```

### Degeneracy Handling

After hull construction:
1. Check adjacent facet pairs for near-coplanarity (angle within tolerance)
2. Merge nearly-coplanar facets into non-simplicial facets (>4 vertices)
3. This matches qhull's `MERGEexact` behavior for Delaunay

---

## Phase 2: Delaunay Wrapper (`src/delaunay.zig`)

Replace existing Bowyer-Watson implementation with a thin wrapper:

### 4D Lift
```zig
fn liftTo4D(points: []const Vec3) []Vec4 {
    // (x, y, z) -> (x, y, z, x*x + y*y + z*z)
}
```

### Last-Coordinate Scaling (matching `qh_scalelast`)
```zig
fn scaleLast(lifted: []Vec4, max_coord: f64) void {
    // Scale w-coordinate to [0, max_coord] range
    // Reduces numerical issues from w being much larger than x,y,z
}
```

### Point at Infinity (Qz option)
```zig
fn addPointAtInfinity(lifted: *ArrayList(Vec4)) void {
    // Append (0, 0, 0, very_large_w) to help with edge cases
}
```

### Qt Triangulation
```zig
fn triangulateMergedFacet(facet: Facet) []Facet {
    // Fan triangulation from one apex vertex
    // Split non-simplicial facet (>4 vertices) into simplicial sub-facets
}
```

### Lower Envelope Extraction
```zig
fn extractDelaunayTetrahedra(facets: []const Facet, infinity_idx: ?u32) []Tetrahedron {
    // Lower envelope: facets where normal[3] < 0 (w-component negative)
    // Filter out tetrahedra referencing the infinity point
}
```

### Public API (UNCHANGED)
```zig
pub fn triangulate(allocator: Allocator, points: []const Vec3) !DelaunayResult {
    // 1. Lift to 4D
    // 2. Scale last coordinate
    // 3. Add point at infinity (Qz)
    // 4. Compute 4D convex hull (quickhull4d)
    // 5. Merge near-coplanar facets (degeneracy)
    // 6. Triangulate merged facets (Qt)
    // 7. Extract lower envelope
    // 8. Filter infinity-point tetrahedra
    // 9. Return DelaunayResult
}
```

The `Tetrahedron` and `DelaunayResult` types remain identical.

---

## Phase 3: Integration and Validation

### root.zig
Add `pub const quickhull4d = @import("quickhull4d.zig");` and add to test block.

### Tests

**quickhull4d.zig tests:**
1. Hyperplane normal computation — known 4D points
2. Initial simplex construction — 6+ points in 4D
3. Visibility check — point above/below facet
4. Full 4D convex hull — small point set, verify all points inside hull
5. Merge detection — nearly-coplanar facets identified

**delaunay.zig tests (preserve ALL existing + add new):**
1. All existing tests must pass (4 points, 5 points, cube, random 30, coplanar, etc.)
2. `verifyDelaunayProperty` helper continues to be the definitive correctness check
3. New: co-spherical point set with known qhull output

### Cross-validation
```bash
zig build test                                          # All tests pass
zig build -Doptimize=ReleaseFast
./zig-out/bin/zpocket test_data/mini_bench/tiny.pdb     # Expect: 1 pocket
./zig-out/bin/zpocket test_data/mini_bench/small.pdb    # Expect: 4 pockets
./zig-out/bin/zpocket test_data/mini_bench/medium.pdb   # Expect: 15 pockets
./zig-out/bin/zpocket test_data/mini_bench/large.pdb    # Expect: 52 pockets
./zig-out/bin/zpocket test_data/mini_bench/huge.pdb     # Expect: 151 pockets (was 152)
```

---

## Reference Files

| File | Purpose |
|------|---------|
| `$(ghq root)/github.com/qhull/qhull/src/libqhull_r/libqhull_r.c` | Main Quickhull algorithm (`qh_buildhull`, `qh_addpoint`) |
| `$(ghq root)/github.com/qhull/qhull/src/libqhull_r/geom2_r.c` | `qh_setdelaunay()` (4D lift), `qh_scalelast()` |
| `$(ghq root)/github.com/qhull/qhull/src/libqhull_r/poly2_r.c` | Facet/ridge/vertex operations |
| `$(ghq root)/github.com/qhull/qhull/src/libqhull_r/merge_r.c` | Facet merging for degeneracies |
| `src/delaunay.zig` | Current Bowyer-Watson (to be replaced) |
| `src/geometry.zig` | Vec3 type, predicates (unchanged) |

---

## Risks and Mitigations

| Risk | Mitigation |
|------|------------|
| Merge tolerance mismatch → different triangulation | Start with qhull's exact tolerance formula; iterate comparing tet counts on test structures |
| Performance regression for small inputs | Quickhull is O(n log n) avg vs BW's O(n^2); should be faster for large inputs |
| 4D numerical instability | Use qhull's precision model; verify with existing `verifyDelaunayProperty` |
| Scope creep (full qhull reimplementation) | Only implement: initial simplex, main loop, merge, Qt triangulate, lower envelope — NO general N-dimensional support |

---

- [ ] **DONE** - Plan complete
