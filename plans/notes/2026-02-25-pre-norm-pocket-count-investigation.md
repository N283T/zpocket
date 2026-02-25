# Pre-Normalization Pocket Count Investigation

Date: 2026-02-25

## Goal

Identify why zpocket produces 1-2 more pre-normalization pockets than fpocket on
some structures, despite final pocket counts matching exactly.

## Key Finding: fpocket stdio Buffer Flush Bug

The root cause is a **stdio buffer flush bug in fpocket**, NOT an inherent Delaunay
difference. zpocket's Quickhull4D produces **identical tetrahedra** to standalone qhull.

### tiny.pdb Results

| Metric | zpocket | fpocket | standalone qhull |
|--------|---------|---------|------------------|
| Delaunay tetrahedra (total) | 673 | 673 (reported) | 673 |
| Tetrahedra actually read | **673** | **547** | 673 |
| Alpha spheres (after all filters) | **104** | **96** | — |
| Missing tetrahedra | 0 | **126** | 0 |

All 96 fpocket spheres match zpocket exactly (center + radius within 1e-4).
zpocket has 8 extra spheres from 8 of its 126 "extra" tetrahedra.

### The Bug

In fpocket's `voronoi.c`, function `load_vvertices()`:

```c
// voronoi.c:138
run_qvoronoi(fvoro, ftmp);   // writes to FILE* ftmp — no flush!

// voronoi.c:149-152
fill_vvertices(lvvert, tmpn2, ...);  // re-opens tmpn2 by PATH, reads file

// voronoi.c:161
fclose(ftmp);                 // flush happens HERE — too late
```

`run_qvoronoi()` writes qvoronoi output to `ftmp` via `qh_produce_output()`, but
never calls `fflush()`. When `fill_vvertices()` re-opens the same file path to read
it, ~126 lines are still sitting in the C stdio buffer and haven't been written to disk.

**Evidence**:
- File captured before `fill_vvertices` reads it: **1223 lines** (truncated)
- File captured after `fclose(ftmp)`: **1349 lines** (complete)
- Difference: **126 lines** — exactly the 126 missing facets

### zpocket Matches Standalone qhull Exactly

Standalone `qdelaunay Qt` with the same 122 input atoms produces **673 tetrahedra**,
matching zpocket's Quickhull4D perfectly. Standalone `qvoronoi p i Pp Qz Qt` also
produces 673/673 vertices and facets.

The initial hypothesis that zpocket had "extra tetrahedra from cospherical degeneracy"
was wrong. zpocket produces the correct result; fpocket is losing tetrahedra due to
the buffer flush bug.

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

8 of the 126 missing tetrahedra would produce alpha spheres that pass all filters.
These 8 missing spheres cause fpocket to have fewer pre-normalization pockets.

After normalization, scoring, and the `dropSmallNpolarPockets` filter, the difference
is eliminated, producing matching final pocket counts.

## Fix (for fpocket)

Add `fflush(ftmp)` after `run_qvoronoi()` and before `fill_vvertices()`:

```c
run_qvoronoi(fvoro, ftmp);
fflush(ftmp);                 // <-- fix: flush buffer before reading
int status = M_VORONOI_SUCCESS;
```

This would make fpocket produce 673 tetrahedra → ~104 alpha spheres → matching
zpocket exactly.

## Conclusion

The pre-normalization pocket count difference is caused by an **fpocket bug**, not
an inherent algorithmic difference. zpocket's implementation is correct and matches
standalone qhull exactly.

**For zpocket**: No changes needed. zpocket produces the correct result.

**For fpocket**: A one-line `fflush(ftmp)` fix would eliminate the difference.
This could be submitted as a PR to the fpocket repository.

---
- [x] **DONE** - Investigation complete
