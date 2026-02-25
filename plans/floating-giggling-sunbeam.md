# Investigate Pre-Normalization Pocket Count Mismatch

## Context

zpocket and fpocket produce identical final pocket counts (1, 4, 15, 52, 151) and matching
descriptors, but the **pre-normalization pocket count** differs by 1-2:

| Structure | zpocket | fpocket | delta |
|-----------|---------|---------|-------|
| tiny      | 25      | 23      | +2    |
| small     | 76      | 76      | 0     |
| medium    | 312     | 311     | +1    |

This affects `nas_norm` (min-max normalization), causing rank swaps at rank 16+.
Root cause is likely different Delaunay tetrahedra from numerical precision differences
(zpocket: native 4D Quickhull f64, fpocket: external qvoronoi via temp files).

**Goal**: Identify exactly which alpha spheres differ, trace to source tetrahedra,
and determine if the gap is fixable or inherent.

---

## Approach: Bottom-Up Comparison on tiny.pdb

Use tiny.pdb (delta = +2, smallest test case) for investigation.

### Step 1: Dump alpha spheres from zpocket

Add temporary `std.debug.print` to `pipeline.zig` after `extractAlphaSpheres()` (line 102).
For each sphere, output to stderr:
```
SPHERE <idx> center=<x>,<y>,<z> radius=<r> neighbors=<a0>,<a1>,<a2>,<a3> apolar=<0|1>
```
Sort by (center.x, center.y, center.z) for comparison.

**File**: `src/pipeline.zig` — add debug block after line 104

### Step 2: Dump alpha spheres from fpocket

Add `fprintf(stderr, ...)` in fpocket's `fpocket.c` after `load_vvertices()` returns (line 84).
Loop over `lvert->vertices[0..nvert]` and output same format:
```
SPHERE <idx> center=<x>,<y>,<z> radius=<r> neighbors=<a0>,<a1>,<a2>,<a3> apolar=<type>
```

**File**: `/Users/nagaet/ghq/github.com/Discngine/fpocket/src/fpocket.c` — add debug block after line 105

### Step 3: Run both on tiny.pdb, capture output

```bash
# zpocket
zig build run -- test_data/mini_bench/tiny.pdb 2> /tmp/zp_spheres.txt

# fpocket
cd $(ghq root)/github.com/Discngine/fpocket
make ARCH=MACOSXARM64
bin/fpocket -f $(zpocket_path)/test_data/mini_bench/tiny.pdb 2> /tmp/fp_spheres.txt
```

### Step 4: Compare with Python script

Write `test_data/compare_spheres.py`:
1. Parse both sphere dumps (center, radius, neighbors)
2. Match spheres by (center, radius) with tolerance 1e-4
3. Report:
   - Total sphere count in each
   - Matched spheres
   - Spheres in zpocket only (extras)
   - Spheres in fpocket only (missing from zpocket)
4. For unmatched spheres, show neighbor atom indices

### Step 5: Trace unmatched spheres to tetrahedra

If sphere counts differ:
- Add tetrahedron dump to zpocket (in `voronoi.zig:extractAlphaSpheres`, print each
  tetrahedron's 4 vertex indices before filtering)
- Find which tetrahedra produce the extra spheres
- Check if those tetrahedra involve near-degenerate (coplanar) atoms

If sphere counts match but clustering differs:
- Dump cluster assignments from both
- Check for sphere pairs at exactly the 2.4Å boundary

### Step 6: Analyze root cause and decide fix approach

Possible outcomes:
- **Extra tetrahedra from degenerate configs**: Accept as inherent, or apply joggle/perturbation
- **Different circumcenter precision**: Might be fixable by matching qhull's computation
- **Clustering boundary differences**: Might be fixable with exact distance matching

---

## Files to Modify (temporary debug changes)

| File | Change | Revert after? |
|------|--------|---------------|
| `src/pipeline.zig` | Add stderr sphere dump after line 104 | Yes |
| `fpocket/src/fpocket.c` | Add stderr sphere dump after line 105 | Yes |
| `test_data/compare_spheres.py` | New comparison script | Keep |

---

## Verification

- zpocket sphere dump: `zig build run -- test_data/mini_bench/tiny.pdb 2>&1 | grep SPHERE | wc -l`
- fpocket sphere dump: `bin/fpocket -f tiny.pdb 2>&1 | grep SPHERE | wc -l`
- Compare: `uv run test_data/compare_spheres.py /tmp/zp_spheres.txt /tmp/fp_spheres.txt`

---

- [x] **DONE** - Investigation complete
