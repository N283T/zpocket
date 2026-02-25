# fpocket Verification Patches

## Philosophy

These patches fix bugs in fpocket to produce **biologically correct** output.
zpocket is developed against the patched fpocket as ground truth, not the
unpatched version. The goal is correctness, not bug-for-bug compatibility.

When fpocket has a bug, we fix fpocket (in these patches) and implement the
correct behavior in zpocket. We do NOT replicate fpocket bugs in zpocket.

## Patches

Apply with `git am < fpocket-verification.patch` on fpocket master.

### Patch 1: fflush qvoronoi output buffer (`voronoi.c`)

`run_qvoronoi()` writes to `FILE *ftmp`, but `fill_vvertices()` re-opens the
same path to read before `fclose(ftmp)` flushes the write buffer. This loses
~126 Delaunay facets on small structures.

**Impact**: 1-2 fewer pre-filter alpha spheres, propagating to 1-2 fewer
pre-normalization pockets. Final pocket counts are often unchanged (dropped
by quality filter), but normalization ranges differ slightly.

### Patch 2: nvert<=1 guard (`descriptors.c`)

For single-sphere pockets, `as_density = 0/0 = nan` and `as_max_dst = -1`
(sentinel). These poison min/max normalization for ALL pockets.

**Impact**: `as_density_norm = nan` for every pocket. `as_max_dst_norm` off
by ~2.5% due to sentinel stretching the range.

### Patch 3: min_bfactor initialization (`rpdb.c`, `rpdb.h`)

`min_bfactor` initialized to 0.0, never updated for positive B-factors.
Inflates `bf_range_quarter = (max - 0) / 4`, making the B-factor
heterogeneity filter too permissive.

**Impact**: ~21 fewer bfactor rejections on 3pa4 (out of 13557 tetrahedra),
resulting in 1 extra pocket. Affects structures with high B-factor range.

## Verification

After applying all three patches and rebuilding fpocket:

```bash
cd <fpocket-repo>
git am < fpocket-verification.patch
make ARCH=MACOSXARM64  # or appropriate arch
```

zpocket and patched fpocket produce identical pocket counts on all 15 test
structures (5 mini_bench + 10 mdpocket test data).
