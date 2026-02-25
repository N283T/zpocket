# fpocket Issue: Missing `fflush()` in `load_vvertices()` causes silent loss of Voronoi vertices

## Title

`load_vvertices()` reads qvoronoi output before stdio buffer is flushed — silently loses ~10% of Delaunay facets

## Body

### Summary

In [`src/voronoi.c`](https://github.com/Discngine/fpocket/blob/master/src/voronoi.c), `load_vvertices()` calls `run_qvoronoi()` which writes output to a `FILE *ftmp`. The function then calls `fill_vvertices()` which re-opens the same file **by path** to read it. However, `fclose(ftmp)` — which flushes the stdio buffer to disk — happens **after** `fill_vvertices()` has already read the file. This means data still in the stdio buffer is silently lost.

### Location

https://github.com/Discngine/fpocket/blob/master/src/voronoi.c#L138-L155

```c
run_qvoronoi(fvoro, ftmp);              // writes to FILE *ftmp (no flush)
int status = M_VORONOI_SUCCESS;

if (status == M_VORONOI_SUCCESS)
{
    if (j == 0)
    {
        fill_vvertices(lvvert, tmpn2, pdb->latoms, pdb->natoms,
                       params, xshift, yshift, zshift, pdb->avg_bfactor, pdb);
        // ^^^ re-opens tmpn2 by path — reads truncated file
    }
    // ...
}
//        printf("nverts : %d\n", lvvert->nvert);
fclose(fvoro);
fclose(ftmp);    // <-- buffer flushed here, AFTER fill_vvertices already read
```

### Cause

C stdio buffers writes in memory (typically 4096 or 8192 bytes). `run_qvoronoi()` calls [`qh_produce_output()`](https://github.com/Discngine/fpocket/blob/master/src/qhull/src/qvoronoi/qvoronoi.c) which writes to `ftmp`, but does not call `fflush()` before returning. When `fill_vvertices()` opens the same file path with a new `FILE *`, it sees only what has been physically written to disk — the tail of the output is still sitting in the first `FILE *`'s buffer.

Note that `fvoro` (the input file) is correctly handled — it has `fflush(fvoro)` before `rewind(fvoro)` on [line 134](https://github.com/Discngine/fpocket/blob/master/src/voronoi.c#L134). The same treatment is missing for `ftmp`.

### Reproduction

Using AlphaFold prediction for Protein YtgA ([UniProt P0DSH8](https://www.uniprot.org/uniprot/P0DSH8), 16 residues, 122 heavy atoms):

**Without fix** (current code):
```
nvert = 96   (Voronoi vertices / alpha spheres loaded)
```

**With `fflush(ftmp)` added after `run_qvoronoi()`:**
```
nvert = 104  (Voronoi vertices / alpha spheres loaded)
```

**Standalone qvoronoi** (same input, same options `p i Pp Qz Qt`):
```
673 Voronoi vertices, 673 Delaunay facets  (complete output)
```

The unflushed buffer contains ~126 lines of qvoronoi output (Delaunay facet neighbor indices in the `i` section). These 126 missing facets result in 8 fewer alpha spheres passing through the radius/equidistance filters, which propagates to 1-2 fewer pockets before the final quality filter.

The data loss scales with structure size — larger proteins with more atoms are likely to lose more facets.

### Impact

- Silent loss of valid Delaunay tetrahedra (and their corresponding Voronoi vertices)
- Fewer alpha spheres detected, leading to fewer pre-normalization pockets
- Affects `nas_norm` (min-max normalization of alpha sphere count), which is used in pocket scoring with weight 0.48
- On small proteins this causes 1-2 missing pockets; on larger structures the effect may be greater
- Final pocket counts are often unaffected (the missing pockets tend to be low-scoring), but the normalization difference can cause rank swaps among mid-ranked pockets

### Fix

Add `fflush(ftmp)` after `run_qvoronoi()` returns, before `fill_vvertices()` reads the file:

```c
run_qvoronoi(fvoro, ftmp);
fflush(ftmp);                // <-- flush buffer to disk before reading
int status = M_VORONOI_SUCCESS;
```

This is a one-line fix with no side effects. After applying it, the number of loaded Voronoi vertices matches standalone `qvoronoi` output exactly.

### Environment

- fpocket built from `master` branch
- macOS (ARM64), clang
- Tested with qhull as embedded in fpocket's `src/qhull/` (libqhull 2015.2)
