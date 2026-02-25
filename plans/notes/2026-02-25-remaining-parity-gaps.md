# Remaining Parity Gaps with fpocket

Date: 2026-02-25

## Status

Pocket counts match exactly across all 5 benchmarks (1, 4, 15, 52, 151).
All non-volume descriptors match within 0.001 on rank-aligned pockets.
Top ~15 pockets rank identically on all structures.

Two remaining issues are documented below.

---

## 1. Pre-Normalization Pocket Count Mismatch

### Symptom

The number of pockets BEFORE the drop-low-quality filter differs slightly:

| Structure | zpocket | fpocket | delta |
|-----------|---------|---------|-------|
| tiny      | 25      | 23      | +2    |
| small     | 76      | 76      | 0     |
| medium    | 312     | 311     | +1    |
| large     | ?       | ?       | ~1-2  |

Final (post-filter) counts match exactly, but the pre-filter set affects
min-max normalization of `nas_norm` (number of alpha spheres, normalized).

### Impact on Ranking

- `nas_norm` is used in `pocketScore` with coefficient 0.48461469.
- A different min/max changes normalization by O(0.001) for low-scoring pockets.
- Causes rank swaps starting around rank 16 on large.pdb (score diff ~0.003).
- Top ~15 pockets are unaffected.
- MC Volume noise does NOT affect ranking (volume is not in scoring formula).

### Root Cause (INVESTIGATED): fpocket stdio Buffer Flush Bug

See `plans/notes/2026-02-25-pre-norm-pocket-count-investigation.md` for full analysis.

fpocket's `load_vvertices()` in `voronoi.c` has a stdio buffer flush bug:
`run_qvoronoi()` writes output to `FILE* ftmp`, but `fill_vvertices()` re-opens the
same file path to read it **before** `fclose(ftmp)` flushes the buffer. This causes
~126 lines (~126 Delaunay facets) to be missing from the output.

**zpocket is correct.** Standalone `qdelaunay Qt` and `qvoronoi p i Pp Qz Qt` both
produce 673 tetrahedra on tiny.pdb, matching zpocket's Quickhull4D exactly.
fpocket only reads 547 due to the unflushed buffer.

- 8 of the 126 missing tetrahedra produce alpha spheres passing all filters
- These 8 missing spheres cause fpocket to have fewer pre-normalization pockets
- Adding `fflush(ftmp)` after `run_qvoronoi()` in fpocket would fix the bug

### Resolution

**zpocket is correct; fpocket has a bug.** No changes needed in zpocket.
A one-line fix (`fflush(ftmp)`) in fpocket's `voronoi.c` would eliminate the
difference. This could be submitted as a PR to fpocket.

### Priority

Low. Documented and understood. The difference only affects low-scoring pockets
(rank 16+) and disappears after final filtering.

---

## 2. MC Volume Stochastic Difference

### Symptom

MC volume estimates differ by ~1-5% relative error between zpocket and fpocket.

Examples (tiny.pdb Pocket 1): zpocket=219, fpocket=222.
Examples (medium.pdb Pocket 5): zpocket=823, fpocket=781.

### Impact on Ranking

**None.** MC volume (`descriptors.volume`) is NOT used in either `pocketScore`
or `drugScore`. Only `convex_hull_volume` (deterministic) is used in scoring.
MC volume is stored as a descriptor for reporting purposes only.

### Root Cause

Different random number generators:
- fpocket: `rand()` seeded by `time(NULL)` (non-deterministic, C stdlib).
- zpocket: Xoshiro256** seeded with constant 42 (deterministic).

Algorithm is identical: -1.6 correction, 100 reps x 300 samples, averaged.
Expected value matches; actual values differ due to different random sequences.

Statistical analysis: for 30,000 total samples and typical fill ratio p~0.1-0.2,
the standard error of comparing two independent MC estimates is ~2-4% (1 sigma).
Observed differences are within 2 sigma.

### Possible Improvements

- Not worth fixing for parity (different RNG, same expected value).
- Could increase `mc_iterations` for lower variance (e.g., 3000 -> ~0.5% SE),
  but this is 10x slower and fpocket uses 300.
- Could replicate C `rand()` with same seed, but fpocket's seed is `time(NULL)`
  so exact matching is impossible anyway.

### Priority

None. No impact on ranking or biological interpretation.

---

## Summary

| Gap | Impact on ranking | Priority | Status |
|-----|-------------------|----------|--------|
| Pre-norm pocket count | Rank 16+ swaps | Low | Investigated: fpocket buffer flush bug, zpocket is correct |
| MC Volume noise | None | None | Accepted (different RNG) |
