# Remaining Parity Gaps with fpocket

Date: 2026-02-25

## Status

Pocket counts match exactly across all 5 mini_bench structures (1, 4, 15, 52, 151)
and all 10 fpocket mdpocket test structures (14, 18, 20, 23, 21, 18, 18, 17, 15, 18).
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

### Root Cause: fpocket Bugs (Not Delaunay Differences)

Two fpocket bugs contribute to the mismatch:

**Bug #1: stdio buffer flush** (`voronoi.c`)

fpocket's `load_vvertices()` calls `run_qvoronoi()` which writes to
`FILE *ftmp`, then `fill_vvertices()` re-opens the same file by path
before `fclose(ftmp)` flushes the stdio buffer. This loses ~126 Delaunay
facets (the tail of qvoronoi's output still in the write buffer).

- Standalone `qdelaunay Qt` produces 673 tetrahedra on tiny.pdb
- zpocket's 4D Quickhull produces 673 tetrahedra (exact match)
- fpocket only reads 547 tetrahedra (126 missing due to unflushed buffer)
- Fix: add `fflush(ftmp)` after `run_qvoronoi()` (1 line)

See `fpocket-issue-fflush-bug.md` for full write-up.

**Bug #2: missing `nvert<=1` guard** (`descriptors.c`)

For 1-sphere pockets, `as_density = 0/0 = nan` and `as_max_dst = -1`
(sentinel). These poison normalization min/max in `set_normalized_descriptors()`.

- `as_density_norm = nan` for all pockets (nan poisons all comparisons)
- `as_max_dst_norm` ~2.5% off (sentinel -1 stretches range)

See `fpocket-verification-guide.md` for full trace.

### Resolution

**zpocket is correct; fpocket has bugs.** No changes needed in zpocket.
Verification patches: `fpocket-verification.patch` (2 fixes, can be applied
with `git am`).

### Priority

None for zpocket. Both issues are fpocket bugs. zpocket matches standalone
qhull exactly and handles edge cases correctly.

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

### Priority

None. No impact on ranking or biological interpretation.

---

## Summary

| Gap | Impact on ranking | Priority | Status |
|-----|-------------------|----------|--------|
| Pre-norm pocket count | Rank 16+ swaps | None | fpocket bugs (fflush + nvert<=1), zpocket correct |
| MC Volume noise | None | None | Accepted (different RNG) |
