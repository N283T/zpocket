# Remaining Parity Gaps with fpocket

Date: 2026-02-25

## Status

With fpocket verification patches applied (3 bug fixes), pocket counts match
exactly across all 15 test structures:

- 5 mini_bench: 1, 4, 15, 52, 151
- 10 mdpocket test: 14, 18, 20, 22, 21, 18, 18, 17, 14, 18

All non-volume descriptors match within 0.001 on rank-aligned pockets.

Note: counts differ from unpatched fpocket on structures affected by the
min_bfactor bug (e.g. 3pa4: patched=22, unpatched=23; 5opu: patched=14,
unpatched=17). The patched values are biologically correct.

One remaining gap is documented below.

---

## 1. fpocket Bugs Fixed in Verification Patches

Three fpocket bugs were identified and fixed. See `fpocket-verification-patches-README.md`
for details and `fpocket-verification.patch` to apply.

**Bug #1: stdio buffer flush** (`voronoi.c`)

fpocket's `load_vvertices()` calls `run_qvoronoi()` which writes to
`FILE *ftmp`, then `fill_vvertices()` re-opens the same file by path
before `fclose(ftmp)` flushes the stdio buffer. This loses ~126 Delaunay
facets. Fix: add `fflush(ftmp)` after `run_qvoronoi()`.

**Bug #2: missing `nvert<=1` guard** (`descriptors.c`)

For 1-sphere pockets, `as_density = 0/0 = nan` and `as_max_dst = -1`
(sentinel). These poison normalization min/max for ALL pockets.
Fix: extend `nvert==0` guard to `nvert<=1`.

**Bug #3: min_bfactor = 0.0 initialization** (`rpdb.c`)

`min_bfactor` initialized to 0.0, never updated for positive B-factors.
Inflates `bf_range_quarter = (max - 0) / 4` in the B-factor heterogeneity
filter, making it too permissive. Fix: initialize to `FLT_MAX`.

zpocket implements the correct behavior for all three.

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

### Priority

None. No impact on ranking or biological interpretation.

---

## Summary

| Gap | Impact on ranking | Priority | Status |
|-----|-------------------|----------|--------|
| fpocket bugs (3) | Rank 16+ swaps (unpatched) | None | Fixed in verification patches; zpocket correct |
| MC Volume noise | None | None | Accepted (different RNG) |
