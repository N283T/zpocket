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

### Root Cause

Delaunay triangulation numerical differences:
- zpocket uses native Zig 4D Quickhull (f64 throughout).
- fpocket uses external qvoronoi (qhull) via temp files.
- Floating-point rounding order differs, producing 1-2 extra/missing tetrahedra
  at degenerate or near-degenerate configurations.
- Different tetrahedra -> different alpha spheres -> different clusters ->
  different pre-normalization pocket set.

### Investigation Approach

1. **Identify the extra pockets**: Compare zpocket's pre-normalization pocket
   list (all clusters, before dropLowQualityPockets) with fpocket's.
   Add temporary JSON dump of pre-filter pockets in both.

2. **Trace to alpha spheres**: The extra pockets likely contain alpha spheres
   from tetrahedra that only appear in one implementation. Compare alpha
   sphere lists (center + radius) between zpocket and fpocket.

3. **Trace to tetrahedra**: Find the tetrahedra producing the extra spheres.
   Check if they involve near-degenerate point configurations (coplanar or
   nearly-coplanar atoms). These are the tetrahedra where qhull and Quickhull
   make different convex hull decisions.

4. **Possible fixes**:
   - Apply the same perturbation/joggle as qhull (`Qt` flag).
   - Post-filter alpha spheres more aggressively (e.g., circumradius tolerance).
   - Accept the difference as inherent to different Delaunay implementations.

### Priority

Low-medium. The difference only affects low-scoring pockets (rank 16+) that
are biologically less interesting. Top pockets match exactly.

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

| Gap | Impact on ranking | Priority | Effort |
|-----|-------------------|----------|--------|
| Pre-norm pocket count | Rank 16+ swaps | Low-medium | Medium (Delaunay debugging) |
| MC Volume noise | None | None | N/A |
