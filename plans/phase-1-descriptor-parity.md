# Phase 1: Descriptor Parity with fpocket

## Goal

Make zpocket's descriptor values and scoring match fpocket's output exactly
(within f32 rounding tolerance), enabling direct JSON comparison.

## Prerequisites

- fpocket fork (`N283T/fpocket`) now outputs `*_pockets.json` with full-precision
  descriptor values, including debug fields (`convex_hull_volume`, normalized
  descriptors).
- Comparison script: `test_data/compare_pockets.py`

## Cross-validation baseline (pocket counts already match)

| Structure | fpocket | zpocket |
|-----------|---------|---------|
| tiny      | 1       | 1       |
| small     | 4       | 4       |
| medium    | 15      | 15      |
| large     | 52      | 52      |
| huge      | 151     | 151     |

---

## Task 1: scoring uses wrong volume field

**Status**: Not started
**Impact**: HIGH — score formula input differs by ~100x
**Files**: `src/scoring.zig`

### Problem

fpocket's `score_pocket()` (pscoring.c:241-247) uses `convex_hull_volume`:
```c
score = -0.03783394
    + 0.48461469  * nas_norm
    + 0.09093926  * as_density
    + 0.0004155899 * convex_hull_volume   // <-- convex hull
    - 0.003995233 * surf_pol_vdw14
    - 0.004072336 * surf_apol_vdw14;
```

zpocket's `pocketScore()` uses `d.volume` (Monte Carlo volume):
```zig
return -0.03783394
    + 0.48461469  * norms.nas_norm
    + 0.09093926  * d.alpha_density
    + 0.0004155899 * d.volume             // <-- MC volume (WRONG)
    ...
```

fpocket has **two** volume fields:
- `desc->volume` = Monte Carlo sampling (`get_verts_volume_ptr`)
- `desc->convex_hull_volume` = convex hull of alpha sphere centers (`get_convex_hull_volume` via qconvex)

For tiny.pdb: MC volume = 216, convex_hull_volume = 2.29

### Fix

1. Add `convex_hull_volume` field to `types.Descriptors`
2. Compute convex hull volume in `descriptors.zig` (can reuse quickhull4d or
   implement 3D convex hull volume from alpha sphere centers)
3. Use `convex_hull_volume` in `scoring.pocketScore()` instead of `d.volume`
4. Keep `volume` (MC) for JSON output (matches fpocket's `_info.txt` "Volume")

### Notes

- fpocket's `get_convex_hull_volume` calls qconvex on alpha sphere centers
- Returns 0.0 when `nvert < 10`
- zpocket already has quickhull4d — might extract 3D hull from it, or compute
  volume directly from alpha sphere centers

---

## Task 2: Pipeline ordering (normalize before drop)

**Status**: Not started
**Impact**: HIGH — normalized descriptors differ, changing score and rank
**Files**: `src/pipeline.zig`, `src/scoring.zig`

### Problem

fpocket order (fpocket.c:183-199):
1. `set_pockets_descriptors()` — compute descriptors + normalize + score
2. `dropSmallNpolarPockets()` — filter

zpocket order (pipeline.zig:140-187):
1. `descriptors.calculate()` — compute descriptors
2. `pocket.dropLowQualityPockets()` — filter
3. `scoring.scoreAndRank()` — normalize + score

Normalization uses min-max across all pockets. When the set of pockets differs
(pre-drop vs post-drop), the normalized values change.

### Fix

Move `scoring.scoreAndRank()` **before** `dropLowQualityPockets()` in pipeline.zig.

After scoring, the dropped pockets are removed but scores are preserved.
This matches fpocket's behavior where scoring happens on the full set.

### Caveat

`dropLowQualityPockets` uses `alpha_density` (raw descriptor), NOT the
normalized/scored values, so reordering is safe.

---

## Task 3: flexibility normalization

**Status**: Not started
**Impact**: MEDIUM — flexibility value in JSON is wrong, but flex is not used in score formula
**Files**: `src/scoring.zig` or `src/descriptors.zig`

### Problem

fpocket overwrites `flex` with its normalized value in `set_normalized_descriptors()`
(pocket.c:756):
```c
if(flex_M - flex_m != 0.0)
    dcur->flex = (dcur->flex - flex_m) / (flex_M - flex_m);
```
Single-pocket case: `dcur->flex = 0.0` (pocket.c:781).

zpocket stores the raw B-factor average (e.g., 83.5 for tiny) and never
normalizes it.

### Fix

In `scoring.zig` (during the normalization pass), also normalize flexibility:
- Multi-pocket: `flex = (flex - flex_min) / (flex_max - flex_min)`
- Single-pocket: `flex = 0.0`

Update `Pocket.descriptors.flexibility` in-place (matching fpocket's behavior
of overwriting the field).

---

## Task 4: SASA ~2x discrepancy

**Status**: Not started — needs investigation
**Impact**: HIGH — surf_pol_vdw14 and surf_apol_vdw14 feed directly into score formula
**Files**: `src/sasa.zig`

### Problem

| Field | fpocket | zpocket | ratio |
|-------|---------|---------|-------|
| surf_pol_vdw14 | 37.5 | 73.9 | 1.97 |
| surf_apol_vdw14 | 29.0 | 53.1 | 1.83 |
| surf_vdw14 | 66.5 | 127.1 | 1.91 |
| surf_pol_vdw22 | 52.2 | 71.3 | 1.37 |
| surf_apol_vdw22 | 22.9 | 40.1 | 1.75 |
| surf_vdw22 | 75.1 | 111.4 | 1.48 |

Both use identical algorithm: Fibonacci spiral 100 points, vrefburried, burial check.

### Hypotheses (to investigate)

1. **f32 vs f64 precision**: fpocket stores coordinates as `float` (f32). The
   distance comparisons (`ddist`) in the burial/vrefburried checks may give
   different results with f64 precision, changing exposed point counts.

2. **Surrounding atoms set differs**: `collectSurroundingAtoms` threshold
   `dsq < (radius + 1.0)²` — with f32 truncated coordinates vs f64, different
   atoms may be included/excluded.

3. **Unique atoms set differs**: fpocket's `get_unique_atoms_DEPRECATED` uses
   pointer comparison (`atom_in_list`). zpocket uses atom index. If atom
   deduplication differs, different atoms get SASA calculated.

### Investigation plan

- Add debug output to fpocket: print n_unique_atoms and n_surrounding_atoms per pocket
- Compare with zpocket's counts
- If counts match, the difference is in per-point burial decisions (f32 vs f64)
- If counts differ, trace the atom collection logic

---

## Task 5: MC Volume difference (informational)

**Status**: Low priority
**Impact**: LOW — MC volume is output to JSON but NOT used in scoring (convex_hull_volume is)

fpocket MC volume (tiny): 216, zpocket: 666.
Ratio ~3x. Likely due to:
- Different random seeds
- Different iteration counts (fpocket uses `niter` param, zpocket uses fixed `mc_iterations * 300`)
- f32 vs f64 in bounding box and point-in-sphere checks

Can investigate after higher-priority items are resolved.

---

## Verification

After each fix, run:
```bash
# Rebuild zpocket
zig build -Doptimize=ReleaseFast

# Generate zpocket JSON
./zig-out/bin/zpocket test_data/mini_bench/tiny.pdb > /tmp/zpocket_tiny.json

# Compare
uv run --script test_data/compare_pockets.py \
    test_data/mini_bench/tiny_out/tiny_pockets.json \
    /tmp/zpocket_tiny.json
```

Target: all fields match within tolerance (1e-3 for floats) when pockets are
matched by center proximity.

### Compare script improvement (when needed)

Update `compare_pockets.py` to match pockets by nearest center instead of rank,
since ranking may differ until all scoring issues are fixed.

---

- [ ] **DONE** - Phase complete
