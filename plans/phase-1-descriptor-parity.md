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

## Task 4: SASA HETATM surrounding atoms

**Status**: DONE
**Impact**: HIGH — surf_pol_vdw14 and surf_apol_vdw14 feed directly into score formula
**Files**: `src/sasa.zig`, `src/pdb_reader.zig`, `src/descriptors.zig`, `src/pipeline.zig`, `src/main.zig`

### Root Cause

fpocket uses TWO PDB copies:
- `pdb` (M_DONT_KEEP_LIG): ATOM records only — for pocket detection
- `pdb_w_lig` (M_KEEP_LIG): ATOM + non-water HETATM — for SASA burial check

zpocket was using ATOM-only atoms for both detection and SASA, missing nearby
HETATM atoms (ligands, cofactors, ions) that can bury test points.

### Fix

1. `pdb_reader.zig`: Added `parsePdbAtomDataEx(allocator, bytes, include_hetatm)`
   - When `include_hetatm=true`, parses both ATOM and HETATM records (waters skipped)
2. `sasa.zig`: Added `sasa_atoms` parameter to `calcPocketSasa`
   - Surrounding atoms collected from `sasa_atoms` (HETATM-inclusive)
   - Unique atoms still from pocket's alpha sphere neighbors
3. `descriptors.zig`, `pipeline.zig`: Threaded `sasa_atoms` parameter through
4. `main.zig`: For PDB files, creates HETATM-inclusive AtomData for SASA

### Verification

All 15 structures match fpocket within ±0.001 (fprintf rounding only):
- mini_bench: tiny, small, medium, large (exact), huge (3 × 0.001 rounding)
- mdpocket_bench: all 10 structures match (2yex had 1 × 0.001 rounding)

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
