# fpocket Parity Verification Guide

Date: 2026-02-25

> Historical. This records the February 2026 rank-aligned comparison, before
> the SASA self-burial fix. For the current patch set, what still differs and
> how to compare, see `fpocket-verification-patches-README.md`.

## Overview

zpocket's descriptor output has been verified against fpocket on the mini_bench
test suite (tiny, small, medium, large, huge). This document summarizes
verification results and known fpocket bugs that affect comparison.

---

## Verification Results

### Pocket Counts — All Match

| Structure | fpocket | zpocket |
|-----------|---------|---------|
| tiny      | 1       | 1       |
| small     | 4       | 4       |
| medium    | 15      | 15      |
| large     | 52      | 52      |
| huge      | 151     | 151     |

### Raw Descriptors — All Match

All non-volume raw descriptors match fpocket within float precision on
rank-aligned pockets. Verified on tiny (1 pocket) and small (4 pockets).

Includes: `mean_alpha_radius`, `alpha_density`, `max_alpha_distance`,
`mean_local_hyd_density`, `hydrophobicity_score`, `volume_score`,
`polarity_score`, `charge_score`, `prop_polar_atoms`, `prop_apolar_alpha`,
`flexibility`, `surf_{pol,apol}_vdw{22,14}`, `mean_asph_solv_access`.

MC volume differs ~1-5% (different RNG, not in scoring formula; see
`2026-02-25-remaining-parity-gaps.md`).

### Normalized Descriptors (PR #11)

Verified on small.pdb, 4 surviving pockets:

| Field                     | Status          |
|---------------------------|-----------------|
| `nas_norm`                | Exact match     |
| `prop_asapol_norm`        | Exact match     |
| `mean_loc_hyd_dens_norm`  | Exact match     |
| `polarity_score_norm`     | Exact match     |
| `mean_asph_solv_access`   | Exact match     |
| `as_density_norm`         | fpocket=nan (Bug #2) |
| `as_max_dst_norm`         | ~2.5% off (Bug #1 + Bug #2) |

---

## fpocket Bugs Found

### Bug #1: Missing `fflush()` in `load_vvertices()` (voronoi.c)

`run_qvoronoi()` writes to `FILE *ftmp`, then `fill_vvertices()` re-opens
the same path before `fclose(ftmp)`. Data in stdio buffer is lost.

- **Effect**: ~126 Delaunay facets lost, 8 fewer alpha spheres, 1-2 fewer
  pre-filter pockets
- **Impact on zpocket comparison**: Different pre-filter pocket set changes
  min/max for normalization. Causes `nas_norm` and `as_max_dst_norm` to
  differ slightly (rank swaps at rank 16+)
- **Fix**: `fflush(ftmp)` after `run_qvoronoi()` (1 line)
- **Details**: `fpocket-issue-fflush-bug.md`

### Bug #2: Missing `nvert<=1` guard in `set_descriptors()` (descriptors.c)

For 1-sphere pockets, `set_descriptors()` computes:
- `as_density = 0.0 / ((1*1-1)*0.5) = 0.0/0.0 = nan`
- `as_max_dst = -1.0` (initial sentinel, pairwise loop never runs)

The `nvert==0` guard at line 260 catches 0-sphere pockets but not 1-sphere.

- **Effect on `as_density_norm`**: First pre-filter pocket has `as_density=nan`.
  `set_normalized_descriptors()` line 689 sets `density_M = density_m = nan`.
  All subsequent comparisons with nan return false (IEEE 754), so min/max
  never update. Result: `as_density_norm = nan` for ALL pockets.
- **Effect on `as_max_dst_norm`**: First pocket has `as_max_dst = -1`.
  This becomes `as_max_dst_m = -1`, stretching the normalization range
  (fpocket: range=10.34, zpocket: range=9.34 on small.pdb).
- **Fix**: Change `if (nvert==0)` to `if (nvert<=1)` and zero
  `as_density` and `as_max_dst` (5 lines changed)

### Verification trace (Bug #2)

```
descriptors.c:170  float as_density = 0.0, as_max_dst = -1.0;    // init
descriptors.c:257  desc->as_density = 0.0 / 0.0;                 // nan (nvert=1)
descriptors.c:252  desc->as_max_dst = -1.0;                      // sentinel (no pairs)
descriptors.c:260  if (nvert==0) { ... }                          // guard SKIPPED (nvert=1)

pocket.c:689       density_M = density_m = nan;                   // poisoned
pocket.c:703       (1.178 > nan) == false;                        // all subsequent: no update
pocket.c:705       (1.178 < nan) == false;
pocket.c:FINAL     density_M=nan, density_m=nan                   // confirmed by debug
pocket.c:744       (nan - nan != 0.0) == true;                    // proceeds to normalize
pocket.c:745       (value - nan) / (nan - nan) = nan              // all pockets nan
```

---

## Applying Verification Patches

To apply both fixes to a local fpocket clone for verification:

```bash
cd /path/to/fpocket
git am < /path/to/zpocket/plans/notes/fpocket-verification.patch
make ARCH=MACOSXARM64   # or LINUXAMD64
```

Or apply manually:
1. `voronoi.c:138` — add `fflush(ftmp);` after `run_qvoronoi(fvoro, ftmp);`
2. `descriptors.c:260` — change `if (nvert==0)` to `if (nvert<=1)`, zero
   `as_density` and `as_max_dst`, conditionally preserve per-sphere fields

---

## How to Run Verification

```bash
# Build zpocket
cd /path/to/zpocket
zig build

# Build fpocket (with patches for full comparison)
cd /path/to/fpocket
make ARCH=MACOSXARM64

# Run both on test structures
for f in tiny small medium large huge; do
  ./zig-out/bin/zpocket test_data/mini_bench/${f}.pdb > /tmp/zp_${f}.json
  fpocket -f test_data/mini_bench/${f}.pdb
done

# Compare pocket counts
for f in tiny small medium large huge; do
  zp=$(jq '.pockets | length' /tmp/zp_${f}.json)
  fp=$(grep -c "^Pocket" test_data/mini_bench/${f}_out/${f}_info.txt)
  echo "${f}: zpocket=${zp} fpocket=${fp}"
done

# Compare descriptors (example: small.pdb pocket 1)
jq '.pockets[0].descriptors' /tmp/zp_small.json
# vs fpocket _info.txt (%.3f precision) or patched JSON output
```
