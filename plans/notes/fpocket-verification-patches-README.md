# fpocket Verification Patch

## Philosophy

The patch fixes what is still wrong in fpocket so that it can serve as a
reference for zpocket. zpocket implements the corrected behaviour; it does
not replicate fpocket bugs. Compare zpocket against an fpocket built with
this patch, not against stock fpocket.

## Applying

The patch is a plain diff against fpocket master (Discngine/fpocket,
16ff6d5, 2026-12-07: 4.2.4 plus the fixes merged for 4.2.5). Do not modify a
checkout you use for anything else: copy it.

```bash
mkdir fpocket-p && git -C <fpocket-repo> archive 16ff6d5 | tar -x -C fpocket-p
cd fpocket-p
patch -p1 < <zpocket>/plans/notes/fpocket-verification.patch
make ARCH=MACOSXARM64   # serial make; -j races in the bundled qhull build
bin/fpocket -f input.pdb
```

Then compare with `scripts/vs_fpocket.py <name>_out zpocket.json`.

## Patches

### 1. SASA self-burial (`asa.c`)

`set_ASA()` skips the atom itself with `a != cura`, but `cura` comes from the
protein-only `s_pdb` and `a` from `pdb_w_lig`, so the pointers never match.
Each atom then buries the test points on its own expanded sphere whenever the
point is closer than `r + probe`, which holds for about half of them through
rounding. Every reported SASA is roughly half the true value (median ratio
1.90-2.07 per structure on mini_bench, 1ss8, 1aon, 1jj2). The fix compares
positions.

Upstream knows this (Discngine/fpocket#193) and left it out of 4.2.5: it
changes every SASA descriptor and the scores, which have to be validated
again first.

fpocket's score weights were fitted on the halved areas. With this patch the
binary reports corrected areas but still applies the original weights, so its
pocket ranking is scrambled. zpocket scales the SASA terms by 0.5 before
scoring (`scoring.fpocket_sasa_calibration`). Compare descriptors, not scores
or ranks, against this binary; compare ranks against a build without the
`asa.c` hunks.

### 2. JSON output (`fpout.c`, `fpout.h`)

Not a fix: writes `<name>_pockets.json` with full-precision descriptors, so
comparisons are not limited by the 3-decimal text output.

## Fixed upstream since 4.2.2

Earlier versions of this patch (against 6c7c55d, 4.2.2) also carried the
fixes below. fpocket master has them now, so they are gone from the patch.
No release contains them yet (4.2.4 does not).

| Bug | Upstream |
|---|---|
| qvoronoi output read back before it is flushed | 473b946 |
| NaN density and score for one-sphere pockets | #197 |
| `min_bfactor` always 0 (B-factor filter too permissive) | #212; statistics now over heavy atoms |
| Monte Carlo volume box (`else if` skips the max; min 3.2 Å too low) | #210; the seed is fixed too |
| mmCIF input uses molfile radii instead of fpocket's table | #203 |
| Residues on different chains counted once | 918aba0 (chain, number, insertion code) |

## What remains different

With the patch, on tiny/small/medium/large/huge, 1ss8 and 1aon:

- pocket counts and alpha sphere sets are equal, except one 1aon pocket
  where a cluster forms differently (fpocket computes in f32, zpocket in f64);
- SASA differs on 7 of about 1250 pockets, each time by exactly one test
  point on one atom, at points whose burial or facing margin is around
  1e-5 Å² (f32 rounding);
- volume: zpocket's default is the exact union of the shrunken spheres;
  fpocket's is a Monte Carlo estimate, up to 3.6% apart;
- scores and ranks: see patch 1. Against a build without the `asa.c` hunks,
  fpocket's top pocket is zpocket's rank 1 on five of the seven structures
  and rank 2 on the other two (large, 1ss8); rank Spearman is 0.78-0.90 on
  the structures with 15 or more pockets.
