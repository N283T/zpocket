# fpocket Verification Patches

## Philosophy

These patches fix bugs in fpocket so that it can serve as a reference for
zpocket. zpocket implements the corrected behaviour; it does not replicate
fpocket bugs. Compare zpocket against an fpocket built with this patch, not
against stock fpocket.

## Applying

The patch is a plain diff against fpocket master (Discngine/fpocket,
6c7c55d). Do not modify a checkout you use for anything else: copy it.

```bash
mkdir fpocket-p && git -C <fpocket-repo> archive HEAD | tar -x -C fpocket-p
cd fpocket-p
patch -p1 < <zpocket>/plans/notes/fpocket-verification.patch
make ARCH=MACOSXARM64   # serial make; -j races in the bundled qhull build
bin/fpocket -f input.pdb
```

Then compare with `scripts/vs_fpocket.py <name>_out zpocket.json`.

## Patches

### 1. fflush qvoronoi output (`voronoi.c`)

`run_qvoronoi()` writes to `FILE *ftmp`, but `fill_vvertices()` re-opens the
same path to read before the write buffer is flushed. About 126 Delaunay
facets are lost on small structures, giving 1-2 fewer pre-filter pockets and
slightly different normalisation ranges.

### 2. nvert<=1 guard (`descriptors.c`)

For single-sphere pockets `as_density = 0/0 = nan` and `as_max_dst = -1`
(sentinel). Both poison min/max normalisation for every pocket
(`as_density_norm = nan` everywhere).

### 3. min_bfactor initialisation (`rpdb.c`, `rpdb.h`)

`min_bfactor` starts at 0.0 and is never updated for positive B-factors,
which inflates `bf_range_quarter` and makes the B-factor heterogeneity
filter too permissive.

### 4. JSON output (`fpout.c`, `fpout.h`)

Not a fix: writes `<name>_pockets.json` with full-precision descriptors, so
comparisons are not limited by the 3-decimal text output.

### 5. SASA self-burial (`asa.c`)

`set_ASA()` skips the atom itself with `a != cura`, but `cura` comes from the
protein-only `s_pdb` and `a` from `pdb_w_lig`, so the pointers never match.
Each atom then buries the test points on its own expanded sphere whenever the
point is closer than `r + probe`, which holds for about half of them through
rounding. Every reported SASA is roughly half the true value (median ratio
1.90-2.07 per structure on mini_bench, 1ss8, 1aon, 1jj2). The fix compares
positions.

fpocket's score weights were fitted on the halved areas. With this patch the
binary reports corrected areas but still applies the original weights, so its
pocket ranking is scrambled (on huge.pdb the previous top pocket drops to
rank 149). zpocket scales the SASA terms by 0.5 before scoring
(`scoring.fpocket_sasa_calibration`). Compare descriptors, not scores or
ranks, against this binary; compare ranks against a build without patch 5.

### 6. Monte Carlo volume bounding box (`voronoi.c`)

`get_verts_volume_ptr()` updates the max of an axis only when the min did not
move (`else if`), which can cut part of the pocket out of the box, and sets
the min to `c - r + correct`, 3.2 Å lower than needed. The box is now
`c ± |r + correct|` with min and max updated independently.

### 7. mmCIF radii (`read_mmcif.c`)

For mmCIF input fpocket takes atom radii from the molfile plugin instead of
its own table, so the same structure gets different radii from PDB and mmCIF
input (Mg is about 1.2 Å instead of 1.73 Å). The patch uses
`pte_get_vdw_ray()` for both, as zpocket does.

### 8. Residues on different chains (`descriptors.c`)

`set_atom_based_descriptors()` counts a residue once per residue number,
ignoring the chain, so interface pockets lose residues from the second chain
(hydrophobicity, volume, polarity and charge scores). The patch keys residues
by number and chain.

## What remains different

With all patches, on tiny/small/medium/large/huge, 1ss8 and 1aon:

- pocket counts and alpha sphere sets are equal, except one 1aon pocket
  where a cluster forms differently (fpocket computes in f32, zpocket in f64);
- SASA differs on 6 of about 1250 pockets, each time by exactly one test
  point on one atom, at points whose burial or facing margin is around
  1e-5 Å² (f32 rounding);
- volume: zpocket's default is the exact union of the shrunken spheres;
  fpocket's is a time-seeded Monte Carlo estimate, a few percent apart;
- scores and ranks: see patch 5.
