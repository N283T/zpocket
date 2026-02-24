# zpocket Phase 2: Library Completeness Design

## Goal

Complete zpocket as a high-quality Zig library for protein pocket detection by implementing missing descriptors (SASA, volume_score), fixing drug_score accuracy, adding mmCIF input support, and expanding test coverage.

## Architecture

Phase 2 adds three capabilities to the existing pipeline without changing the core detection flow:
1. **SASA calculation** (new module) feeds surf_pol_vdw22 into descriptors → fixes drug_score
2. **volume_score** (table lookup) completes the remaining stubbed descriptor
3. **mmCIF reader** (new module from zsasa) adds a second input format

## Scope

**In scope:**
- SASA calculation (Shrake-Rupley, probe 2.2 A) → surf_pol_vdw22
- volume_score via amino acid volume lookup table
- drug_score formula correction (add surf_pol_vdw22 term)
- mmCIF input support (from zsasa)
- Descriptor cross-validation tests (fpocket comparison)
- quickhull4d visited allocation optimization

**Out of scope (Phase 3+):**
- dpocket / mdpocket / tpocket sub-tools
- PDB output / _out/ directory structure
- PyMOL/VMD visualization scripts
- Full CLI feature parity with fpocket

---

## Component 1: SASA Calculation

### New file: `src/sasa.zig`

Implements Shrake-Rupley SASA for pocket-surrounding atoms, ported from zsasa's `shrake_rupley.zig`.

**Algorithm:**
1. Identify atoms surrounding the pocket (within cutoff distance of any alpha sphere center)
2. Generate N=100 spiral test points on a unit sphere (Fibonacci spiral, matching fpocket's `M_NSPIRAL=100`)
3. For each atom:
   - Scale test points by (vdw_radius + probe_radius) and translate to atom position
   - For each test point, check if it's inside any neighboring atom's (vdw_radius + probe_radius) sphere
   - Count exposed points
   - SASA = 4 * PI * (r + probe)^2 * (exposed / total_points)
4. Classify by electronegativity:
   - Polar (electroneg > 2.8): add to surf_pol_vdw22
   - Apolar (electroneg <= 2.8): add to surf_apol_vdw22

**Key parameters (matching fpocket):**
- Probe radius: 2.2 A (not the standard 1.4 A)
- Test points: 100 (Fibonacci spiral)
- Polarity threshold: electronegativity > 2.8

**Dependencies from zsasa:**
- `test_points.zig` → spiral point generation (or inline, it's ~20 lines)
- `shrake_rupley.zig` → core per-atom SASA function

**Integration into `descriptors.zig`:**
- Add SASA step after collecting unique residues
- Store results in `Descriptors.surf_pol_vdw22` (currently hardcoded 0.0)

### New Descriptors fields

`types.zig` Descriptors already has `surf_pol_vdw22: f64`. Add:
- `surf_apol_vdw22: f64` — apolar SASA
- `surf_vdw22: f64` — total SASA (sum of polar + apolar)

### drug_score fix

`scoring.zig` currently computes drug_score without surf_pol_vdw22. Update formula:

```
drug_score = 1.0 / (1.0 + exp(-(
    -9.5698768
    + 7.479844 * mean_loc_hyd_dens_norm
    + 0.3696134 * max_alpha_distance
    - 0.04671833 * surf_pol_vdw22   ← ADD THIS
)))
```

Where `mean_loc_hyd_dens_norm` = mean_local_hyd_density normalized to [0, 1].

---

## Component 2: volume_score

### Changes to `src/amino_acid.zig`

Add volume field to AminoAcid struct:

```
GLY: 1.0, ALA: 2.0, SER: 2.0, VAL: 4.0, THR: 3.0,
PRO: 3.0, ASP: 3.0, CYS: 3.0, ASN: 3.0, GLN: 4.0,
GLU: 4.0, HIS: 4.0, ILE: 5.0, LEU: 5.0, MET: 5.0,
LYS: 6.0, PHE: 6.0, ARG: 7.0, TYR: 7.0, TRP: 8.0
```

### Changes to `src/descriptors.zig`

In `calculate()`, after collecting unique residues:
```
volume_score = sum(aa.volume for each unique residue) / n_residues
```

---

## Component 3: mmCIF Input

### New files

- `src/cif_tokenizer.zig` — Generic CIF tokenizer (from zsasa)
- `src/mmcif_reader.zig` — mmCIF atom_site parser → AtomData (SoA)

### Field mapping

| mmCIF field | AtomData field |
|-------------|---------------|
| Cartn_x/y/z | x, y, z |
| B_iso_or_equiv | bfactor |
| label_comp_id | residue_name |
| auth_asym_id | chain_id |
| auth_seq_id | residue_num |
| type_symbol | element (via periodic_table lookup) |
| label_atom_id | atom_name |

### Format auto-detection in `main.zig`

Detect by file extension:
- `.cif`, `.mmcif` → mmCIF reader
- `.pdb`, `.ent`, other → PDB reader (existing)

---

## Component 4: Testing & Performance

### Descriptor cross-validation

For each of the 5 test structures, compare zpocket vs fpocket:
- drug_score (within tolerance, e.g., 0.01)
- surf_pol_vdw22 (within tolerance)
- volume_score (within tolerance)
- Pocket count (exact match — already verified)

### New unit tests

- SASA: known sphere (analytical solution = 4*pi*r^2), single atom in isolation
- volume_score: known residue set → expected sum
- mmCIF reader: parse test fixture → compare with PDB reader output
- cif_tokenizer: token-level tests

### Performance

- quickhull4d.zig: move `visited` allocation outside main loop, realloc only when facets grow
- No other optimizations in Phase 2

---

## File Change Summary

| File | Action | Purpose |
|------|--------|---------|
| `src/sasa.zig` | Create | Shrake-Rupley SASA calculation |
| `src/cif_tokenizer.zig` | Create | CIF format tokenizer (from zsasa) |
| `src/mmcif_reader.zig` | Create | mmCIF → AtomData parser |
| `src/amino_acid.zig` | Modify | Add volume field to AA table |
| `src/descriptors.zig` | Modify | Integrate SASA + volume_score |
| `src/scoring.zig` | Modify | Add surf_pol_vdw22 to drug_score formula |
| `src/types.zig` | Modify | Add surf_apol_vdw22, surf_vdw22 fields |
| `src/main.zig` | Modify | Format auto-detection |
| `src/root.zig` | Modify | Add new module exports |
| `src/quickhull4d.zig` | Modify | Optimize visited allocation |

## Priority Order

1. SASA + drug_score fix (highest impact — fixes scoring accuracy)
2. volume_score (simple, completes descriptors)
3. mmCIF reader (new input format)
4. Cross-validation tests (verification)
5. Performance optimization (polish)

## Success Criteria

- drug_score values within 0.05 of fpocket for top-ranked pockets on all 5 test structures
- volume_score matches fpocket within 0.01
- surf_pol_vdw22 matches fpocket within 5%
- mmCIF and PDB readers produce identical AtomData for same structure
- All existing tests pass + new tests pass
- No memory leaks (zig test allocator)
