# Changelog

## [0.2.0] - Unreleased

### Breaking

- **Removed legacy fpocket directory output** (`<name>_out/`, PyMOL/VMD scripts,
  `*_info.txt`, `*_pockets.pqr`, `pockets/pocketN_*.pdb`, `--stp`) and custom
  JSON structure input. `zpocket` now emits clean JSON to stdout by default, or
  auto-dispatches `-o <path>` to `.json`, `.csv`, Snappy `.parquet`, compact
  mmCIF (`.cif`/`.mmcif`), or BinaryCIF (`.bcif`) site annotations.
- **Default scorer changed from legacy `fpocket` to `--scorer auto`**: selects
  zero-leakage calibrated `zscore`/`zdrug` for most detectors (`geometric` for
  `kvfinder`, Halgren `sitemap` for `sitemap`). Pass `--scorer fpocket`
  explicitly for exact legacy fpocket score parity on `alpha_sphere`.

### Added

- **Shape anisotropy, Koenderink curvature & multi-physics region profiling**
  (`src/geom/shape_curvature.zig`, `src/describe/region.zig`,
  `proofs/ZpocketProofs/ProfileGeometry.lean`):
  - Added 3×3 symmetric Jacobi principal-axes shape ratios (`sphericity`,
    `elongation`, `flatness`, `anisotropy`), exact Delaunay convex-hull
    surface area & `rugosity`, Koenderink Shape Index (`shape_index_mean`,
    `shape_index_p10`) & `curvedness_mean` via quadratic Monge-patch fits on
    SAS points, and size-normalized extensive metrics (`vol_norm_sasa`,
    `area_norm_sasa`, `n_protein_res`) to `PocketDescriptors`.
  - Added `zpocket.describe.region` (`ProteinProfileContext` + `profileRegion`)
    for ligand-anchored (4.5 / 6.0 Å), explicit-residue, or de-novo pocket
    profiling across geometry, `ztopo.flow`/tunnels, ff14SB 4-probe energies,
    `znma` mechanics (raw + within-protein Z-score & percentile rank),
    `sasrank`, and `inflate`, plus boundary-free SAS point-cloud CSV/JSONL
    exporters (`writeFgwCloudCsv`, `writeFgwCloudJsonl`) for `zot fgw`.
  - Added 30 `#audit` Lean 4 theorems in `ProfileGeometry.lean` (173 total in
    `ZpocketProofs`, 0 `sorry`, standard 3 axioms only).
- **10 new non-AI pocket detection engines** alongside `alpha_sphere` (11 total):
  - `castp`: weighted alpha-complex discrete flow (`ztopo.flow`), exact
    analytical pocket/void volume, H2 persistence, and optional Voronoi
    dual-graph exit tunnels (`--tunnels`, CAVER/MOLE).
  - `ligsite`, `pocketpicker`: 3D voxel ray-casting engines (7-direction PSP and
    30-direction isotropic buriedness).
  - `ghecom`, `kvfinder`: exact 3D-EDT morphological closing and dual-probe
    bulk-frontier erosion engines.
  - `autosite`, `sitemap`, `qsitefinder`: AMBER ff14SB energy-probe detectors
    sharing an 8.5 Å `AutoGrid` physical field.
  - `topofield`: persistence-decomposed multiscale-enclosure physical-field
    engine (`flow ∪ closing`, persistence watershed splitting, `B_Ω²`-weighted
    Helmholtz probe-field `V_cap` core integral, `--topofield-ablation`).
  - `consensus`: non-chaining greedy anchor ensemble over
    `{alpha_sphere, castp, sitemap, topofield}` with giant-pocket guard.
- **Pluggable scorers (`--scorer`)**: zero-leakage calibrated linear-logistic
  `calibrated` (`zscore` ligandability + NRDLD 110 `zdrug` druggability),
  Halgren `sitemap` (`SiteScore`/`Dscore`), `autosite` (`v * buriedness^2 / r_g`),
  `topofield`, `fpocket`, `geometric`, `druggability`, and `energy`.
- **Modern I/O & downstream adapters via `zbiokit-commons@v0.11.2`**:
  - Single-pass PDB/mmCIF/BinaryCIF/GRO loader with transparent `.gz`/`.zst`/`.lz4`
    decompression and dual `label_*`/`auth_*` residue numbering.
  - Snappy Apache Parquet & CSV tabular writers, compact mmCIF/BinaryCIF site
    annotations (`_zpocket_site`, `_zpocket_residue`, `_zpocket_point`), and
    MRC2014 (`.mrc`) + OpenDX (`.dx`) volumetric energy map exports (`--energy-dir`).
  - Downstream adapters: `--export-vina`, `--export-boltz`, `--export-mvsj`.
  - Full MD trajectory support in `zpocket md` (XTC, TRR, DCD, NetCDF + GRO/PDB/mmCIF/BCIF).
- **`zpocket sasrank` (`SASRank`) — P2Rank-inspired pure-Zig SAS-point + flat-array GBDT (+ optional verified physics) engine**:
  - Deterministic parallel Fibonacci-sphere SAS point generator (`src/sasrank/surface.zig`,
    `r_vdw + 1.4 Å`, default 24 pts/atom, bit-identical `--threads 1` vs `8`).
  - Exact 40-feature local SAS-point descriptor extractor (`src/sasrank/features.zig`:
    8 multiscale protrusion + 42-ray bitmask analytic enclosure, 16 linear-decay
    `≤ 6.0 Å` atomic chemistry, 10 residue & ff14SB Helmholtz probe energy, plus
    6 optional `--physics` ENM/PRS/MSF/Top8000 rotamer channels strictly zeroed
    in static mode) with zero-skew `ZSRK` v1 SoA binary & `.jsonl` feature dumps
    (`--dump-features`, `--dump-only`).
  - Zero-dependency pure-Zig flat-array GBDT inference engine (`src/sasrank/gbdt.zig`)
    supporting compile-time embedded `const Model` and runtime `--model <path.json>`
    (both `zpocket_gbdt_v1` flat JSON and native LightGBM `dump_model()` JSON,
    with exact `floorToF32` split parity `< 3.3×10⁻⁸` vs LightGBM).
  - P2Rank-style single-linkage `3.0 Å` clustering on Lean-proven `spatial.Grid`,
    `sum(p_i²)` pocket ranking + NRDLD `zdrug`, standard `.probe_points`
    `PocketCandidate` integration (`zpocket detect --method sasrank` + dedicated
    `zpocket sasrank` CLI with JSON/JSONL/CSV/Parquet/mmCIF/BCIF/Vina/Boltz/MVSJ),
    and per-residue `ResidueSasRankProfile` (`max_prob`, `top3_mean_prob`, `sum_p2`,
    `n_sas_points`).
  - Embedded zero-leakage LightGBM weights (`src/sasrank/models.zig`: `ligand`
    180×47, `cryptic-static` 150×47, `cryptic-physics` 150×47; strict 0/0/0
    PDB/UniProt/component overlap across all 8 holdouts): PoseBusters `72.0%` T1
    (`+6.5 pp`, `p = 0.0158`, `67.9 ms`), Astex `78.8%` T1 (`+15.3 pp`, `p = 0.0192`),
    `apo_holo_test` `55.4%` T1, AFDB `58.1%` Any-Site (`+8.3 pp`, `p = 0.0014`),
    true zero-shot CryptoBench `0.7619` ROC / `0.2191` PR / `0.2504` MCC, and
    CryptoBench B1 `0.7739` ROC / `0.2493` PR / `0.3033` MCC / `43.9%` T1 (`112 ms`);
    candidly discloses `shallow_groove` weakness (`12.0%` vs `20.7%`, `p = 0.0106`)
    and causal B2-vs-B1 audit showing `--physics` improves cross-protein length
    calibration (`0.7948` ROC / `0.2840` PR) rather than within-protein ranking
    (`p = 0.9468`).
  - 21 machine-checked Lean 4 theorems (`proofs/ZpocketProofs/SasRank.lean`,
    0 `sorry`, standard 3 axioms only).
- **`zpocket inflate` (`ProbeInflate`) — Single-shot Directed-LRT + Mechanics + Zero-MD Top8000 Rotamer Cryptic Pocket Engine**:
  - Subsurface tiny micro-void & shallow indentation seeding (`src/inflate/seeds.zig`,
    `r ∈ [2.0, 4.5] Å`, exact 42-ray analytic enclosure, Voronoi packing-defect
    density, deterministic `2.5 Å` greedy spatial clustering).
  - Zero-MD Top8000 / Penultimate discrete side-chain rotamer gate opener
    (`src/inflate/rotamer_gate.zig`) covering all 14 gatekeeper residues
    (`ARG, HIS, LYS, MET, PHE, TRP, TYR, ASP, ASN, GLU, GLN, LEU, ILE, VAL`)
    with exact Rodrigues dihedral rotations (`< 1e-12 Å` bond preservation),
    `AutoGrid` softened LJ 12-6 clash energy, Boltzmann cost `dE_rot`, unlocked
    clearance `dr_rot`, volume `dV_rot`, and apolar exposure `dSASA_hydro`.
  - Single-eigensolve `znma.mechanics` integration (`src/inflate/engine.zig`):
    Directed LRT (`chi_open`, `min_elastic_energy`, `coop_ratio`, `local_strain_ratio`),
    single-pass thermal/unit Binding Leverage (`--leverage-weight thermal` default),
    Fast-DPA perturbation entropy, Sacquin-Mora mechanical rigidity contrast (`CV(k_i)`),
    and `znma.prs` effectiveness/sensitivity, coupled with localized top-K
    (`--max-inflate-loci 32`) single-shot physical probe inflation and post-inflation
    `energy_grid` C/OA/HD probe affinity.
  - Zero-leakage calibrated physical weights (`L2-17`, fit strictly on CryptoBench
    non-test `train-0..3`) reaching Pooled ROC-AUC `0.786` / PR-AUC `0.186` /
    MCC `0.231` on untouched CryptoBench Test (`n = 222`), with `--ablation seeds|lrt|mechanics|rotamer|full`,
    JSON/JSONL/Parquet, `--mrc-inflate`, `--export-opened-cif`, and Vina/Boltz-2 exports.
  - 27 machine-checked Lean 4 theorems (`proofs/ZpocketProofs/ProbeInflate.lean`,
    0 `sorry`, standard 3 axioms only).
- **`zpocket dyn` (`DynPocket`) — NMA-driven dynamic, cryptic & allosteric pocket engine**:
  - Built on `znma` (`pfANM`/`ANM`/`RTB` + `znma.prs` Linear Response Theory allostery
    and rigid-residue Kabsch all-atom mode lifting with `< 1e-12 Å` intra-residue
    bond-length preservation) and `zbiokit_commons` `AutoGrid` steric-clash damping
    guard (`≥ 1.8 Å` non-bonded inter-residue clearance).
  - Built-in `--enm auto` (default: `pfanm` ≤ 600 residues, `rtb` > 600 residues,
    configurable via `--rtb-threshold`), deterministic Boltzmann-weighted ensemble
    (`apo` + single-mode `±rmsd` + Halton multi-mode thermal combinations), and
    bit-identical multi-threaded ensemble pocket tracking (`--threads`).
  - Noise-gated dimensionless `cryptic_score` (`score_max >= 0.25`,
    `boltzmann_p_open >= 0.05`), `hybrid_score = max(0, score_apo) + cryptic_score`,
    `allosteric_score = 0.8 * max(0, score_max) + 0.2 * norm_prs_effectiveness`,
    configurable `--rank hybrid|max|cryptic|allosteric` (default: `hybrid`), and
    distal (`>= 8.0 Å`, configurable `--allosteric-min-dist`, top-20) symmetric
    LRT `allosteric_couplings[]` (`partner_track_id`, `distance`, `coupling_mean`,
    `coupling_max`, `normalized_coupling`).
  - Per-residue `ResidueDynProfile` (dual `label_*`/`auth_*` IDs), 3D openness
    frequency & cryptic opening gain volumetric maps (`--mrc-freq`, `--mrc-cryptic`,
    `.mrc`/`.dx`), JSON/JSONL/Snappy Parquet output, exact NMA-opened all-atom
    mmCIF export (`--export-opened-cif`), and Vina/Boltz-2 adapters.
  - Verified on a 5-axis hard-benchmark suite (1,606 structures): CryptoBench
    Test (`n = 222`) residue ROC-AUC `0.747 → 0.778` (`p = 2.8×10⁻⁶`) and
    `apo + cryptic` PR-AUC `0.176 → 0.185` (`p = 9.9×10⁻⁸`); NRDLD-Apo
    (`n = 64`) E2E druggability ROC-AUC `0.815 → 0.850` and MCC `0.534 → 0.637`;
    Multi-Site (`n = 143`) distal PR-AUC `0.123 → 0.191` (`+55%` rel) with
    `--rank allosteric`.
- **Lean 4 proofs (`proofs/ZpocketProofs/TopoField.lean`, `DynPocket.lean`)**: 14
  `TopoField` + 37 `DynPocket` machine-checked theorems (0 `sorry`, standard 3
  axioms only) covering morphological closing monotonicity & clearance bounds,
  persistence watershed seed stability & single-peak non-fragmentation,
  Helmholtz free-energy bounds, `V_cap` boundedness & cross-protein locality,
  rigid-residue bond-length invariance, Boltzmann weight normalization, LRT
  Green's function symmetry & PSD, and gated cryptic/hybrid/allosteric score
  bounds.

### Changed

- Migrated all structure/trajectory/table/grid I/O, parallel LPT batch
  execution, ordered emitters, and Lean 4-proven `spatial.Grid`/`AutoGrid` to
  `zbiokit-commons@v0.11.2` and refactored `src/` into modular `apps/`, `chem/`,
  `describe/`, `detectors/`, `geom/`, `io/`, `model/`, and `score/` packages.
- Optimized `TopoField` and eliminated 26-CC surface percolation in `ghecom`,
  `ligsite`, and `pocketpicker`, reducing Pred/GT5 residue ratios from 22x–37x
  to 2.7x–4.7x and lifting Top-1 DCA by +24% to +41%.

### Fixed

- **Energy grid 8.5 Å `AutoGrid` cutoff (`chem/energy_grid.zig`)**: replaced the
  legacy 1.0 Å 3×3×3 cell grid that silently truncated LJ/Coulomb neighbors
  beyond ~1–2 Å with `zbiokit_commons.spatial.AutoGrid` at `reach = 8.5 Å`.

---

## [0.1.0-pre] — Earlier Unreleased Changes

### Breaking

- SASA descriptors (`surf_*_vdw14`, `surf_*_vdw22`, per-atom `a0`) are about
  twice the previous values: an atom no longer buries its own test points
  (fpocket's `a != cura` check never fires). Pocket scores keep fpocket's
  weights with the SASA terms scaled by 0.5
  (`scoring.fpocket_sasa_calibration`); ranks still move (old top pocket at
  rank 1 or 2 on the test set, top-10 overlap 3-9 of 10).
- `volume` is the exact volume of the union of the alpha spheres shrunk by
  1.6 Å (ztopo) instead of a Monte Carlo estimate. New JSON field
  `volume_method` (`exact`, or `monte_carlo` when requested, or when ztopo
  rejects a pocket's spheres or cannot vouch for the result).
- Zig 0.17.1 is required; ztopo is fetched by URL and hash (pinned to a
  commit until ztopo has tags), so no `../ztopo` checkout is needed; ztraj's
  `ztraj-io` reads XTC/DCD.

### Changed

- Delaunay triangulation by ztopo instead of the built-in 4D Quickhull.
- The pipeline computes in f64; the f32 rounding that imitated fpocket is gone.
- mmCIF input and batch mode now include non-water HETATM atoms as SASA
  buriers, as single-file PDB input did.
- Residues are keyed by the full chain id and number (was the first chain
  byte).
- `--threads` also applies to single-file mode (per-pocket descriptors,
  default CPU count). Output does not depend on it.
- Clustering and the SASA surrounding-atom search use a cell list proven
  equal to the brute-force scan (`proofs/`); clusters the quality filter
  drops skip volume, hull and SASA.
- ztopo's faster Delaunay triangulation (`regular.delaunay`, about 3.5x
  faster on 1aon and 4v6x); output is byte-identical. Coordinates outside
  the range of ztopo's exact predicates are an error (`InputOutOfRange`) for
  the atom triangulation, and fall back to the flagged Monte Carlo estimate
  for a pocket's exact volume.
- Exact volume through ztopo's `measure.unionOfBallsOf`, which flags what it
  cannot certify (`error.Unreliable`, then the Monte Carlo fallback). Fixes
  pockets whose nearly flat tetrahedra got wrong orthospheres: up to 15% low
  on 4v6x, 0.9% on huge. Other volumes move by about 1e-8 relative (the
  weight perturbation). The volume stage is about 23% slower.
- PDB and mmCIF input is parsed once for both atom sets (detection and SASA
  burial) instead of twice.
- 4v6x (238k atoms): 55 s to 2.1 s with one thread, 0.8 s with ten.

### Fixed

- Monte Carlo volume (`--volume mc`): bounding box covered by both min and
  max updates and centred on the shrunk spheres; per-pocket seed instead of
  one seed for all pockets.
- Alpha sphere radius is the circumradius, independent of vertex order.
- PDB writers: no `+` sign on integers, no overflow for residue numbers of
  1000 or more (directory mode hung on huge.pdb).
- `--help` alignment of `--volume`.

### Added

- `--volume exact|mc`, `--timing` (per-stage wall time on stderr).
- `proofs/`: Lean 4 proofs of the grid scans.
- `scripts/vs_fpocket.py`, `scripts/cmp_pockets.py`; `test_data/test_parity.py`
  now matches pockets by spheres and compares descriptors only.
- fpocket verification patch, now against fpocket master (16ff6d5): the
  SASA self-burial fix and a JSON output. The Monte Carlo box, mmCIF radii,
  chain, flush, one-sphere and B-factor fixes it carried for 4.2.2 are in
  fpocket master.

### Removed

- Built-in 4D Quickhull and predicates, `neighbor.zig`, `allocators.zig`,
  unused SIMD helpers, `test_data/compare_pockets.py`,
  `compare_spheres.py`, `validate_descriptors.py`, finished plans.

### Open

- Refit the pocket and drug score weights on corrected SASA, then drop
  `fpocket_sasa_calibration`.

Earlier unreleased changes, before the ztopo port:

### Changed
- **Migrated to Zig 0.16.0** (#41). Bumps `minimum_zig_version` from 0.15.2 to 0.16.0. Threads `std.Io` through the entire call graph via `std.process.Init`-style `main` entry. All `std.fs.*` operations migrated to `std.Io.{Dir,File}`; all `std.io.{Reader,Writer}` migrated to `std.Io.{Reader,Writer}` (Writergate). `std.mem.indexOf*` renamed to `std.mem.find*` (124 sites). `std.AutoHashMap` and `ArrayListUnmanaged` migrated to `.empty` init pattern. Upgraded `zxdrfile` dependency from v0.1.1 to v0.4.0 for Zig 0.16 compatibility. Pocket counts and descriptors verified identical on all 15 test structures.

### Added
- Electrostatic energy grid calculation (`energy.zig`) — LJ 12-6 VdW + sigmoidal dielectric electrostatics at 0.3 Å resolution with ACC/DON/neutral alpha sphere classification
- Built-in AMBER ff14SB partial charges (`residue_charges.zig`) — 1282 charge entries from amino12.lib (28 residues + N/C-terminal variants), enabling energy grids without external tools
- AMBER prmtop topology parser (`topology.zig`) — parse CHARGE, AMBER_ATOM_TYPE, RADII sections for explicit topology support
- Force field parameter table (`ff_params.zig`) — 43 AMBER atom types with VdW radius and well depth (ff99SBildn + ff14SB additions)
- Spatial coordinate grid (`coord_grid.zig`) — 1.0 Å resolution grid for fast 3×3×3 neighbor atom lookup during energy calculation
- OpenDX writer (`dx_writer.zig`) — per-pocket .dx file output for VMD visualization
- CLI: `-e/--energy` flag to enable energy grid calculation with built-in charges
- CLI: `-y/--topology <prmtop>` flag for explicit AMBER topology (implies `--energy`)
- Native PDB file reader (`pdb_reader.zig`) — read PDB files directly without Python preprocessing
- mmCIF reader (`mmcif_reader.zig`) — parse _atom_site records from .cif/.mmcif files
- CIF tokenizer (`cif_tokenizer.zig`) — streaming lexer for CIF/mmCIF format
- SASA module (`sasa.zig`) — Shrake-Rupley solvent-accessible surface area calculation
- Element symbol-to-atomic-number lookup (`atomicNumberFromSymbol`) covering ~50 elements
- Auto-detect input format from file extension (`.pdb`, `.cif`, `.mmcif`, or `.json`) in CLI
- Descriptor: `volume_score` — mean amino acid volume score for unique surrounding residues
- Descriptor: `surf_pol_vdw22` — polar SASA using 2.2 Å probe radius
- Descriptor: `surf_apol_vdw22` — apolar SASA using 2.2 Å probe radius
- Descriptor: `surf_vdw22` — total SASA (polar + apolar)
- Descriptor: `alpha_density` — mean pairwise distance between alpha sphere centers
- Descriptor: `max_alpha_distance` — maximum pairwise distance between sphere centers
- Descriptor: `mean_local_hyd_density` — mean apolar overlap count per apolar sphere
- Descriptor: `flexibility` — mean B-factor of contacted atoms (deduplicated)
- Descriptor: `prop_polar_atoms` — percentage of polar atoms among contacted atoms
- Post-descriptor quality filter (`dropLowQualityPockets`) matching fpocket's `dropSmallNpolarPockets()`
- Voronoi filtering: equidistance check, B-factor filter, barycenter distance filter (matching fpocket's testVvertice)

### Fixed
- **Union-find cluster ID normalization bug** — the normalization pass overwrote parent pointers with cluster IDs before all find() calls completed, corrupting the union-find structure and merging unrelated clusters into a single giant cluster. Fixed by resolving all roots first, then assigning contiguous IDs in a second pass.
- **Float precision mismatch** — atom coordinates and circumsphere centers are now truncated to f32 precision to match fpocket's C `float` storage. This ensures the Delaunay triangulation operates on the same precision inputs as fpocket's qvoronoi, producing correct clustering at the 2.4 Å threshold.
- **SASA neighbor occlusion** — pocket SASA now uses all nearby protein atoms (within 8.4 Å cutoff) as occlusion neighbors, not just pocket atoms. Fixes drug_score being 1000x too small.
- **Missing errdefer** — added errdefer on final toOwnedSlice in pdb_reader and mmcif_reader

### Changed
- Pocket assignment no longer merges pockets by barycenter distance (aligns with fpocket, which has no such step)
- Quickhull4d: hoisted visited allocation out of main loop for performance

### Removed
- `refinePockets()` and `mergePocketInto()` from pocket.zig (fpocket does not merge by barycenter)
- `refine_distance` parameter from PipelineParams

## [0.0.1] - 2026-02-24

### Added
- Core pocket detection pipeline (Voronoi -> clustering -> pockets)
- Pure Zig 3D Delaunay triangulation (Bowyer-Watson, no C dependencies)
- Robust geometric predicates (orient3d, insphere)
- SIMD-optimized distance calculations
- Spatial hash grid for O(1) neighbor queries
- Single-linkage hierarchical clustering
- Pocket descriptor calculation (partial dpocket subset; see descriptors.zig for pending fields)
- Drug score and pocket ranking
- JSON input/output (SoA format)
- Python PDB/mmCIF preprocessing script (gemmi)
- CLI with configurable parameters
- Benchmark harness (ReleaseFast)
