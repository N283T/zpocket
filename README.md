# zpocket

Fast, deterministic, non-AI protein pocket detection and druggability platform
in pure Zig, backed by exact computational geometry
([ztopo](https://github.com/N283T/ztopo)), shared structural-biology I/O
([zbiokit-commons](https://github.com/N283T/zbiokit-commons)), and Lean 4
formal verification.

## Features

### 12 Pocket Detection Methods (`--method`: 11 Non-AI + `sasrank` Pure-Zig GBDT)

| Method | Family | Key Mechanism |
|---|---|---|
| `alpha_sphere` *(default)* | Voronoi / Delaunay | Exact regular triangulation (`ztopo`), alpha-sphere filtering, single-linkage clustering, exact union-of-balls volume |
| `castp` | Discrete Flow / Topology | Weighted alpha-complex discrete flow (`ztopo.flow`), exact analytical pocket/void volume, H2 persistence, optional Voronoi exit tunnels (`--tunnels`, CAVER/MOLE) |
| `ligsite` | Grid Ray-Casting | 7-direction Protein-Solvent-Protein (PSP) scanning on 3D voxel grid |
| `pocketpicker` | Grid Ray-Casting | 30-direction isotropic buriedness scanning in the surface shell |
| `ghecom` | Multiscale Morphology | Exact 3D Euclidean distance transform (EDT) multiscale morphological closing with `R_inaccess` film trimming |
| `kvfinder` | Dual-Probe Morphology | Dual-probe (`probe_in`/`probe_out`) cavity extraction with bulk-frontier erosion (`--removal-distance`) |
| `autosite` | Energy Probe | Multi-probe (`C`, `OA`, `HD`) AMBER ff14SB affinity grids (`AutoGrid` 8.5 Å cutoff) with 26-CC fill clustering |
| `sitemap` | Energy Probe | Sheltered site points passing vdW energy and 110-ray Fibonacci enclosure (`e >= 0.4`) with hydrophobic/hydrophilic typing |
| `qsitefinder` | Energy Probe | United-atom methyl (`CH3`) vdW interaction probe grid clustering |
| `topofield` | Topological + Physical Field | Discrete flow ∪ multiscale closing + persistence watershed splitting + `B_Ω²`-weighted Helmholtz probe-field & ligand-size `V_cap` core integral (`--topofield-ablation`) |
| `sasrank` | SAS-Point GBDT | P2Rank-inspired segmentation-free Fibonacci SAS points + 40 local chemical/energy/physics descriptors + zero-dependency pure-Zig flat-array LightGBM GBDT (`sum(p_i²)` clustering) |
| `consensus` | Multi-Detector Ensemble | Non-chaining greedy anchor clustering over `{alpha_sphere, castp, sitemap, topofield}` with giant-pocket guard |

### Pluggable Scorers (`--scorer`)

- **`auto` *(default)***: Selects the benchmark-verified default per detector —
  `calibrated` (`zscore` + `zdrug`) for `alpha_sphere`, `topofield`, `consensus`,
  `castp`, `ligsite`, `pocketpicker`, `ghecom`, `autosite`, and `qsitefinder`;
  `geometric` for `kvfinder`; `sitemap` (`SiteScore`/`Dscore`) for `sitemap`;
  and native `sasrank` (`sum(p_i²)` + NRDLD `zdrug`) for `sasrank`.
  Any explicit `--scorer` overrides `auto`.
- **`calibrated`** *(alias: `zscore`)*: Zero-leakage L2-regularized linear-logistic
  ligandability (`zscore`, 17 scale-free detector-agnostic descriptors fit strictly
  on Track B training splits with zero holdout leakage) and separate NRDLD 110
  druggability (`zdrug`, 5-fold superfamily-grouped CV). Strictly local (no
  per-protein min-max normalization), so scores are comparable across proteins.
- **`sitemap`** *(aliases: `sitescore`, `dscore`)*: Halgren (2009) `SiteScore`
  and `Dscore` on any detector's pockets.
- **`autosite`**: Ravindranath & Sanner (2016) `v * buriedness^2 / r_g` composite
  score (plus Halgren `Dscore`).
- **`topofield`**: `TopoField` `B_Ω²`-weighted Helmholtz probe-field `V_cap` core
  integral.
- **`fpocket`**: Legacy fpocket pocket & drug score weights (exact legacy parity
  on `alpha_sphere`, with corrected non-self-buried SASA scaled by 0.5 inside the
  score formula).
- **`geometric`**, **`druggability`**, **`energy`**: Detector-agnostic geometric,
  empirical druggability, and probe interaction energy scorers.

### Modern I/O, Trajectories & Downstream Adapters

Built on `zbiokit-commons@v0.11.2`:

- **Inputs**: PDB (`.pdb`/`.ent`), mmCIF (`.cif`/`.mmcif`), BinaryCIF (`.bcif`),
  and GRO (`.gro`), all with transparent `.gz`, `.zst`, and `.lz4` decompression.
  Single-pass parsing preserves both `label_*` and `auth_*` residue numbering and
  retains non-water `HETATM` atoms as SASA buriers.
- **Primary Outputs (`-o`)**: Clean JSON to stdout by default, or auto-dispatched
  by extension to `.json`, `.csv`, Snappy-compressed Apache `.parquet`, or compact
  mmCIF (`.cif`/`.mmcif`) / BinaryCIF (`.bcif`) site annotations (`_zpocket_site`,
  `_zpocket_residue`, `_zpocket_point` — without duplicating full receptor coordinates).
- **SASRank, Batch, MD, NMA Dynamic & ProbeInflate Modes**:
  - `zpocket sasrank` (`SASRank`): Clean-room, zero-dependency pure-Zig
    **P2Rank-inspired segmentation-free SAS-point + flat-array GBDT (+ optional
    verified physics)** pocket & cryptic-site engine. Samples deterministic
    Fibonacci-sphere SAS points (`r_vdw + 1.4 Å`, 24 pts/atom), computes 34
    static multiscale protrusion, 42-ray analytic enclosure, linear-decay local
    chemistry, residue, and ff14SB Helmholtz probe-energy descriptors (plus 6
    optional `--physics` ENM/PRS/MSF/Top8000 rotamer channels, zeroed in static
    mode), scores points with embedded zero-leakage LightGBM weights
    (`--profile ligand|cryptic|cryptic-static|cryptic-physics`) or runtime JSON
    models (`--model <path.json>`), clusters positive points at `3.0 Å` on
    Lean-proven `spatial.Grid` with P2Rank `sum(p_i²)` scoring + NRDLD `zdrug`,
    and emits per-residue `ResidueSasRankProfile` (`max_prob`, `top3_mean_prob`,
    `sum_p2`, `n_sas_points`), JSON/JSONL/CSV/Parquet/mmCIF/BCIF, Vina/Boltz-2/MVSJ,
    and compact `ZSRK` v1 binary / JSONL feature dumps (`--dump-features`, `--dump-only`).
  - `zpocket inflate` (`ProbeInflate`): Single-shot **Directed-LRT + Elastic
    Mechanics + Zero-MD Top8000 Side-Chain Rotamer Gate Cryptic Pocket Engine**.
    Extracts subsurface tiny micro-void & shallow indentation seeds (`r ∈ [2.0, 4.5] Å`,
    below fpocket's `3.4 Å` floor) with exact 42-ray analytic enclosure, runs a
    single `znma` eigendecomposition (`--enm auto`: `pfanm ≤ 600` / `rtb > 600`)
    wired to `znma.mechanics` (Directed LRT opening compliance & cooperative
    breathing ratio, thermal/unit Binding Leverage `L_10`, Fast-DPA perturbation
    entropy, Sacquin-Mora mechanical rigidity contrast `CV(k_i)`) and `znma.prs`,
    evaluates canonical Top8000 side-chain rotamer gates for all 14 gatekeeper
    residues (`< 1e-12 Å` exact Rodrigues covalent bond preservation), applies
    localized single-shot physical probe inflation (rigid-residue lifted LRT +
    `AutoGrid` clash guard `≥ 1.8 Å` + clash-free rotamer patch + `energy_grid`
    C/OA/HD probe affinity) on the top `--max-inflate-loci` (default `32`) sites,
    and ranks both sites and per-residue `ResidueInflateProfile` using zero-leakage
    calibrated physical weights (`L2-17`, fit strictly on CryptoBench `train-0..3`).
    Supports `--ablation seeds|lrt|mechanics|rotamer|full`, `--leverage-weight thermal|unit`,
    JSON/JSONL/Snappy Parquet, `--mrc-inflate`, `--export-opened-cif`, and Vina/Boltz-2.
  - `zpocket dyn`: Physics-based **NMA-driven dynamic, cryptic & allosteric pocket
    engine** built on [znma](https://github.com/N283T/znma). Automatically selects
    parameter-free ANM (`pfanm`, `≤ 600` residues) or RTB (`> 600` residues) via
    `--enm auto` (or explicit `pfanm`/`anm`/`rtb`), lifts low-frequency collective
    modes to all heavy atoms via rigid-residue Kabsch isometries (`< 1e-12 Å`
    intra-residue bond preservation) with an `AutoGrid` steric-clash damping guard
    (`≥ 1.8 Å`), tracks pockets deterministically across Boltzmann-weighted frames,
    and scores dynamic tracks with `--rank hybrid|max|cryptic|allosteric` plus
    Linear Response Theory (PRS) allosteric effectiveness, sensitivity, compliance,
    and distal (`≥ 8.0 Å`, top-20) pocket-to-pocket couplings. Emits JSON/JSONL,
    Snappy Parquet (`--parquet`), 3D openness frequency & cryptic opening gain
    volumetric maps (`--mrc-freq`, `--mrc-cryptic`), exact NMA-opened all-atom
    mmCIF (`--export-opened-cif`), and Vina/Boltz-2 adapters.
  - `zpocket batch`: LPT file-size scheduled multi-threaded batch detection writing
    input-ordered JSONL plus optional `--csv` and `--parquet` summary tables.
  - `zpocket md`: Full MD trajectory pocket detection on XTC, TRR, DCD, and NetCDF
    (`.nc`/`.ncdf`) trajectories (with PDB/mmCIF/BCIF/GRO topology) or frame lists
    (`--list`), supporting `--stride`, `--start`, `--end`, JSONL, CSV, and Parquet.
- **Shape Anisotropy, Koenderink Curvature & Multi-Physics Region Profiling (`geom/shape_curvature.zig`, `describe/region.zig`)**:
  - Extended `PocketDescriptors` with 3×3 symmetric Jacobi principal-axes shape ratios
    (`sphericity`, `elongation`, `flatness`, `anisotropy`), exact Delaunay convex-hull
    surface area & `rugosity`, Koenderink Shape Index (`shape_index_mean`, `shape_index_p10`)
    & `curvedness_mean` via weighted quadratic Monge-patch fits on SAS points, and
    size-normalized extensive metrics (`vol_norm_sasa`, `area_norm_sasa`, `n_protein_res`).
  - `zpocket.describe.region`: Shared per-protein `ProteinProfileContext` + `profileRegion`
    for ligand-anchored (4.5 / 6.0 Å), explicit-residue, or de-novo pocket profiling across
    geometry, `ztopo.flow`/tunnels, ff14SB 4-probe energies, `znma` mechanics (raw +
    within-protein Z-score & percentile rank), `sasrank`, and `inflate`, plus boundary-free
    SAS point-cloud CSV/JSONL export (`writeFgwCloudCsv` / `writeFgwCloudJsonl`) for `zot fgw`.
- **Volumetric Maps (`-e` / `-y` / `--energy-dir`)**: Per-pocket LJ 12-6 VdW and
  sigmoidal-dielectric electrostatic grids (8.5 Å `AutoGrid` cutoff, built-in
  AMBER ff14SB charges or explicit `-y <prmtop>`) exported as MRC2014 (`.mrc`) and
  OpenDX (`.dx`).
- **Downstream Export Adapters**:
  - `--export-vina <path>`: AutoDock Vina / GNINA box config (+4 Å padding per side).
  - `--export-boltz <path>`: Boltz-2 pocket constraints YAML (`label_*` with `auth_*` fallback).
  - `--export-mvsj <path>`: MolViewSpec JSON (`.mvsj`) for Mol\* visualization (`--top N`).

All modes produce bit-identical output for any `--threads`.

## Requirements & Build

- Zig `0.17.1`
- Dependencies fetched automatically by `zig build`:
  - [ztopo](https://github.com/N283T/ztopo) (regular triangulation, discrete flow, exact union-of-balls volume)
  - [znma](https://github.com/N283T/znma) (ENM normal modes `pfANM`/`ANM`/`RTB`, Perturbation Response Scanning / LRT allostery, rigid-residue lifting)
  - [zbiokit-commons](https://github.com/N283T/zbiokit-commons) (`v0.11.2`)

```bash
zig build -Doptimize=ReleaseFast   # installs zig-out/bin/zpocket and zig-out/bin/zpocket-bench
zig build test --summary all
```

## Usage

```bash
# Single structure (JSON to stdout, default alpha_sphere + calibrated scorer)
zpocket protein.cif.gz
zpocket protein.bcif --method sasrank -o pockets.json
zpocket protein.bcif --method topofield -o pockets.parquet
zpocket protein.pdb --method castp --tunnels -o sites.cif
zpocket protein.cif --method consensus --export-vina box.txt --export-boltz pocket.yaml --export-mvsj view.mvsj

# SASRank pure-Zig GBDT pocket & cryptic-site engine
zpocket sasrank protein.cif.gz --profile ligand --threads 8 -o sasrank.json
zpocket sasrank apo_protein.cif.gz --profile cryptic-static --threads 8 --parquet pockets.parquet -o cryptic.json
zpocket sasrank apo_protein.cif.gz --profile cryptic-physics --threads 8 --export-vina box.txt --export-boltz pocket.yaml
zpocket sasrank protein.cif.gz --model custom_lgb.json --point-threshold 0.40 --cif sites.cif --bcif sites.bcif
zpocket sasrank protein.cif.gz --dump-only --dump-features features.bin --threads 8

# Exact legacy fpocket scoring parity
zpocket protein.pdb --method alpha_sphere --scorer fpocket

# Energy grids (built-in ff14SB or AMBER prmtop) as MRC2014 + OpenDX
zpocket protein.pdb -e --energy-dir maps/
zpocket protein.pdb -y system.prmtop --energy-dir maps/

# Parallel batch detection (LPT scheduling, deterministic order)
zpocket batch --dir structures/ --method alpha_sphere --threads 8 --parquet pockets.parquet > pockets.jsonl
zpocket batch --list files.txt --csv pockets.csv -o pockets.jsonl

# Single-shot Directed-LRT + Mechanics + Top8000 Rotamer ProbeInflate engine
zpocket inflate apo_protein.cif.gz --threads 8 \
  --mrc-inflate inflate_density.mrc --export-opened-cif opened_inflate.cif \
  --export-vina box.txt --export-boltz pocket.yaml --parquet sites.parquet -o inflate_report.json
zpocket inflate apo_protein.cif.gz --ablation rotamer --leverage-weight thermal --jsonl > sites.jsonl

# NMA-driven dynamic, cryptic & allosteric pocket engine (`--enm auto`, `--rank hybrid`)
zpocket dyn apo_protein.cif.gz --threads 8 \
  --mrc-freq openness.mrc --mrc-cryptic cryptic_gain.mrc \
  --export-opened-cif opened.cif --export-vina box.txt --export-boltz pocket.yaml \
  --parquet tracks.parquet -o dyn_report.json
zpocket dyn protein.cif.gz --rank allosteric --allosteric-min-dist 8.0 --jsonl > tracks.jsonl

# MD trajectory pocket tracking (XTC / TRR / DCD / NetCDF)
zpocket md -t traj.xtc topology.gro --stride 10 --threads 8 --parquet md_pockets.parquet > frames.jsonl
zpocket md --list frames.txt --method topofield --csv md_pockets.csv
```

Run `zpocket --help`, `zpocket sasrank --help`, `zpocket inflate --help`, `zpocket dyn --help`, `zpocket batch --help`, or `zpocket md --help` for the full option list.

## Formal Verification (Lean 4)

The `proofs/` Lean 4 project (`cd proofs && lake build`) machine-checks core
geometric and scoring invariants with **0 `sorry`** and no custom axioms:

- **Spatial cell-list equivalence (`Cell.lean`, `Clustering.lean`, `Queries.lean`, `Float.lean`, `FloatConcrete.lean`, `Pruned.lean`, `UnionFind.lean`)**:
  Proves that the `spatial.Grid` cell-list scans used in single-linkage clustering
  and SASA surrounding-atom search return the exact brute-force results, IEEE-754
  rounding included.
- **`TopoField` invariants (`TopoField.lean`, 14 theorems, 0 `sorry`)**:
  1. Multiscale morphological closing extensivity, radius monotonicity in normed
     spaces, and clearance lower bound (`R_inaccess(x) >= r_clear(x)`).
  2. Persistence watershed seed set antitonicity/monotonicity in `τ_pers`,
     `V_min_sub`, and `η_max`, plus zero over-fragmentation on single-peak cavities.
  3. Helmholtz free-energy density bounds (`min(E) - kT log 3 <= E_best <= min(E)`).
  4. `V_cap` core integral non-negativity, cap monotonicity, uniform boundedness
     independent of pocket volume, and strict invariance under adding distant
     protein domains beyond the interaction cutoff.
- **`DynPocket` invariants (`DynPocket.lean`, 37 theorems, 0 `sorry`)**:
  1. Exact intra-residue bond-length invariance under rigid-residue linear
     isometries and concrete 3×3 orthogonal matrices (`Rᵀ R = I`).
  2. Harmonic mode energy non-negativity, Boltzmann weight positivity /
     antitonicity / `[0, 1]` openness probability normalization.
  3. Linear Response Theory Green's function symmetry & positive
     semidefiniteness (`fᵀ G f ≥ 0`), plus symmetric residue- and pocket-level
     PRS couplings (`R(A, B) = R(B, A) ≥ 0`).
  4. Noise-gated `cryptic_score`, `hybrid_score`, and `allosteric_score`
     non-negativity, zero-on-static/flicker suppression, monotonicity, and
     uniform `[0, 1]` bounds for calibrated scorers.

- **`ProbeInflate` invariants (`ProbeInflate.lean`, 27 theorems, 0 `sorry`)**:
  1. Variational minimum-energy Directed-LRT inflation bound (`Δr² / (2 χ_open) ≤ E(q)`
     via weighted Cauchy-Schwarz) with exact attainment at `q*`, plus `coop_ratio` positivity.
  2. Exact Rodrigues dihedral rotation dot-product, covalent bond-length, bond-angle,
     and axis-atom invariance (`CA -> CB` χ1, `CB -> Xγ` χ2).
  3. Thermodynamic cavitation score non-negativity, hydrophobic-gain monotonicity,
     and antitonicity in elastic energy, rotamer transition cost, and core strain.
  4. Fast-DPA perturbation entropy non-negativity, wall rigidity `CV(k_i)` zero-on-uniform
     core property, and calibrated logistic sigmoid `(0, 1)` bounds & monotonicity.
- **`SASRank` invariants (`SasRank.lean`, 21 theorems, 0 `sorry`)**:
  1. Flat-array GBDT bounded traversal termination (under preorder topological
     indexing) and deterministic range bounds (`min_leaf ≤ evalTree ≤ max_leaf`,
     plus ensemble sum bounds).
  2. Logistic sigmoid `(0, 1)` bounds, `σ(0) = 1/2`, and strict monotonicity.
  3. P2Rank squared-probability cluster score `S(C) = ∑ p_i²` non-negativity,
     subset monotonicity, strict monotonicity upon adding any positive-probability
     SAS point, and cardinality upper bound for `p_i ∈ [0, 1]`.
  4. Linear-decay local chemistry weight `w(d, R) ∈ [0, 1]` bounds, boundary
     values, and distance antitonicity.
- **`ProfileGeometry` invariants (`ProfileGeometry.lean`, 30 `#audit` theorems, 173 total in `ZpocketProofs`, 0 `sorry`)**:
  1. Koenderink Shape Index `S(k₁, k₂) ∈ [-1, 1]`, exact positive scale invariance
     `S(c k₁, c k₂) = S(k₁, k₂)`, concavity/convexity sign (`k₁, k₂ < 0 → S < 0`),
     and canonical spherical cup (`-1`), cap (`+1`), and saddle (`0`) landmarks.
  2. Koenderink Curvedness `C(k₁, k₂) = √((k₁² + k₂²) / 2) ≥ 0`, zero characterization,
     symmetry, and positive 1-homogeneity (`C(c k₁, c k₂) = c · C(k₁, k₂)`).
  3. Principal-axes shape-tensor ratios (`elongation`, `flatness`, `anisotropy`)
     bounded in `[0, 1]` and scale-invariant for `λ₁ ≥ λ₂ ≥ λ₃ ≥ 0`.
  4. Within-protein Z-score exact shift & positive scale invariance (`Z(a x + b) = Z(x)`
     for `a > 0`) and zero-sum identity (`∑ Z(x) = 0`).

## Known Limitations

- **`sasrank` on flat exposed grooves & buried `SAS = 0` residues**:
  `sasrank` relies on solvent-accessible surface points and multiscale burial
  features, so flat, highly exposed grooves can be under-scored relative to
  geometric detectors (`alpha_sphere`, `topofield`), and completely buried
  residues with zero exposed SAS points receive score `0.0` (use `zpocket inflate`
  or `zpocket dyn` for occluded cavities requiring conformational opening).
- **Cryptic sidechain-gated & disordered pockets**: Rigid-residue NMA (`zpocket dyn`)
  captures collective backbone hinge/loop openings, not openings gated solely by
  local sidechain rotamer flips or disorder-to-order folding. Raw `nma_msf` and
  `prs_sensitivity` reflect solvent-exposed loop flexibility rather than binding
  affinity (prefer `hybrid`, `max`, or `--rank allosteric`). For explicit
  sidechain flexibility, pair with `zpocket inflate` or `zpocket md`.
- **`kvfinder` under `--scorer calibrated`**: `--scorer auto` pairs `kvfinder`
  with `.geometric`; passing `--scorer calibrated` explicitly is not calibrated
  for `kvfinder`'s bulk-frontier-eroded depth scale.
- **Differences from fpocket**: `alpha_sphere` with `--scorer fpocket` fixes
  fpocket's SASA self-burial bug (upstream `Discngine/fpocket#193`, scaling SASA
  terms by `0.5` inside the legacy score formula while reporting true areas),
  uses exact union-of-balls volume by default (`--volume mc` for Monte Carlo),
  and computes in `f64`.

## Project Structure

```
src/
├── main.zig, cli.zig, root.zig, timing.zig
├── apps/        pipeline.zig, batch.zig, md.zig, dyn.zig, inflate.zig, sasrank.zig
├── sasrank/     root.zig, surface.zig, features.zig, gbdt.zig, cluster.zig, models.zig
├── dyn/         root.zig, ensemble.zig, tracker.zig, cryptic.zig
├── inflate/     root.zig, seeds.zig, rotamer_gate.zig, engine.zig
├── model/       structure_view.zig, candidate.zig, descriptors.zig, params.zig
├── detectors/   detector.zig, alpha_sphere.zig, castp.zig, grid_ray.zig,
│                dual_probe.zig, energy_probe.zig, topofield.zig
├── describe/    consensus.zig, region.zig
├── score/       scorer.zig, calibrated.zig, fpocket.zig, sitemap.zig,
│                autosite.zig, topofield.zig
├── geom/        triangulation.zig, clustering.zig, pocket_sasa.zig,
│                convex_hull.zig, shape_curvature.zig, voxel_grid.zig,
│                watershed.zig, simd.zig, vec.zig
├── chem/        energy_grid.zig, probe_field.zig, topology.zig, ff_params.zig,
│                residue_charges.zig, amino_acid.zig, electroneg.zig
└── io/          loader.zig, json.zig, table.zig, struct_out.zig,
                 volume_out.zig, adapters.zig
bench/main.zig   zpocket-bench harness
proofs/          Lean 4 proofs (spatial.Grid + TopoField + DynPocket + ProbeInflate + SasRank + ProfileGeometry)
scripts/         cmp_pockets.py, vs_fpocket.py, pdb_to_json.py
```

## License

MIT
