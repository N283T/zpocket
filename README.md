# zpocket

Fast, deterministic, non-AI protein pocket detection and druggability platform
in pure Zig, backed by exact computational geometry
([ztopo](https://github.com/N283T/ztopo)), shared structural-biology I/O
([zbiokit-commons](https://github.com/N283T/zbiokit-commons)), and Lean 4
formal verification.

## Features

### 11 Non-AI Pocket Detection Methods (`--method`)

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
| `consensus` | Multi-Detector Ensemble | Non-chaining greedy anchor clustering over `{alpha_sphere, castp, sitemap, topofield}` with giant-pocket guard |

### Pluggable Scorers (`--scorer`)

- **`auto` *(default)***: Selects the benchmark-verified default per detector —
  `calibrated` (`zscore` + `zdrug`) for `alpha_sphere`, `topofield`, `consensus`,
  `castp`, `ligsite`, `pocketpicker`, `ghecom`, `autosite`, and `qsitefinder`;
  `geometric` for `kvfinder`; and `sitemap` (`SiteScore`/`Dscore`) for `sitemap`.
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
- **Batch & MD Modes**:
  - `zpocket batch`: LPT file-size scheduled multi-threaded batch detection writing
    input-ordered JSONL plus optional `--csv` and `--parquet` summary tables.
  - `zpocket md`: Full MD trajectory pocket detection on XTC, TRR, DCD, and NetCDF
    (`.nc`/`.ncdf`) trajectories (with PDB/mmCIF/BCIF/GRO topology) or frame lists
    (`--list`), supporting `--stride`, `--start`, `--end`, JSONL, CSV, and Parquet.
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
  - [zbiokit-commons](https://github.com/N283T/zbiokit-commons) (`v0.11.2`)

```bash
zig build -Doptimize=ReleaseFast   # installs zig-out/bin/zpocket and zig-out/bin/zpocket-bench
zig build test --summary all
```

## Usage

```bash
# Single structure (JSON to stdout, default alpha_sphere + calibrated scorer)
zpocket protein.cif.gz
zpocket protein.bcif --method topofield -o pockets.parquet
zpocket protein.pdb --method castp --tunnels -o sites.cif
zpocket protein.cif --method consensus --export-vina box.txt --export-boltz pocket.yaml --export-mvsj view.mvsj

# Exact legacy fpocket scoring parity
zpocket protein.pdb --method alpha_sphere --scorer fpocket

# Energy grids (built-in ff14SB or AMBER prmtop) as MRC2014 + OpenDX
zpocket protein.pdb -e --energy-dir maps/
zpocket protein.pdb -y system.prmtop --energy-dir maps/

# Parallel batch detection (LPT scheduling, deterministic order)
zpocket batch --dir structures/ --method alpha_sphere --threads 8 --parquet pockets.parquet > pockets.jsonl
zpocket batch --list files.txt --csv pockets.csv -o pockets.jsonl

# MD trajectory pocket tracking (XTC / TRR / DCD / NetCDF)
zpocket md -t traj.xtc topology.gro --stride 10 --threads 8 --parquet md_pockets.parquet > frames.jsonl
zpocket md --list frames.txt --method topofield --csv md_pockets.csv
```

Run `zpocket --help`, `zpocket batch --help`, or `zpocket md --help` for the full option list.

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

## Benchmarks

Evaluated in `ReleaseFast` on Apple Silicon with **0 structure failures** across
external holdouts (`posebusters_428`: 428 structures / 675 sites; `astex_85`: 85
structures / 148 sites; `nrdld_110`: 110 sites, 68 druggable / 42 less druggable)
and 5-axis zero-leakage local PDB holdouts (`holo_test`: 227 structures / 587
sites; strict `apo_holo_test`: 121 apo–holo pairs / 258 sites with 0 non-polymer
atoms within 4 Å).

### Pocket Localization (`DCA <= 4.0 Å`: Top-1 / Top-3, Pooled AUROC)

| Method : Scorer | PoseBusters 428 | Astex 85 | `holo_test` 227 | `apo_holo_test` 121 |
|---|---:|---:|---:|---:|
| `alpha_sphere:calibrated` *(auto)* | **65.4% / 81.1%** (0.900) | 63.5% / 82.4% (0.923) | **66.1% / 82.4%** (0.904) | 45.5% / **69.4%** (0.900) |
| `consensus:calibrated` *(auto)* | 55.8% / 74.3% (0.868) | **64.7%** / 78.8% (0.898) | 56.4% / 72.2% (0.880) | 43.0% / 65.3% (0.876) |
| `topofield:calibrated` *(auto)* | 50.0% / 65.4% (0.895) | 58.8% / 76.5% (0.943) | 52.0% / 69.6% (0.911) | 39.7% / 60.3% (0.909) |
| `sitemap:sitemap` *(auto)* | 48.8% / 61.9% (0.904) | 56.5% / 68.2% (**0.970**) | 46.7% / 60.8% (0.909) | 35.5% / 52.9% (0.866) |
| `castp:calibrated` *(auto)* | 48.4% / 63.8% (0.850) | 48.2% / 65.9% (0.873) | 42.7% / 60.8% (0.816) | 40.5% / 53.7% (0.794) |
| `ghecom:calibrated` *(auto)* | 46.5% / 68.0% (**0.921**) | 51.8% / 77.6% (0.937) | 49.3% / 74.4% (**0.940**) | **46.3%** / 66.9% (**0.920**) |
| `kvfinder:geometric` *(auto)* | 44.4% / 61.2% (0.871) | 52.9% / 72.9% (0.936) | 39.2% / 62.1% (0.872) | 27.3% / 49.6% (0.816) |
| `ligsite:calibrated` *(auto)* | 44.2% / 61.9% (0.880) | 57.6% / **87.1%** (0.904) | 42.7% / 61.2% (0.873) | 26.4% / 45.5% (0.810) |
| `pocketpicker:calibrated` *(auto)* | 43.7% / 64.5% (0.902) | 47.1% / 67.1% (0.931) | 47.1% / 67.4% (0.915) | 34.7% / 57.9% (0.903) |
| `autosite:calibrated` *(auto)* | 42.1% / 61.4% (0.910) | 52.9% / 76.5% (0.937) | 42.3% / 65.6% (0.895) | 32.2% / 54.5% (0.877) |
| `alpha_sphere:fpocket` *(legacy)* | 40.2% / 60.3% (0.743) | 35.3% / 65.9% (0.781) | 41.0% / 53.3% (0.577) | 28.9% / 41.3% (0.543) |

### Druggability (`NRDLD 110`: 68 Druggable / 42 Less Druggable)

| Method | Unbiased 5-Fold Superfamily-Grouped CV (ROC-AUC / PR-AUC / MCC) | Compiled `zdrug` ROC-AUC *(deploy check)* |
|---|---:|---:|
| `alpha_sphere:calibrated` | **0.890** / 0.923 / 0.602 | 0.945 *(in-sample)* |
| `consensus:calibrated` | **0.888** / 0.921 / 0.657 | 0.884 |
| `sitemap:calibrated` | **0.867** / 0.915 / **0.678** | 0.888 *(native `Dscore`: 0.814)* |
| `topofield:calibrated` | **0.842** / 0.858 / 0.523 | 0.904 |
| `castp:calibrated` | **0.806** / 0.887 / 0.532 | 0.839 |

> **Methodology & caveats**: Compiled `zdrug` weights in `src/score/calibrated.zig`
> were fit on all 110 NRDLD sites at nested-CV `λ = 0.5`, so the `0.945` ROC-AUC on
> `alpha_sphere` is an *in-sample* deployment check; the **5-fold superfamily-grouped
> CV** column (82 UniProt+Pfam+SCOP2B-SF components, zero fold overlap) is the
> unbiased out-of-sample estimate. On non-`alpha_sphere` detectors (`castp`,
> `sitemap`), `zdrug` ranks strongly (`0.839–0.888` ROC-AUC) but raw probabilities
> shift below `0.50` due to detector-specific depth scales; use `Dscore`
> (`--scorer sitemap`) or detector-specific thresholds when thresholding at `0.50`.

### Single-Protein Latency (Apple Silicon, Unloaded Sequential, Astex `n = 25`)

| Method : Scorer | 8 Threads Median / p95 (ms) | 1 Thread Median / p95 (ms) |
|---|---:|---:|
| `alpha_sphere:calibrated` | **20.6** / 39.7 | 40.4 / 96.9 |
| `castp:calibrated` | **41.5** / 93.0 | 45.0 / 97.7 |
| `ligsite:calibrated` | **45.2** / 99.0 | 132.5 / 320.8 |
| `sitemap:calibrated` | **62.5** / 135.0 | 398.7 / 873.5 |
| `topofield:calibrated` | **83.7** / 226.0 | 205.6 / 577.3 |
| `kvfinder:calibrated` | **95.4** / 230.8 | 308.2 / 687.9 |
| `ghecom:calibrated` | **124.9** / 281.0 | 421.3 / 1006.3 |
| `consensus:calibrated` | **189.3** / 502.6 | 642.1 / 1662.4 |

### Known Limitations

- **Cryptic apo pockets (`> 2.5 Å` RMSD, `n = 12`)**: Single-structure static
  detectors recover `33%–42%` Top-1 DCA on collapsed apo conformations; use
  `zpocket md` over MD trajectories or conformational ensembles for cryptic sites.
- **`kvfinder` under `--scorer calibrated`**: Because `kvfinder` was excluded from
  pooled `zscore` training and has bulk-frontier-eroded depth distributions,
  `--scorer auto` pairs `kvfinder` with `.geometric`; passing `--scorer calibrated`
  explicitly degrades `kvfinder` accuracy.
- **Differences from fpocket**: `alpha_sphere` with `--scorer fpocket` fixes
  fpocket's SASA self-burial bug (upstream `Discngine/fpocket#193`, scaling SASA
  terms by `0.5` inside the legacy score formula while reporting true areas),
  uses exact union-of-balls volume by default (`--volume mc` for Monte Carlo),
  and computes in `f64`.

## Project Structure

```
src/
├── main.zig, cli.zig, root.zig, timing.zig
├── apps/        pipeline.zig, batch.zig, md.zig
├── model/       structure_view.zig, candidate.zig, descriptors.zig, params.zig
├── detectors/   detector.zig, alpha_sphere.zig, castp.zig, grid_ray.zig,
│                dual_probe.zig, energy_probe.zig, topofield.zig
├── describe/    consensus.zig
├── score/       scorer.zig, calibrated.zig, fpocket.zig, sitemap.zig,
│                autosite.zig, topofield.zig
├── geom/        triangulation.zig, clustering.zig, pocket_sasa.zig,
│                convex_hull.zig, voxel_grid.zig, watershed.zig, simd.zig, vec.zig
├── chem/        energy_grid.zig, probe_field.zig, topology.zig, ff_params.zig,
│                residue_charges.zig, amino_acid.zig, electroneg.zig
└── io/          loader.zig, json.zig, table.zig, struct_out.zig,
                 volume_out.zig, adapters.zig
bench/main.zig   zpocket-bench harness
proofs/          Lean 4 proofs (spatial.Grid equivalence + TopoField.lean)
scripts/         cmp_pockets.py, vs_fpocket.py, pdb_to_json.py
```

## License

MIT
