# zpocket

Protein pocket detection in Zig, following
[fpocket](https://github.com/Discngine/fpocket): alpha spheres from a
Delaunay triangulation of the atom centres, single-linkage clustering,
pocket descriptors, fpocket's pocket and drug scores. Where fpocket has a
bug, zpocket computes the corrected value; see "Differences from fpocket".

## Requirements

- Zig 0.17.1
- [ztopo](https://github.com/N283T/ztopo) checked out next to this
  repository (`../ztopo`; path dependency). It provides the regular
  triangulation and the union-of-balls volume.
- ztraj is fetched by `zig build` (XTC/DCD reading).

## Build

```bash
zig build -Doptimize=ReleaseFast   # zig-out/bin/zpocket, zig-out/bin/zpocket-bench
zig build test
```

## Usage

```bash
zpocket protein.pdb                  # writes protein_out/ (fpocket layout)
zpocket structure.cif -o out_dir     # mmCIF input, custom output directory
zpocket --json protein.pdb           # JSON to stdout, no directory
zpocket --threads 1 protein.pdb      # descriptor threads (default: CPU count)
zpocket --volume mc protein.pdb      # Monte Carlo volume instead of the exact one
zpocket --timing --json protein.pdb > /dev/null   # stage times on stderr
zpocket -e protein.pdb               # energy grids with built-in ff14SB charges
zpocket -y topology.prmtop protein.pdb

zpocket batch --dir structures/ --threads 8 > pockets.jsonl
zpocket batch --list files.txt -o pockets.jsonl
zpocket md -t traj.xtc topology.pdb --csv descriptors.csv > frames.jsonl
zpocket md --list frames.txt --stride 10
```

Input format follows the extension: `.pdb`/`.ent`, `.cif`/`.mmcif`, else
JSON (SoA atom data, see `scripts/pdb_to_json.py`). `zpocket --help`,
`zpocket batch --help` and `zpocket md --help` list all options.

The directory output contains `<name>_out.pdb`, `<name>_out.cif`,
`<name>_info.txt`, `<name>_pockets.pqr`, `<name>_pockets.json`, PyMOL and
VMD scripts, and `pockets/pocket<N>_atm.pdb` / `pocket<N>_vert.pqr` per
pocket (plus `.dx` energy grids with `-e`/`-y`). Alpha spheres use residue
name `01`; `--stp` writes fpocket's `STP`.

Results do not depend on `--threads`.

## Pipeline

1. Parse ATOM records for detection, and ATOM plus non-water HETATM records
   as the atoms that bury surface in the SASA calculation.
2. Delaunay triangulation of the atom centres (ztopo).
3. Alpha spheres: circumspheres with radius in [3.4, 6.2] Å, filtered by
   B-factor, barycentre distance and polarity as in fpocket.
4. Single-linkage clustering at 2.4 Å.
5. Pockets with at least 15 spheres.
6. Descriptors per pocket: volume, convex hull volume, SASA at 1.4 and
   2.2 Å probe, hydrophobicity, polarity, charge, flexibility, alpha sphere
   statistics, amino acid composition. Kept pockets are processed in parallel.
7. Normalisation, pocket score and drug score, fpocket's quality filter,
   ranking by score.

The grid (cell list) scans in clustering and in the SASA surrounding-atom
search are proven in Lean 4 to return the brute-force results, rounding
included (`proofs/`).

## Differences from fpocket

zpocket is compared against fpocket master (16ff6d5, the fixes for 4.2.5)
built with `plans/notes/fpocket-verification.patch`, which fixes the SASA
self-burial on the fpocket side. With it, on the five mini_bench structures,
1ss8 and 1aon, pocket counts and alpha sphere sets are equal (one 1aon
cluster forms differently), and SASA differs on 7 of 1245 pockets by one test
point at a rounding boundary. Releases up to 4.2.4 have further bugs that
master fixes (lost qvoronoi output, B-factor minimum, Monte Carlo box, mmCIF
radii, residues without chain); zpocket never had them. See
`plans/notes/fpocket-verification-patches-README.md`.

- **SASA self-burial.** fpocket's check that skips the atom itself compares
  pointers into two different atom arrays and never fires, so each atom
  buries about half of its own test points. zpocket's areas are therefore
  about twice fpocket's (median ratio 1.90-2.07 per structure). Open
  upstream as Discngine/fpocket#193.
- **Scores.** fpocket's score weights were fitted on the halved areas.
  zpocket scales the SASA terms of the pocket score and drug score by 0.5
  (`scoring.fpocket_sasa_calibration`) and reports the corrected areas. On
  the seven structures compared, the top pocket of an fpocket build without
  the self-burial fix is zpocket's rank 1 or 2. Refitting the weights on
  corrected areas is open.
- **Volume.** By default the exact volume of the union of the alpha spheres
  shrunk by 1.6 Å, the region fpocket's Monte Carlo estimate samples.
  `--volume mc` keeps the estimate, with a seed per pocket. fpocket's own estimate scatters by 1.5-2% (95th
  percentile) around the exact value, without bias. The exact value comes
  from ztopo's `measure.unionOfBallsOf`, which perturbs each squared radius
  by at most a relative 2^-27 (volume within about 1e-8). When ztopo cannot
  vouch for a result (`error.Unreliable`) or rejects the input, the pocket
  gets the Monte Carlo estimate and `volume_method` says `monte_carlo`. On
  the 4390 pockets of the nine benchmark structures no pocket fell back,
  and every exact volume agrees with a grid quadrature to 4e-6.
- **mmCIF input** uses the same radii as PDB input, and HETATM atoms bury
  surface for every input path, batch mode included.
- **Residues** are told apart by chain and number.
- **Precision.** zpocket computes in f64, fpocket in f32.

## Performance

Apple M4 (4 performance + 6 efficiency cores, 32 GB), macOS, ReleaseFast.
`zpocket-bench` wall time of the pipeline (triangulation to ranking; read,
parse and output excluded), minimum over the iterations given. Inputs:
`test_data/mini_bench/*.pdb` and the wwPDB mmCIF files of 1ss8, 1aon, 1jj2
and 4v6x. Measured while other jobs kept about three cores busy (load
average about 3), so the 10-thread column is somewhat pessimistic.

| structure | atoms | pockets | 1 thread (ms) | 10 threads (ms) | triangulation (ms) |
|---|---|---|---|---|---|
| tiny | 122 | 1 | 0.2 | 0.2 | 0.1 |
| small | 440 | 4 | 1.2 | 0.9 | 0.5 |
| medium | 2122 | 15 | 7.4 | 4.8 | 3.1 |
| large | 5804 | 52 | 24.0 | 13.1 | 8.7 |
| huge | 17331 | 151 | 70.5 | 39.4 | 25.2 |
| 1ss8 | 26957 | 283 | 142.0 | 66.6 | 40.4 |
| 1aon | 58674 | 739 | 361.2 | 151.7 | 86.6 |
| 1jj2 | 90418 | 781 | 746.8 | 295.1 | 134.5 |
| 4v6x | 237685 | 2364 | 2140.3 | 772.1 | 366.2 |

The triangulation (ztopo, single-threaded) is the same with any thread
count; with 10 threads it is 46-64% of the wall time from huge upwards.
With one thread the per-pocket descriptors are the largest part (56-76%
from huge upwards): the exact volume (27-33% of the total) and the two
SASA passes (17-32%). Parsing (not in the table) reads the file once for
both atom sets: 17 ms on 1aon, 69 ms on 4v6x.

For reference, the patched fpocket (single-threaded, writing its output
directory, measured at a load average of about 7) took 0.65 s on medium,
7.3 s on huge, 14.8 s on 1ss8 and 58 s on 1aon; `zpocket` in directory mode
took 0.02 s, 0.14 s, 0.28 s and 0.72 s with 1 thread, and 0.02 s, 0.11 s,
0.20 s and 0.47 s with 10.

Reproduce:

```bash
zig build -Doptimize=ReleaseFast
for s in tiny small medium large huge; do
  ./zig-out/bin/zpocket-bench test_data/mini_bench/$s.pdb 5 1
  ./zig-out/bin/zpocket-bench test_data/mini_bench/$s.pdb 5 10
done
for id in 1ss8 1aon 1jj2; do                # any wwPDB mmCIF copy
  ./zig-out/bin/zpocket-bench $id.cif 2 1
  ./zig-out/bin/zpocket-bench $id.cif 2 10
done
./zig-out/bin/zpocket-bench 4v6x.cif 1 1
./zig-out/bin/zpocket-bench 4v6x.cif 1 10
```

The third argument is the thread count (0 = CPU count). Each run prints the
per-stage breakdown; `zpocket --timing` prints the same for a CLI run.

## Project structure

```
src/
├── main.zig, cli.zig            CLI
├── batch.zig, mdpocket.zig      batch and trajectory modes
├── pipeline.zig                 stage orchestration
├── types.zig                    AtomData (SoA), AlphaSphere, Pocket, Descriptors, PipelineParams
├── pdb_reader.zig, mmcif_reader.zig, cif_tokenizer.zig, json_reader.zig
├── triangulation.zig            Delaunay tetrahedra (ztopo)
├── voronoi.zig                  alpha spheres and their filters
├── spatial.zig                  proven cell list
├── clustering.zig               single-linkage clustering
├── pocket.zig                   pocket assignment and quality filter
├── descriptors.zig              descriptors, exact and Monte Carlo volume
├── sasa.zig                     pocket-facing SASA, ABPA atoms
├── convex_hull.zig              convex hull volume
├── scoring.zig                  normalisation, scores, ranking
├── amino_acid.zig, periodic_table.zig
├── geometry.zig, simd.zig, thread_pool.zig, timing.zig
├── fpocket_output.zig, pdb_writer.zig, cif_writer.zig, pqr_writer.zig,
│   pocket_writer.zig, info_writer.zig, visu_writer.zig, json_writer.zig,
│   csv_writer.zig, pdb_fields.zig
└── energy.zig, residue_charges.zig, topology.zig, ff_params.zig,
    coord_grid.zig, dx_writer.zig       energy grids
bench/main.zig                   zpocket-bench
scripts/                         vs_fpocket.py, cmp_pockets.py, pdb_to_json.py
proofs/                          Lean 4 proofs of the grid scans
plans/notes/                     fpocket verification patch and notes
```

## License

MIT
