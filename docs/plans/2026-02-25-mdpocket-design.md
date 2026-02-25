# mdpocket Design: MD Trajectory Pocket Detection

Date: 2026-02-25

## Goal

Add an `md` subcommand to zpocket that detects pockets across molecular dynamics
trajectory frames, outputting per-frame results as JSON Lines and an optional CSV
descriptor table. This is the detect-only mode; characterize mode is a future follow-up.

## Requirements

- **Input formats**: XTC (GROMACS), DCD (NAMD/CHARMM), or a list of pre-aligned PDB files
- **Output formats**: JSON Lines (per-frame pockets) + optional CSV (frame x pocket descriptor table)
- **Processing**: Sequential, frame-by-frame (parallel processing is a future follow-up)
- **Scope**: Detect mode only (no grid accumulation or ROI characterize mode)
- **Error handling**: Fault-tolerant for PDB list mode; fail-fast for trajectory I/O errors

## CLI Interface

```
zpocket md [options] -t <trajectory.xtc|.dcd> <topology.pdb>
zpocket md [options] --list <pdb_list.txt>
```

### Options

| Flag | Description | Default |
|------|-------------|---------|
| `-t <path>` | Trajectory file (XTC or DCD) | — |
| `--list <path>` | PDB file list (one path per line, # comments) | — |
| `-o <path>` | JSON Lines output file | stdout |
| `--csv <path>` | CSV descriptor table output | none |
| `-m`, `--min-radius` | Min alpha sphere radius | 3.4 |
| `-M`, `--max-radius` | Max alpha sphere radius | 6.2 |
| `-d`, `--distance` | Clustering distance | 2.4 |
| `-n`, `--min-spheres` | Min spheres per pocket | 15 |
| `--stride <N>` | Process every Nth frame | 1 |
| `--start <N>` | Start frame index | 0 |
| `--end <N>` | End frame index | last |

### Input Modes

**Trajectory mode** (`-t`): Reads topology PDB once for atom metadata (names, residues,
elements, VDW radii). Reads trajectory frames one at a time, updating only x/y/z
coordinates in the AtomData structure. XTC coordinates are in nanometers (scaled by 10x
to Angstroms). DCD coordinates are already in Angstroms.

**PDB list mode** (`--list`): Each PDB is parsed independently, like batch mode. No
topology file needed. Fault-tolerant: failed files emit error JSON lines.

## Architecture

### New Files

| File | Role |
|------|------|
| `src/xtc.zig` | XTC trajectory reader (copied from freesasa-zig) |
| `src/dcd.zig` | DCD trajectory reader (copied from freesasa-zig) |
| `src/mdpocket.zig` | MD subcommand: CLI parsing, frame loop, output coordination |
| `src/csv_writer.zig` | CSV descriptor table writer |

### Modified Files

| File | Change |
|------|--------|
| `src/main.zig` | Add `md` subcommand dispatch |
| `src/root.zig` | Register new modules |
| `src/json_writer.zig` | Add `writeMdLine()` (frame number + step/time metadata) |

### Data Flow

```
Trajectory mode:
  topology.pdb --> AtomData (atom names, elements, residues, VDW radii)
  traj.xtc/dcd --> XtcReader/DcdReader
  |
  frame loop:
    frame.coords --> update AtomData x,y,z
    --> pipeline.detectPockets()
    --> JSON Lines: {"frame":0, "step":100, "time":1.0, "n_pockets":4, "pockets":[...]}
    --> CSV row: frame, pocket_rank, score, drug_score, volume, ...

PDB list mode:
  frames.txt --> file path list
  |
  file loop:
    PDB parse --> AtomData
    --> pipeline.detectPockets()
    --> JSON Lines: {"frame":0, "file":"frame_001.pdb", "n_pockets":4, "pockets":[...]}
    --> CSV row: frame, pocket_rank, score, drug_score, volume, ...
```

### Coordinate Update Mechanism

In trajectory mode, AtomData is built once from the topology PDB. For each frame, only
the x, y, z coordinate arrays are overwritten from the trajectory frame data. All other
fields (atom_name, residue_name, chain_id, element, is_polar, vdw_radius, bfactor) remain
unchanged. This avoids re-parsing and re-allocating per frame.

```zig
fn updateCoordinates(atoms: *types.AtomData, coords: []const f32, scale: f64) void {
    for (0..atoms.len) |i| {
        atoms.x[i] = @as(f32, @floatCast(@as(f64, coords[i * 3 + 0]) * scale));
        atoms.y[i] = @as(f32, @floatCast(@as(f64, coords[i * 3 + 1]) * scale));
        atoms.z[i] = @as(f32, @floatCast(@as(f64, coords[i * 3 + 2]) * scale));
    }
}
```

## Output Formats

### JSON Lines (per frame)

Trajectory mode:
```jsonl
{"frame":0,"step":0,"time":0.0,"n_pockets":4,"pockets":[...]}
{"frame":1,"step":100,"time":1.0,"n_pockets":3,"pockets":[...]}
```

PDB list mode:
```jsonl
{"frame":0,"file":"frame_001.pdb","n_pockets":4,"pockets":[...]}
{"frame":1,"file":"frame_002.pdb","n_pockets":3,"pockets":[...]}
```

Error (PDB list mode only):
```jsonl
{"frame":5,"file":"bad.pdb","error":"failed to parse PDB"}
```

### CSV Descriptor Table (optional, --csv)

```csv
frame,pocket_rank,score,drug_score,volume,n_alpha_spheres,mean_alpha_radius,alpha_density,mean_local_hyd_density,polarity_score,apolar_sasa,polar_sasa
0,1,34.5,0.89,1234.5,42,4.2,0.8,15.3,12,456.7,123.4
0,2,28.1,0.72,987.3,35,4.0,0.7,12.1,8,345.6,98.7
1,1,33.2,0.87,1198.4,40,4.1,0.8,14.8,11,432.1,115.6
```

## Error Handling

| Situation | Behavior |
|-----------|----------|
| Topology read failure | Exit with error |
| Unknown trajectory format | Exit with error |
| Atom count mismatch (topology vs trajectory) | Exit with error |
| Trajectory frame read error | Stop processing (already-written frames are preserved) |
| PDB list file read failure | Error JSON line, continue to next file |
| Pipeline failure | Error JSON line, continue to next frame |

## Testing Strategy

1. **XTC/DCD reader tests**: Copy from freesasa-zig with small test trajectory files
2. **Coordinate update tests**: Verify AtomData x/y/z updated correctly from frame data
3. **mdpocket integration tests**: Small PDB list (mini_bench tiny.pdb x2-3) with JSON Lines verification
4. **CSV writer tests**: Header format, value format, multiple rows
5. **Frame filtering tests**: stride, start, end combinations
6. **Error handling tests**: Missing topology, atom count mismatch, bad PDB in list

## Decisions

- **XTC/DCD readers**: Copied from freesasa-zig (not shared library) for simplicity
- **No grid accumulation**: This is detect-only; grid/density maps are a future characterize mode
- **No parallelism**: Sequential frame processing; parallel is a future follow-up
- **Trajectory errors are fatal**: Unlike PDB list mode, a corrupt trajectory frame stops processing
- **CSV is optional**: Only produced when `--csv` is specified

---
- [ ] **DONE** - Design complete
