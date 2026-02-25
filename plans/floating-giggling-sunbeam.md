# Add JSON Output to fpocket Fork

## Context

zpocket outputs JSON, but fpocket outputs `_info.txt` (human-readable, %.3f precision) and PQR files.
To validate zpocket's descriptor values against fpocket at full float precision, we add a
`*_pockets.json` output to our fpocket fork (`N283T/fpocket`).

**Goal**: fpocket outputs `*_pockets.json` alongside existing files, matching zpocket's JSON schema,
enabling direct `jq`/Python comparison of all descriptor values at full precision.

**Repo**: `/Users/nagaet/ghq/github.com/N283T/fpocket/`

---

## Design

Add one new file (`write_json.c` / `write_json.h`) that serializes `c_lst_pockets` to JSON.
Call it from `write_out_fpocket()` in `fpout.c`. No flags needed — always emit JSON alongside existing output.

### JSON Schema (matches zpocket)

```json
{
  "pockets": [
    {
      "rank": 1,
      "score": 0.4321...,
      "drug_score": 0.891...,
      "center": [x, y, z],
      "n_alpha_spheres": 42,
      "n_alpha_apol": 30,
      "n_alpha_pol": 12,
      "descriptors": {
        "volume": 1234.567...,
        "mean_alpha_radius": 4.5...,
        "alpha_density": 3.2...,
        "max_alpha_distance": 15.8...,
        "mean_local_hyd_density": 12.3...,
        "hydrophobicity_score": 45.6...,
        "volume_score": 3.2...,
        "polarity_score": 5,
        "charge_score": -1,
        "prop_polar_atoms": 33.2...,
        "prop_apolar_alpha": 0.71...,
        "flexibility": 0.45...,
        "surf_pol_vdw22": 12.3...,
        "surf_apol_vdw22": 45.6...,
        "surf_vdw22": 57.9...,
        "surf_pol_vdw14": 10.1...,
        "surf_apol_vdw14": 40.2...,
        "surf_vdw14": 50.3...,
        "aa_composition": [2, 0, 1, ...]
      }
    }
  ]
}
```

All floats use `%.17g` (full double precision). Field names match zpocket's `json_writer.zig`.

---

## Files to Modify

| File | Action | What |
|------|--------|------|
| `src/write_json.c` | **Create** | JSON serialization of pockets |
| `headers/write_json.h` | **Create** | Header with `write_pockets_json()` declaration |
| `src/fpout.c` | **Modify** | Add `#include` and call `write_pockets_json()` after line 117 |
| `Makefile` | **Modify** | Add `$(PATH_OBJ)write_json.o` to `FPOBJ` |

---

## Implementation

### `headers/write_json.h`

```c
#ifndef WRITE_JSON_H
#define WRITE_JSON_H
#include "pocket.h"
void write_pockets_json(const char *path, c_lst_pockets *pockets);
#endif
```

### `src/write_json.c`

Key function: `write_pockets_json(path, pockets)`

- Open file, write `{"pockets":[`
- Iterate pocket list (`npcur = pockets->first`)
- For each pocket:
  - `rank` = 1-based index
  - `score` = `p->score`
  - `drug_score` = `p->pdesc->drug_score`
  - `center` = pocket barycenter (computed from alpha sphere coords, stored in `v->bary`)
  - `n_alpha_spheres` = `p->pdesc->nb_asph`
  - `n_alpha_apol` = `p->nAlphaApol`
  - `n_alpha_pol` = `p->pdesc->nb_asph - p->nAlphaApol`
  - `descriptors` = all `s_desc` fields mapped to zpocket names
- Close `]}`

Field mapping (`s_desc` → JSON key):

| s_desc field | JSON key |
|-------------|----------|
| `volume` (or `convex_hull_volume`) | `volume` |
| `mean_asph_ray` | `mean_alpha_radius` |
| `as_density` | `alpha_density` |
| `as_max_dst` | `max_alpha_distance` |
| `mean_loc_hyd_dens` | `mean_local_hyd_density` |
| `hydrophobicity_score` | `hydrophobicity_score` |
| `volume_score` | `volume_score` |
| `polarity_score` | `polarity_score` |
| `charge_score` | `charge_score` |
| `prop_polar_atm` | `prop_polar_atoms` |
| `apolar_asphere_prop` | `prop_apolar_alpha` |
| `flex` | `flexibility` |
| `surf_pol_vdw22` | `surf_pol_vdw22` |
| `surf_apol_vdw22` | `surf_apol_vdw22` |
| `surf_vdw22` | `surf_vdw22` |
| `surf_pol_vdw14` | `surf_pol_vdw14` |
| `surf_apol_vdw14` | `surf_apol_vdw14` |
| `surf_vdw14` | `surf_vdw14` |
| `aa_compo[20]` | `aa_composition` |

Note: fpocket uses `convex_hull_volume` (from Voronoi vertices) as the volume
in the scoring formula. Check which field `_info.txt` reports as "Volume" —
it's `pdesc->volume`. Use the same one.

### `src/fpout.c` changes

After line 117 (`write_pockets_single_pqr`), add:
```c
sprintf(fout, "%s_pockets.json", out_path_tmp);
write_pockets_json(fout, pockets);
```

### `Makefile` change

Add `$(PATH_OBJ)write_json.o` to `FPOBJ` list.

---

## Verification

```bash
# Build
cd $(ghq root)/github.com/N283T/fpocket
make ARCH=MACOSXARM64

# Run on test structures
for f in tiny small medium large huge; do
  bin/fpocket -f $(ghq root)/github.com/N283T/zpocket/test_data/mini_bench/${f}.pdb
done

# Check JSON output exists and is valid
jq . test_data/mini_bench/tiny_out/tiny_pockets.json

# Compare with zpocket (example)
cd $(ghq root)/github.com/N283T/zpocket
zig build -Doptimize=ReleaseFast
./zig-out/bin/zpocket test_data/mini_bench/tiny.pdb > /tmp/zpocket_tiny.json

# Python comparison script (already at test_data/validate_descriptors.py or new)
python3 compare_json.py fpocket_tiny.json zpocket_tiny.json
```

---

## Bonus: Comparison Script

After JSON output works, add a small Python script (`test_data/compare_pockets.py`) that:
1. Loads fpocket and zpocket JSON
2. Matches pockets by rank
3. Prints per-field absolute/relative diff
4. Flags fields exceeding tolerance (e.g. 1e-3 for floats)

---

- [ ] **DONE** - Plan complete
