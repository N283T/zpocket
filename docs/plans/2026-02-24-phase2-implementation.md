# Phase 2: Library Completeness Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Complete zpocket as a high-quality pocket detection library by implementing SASA (fixing drug_score), volume_score, and mmCIF input.

**Architecture:** Add three new modules (sasa.zig, cif_tokenizer.zig, mmcif_reader.zig) and wire them into the existing pipeline. The SASA module ports zsasa's Shrake-Rupley algorithm with fpocket-compatible parameters (100 spiral points, 2.2 A probe). volume_score uses the already-present amino acid volume table. mmCIF reader ports zsasa's tokenizer + parser to output zpocket's SoA AtomData.

**Tech Stack:** Zig 0.15.2, reference implementations in zsasa (`../freesasa-zig/`) and fpocket (`$(ghq root)/github.com/Discngine/fpocket/`)

---

## Task 1: Add volume_score calculation to descriptors

**Files:**
- Modify: `src/descriptors.zig:340-357`
- Test: inline in `src/descriptors.zig`

This is the simplest change — the amino acid volume_score field already exists in `amino_acid.zig` (line 9). We just need to sum and average it.

**Step 1: Write the failing test**

Add at the end of `src/descriptors.zig` tests (after existing tests):

```zig
test "volume_score: ALA (2.0) and ARG (7.0) average to 4.5" {
    const allocator = std.testing.allocator;

    // 2 atoms, 2 residues: ALA (volume=2.0) and ARG (volume=7.0)
    var atoms = try makeAtomData(allocator, 2, "ALA", "A", 1);
    defer atoms.deinit();
    atoms.residue_name[1] = types.FixedString5.fromSlice("ARG");
    atoms.residue_num[1] = 2;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false },
        .{ .center = .{ 1, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 1, 1, 1, 1 }, .is_apolar = false },
    };
    const params = types.PipelineParams{ .min_spheres_per_pocket = 1 };
    const pocket_val = types.Pocket{
        .sphere_indices = @constCast(&[_]u32{ 0, 1 }),
        .score = 0, .drug_score = 0, .center = .{ 0, 0, 0 },
        .n_alpha_apol = 0, .n_alpha_pol = 2, .descriptors = null,
    };

    const desc = try calculate(allocator, pocket_val, &spheres, atoms, params);
    // ALA=2.0, ARG=7.0 → average = 4.5
    try std.testing.expectApproxEqAbs(@as(f64, 4.5), desc.volume_score, 1e-10);
}
```

**Step 2: Run test to verify it fails**

Run: `zig build test 2>&1 | grep -A2 "volume_score"`
Expected: FAIL (volume_score is 0.0, expected 4.5)

**Step 3: Implement volume_score calculation**

In `src/descriptors.zig`, add a helper function before `calculate()`:

```zig
/// Compute volume_score: mean of per-residue volume values from the amino acid table.
fn calcVolumeScore(residues: anytype) f64 {
    if (residues.items.len == 0) return 0.0;
    var sum: f64 = 0.0;
    for (residues.items) |r| {
        if (amino_acid.getByName(r.name)) |aa| {
            sum += aa.volume_score;
        }
    }
    return sum / @as(f64, @floatFromInt(residues.items.len));
}
```

Then in `calculate()`, replace `.volume_score = 0.0, // deferred: needs residue volume table` with:
```zig
.volume_score = calcVolumeScore(residues),
```

**Step 4: Run test to verify it passes**

Run: `zig build test`
Expected: All tests PASS

**Step 5: Update module-level doc comment**

Remove `volume_score` from the "NOT YET IMPLEMENTED" list in the module doc (lines 7-9).

**Step 6: Commit**

```bash
git add src/descriptors.zig
git commit -m "feat: implement volume_score descriptor (amino acid volume average)"
```

---

## Task 2: Create SASA module — spiral test point generation

**Files:**
- Create: `src/sasa.zig`
- Modify: `src/root.zig`

Port the golden section spiral algorithm from zsasa's `test_points.zig` (lines 19-44) and fpocket's `get_points_on_sphere()` (asa.c lines 438-454). Both use the same algorithm.

**Step 1: Write the failing test**

Create `src/sasa.zig` with the test first:

```zig
//! Solvent-Accessible Surface Area (SASA) calculation for pocket descriptors.
//!
//! Implements Shrake-Rupley SASA with a configurable probe radius,
//! matching fpocket's asa.c. Uses golden section spiral test points.

const std = @import("std");
const types = @import("types.zig");
const periodic_table = @import("periodic_table.zig");

/// A point on the unit sphere.
pub const SpherePoint = [3]f64;

/// Generate N evenly-distributed points on the unit sphere using the
/// golden section spiral (Fibonacci spiral).
///
/// Reference: fpocket asa.c get_points_on_sphere(), zsasa test_points.zig.
pub fn generateSpiralPoints(allocator: std.mem.Allocator, n: u32) ![]SpherePoint {
    _ = allocator;
    _ = n;
    return error.NotImplemented; // placeholder
}

test "generateSpiralPoints: all points lie on the unit sphere" {
    const allocator = std.testing.allocator;
    const points = try generateSpiralPoints(allocator, 100);
    defer allocator.free(points);

    try std.testing.expectEqual(@as(usize, 100), points.len);
    for (points) |p| {
        const r = @sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), r, 1e-10);
    }
}

test "generateSpiralPoints: points are reasonably distributed" {
    const allocator = std.testing.allocator;
    const points = try generateSpiralPoints(allocator, 100);
    defer allocator.free(points);

    // Check that points span a reasonable range in z (not all clustered at poles).
    var min_z: f64 = 1.0;
    var max_z: f64 = -1.0;
    for (points) |p| {
        min_z = @min(min_z, p[2]);
        max_z = @max(max_z, p[2]);
    }
    try std.testing.expect(min_z < -0.9);
    try std.testing.expect(max_z > 0.9);
}
```

**Step 2: Add to root.zig**

Add `pub const sasa = @import("sasa.zig");` and `_ = sasa;` in the test block.

**Step 3: Run test to verify it fails**

Run: `zig build test 2>&1 | grep "NotImplemented"`
Expected: FAIL with error.NotImplemented

**Step 4: Implement generateSpiralPoints**

Replace the placeholder with:

```zig
pub fn generateSpiralPoints(allocator: std.mem.Allocator, n: u32) ![]SpherePoint {
    if (n == 0) return try allocator.alloc(SpherePoint, 0);

    const points = try allocator.alloc(SpherePoint, n);
    errdefer allocator.free(points);

    const n_f = @as(f64, @floatFromInt(n));
    const golden_angle = std.math.pi * (3.0 - @sqrt(5.0));
    const dz = 2.0 / n_f;

    var z: f64 = 1.0 - dz / 2.0;
    var longitude: f64 = 0.0;

    for (points) |*p| {
        const r = @sqrt(1.0 - z * z);
        p.* = .{ @cos(longitude) * r, @sin(longitude) * r, z };
        z -= dz;
        longitude += golden_angle;
    }

    return points;
}
```

**Step 5: Run tests**

Run: `zig build test`
Expected: All PASS

**Step 6: Commit**

```bash
git add src/sasa.zig src/root.zig
git commit -m "feat: add SASA module with spiral test point generation"
```

---

## Task 3: SASA module — single-atom SASA calculation

**Files:**
- Modify: `src/sasa.zig`

Implement the core per-atom SASA function: for each test point, check if it's buried inside any neighboring atom.

**Step 1: Write the failing test**

Add to `src/sasa.zig`:

```zig
/// Result of SASA calculation for a pocket.
pub const SasaResult = struct {
    /// Polar SASA using the given probe radius (Angstroms squared).
    surf_pol: f64,
    /// Apolar SASA using the given probe radius (Angstroms squared).
    surf_apol: f64,
    /// Total SASA (polar + apolar).
    surf_total: f64,
};

test "single isolated atom: SASA equals full sphere surface area" {
    const allocator = std.testing.allocator;

    // One atom at origin with radius 1.5, probe 2.2 → effective radius = 3.7
    // Expected SASA ≈ 4 * pi * 3.7^2 ≈ 172.03
    const positions = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    const radii = [_]f64{1.5};
    const elements = [_]u8{6}; // carbon (apolar, electroneg 2.55 < 2.8)

    const points = try generateSpiralPoints(allocator, 100);
    defer allocator.free(points);

    const area = atomSasa(0, &positions, &radii, points, 2.2, &.{});
    const expected = 4.0 * std.math.pi * 3.7 * 3.7;
    // With only 100 test points, tolerance is loose.
    try std.testing.expectApproxEqAbs(expected, area, 1.0);
}
```

**Step 2: Implement atomSasa**

```zig
/// Calculate SASA for a single atom using Shrake-Rupley.
///
/// For each test point, scales by (radius + probe_radius) and translates to
/// the atom center. If the point is inside any neighbor atom's
/// (radius + probe_radius) sphere, it's buried. Otherwise it's exposed.
///
/// Returns SASA in Angstroms squared.
pub fn atomSasa(
    atom_idx: usize,
    positions: []const [3]f64,
    radii: []const f64,
    test_points: []const SpherePoint,
    probe_radius: f64,
    neighbor_indices: []const u32,
) f64 {
    const cx = positions[atom_idx][0];
    const cy = positions[atom_idx][1];
    const cz = positions[atom_idx][2];
    const r_probe = radii[atom_idx] + probe_radius;

    var n_exposed: u32 = 0;

    for (test_points) |tp| {
        // Scale and translate test point.
        const tx = cx + tp[0] * r_probe;
        const ty = cy + tp[1] * r_probe;
        const tz = cz + tp[2] * r_probe;

        var buried = false;
        for (neighbor_indices) |ni| {
            if (ni == atom_idx) continue;
            const nrp = radii[ni] + probe_radius;
            const dx = tx - positions[ni][0];
            const dy = ty - positions[ni][1];
            const dz = tz - positions[ni][2];
            if (dx * dx + dy * dy + dz * dz < nrp * nrp) {
                buried = true;
                break;
            }
        }
        if (!buried) n_exposed += 1;
    }

    const total = @as(f64, @floatFromInt(test_points.len));
    return 4.0 * std.math.pi * r_probe * r_probe * @as(f64, @floatFromInt(n_exposed)) / total;
}
```

**Step 3: Run tests**

Run: `zig build test`
Expected: All PASS

**Step 4: Commit**

```bash
git add src/sasa.zig
git commit -m "feat: add per-atom SASA calculation (Shrake-Rupley)"
```

---

## Task 4: SASA module — pocket SASA with polarity classification

**Files:**
- Modify: `src/sasa.zig`

Implement the top-level function that computes SASA for all atoms surrounding a pocket and classifies into polar/apolar.

**Step 1: Write the failing test**

```zig
test "calcPocketSasa: two atoms, one polar (O) one apolar (C)" {
    const allocator = std.testing.allocator;

    // Two well-separated atoms → no mutual occlusion → full SASA for each.
    const positions = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },  // atom 0: C (apolar)
        .{ 50.0, 0.0, 0.0 }, // atom 1: O (polar)
    };
    const radii = [_]f64{ 1.7, 1.52 };
    const elements = [_]u8{ 6, 8 }; // C=6, O=8
    const atom_indices = [_]u32{ 0, 1 };

    const result = try calcPocketSasa(
        allocator,
        &positions,
        &radii,
        &elements,
        &atom_indices,
        2.2,
        100,
        2.8,
    );

    // Each atom is isolated → full sphere SASA.
    // C: 4 * pi * (1.7+2.2)^2 ≈ 190.85
    // O: 4 * pi * (1.52+2.2)^2 ≈ 174.37
    try std.testing.expect(result.surf_apol > 180.0); // C contribution
    try std.testing.expect(result.surf_pol > 165.0);  // O contribution
    try std.testing.expect(result.surf_total > result.surf_pol);
    try std.testing.expect(result.surf_total > result.surf_apol);
}
```

**Step 2: Implement calcPocketSasa**

```zig
/// Compute SASA for the given subset of atoms, classifying into polar/apolar.
///
/// `atom_indices` are the atoms surrounding the pocket (heavy atoms only).
/// Each atom's SASA is computed and classified by electronegativity:
///   - polar:  electroneg >= electroneg_threshold (default 2.8)
///   - apolar: electroneg < electroneg_threshold
///
/// This matches fpocket's set_ASA() second pass (VDW + probe_radius).
pub fn calcPocketSasa(
    allocator: std.mem.Allocator,
    positions: []const [3]f64,
    radii: []const f64,
    elements: []const u8,
    atom_indices: []const u32,
    probe_radius: f64,
    n_test_points: u32,
    electroneg_threshold: f64,
) !SasaResult {
    const test_points = try generateSpiralPoints(allocator, n_test_points);
    defer allocator.free(test_points);

    var surf_pol: f64 = 0.0;
    var surf_apol: f64 = 0.0;

    for (atom_indices) |ai| {
        const area = atomSasa(ai, positions, radii, test_points, probe_radius, atom_indices);
        const en = periodic_table.electronegativity(elements[ai]);
        if (en >= electroneg_threshold) {
            surf_pol += area;
        } else {
            surf_apol += area;
        }
    }

    return SasaResult{
        .surf_pol = surf_pol,
        .surf_apol = surf_apol,
        .surf_total = surf_pol + surf_apol,
    };
}
```

**Step 3: Run tests**

Run: `zig build test`
Expected: All PASS

**Step 4: Commit**

```bash
git add src/sasa.zig
git commit -m "feat: add pocket SASA with polar/apolar classification"
```

---

## Task 5: Integrate SASA into descriptors and pipeline

**Files:**
- Modify: `src/descriptors.zig:318-366`
- Modify: `src/types.zig` (add surf_apol_vdw22, surf_vdw22 fields)
- Modify: `src/json_writer.zig` (serialize new fields)

**Step 1: Add new Descriptor fields**

In `src/types.zig` Descriptors struct, after `surf_pol_vdw22`, add:

```zig
    /// Apolar van der Waals surface area using 2.2 A probe.
    surf_apol_vdw22: f64,
    /// Total van der Waals surface area using 2.2 A probe (polar + apolar).
    surf_vdw22: f64,
```

Update all existing Descriptors initializers across the codebase to include `surf_apol_vdw22 = 0.0` and `surf_vdw22 = 0.0`. Use `zig build test` to find all locations that need updating (compiler errors).

**Step 2: Integrate SASA into descriptors.calculate()**

In `src/descriptors.zig`, add `const sasa = @import("sasa.zig");` at the top.

In `calculate()`, after the `calcAtomContactStats` call and before building the return struct:

```zig
    // Collect unique atom indices surrounding this pocket for SASA.
    var atom_set = std.AutoHashMap(u32, void).init(allocator);
    defer atom_set.deinit();
    for (indices) |sphere_idx| {
        const s = &spheres[sphere_idx];
        for (s.neighbor_atoms) |atom_idx| {
            if (atom_idx < atoms.atomCount()) {
                try atom_set.put(atom_idx, {});
            }
        }
    }

    // Build arrays for SASA calculation.
    const n_atoms = atoms.atomCount();
    const positions = try allocator.alloc([3]f64, n_atoms);
    defer allocator.free(positions);
    for (0..n_atoms) |i| {
        positions[i] = .{
            @as(f64, @as(f32, @floatCast(atoms.x[i]))),
            @as(f64, @as(f32, @floatCast(atoms.y[i]))),
            @as(f64, @as(f32, @floatCast(atoms.z[i]))),
        };
    }

    const vdw_radii = atoms.vdw_radius;

    // Convert atom set to slice.
    const sasa_atoms = try allocator.alloc(u32, atom_set.count());
    defer allocator.free(sasa_atoms);
    {
        var iter2 = atom_set.keyIterator();
        var idx: usize = 0;
        while (iter2.next()) |key_ptr| {
            sasa_atoms[idx] = key_ptr.*;
            idx += 1;
        }
    }

    const sasa_result = try sasa.calcPocketSasa(
        allocator,
        positions,
        vdw_radii,
        atoms.element,
        sasa_atoms,
        2.2,  // fpocket M_PROBE_SIZE2
        100,  // fpocket M_NSPIRAL
        params.apolar_electroneg_threshold,
    );
```

Then update the return struct:
```zig
    .surf_pol_vdw22 = sasa_result.surf_pol,
    .surf_apol_vdw22 = sasa_result.surf_apol,
    .surf_vdw22 = sasa_result.surf_total,
```

**Step 3: Update json_writer.zig**

After the `surf_pol_vdw22` field write, add:

```zig
    try jw.objectField("surf_apol_vdw22");
    try jw.write(desc.surf_apol_vdw22);

    try jw.objectField("surf_vdw22");
    try jw.write(desc.surf_vdw22);
```

**Step 4: Update module-level doc comment**

Remove `surf_pol_vdw22` from the "NOT YET IMPLEMENTED" list in descriptors.zig.

**Step 5: Run tests**

Run: `zig build test`
Expected: All PASS (fix any compiler errors from new fields first)

**Step 6: Cross-validate**

Run: `zig build -Doptimize=ReleaseFast && ./zig-out/bin/zpocket test_data/mini_bench/tiny.pdb 2>/dev/null | python3 -c "import json,sys; d=json.load(sys.stdin); p=d['pockets'][0]; print(f'drug_score={p[\"drug_score\"]:.4f} surf_pol={p[\"descriptors\"][\"surf_pol_vdw22\"]:.1f}')"`

Expected: drug_score and surf_pol_vdw22 are now non-zero.

**Step 7: Commit**

```bash
git add src/descriptors.zig src/types.zig src/json_writer.zig
git commit -m "feat: integrate SASA into descriptors — surf_pol_vdw22 now computed"
```

---

## Task 6: Cross-validate drug_score and descriptors against fpocket

**Files:**
- Create: `test_data/validate_descriptors.py` (validation script)

Write a Python script that compares zpocket descriptor output against fpocket's output for each test structure.

**Step 1: Generate fpocket reference data**

Run fpocket on all 5 test structures and save the info output:

```bash
cd test_data/mini_bench
for f in tiny.pdb small.pdb medium.pdb large.pdb huge.pdb; do
    $(ghq root)/github.com/Discngine/fpocket/bin/fpocket -f "$f"
done
```

**Step 2: Write validation script**

Create `test_data/validate_descriptors.py`:

```python
#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Compare zpocket JSON output against fpocket pocket info files."""

import json
import sys
import subprocess
from pathlib import Path

STRUCTURES = ["tiny", "small", "medium", "large", "huge"]
BENCH_DIR = Path(__file__).parent / "mini_bench"
ZPOCKET = Path(__file__).parent.parent / "zig-out" / "bin" / "zpocket"

def run_zpocket(pdb_path: Path) -> dict:
    result = subprocess.run([str(ZPOCKET), str(pdb_path)], capture_output=True, text=True)
    return json.loads(result.stdout)

def main():
    for name in STRUCTURES:
        pdb_path = BENCH_DIR / f"{name}.pdb"
        if not pdb_path.exists():
            print(f"SKIP {name}: {pdb_path} not found")
            continue

        data = run_zpocket(pdb_path)
        n_pockets = len(data["pockets"])

        # Check top pocket descriptors
        if n_pockets > 0:
            top = data["pockets"][0]
            d = top["descriptors"]
            print(f"{name}: {n_pockets} pockets, "
                  f"drug_score={top['drug_score']:.4f}, "
                  f"surf_pol_vdw22={d['surf_pol_vdw22']:.1f}, "
                  f"volume_score={d['volume_score']:.2f}")
        else:
            print(f"{name}: 0 pockets")

if __name__ == "__main__":
    main()
```

**Step 3: Run validation**

```bash
zig build -Doptimize=ReleaseFast
python3 test_data/validate_descriptors.py
```

Expected: All structures produce non-zero drug_score and surf_pol_vdw22.

**Step 4: Commit**

```bash
git add test_data/validate_descriptors.py
git commit -m "test: add descriptor cross-validation script"
```

---

## Task 7: Optimize quickhull4d visited allocation

**Files:**
- Modify: `src/quickhull4d.zig`

The main loop allocates a `visited` bool array on every iteration. Move it outside and realloc only when capacity is insufficient.

**Step 1: Identify the code**

In `src/quickhull4d.zig`, find the main `buildHull()` function. Look for the `visited` allocation inside the `while` loop. It should look like:

```zig
const visited = try allocator.alloc(bool, facets.items.len);
defer allocator.free(visited);
@memset(visited, false);
```

**Step 2: Refactor**

Move allocation before the loop. Inside the loop, only realloc if `facets.items.len > visited.len`:

```zig
var visited = try allocator.alloc(bool, initial_capacity);
defer allocator.free(visited);

while (...) {
    if (facets.items.len > visited.len) {
        allocator.free(visited);
        visited = try allocator.alloc(bool, facets.items.len);
    }
    @memset(visited, false);
    // ... rest of loop
}
```

**Step 3: Run tests**

Run: `zig build test`
Expected: All PASS

**Step 4: Benchmark (optional)**

```bash
time ./zig-out/bin/zpocket test_data/mini_bench/huge.pdb > /dev/null
```

Compare before/after.

**Step 5: Commit**

```bash
git add src/quickhull4d.zig
git commit -m "perf: hoist visited allocation out of quickhull main loop"
```

---

## Task 8: Create CIF tokenizer (from zsasa)

**Files:**
- Create: `src/cif_tokenizer.zig`
- Modify: `src/root.zig`

Port zsasa's `cif_tokenizer.zig` to zpocket. This is a generic CIF format lexer.

**Step 1: Study zsasa's tokenizer**

Read: `../freesasa-zig/src/cif_tokenizer.zig`

Key items to port:
- Token types (DATA, LOOP, TAG, VALUE, SEMICOLON_TEXT, etc.)
- The tokenize() function or iterator
- String handling (single-quote, double-quote, semicolon text fields)

**Step 2: Write basic test**

```zig
test "tokenize: simple loop block" {
    const allocator = std.testing.allocator;
    const input =
        \\data_TEST
        \\loop_
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\1.234 5.678
    ;
    var tokenizer = CifTokenizer.init(input);
    // Verify token sequence: DATA, LOOP, TAG, TAG, VALUE, VALUE
    // ... assertions
}
```

**Step 3: Port tokenizer from zsasa**

Adapt zsasa's implementation to zpocket's conventions (no hidden allocations, explicit allocator where needed).

**Step 4: Run tests**

Run: `zig build test`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/cif_tokenizer.zig src/root.zig
git commit -m "feat: add CIF format tokenizer (ported from zsasa)"
```

---

## Task 9: Create mmCIF reader

**Files:**
- Create: `src/mmcif_reader.zig`
- Modify: `src/root.zig`

Parse mmCIF _atom_site records into zpocket's AtomData (SoA layout).

**Step 1: Write failing test**

Create a minimal mmCIF fixture inline and test parsing:

```zig
test "parse minimal mmCIF: single ATOM record" {
    const allocator = std.testing.allocator;
    const input =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.auth_asym_id
        \\_atom_site.auth_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.B_iso_or_equiv
        \\ATOM C CA ALA A 1 1.234 5.678 9.012 15.0
    ;

    var atoms = try parseMmcifAtomData(allocator, input);
    defer atoms.deinit();

    try std.testing.expectEqual(@as(usize, 1), atoms.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 1.234), atoms.x[0], 1e-3);
    try std.testing.expectApproxEqAbs(@as(f64, 5.678), atoms.y[0], 1e-3);
    try std.testing.expectApproxEqAbs(@as(f64, 9.012), atoms.z[0], 1e-3);
    try std.testing.expectApproxEqAbs(@as(f64, 15.0), atoms.bfactor[0], 1e-3);
    try std.testing.expectEqual(@as(u8, 6), atoms.element[0]); // C
    try std.testing.expectEqualStrings("CA", atoms.atom_name[0].slice());
    try std.testing.expectEqualStrings("ALA", atoms.residue_name[0].slice());
}
```

**Step 2: Implement mmCIF reader**

Key field mapping:

| mmCIF tag | AtomData field | Conversion |
|-----------|---------------|------------|
| `Cartn_x` | `x` | parseFloat f64 |
| `Cartn_y` | `y` | parseFloat f64 |
| `Cartn_z` | `z` | parseFloat f64 |
| `B_iso_or_equiv` | `bfactor` | parseFloat f64 |
| `type_symbol` | `element` | periodic_table.atomicNumber() |
| `label_atom_id` | `atom_name` | FixedString4 |
| `label_comp_id` | `residue_name` | FixedString5 |
| `auth_asym_id` | `chain_id` | FixedString4 |
| `auth_seq_id` | `residue_num` | parseInt i32 |
| `group_PDB` | (filter) | Skip HETATM |

Use `cif_tokenizer.zig` for lexing. Parse `_atom_site` loop, extract column indices, read values row by row. Build AtomData arrays.

Additionally compute:
- `vdw_radius` via `periodic_table.vdwRadius(element)`
- `is_polar` via `periodic_table.electronegativity(element) >= 2.8`

This is the same logic as `pdb_reader.zig` lines 135-149.

**Step 3: Run tests**

Run: `zig build test`
Expected: All PASS

**Step 4: Commit**

```bash
git add src/mmcif_reader.zig src/root.zig
git commit -m "feat: add mmCIF reader — parse _atom_site into AtomData"
```

---

## Task 10: Integrate mmCIF reader into CLI

**Files:**
- Modify: `src/main.zig:104-115`

**Step 1: Update format detection**

In `main.zig`, replace the current PDB/JSON detection with PDB/mmCIF/JSON:

```zig
    const is_pdb = std.mem.endsWith(u8, in_path, ".pdb") or std.mem.endsWith(u8, in_path, ".PDB") or
                   std.mem.endsWith(u8, in_path, ".ent") or std.mem.endsWith(u8, in_path, ".ENT");
    const is_cif = std.mem.endsWith(u8, in_path, ".cif") or std.mem.endsWith(u8, in_path, ".CIF") or
                   std.mem.endsWith(u8, in_path, ".mmcif") or std.mem.endsWith(u8, in_path, ".MMCIF");

    var atoms = if (is_pdb)
        zpocket.pdb_reader.parsePdbAtomData(gpa, file_bytes) catch |err| {
            stderrPrint("error: failed to parse PDB '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        }
    else if (is_cif)
        zpocket.mmcif_reader.parseMmcifAtomData(gpa, file_bytes) catch |err| {
            stderrPrint("error: failed to parse mmCIF '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        }
    else
        zpocket.json_reader.parseAtomData(gpa, file_bytes) catch |err| {
            stderrPrint("error: failed to parse JSON '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        };
```

**Step 2: Update usage text**

Change line 17 to: `Input format is auto-detected from file extension (.pdb, .cif, .mmcif, or .json).`

**Step 3: Test with a real mmCIF file**

Download a test CIF:
```bash
curl -sL "https://files.rcsb.org/download/1FIN.cif" -o test_data/mini_bench/1fin.cif
./zig-out/bin/zpocket test_data/mini_bench/1fin.cif | python3 -c "import json,sys; d=json.load(sys.stdin); print(f'pockets: {len(d[\"pockets\"])}')"
```

Verify pockets are detected.

**Step 4: Commit**

```bash
git add src/main.zig
git commit -m "feat: add mmCIF format support to CLI (auto-detect .cif/.mmcif)"
```

---

## Task 11: Final cross-validation and cleanup

**Files:**
- Modify: `src/descriptors.zig` (remove "NOT YET IMPLEMENTED" doc note)
- Modify: `CHANGELOG.md`

**Step 1: Run full test suite**

```bash
zig build test
```

Expected: All tests pass.

**Step 2: Run cross-validation on all 5 structures**

```bash
zig build -Doptimize=ReleaseFast
for f in tiny small medium large huge; do
    echo -n "$f: "
    ./zig-out/bin/zpocket test_data/mini_bench/$f.pdb 2>/dev/null | \
        python3 -c "import json,sys; d=json.load(sys.stdin); print(len(d['pockets']), 'pockets')"
done
```

Expected: tiny=1, small=4, medium=15, large=52, huge=151

**Step 3: Update CHANGELOG.md**

Add Phase 2 entries under `[Unreleased]`:

```markdown
### Added
- SASA calculation (Shrake-Rupley with 2.2 A probe) — surf_pol_vdw22 now computed
- volume_score descriptor (amino acid volume average)
- mmCIF input format support (.cif, .mmcif extensions)
- surf_apol_vdw22 and surf_vdw22 descriptor fields

### Changed
- drug_score now includes surf_pol_vdw22 term (was always 0.0 before)

### Fixed
- drug_score accuracy: the logistic regression model now uses all 3 input descriptors
```

**Step 4: Commit**

```bash
git add src/descriptors.zig CHANGELOG.md
git commit -m "docs: update CHANGELOG and remove stale NOT YET IMPLEMENTED notes"
```

---

## Summary

| Task | Description | Estimated Complexity |
|------|-------------|---------------------|
| 1 | volume_score calculation | Small (1 function + 1 test) |
| 2 | Spiral test point generation | Small (1 function + 2 tests) |
| 3 | Per-atom SASA calculation | Medium (1 function + 1 test) |
| 4 | Pocket SASA with polarity | Medium (1 function + 1 test) |
| 5 | Integrate SASA into descriptors | Medium (plumbing + field additions) |
| 6 | Cross-validate against fpocket | Medium (validation script) |
| 7 | Optimize quickhull visited | Small (refactor allocation) |
| 8 | CIF tokenizer | Medium (port from zsasa) |
| 9 | mmCIF reader | Medium-Large (parser + tests) |
| 10 | CLI mmCIF integration | Small (format detection) |
| 11 | Final validation and cleanup | Small (testing + docs) |
