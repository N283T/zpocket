# SIMD & Parallelization Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Optimize zpocket with SIMD vectorization on hot paths and multi-threaded parallelization for batch/MD modes.

**Architecture:** Bottom-up approach. Phase 1 builds a dedicated `simd.zig` module with CPU feature detection and batch distance functions. Phases 2-3 apply SIMD to clustering and descriptors. Phase 4 builds a generic thread pool. Phases 5-6 parallelize batch and MD modes using the thread pool.

**Tech Stack:** Zig 0.15.2, `@Vector` SIMD intrinsics, `std.Thread`, `std.atomic.Value`

**Reference:** freesasa-zig at `../freesasa-zig/` (simd.zig, thread_pool.zig, shrake_rupley.zig, batch.zig)

---

## Task 1: simd.zig - CPU Feature Detection

**Files:**
- Create: `src/simd.zig`
- Modify: `build.zig` (no change needed if using `@import` within module)

**Step 1: Write the failing test**

Add to `src/simd.zig`:

```zig
const std = @import("std");
const builtin = @import("builtin");

// CPU feature detection (comptime)
pub const cpu_features = struct {
    pub const has_avx512f = if (builtin.cpu.arch == .x86_64)
        std.Target.x86.featureSetHas(builtin.cpu.features, .avx512f)
    else
        false;

    pub const has_avx2 = if (builtin.cpu.arch == .x86_64)
        std.Target.x86.featureSetHas(builtin.cpu.features, .avx2)
    else
        false;

    pub const has_neon = builtin.cpu.arch == .aarch64;
};

pub const optimal_vector_width = struct {
    pub const f64_width: comptime_int = if (cpu_features.has_avx512f) 8
        else if (cpu_features.has_avx2) 4
        else 2; // NEON or scalar fallback
};

test "cpu feature detection compiles" {
    // On aarch64: neon=true, avx2=false, avx512f=false
    // On x86_64: depends on CPU
    const width = optimal_vector_width.f64_width;
    try std.testing.expect(width >= 2);
    try std.testing.expect(width <= 8);
}
```

**Step 2: Run test to verify it passes**

Run: `zig build test 2>&1 | grep -E "simd|FAIL|PASS|error"`

Expected: PASS (this is a comptime-only test; it should compile and pass immediately).

**Step 3: Commit**

```bash
git add src/simd.zig
git commit -m "feat(simd): add CPU feature detection module"
```

---

## Task 2: simd.zig - Batch Distance Functions (4-wide and 8-wide)

**Files:**
- Modify: `src/simd.zig`

**Step 1: Write the failing tests**

Add to `src/simd.zig`:

```zig
/// Compute squared distances from one point to 4 target points using SIMD.
/// Returns [4]f64 array of squared distances.
pub fn distanceSquaredBatch4(
    point: [3]f64,
    targets: [4][3]f64,
) [4]f64 {
    _ = point;
    _ = targets;
    return .{ 0, 0, 0, 0 }; // stub
}

/// Compute squared distances from one point to 8 target points using SIMD.
/// Decomposes into two 4-wide operations.
pub fn distanceSquaredBatch8(
    point: [3]f64,
    targets: [8][3]f64,
) [8]f64 {
    _ = point;
    _ = targets;
    return .{ 0, 0, 0, 0, 0, 0, 0, 0 }; // stub
}

test "distanceSquaredBatch4: known distances" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 1.0, 0.0, 0.0 }, // dist_sq = 1
        .{ 0.0, 2.0, 0.0 }, // dist_sq = 4
        .{ 0.0, 0.0, 3.0 }, // dist_sq = 9
        .{ 1.0, 1.0, 1.0 }, // dist_sq = 3
    };
    const result = distanceSquaredBatch4(point, targets);
    const expected = [4]f64{ 1.0, 4.0, 9.0, 3.0 };
    for (result, expected) |r, e| {
        try std.testing.expectApproxEqAbs(r, e, 1e-12);
    }
}

test "distanceSquaredBatch4: non-origin point" {
    const point = [3]f64{ 1.0, 2.0, 3.0 };
    const targets = [4][3]f64{
        .{ 1.0, 2.0, 3.0 }, // same point, dist_sq = 0
        .{ 4.0, 6.0, 3.0 }, // dist_sq = 9+16+0 = 25
        .{ 1.0, 2.0, 6.0 }, // dist_sq = 0+0+9 = 9
        .{ 2.0, 3.0, 4.0 }, // dist_sq = 1+1+1 = 3
    };
    const result = distanceSquaredBatch4(point, targets);
    try std.testing.expectApproxEqAbs(result[0], 0.0, 1e-12);
    try std.testing.expectApproxEqAbs(result[1], 25.0, 1e-12);
    try std.testing.expectApproxEqAbs(result[2], 9.0, 1e-12);
    try std.testing.expectApproxEqAbs(result[3], 3.0, 1e-12);
}

test "distanceSquaredBatch8: known distances" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [8][3]f64{
        .{ 1.0, 0.0, 0.0 },
        .{ 0.0, 2.0, 0.0 },
        .{ 0.0, 0.0, 3.0 },
        .{ 1.0, 1.0, 1.0 },
        .{ 2.0, 2.0, 2.0 },
        .{ 3.0, 0.0, 0.0 },
        .{ 0.0, 4.0, 0.0 },
        .{ 0.0, 0.0, 5.0 },
    };
    const result = distanceSquaredBatch8(point, targets);
    const expected = [8]f64{ 1.0, 4.0, 9.0, 3.0, 12.0, 9.0, 16.0, 25.0 };
    for (result, expected) |r, e| {
        try std.testing.expectApproxEqAbs(r, e, 1e-12);
    }
}
```

**Step 2: Run test to verify they fail**

Run: `zig build test 2>&1 | grep -E "simd|FAIL|PASS"`

Expected: FAIL (stubs return zeros).

**Step 3: Implement SIMD batch distance functions**

Replace the stubs:

```zig
pub fn distanceSquaredBatch4(
    point: [3]f64,
    targets: [4][3]f64,
) [4]f64 {
    const px: @Vector(4, f64) = @splat(point[0]);
    const py: @Vector(4, f64) = @splat(point[1]);
    const pz: @Vector(4, f64) = @splat(point[2]);

    const tx = @Vector(4, f64){ targets[0][0], targets[1][0], targets[2][0], targets[3][0] };
    const ty = @Vector(4, f64){ targets[0][1], targets[1][1], targets[2][1], targets[3][1] };
    const tz = @Vector(4, f64){ targets[0][2], targets[1][2], targets[2][2], targets[3][2] };

    const dx = px - tx;
    const dy = py - ty;
    const dz = pz - tz;

    return dx * dx + dy * dy + dz * dz;
}

pub fn distanceSquaredBatch8(
    point: [3]f64,
    targets: [8][3]f64,
) [8]f64 {
    const lo = distanceSquaredBatch4(point, targets[0..4].*);
    const hi = distanceSquaredBatch4(point, targets[4..8].*);
    return lo ++ hi;
}
```

**Step 4: Run tests to verify they pass**

Run: `zig build test 2>&1 | grep -E "simd|FAIL|PASS"`

Expected: All PASS.

**Step 5: Commit**

```bash
git add src/simd.zig
git commit -m "feat(simd): add batch distance squared functions (4-wide, 8-wide)"
```

---

## Task 3: simd.zig - Within-Distance Batch Check

**Files:**
- Modify: `src/simd.zig`

**Step 1: Write the failing test**

```zig
/// Check if ANY of the 4 targets is within threshold_sq distance squared of point.
/// Uses @reduce(.Or) for early-exit-style horizontal reduction.
pub fn anyWithinDistanceBatch4(
    point: [3]f64,
    targets: [4][3]f64,
    threshold_sq: f64,
) bool {
    _ = point;
    _ = targets;
    _ = threshold_sq;
    return false; // stub
}

/// Returns a bitmask of which of the 4 targets are within threshold_sq.
/// Bit i is set if target[i] is within distance.
pub fn withinDistanceMask4(
    point: [3]f64,
    targets: [4][3]f64,
    threshold_sq: f64,
) u4 {
    _ = point;
    _ = targets;
    _ = threshold_sq;
    return 0; // stub
}

test "anyWithinDistanceBatch4: one within threshold" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 10.0, 0.0, 0.0 }, // dist_sq = 100
        .{ 0.0, 1.0, 0.0 },  // dist_sq = 1 (within)
        .{ 20.0, 0.0, 0.0 }, // dist_sq = 400
        .{ 30.0, 0.0, 0.0 }, // dist_sq = 900
    };
    try std.testing.expect(anyWithinDistanceBatch4(point, targets, 4.0)); // threshold_sq=4
}

test "anyWithinDistanceBatch4: none within threshold" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 10.0, 0.0, 0.0 },
        .{ 20.0, 0.0, 0.0 },
        .{ 30.0, 0.0, 0.0 },
        .{ 40.0, 0.0, 0.0 },
    };
    try std.testing.expect(!anyWithinDistanceBatch4(point, targets, 4.0));
}

test "withinDistanceMask4: specific hits" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 1.0, 0.0, 0.0 }, // dist_sq = 1 (within)
        .{ 10.0, 0.0, 0.0 }, // dist_sq = 100 (out)
        .{ 0.0, 1.5, 0.0 }, // dist_sq = 2.25 (within)
        .{ 20.0, 0.0, 0.0 }, // dist_sq = 400 (out)
    };
    const mask = withinDistanceMask4(point, targets, 4.0);
    try std.testing.expectEqual(@as(u4, 0b0101), mask); // bits 0 and 2 set
}
```

**Step 2: Run test to verify they fail**

Run: `zig build test 2>&1 | grep "withinDistance"`

Expected: FAIL.

**Step 3: Implement**

```zig
pub fn anyWithinDistanceBatch4(
    point: [3]f64,
    targets: [4][3]f64,
    threshold_sq: f64,
) bool {
    const dist_sq = distanceSquaredBatch4(point, targets);
    const threshold_v: @Vector(4, f64) = @splat(threshold_sq);
    const dist_v: @Vector(4, f64) = dist_sq;
    return @reduce(.Or, dist_v < threshold_v);
}

pub fn withinDistanceMask4(
    point: [3]f64,
    targets: [4][3]f64,
    threshold_sq: f64,
) u4 {
    const dist_sq = distanceSquaredBatch4(point, targets);
    const threshold_v: @Vector(4, f64) = @splat(threshold_sq);
    const dist_v: @Vector(4, f64) = dist_sq;
    const mask: @Vector(4, bool) = dist_v < threshold_v;
    return @bitCast(mask);
}
```

**Step 4: Run tests to verify they pass**

Run: `zig build test`

Expected: All PASS.

**Step 5: Commit**

```bash
git add src/simd.zig
git commit -m "feat(simd): add within-distance batch check with mask"
```

---

## Task 4: Clustering SIMD - Refactor Inner Loop

**Files:**
- Modify: `src/clustering.zig`

**Step 1: Run existing parity tests as baseline**

Run: `zig build test 2>&1 | grep -E "cluster|FAIL"`

Expected: All existing clustering tests PASS. Record output for comparison.

Also run the full pipeline parity check:

Run: `zig build run -- test_data/mini_bench/tiny.pdb 2>/dev/null | python3 -c "import sys,json; d=json.load(sys.stdin); print(len(d['pockets']), 'pockets')"`

Expected: `1 pockets`

**Step 2: Add SIMD import and modify singleLinkageClustering**

In `src/clustering.zig`, add the simd import and modify the inner loop of `singleLinkageClustering`:

```zig
const simd = @import("simd.zig");
```

Replace the inner loop (the `for (i + 1..n) |j|` section within `singleLinkageClustering`):

```zig
// Pre-compute squared threshold to avoid sqrt in distance comparisons
const threshold_sq = max_distance * max_distance;

for (0..n) |i| {
    const ci = spheres[i].center;
    var j: usize = i + 1;

    // SIMD batch: process 4 spheres at a time
    while (j + 4 <= n) : (j += 4) {
        const targets = [4][3]f64{
            spheres[j].center,
            spheres[j + 1].center,
            spheres[j + 2].center,
            spheres[j + 3].center,
        };
        const mask = simd.withinDistanceMask4(ci, targets, threshold_sq);
        if (mask != 0) {
            inline for (0..4) |k| {
                if (mask & (1 << k) != 0) {
                    merge(parent, rank, @intCast(i), @intCast(j + k));
                }
            }
        }
    }

    // Scalar tail: remaining elements
    while (j < n) : (j += 1) {
        const cj = spheres[j].center;
        const dx = ci[0] - cj[0];
        const dy = ci[1] - cj[1];
        const dz = ci[2] - cj[2];
        if (dx * dx + dy * dy + dz * dz <= threshold_sq) {
            merge(parent, rank, @intCast(i), @intCast(j));
        }
    }
}
```

Note: The original code uses `sphereDistance() <= max_distance`. The SIMD version uses `dist_sq <= threshold_sq` (no sqrt). These are mathematically equivalent.

**Step 3: Run tests to verify parity**

Run: `zig build test 2>&1 | grep -E "cluster|FAIL"`

Expected: All clustering tests PASS with identical results.

Run full pipeline parity check on all mini_bench structures:

```bash
for f in test_data/mini_bench/*.pdb; do
  count=$(zig build run -- "$f" 2>/dev/null | python3 -c "import sys,json; d=json.load(sys.stdin); print(len(d['pockets']))")
  echo "$(basename $f): $count pockets"
done
```

Expected output:
```
tiny.pdb: 1 pockets
small.pdb: 4 pockets
medium.pdb: 15 pockets
large.pdb: 52 pockets
huge.pdb: 151 pockets
```

**Step 4: Commit**

```bash
git add src/clustering.zig
git commit -m "perf(clustering): SIMD vectorize inner distance loop (4-wide batch)"
```

---

## Task 5: Descriptors SIMD - calcPairwiseStats

**Files:**
- Modify: `src/descriptors.zig`

**Step 1: Run existing tests as baseline**

Run: `zig build test 2>&1 | grep -E "descriptor|pairwise|FAIL"`

Expected: All existing tests PASS.

**Step 2: Add SIMD import and refactor calcPairwiseStats**

In `src/descriptors.zig`, add import:

```zig
const simd = @import("simd.zig");
```

Replace the inner loop of `calcPairwiseStats` with SIMD batching. The key change: use `distanceSquaredBatch4` for 4-wide distance computation, then `@sqrt` each batch result for sum/max accumulation.

```zig
fn calcPairwiseStats(spheres: []const types.AlphaSphere, indices: []const u32) PairwiseStats {
    const n = indices.len;
    if (n < 2) return .{ .density = 0.0, .max_dist = 0.0 };

    var sum: f64 = 0.0;
    var max_d: f64 = 0.0;

    for (0..n) |i| {
        const ci = spheres[indices[i]].center;
        var j: usize = i + 1;

        // SIMD batch: 4 distances at a time
        while (j + 4 <= n) : (j += 4) {
            const targets = [4][3]f64{
                spheres[indices[j]].center,
                spheres[indices[j + 1]].center,
                spheres[indices[j + 2]].center,
                spheres[indices[j + 3]].center,
            };
            const dist_sq = simd.distanceSquaredBatch4(ci, targets);
            inline for (0..4) |k| {
                const d = @sqrt(dist_sq[k]);
                sum += d;
                if (d > max_d) max_d = d;
            }
        }

        // Scalar tail
        while (j < n) : (j += 1) {
            const cj = spheres[indices[j]].center;
            const dx = ci[0] - cj[0];
            const dy = ci[1] - cj[1];
            const dz = ci[2] - cj[2];
            const d = @sqrt(dx * dx + dy * dy + dz * dz);
            sum += d;
            if (d > max_d) max_d = d;
        }
    }

    const n_pairs = @as(f64, @floatFromInt(n * (n - 1))) * 0.5;
    return .{ .density = sum / n_pairs, .max_dist = max_d };
}
```

**Step 3: Run tests to verify parity**

Run: `zig build test`

Expected: All tests PASS.

Run parity check on mini_bench (pocket counts unchanged):

```bash
for f in test_data/mini_bench/*.pdb; do
  count=$(zig build run -- "$f" 2>/dev/null | python3 -c "import sys,json; d=json.load(sys.stdin); print(len(d['pockets']))")
  echo "$(basename $f): $count pockets"
done
```

**Step 4: Commit**

```bash
git add src/descriptors.zig
git commit -m "perf(descriptors): SIMD vectorize calcPairwiseStats distance loop"
```

---

## Task 6: Descriptors SIMD - calcMeanLocalHydDensity

**Files:**
- Modify: `src/descriptors.zig`

**Step 1: Refactor calcMeanLocalHydDensity with SIMD**

The key optimization: replace `sqrt + compare` with `dist_sq < (r_i + r_j)^2`. This eliminates sqrt entirely.

```zig
fn calcMeanLocalHydDensity(spheres: []const types.AlphaSphere, indices: []const u32) f64 {
    const n = indices.len;
    var total_neighbors: f64 = 0.0;
    var n_apolar: f64 = 0.0;

    for (0..n) |i| {
        const si = spheres[indices[i]];
        if (!si.is_apolar) continue;

        var neighbors: u32 = 0;
        var j: usize = 0;

        // SIMD batch: 4 distance checks at a time
        while (j + 4 <= n) : (j += 4) {
            // Check apolar filter for each target
            var valid_count: u32 = 0;
            var targets: [4][3]f64 = undefined;
            var thresholds_sq: [4]f64 = undefined;
            var valid_indices: [4]usize = undefined;

            inline for (0..4) |k| {
                const jk = j + k;
                if (jk != i and spheres[indices[jk]].is_apolar) {
                    const sj = spheres[indices[jk]];
                    targets[valid_count] = sj.center;
                    const sum_r = si.radius + sj.radius;
                    thresholds_sq[valid_count] = sum_r * sum_r;
                    valid_indices[valid_count] = jk;
                    valid_count += 1;
                }
            }

            if (valid_count > 0) {
                // Pad unused slots with large distance targets
                for (valid_count..4) |k| {
                    targets[k] = .{ 1e30, 1e30, 1e30 };
                    thresholds_sq[k] = 0.0;
                }
                const dist_sq = simd.distanceSquaredBatch4(si.center, targets);
                for (0..valid_count) |k| {
                    if (dist_sq[k] <= thresholds_sq[k]) {
                        neighbors += 1;
                    }
                }
            }
        }

        // Scalar tail
        while (j < n) : (j += 1) {
            if (j == i) continue;
            const sj = spheres[indices[j]];
            if (!sj.is_apolar) continue;
            const dx = si.center[0] - sj.center[0];
            const dy = si.center[1] - sj.center[1];
            const dz = si.center[2] - sj.center[2];
            const sum_r = si.radius + sj.radius;
            if (dx * dx + dy * dy + dz * dz <= sum_r * sum_r) {
                neighbors += 1;
            }
        }

        total_neighbors += @as(f64, @floatFromInt(neighbors));
        n_apolar += 1.0;
    }

    if (n_apolar == 0.0) return 0.0;
    return total_neighbors / n_apolar;
}
```

Note: The original used `@sqrt(dist) <= r_i + r_j`, the SIMD version uses `dist_sq <= (r_i + r_j)^2`. Mathematically equivalent, eliminates sqrt.

**Step 2: Run tests to verify parity**

Run: `zig build test`

Expected: All PASS. Run mini_bench parity check as in Task 5 Step 3.

**Step 3: Commit**

```bash
git add src/descriptors.zig
git commit -m "perf(descriptors): SIMD vectorize calcMeanLocalHydDensity (sqrt-free)"
```

---

## Task 7: Descriptors SIMD - MC Volume (isInsidePocket)

**Files:**
- Modify: `src/descriptors.zig`

**Step 1: Identify isInsidePocket**

The `isInsidePocket` function checks if a random point is inside any alpha sphere in the pocket. This is the innermost loop of MC volume (called 30,000 times per pocket).

Refactor to use `anyWithinDistanceBatch4` pattern, but with per-sphere thresholds (each sphere has different `(radius + correction)^2`).

```zig
fn isInsidePocket(
    p: [3]f64,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    correction: f64,
) bool {
    const n = indices.len;
    var i: usize = 0;

    // SIMD batch: check 4 spheres at a time
    while (i + 4 <= n) : (i += 4) {
        const s0 = spheres[indices[i]];
        const s1 = spheres[indices[i + 1]];
        const s2 = spheres[indices[i + 2]];
        const s3 = spheres[indices[i + 3]];

        const targets = [4][3]f64{ s0.center, s1.center, s2.center, s3.center };
        const dist_sq = simd.distanceSquaredBatch4(p, targets);
        const dist_v: @Vector(4, f64) = dist_sq;

        const r0 = s0.radius + correction;
        const r1 = s1.radius + correction;
        const r2 = s2.radius + correction;
        const r3 = s3.radius + correction;
        const thresholds = @Vector(4, f64){ r0 * r0, r1 * r1, r2 * r2, r3 * r3 };

        if (@reduce(.Or, dist_v <= thresholds)) return true;
    }

    // Scalar tail
    while (i < n) : (i += 1) {
        const s = spheres[indices[i]];
        const dx = p[0] - s.center[0];
        const dy = p[1] - s.center[1];
        const dz = p[2] - s.center[2];
        const r = s.radius + correction;
        if (dx * dx + dy * dy + dz * dz <= r * r) return true;
    }

    return false;
}
```

**Step 2: Run tests and parity check**

Run: `zig build test`

Expected: All PASS. Run mini_bench parity check. Note: volume values may differ slightly due to SIMD operation order, but pocket counts and rank order must be preserved.

**Step 3: Commit**

```bash
git add src/descriptors.zig
git commit -m "perf(descriptors): SIMD vectorize isInsidePocket for MC volume"
```

---

## Task 8: thread_pool.zig - Generic Thread Pool

**Files:**
- Create: `src/thread_pool.zig`

**Step 1: Write the failing test**

Create `src/thread_pool.zig` with a generic thread pool and tests:

```zig
const std = @import("std");

/// Generic thread pool with atomic work-stealing and chunk-based distribution.
/// Pattern adapted from freesasa-zig.
pub fn ThreadPool(comptime Context: type, comptime Result: type) type {
    return struct {
        const Self = @This();

        pub const WorkFn = *const fn (Context, usize, usize) Result;

        allocator: std.mem.Allocator,
        threads: []std.Thread,
        results: []Result,
        work_fn: WorkFn,
        context: Context,
        total_items: usize,
        chunk_size: usize,
        next_chunk: std.atomic.Value(usize),
        total_chunks: usize,

        pub fn init(
            allocator: std.mem.Allocator,
            n_threads: usize,
            work_fn: WorkFn,
            context: Context,
            total_items: usize,
            chunk_size: usize,
        ) !Self {
            if (chunk_size == 0) return error.InvalidChunkSize;
            if (n_threads == 0) return error.InvalidThreadCount;

            const cpu_count = std.Thread.getCpuCount() catch 1;
            const actual_threads = @min(n_threads, cpu_count);
            const total_chunks = (total_items + chunk_size - 1) / chunk_size;

            const threads = try allocator.alloc(std.Thread, actual_threads);
            errdefer allocator.free(threads);

            const results = try allocator.alloc(Result, total_chunks);
            errdefer allocator.free(results);

            return Self{
                .allocator = allocator,
                .threads = threads,
                .results = results,
                .work_fn = work_fn,
                .context = context,
                .total_items = total_items,
                .chunk_size = chunk_size,
                .next_chunk = std.atomic.Value(usize).init(0),
                .total_chunks = total_chunks,
            };
        }

        pub fn run(self: *Self) !void {
            for (self.threads) |*thread| {
                thread.* = try std.Thread.spawn(.{}, workerLoop, .{self});
            }
            for (self.threads) |thread| {
                thread.join();
            }
        }

        fn workerLoop(self: *Self) void {
            while (true) {
                const chunk_idx = self.next_chunk.fetchAdd(1, .seq_cst);
                if (chunk_idx >= self.total_chunks) break;

                const chunk_start = chunk_idx * self.chunk_size;
                const chunk_end = @min(chunk_start + self.chunk_size, self.total_items);

                self.results[chunk_idx] = self.work_fn(self.context, chunk_start, chunk_end);
            }
        }

        pub fn getResults(self: *const Self) []const Result {
            return self.results[0..self.total_chunks];
        }

        pub fn deinit(self: *Self) void {
            self.allocator.free(self.threads);
            self.allocator.free(self.results);
        }
    };
}

/// Convenience function: parallel for with reduction.
pub fn parallelFor(
    comptime Context: type,
    comptime Result: type,
    allocator: std.mem.Allocator,
    n_threads: usize,
    work_fn: *const fn (Context, usize, usize) Result,
    context: Context,
    total_items: usize,
    chunk_size: usize,
    reduce_fn: *const fn ([]const Result) Result,
) !Result {
    if (total_items == 0) {
        const empty: []const Result = &.{};
        return reduce_fn(empty);
    }

    // Single-threaded fastpath
    if (n_threads <= 1 or total_items <= chunk_size) {
        const result = work_fn(context, 0, total_items);
        const single: []const Result = &.{result};
        return reduce_fn(single);
    }

    var pool = try ThreadPool(Context, Result).init(
        allocator, n_threads, work_fn, context, total_items, chunk_size,
    );
    defer pool.deinit();

    try pool.run();

    return reduce_fn(pool.getResults());
}

// --- Tests ---

const SumContext = struct {
    data: []const u64,
};

fn sumWorker(ctx: SumContext, start: usize, end: usize) u64 {
    var total: u64 = 0;
    for (ctx.data[start..end]) |v| {
        total += v;
    }
    return total;
}

fn sumReducer(results: []const u64) u64 {
    var total: u64 = 0;
    for (results) |r| {
        total += r;
    }
    return total;
}

test "parallelFor: sum 1..100" {
    const allocator = std.testing.allocator;
    var data: [100]u64 = undefined;
    for (0..100) |i| {
        data[i] = i + 1;
    }

    const result = try parallelFor(
        SumContext, u64, allocator, 4,
        sumWorker, .{ .data = &data }, 100, 10,
        sumReducer,
    );

    try std.testing.expectEqual(@as(u64, 5050), result);
}

test "parallelFor: single-threaded fastpath" {
    const allocator = std.testing.allocator;
    var data: [10]u64 = undefined;
    for (0..10) |i| {
        data[i] = i + 1;
    }

    const result = try parallelFor(
        SumContext, u64, allocator, 1,
        sumWorker, .{ .data = &data }, 10, 5,
        sumReducer,
    );

    try std.testing.expectEqual(@as(u64, 55), result);
}

test "parallelFor: empty input" {
    const allocator = std.testing.allocator;
    const data: []const u64 = &.{};

    const result = try parallelFor(
        SumContext, u64, allocator, 4,
        sumWorker, .{ .data = data }, 0, 10,
        sumReducer,
    );

    try std.testing.expectEqual(@as(u64, 0), result);
}

test "parallelFor: chunk size larger than items (fastpath)" {
    const allocator = std.testing.allocator;
    var data = [_]u64{ 1, 2, 3 };

    const result = try parallelFor(
        SumContext, u64, allocator, 4,
        sumWorker, .{ .data = &data }, 3, 100,
        sumReducer,
    );

    try std.testing.expectEqual(@as(u64, 6), result);
}
```

**Step 2: Run test to verify they pass**

Run: `zig build test 2>&1 | grep -E "thread_pool|parallelFor|FAIL"`

Expected: All PASS.

**Step 3: Commit**

```bash
git add src/thread_pool.zig
git commit -m "feat(thread_pool): add generic ThreadPool with atomic work-stealing"
```

---

## Task 9: CLI --threads Option

**Files:**
- Modify: `src/batch.zig` (add `--threads` parsing)
- Modify: `src/mdpocket.zig` (add `--threads` parsing)
- Modify: `src/cli.zig` (add to help text if applicable)

**Step 1: Add --threads to batch.zig argument parsing**

In the batch argument parsing loop, add handling for `--threads`:

```zig
// In BatchParams or equivalent struct:
n_threads: u32 = 0, // 0 = auto-detect

// In the arg parsing loop:
} else if (cli.eql(arg, "--threads")) {
    i += 1;
    if (i >= raw_args.len) cli.fatal("missing argument for --threads");
    const v = cli.parseU32(raw_args[i], "--threads");
    if (v == 0) cli.fatal("--threads must be >= 1");
    params.n_threads = v;
}
```

**Step 2: Add --threads to mdpocket.zig argument parsing**

Same pattern as batch.zig, in MdParams struct and arg parsing loop.

**Step 3: Run tests**

Run: `zig build test`

Expected: All PASS (no behavioral change yet, just arg parsing).

**Step 4: Commit**

```bash
git add src/batch.zig src/mdpocket.zig
git commit -m "feat(cli): add --threads option to batch and md subcommands"
```

---

## Task 10: Batch Parallelization

**Files:**
- Modify: `src/batch.zig`

**Step 1: Write test for parallel batch**

Add a test or manual verification plan. Since batch processing is I/O + full pipeline, the main test is verifying output equivalence:

```bash
# Sequential baseline (--threads 1)
zig build run -- batch --threads 1 --dir test_data/mini_bench/ > /tmp/seq.jsonl 2>/dev/null

# Parallel (auto threads)
zig build run -- batch --dir test_data/mini_bench/ > /tmp/par.jsonl 2>/dev/null

# Compare (should be identical since input order preserved)
diff /tmp/seq.jsonl /tmp/par.jsonl
```

**Step 2: Implement parallel batch processing**

Refactor the main file processing loop in `batch.zig`:

Key changes:
1. Import `thread_pool` module
2. Create a `BatchContext` struct holding file paths, params, and results array
3. Create a `batchWorker` function that processes one file (per-thread ArenaAllocator)
4. Replace the sequential loop with `ThreadPool` when `n_threads > 1`
5. After all threads join, write results in input order

```zig
const thread_pool = @import("thread_pool.zig");

const BatchResult = struct {
    json_bytes: ?[]const u8, // serialized JSON line (owned by result_allocator)
    is_error: bool,
    elapsed_ns: u64,
};

const BatchContext = struct {
    file_paths: []const []const u8,
    pipeline_params: types.PipelineParams,
    results: []BatchResult,
    result_allocator: std.mem.Allocator,
};

fn batchWorker(ctx: BatchContext, start: usize, end: usize) void {
    var arena = std.heap.ArenaAllocator.init(std.heap.page_allocator);
    defer arena.deinit();

    for (start..end) |idx| {
        defer _ = arena.reset(.retain_capacity);

        var timer = std.time.Timer.start() catch null;
        const path = ctx.file_paths[idx];

        // Process file, capture JSON output as bytes
        const json_bytes = processOneFileToBytes(
            arena.allocator(),
            ctx.result_allocator,
            path,
            ctx.pipeline_params,
        ) catch |err| {
            // Store error result
            ctx.results[idx] = .{
                .json_bytes = formatError(ctx.result_allocator, path, err),
                .is_error = true,
                .elapsed_ns = if (timer) |*t| t.read() else 0,
            };
            continue;
        };

        ctx.results[idx] = .{
            .json_bytes = json_bytes,
            .is_error = false,
            .elapsed_ns = if (timer) |*t| t.read() else 0,
        };
    }
}
```

The sequential output loop afterward:

```zig
// Write results in input order
for (results) |result| {
    if (result.json_bytes) |bytes| {
        try w.writeAll(bytes);
        try w.writeByte('\n');
    }
}
```

Note: This is a sketch. The actual implementation must carefully handle:
- Memory ownership (result JSON bytes must outlive the per-thread arena)
- Error formatting to JSON
- Progress reporting to stderr

**Step 3: Run equivalence test**

```bash
# Sequential
zig build run -- batch --threads 1 --dir test_data/mini_bench/ > /tmp/seq.jsonl 2>/dev/null
# Parallel
zig build run -- batch --threads 4 --dir test_data/mini_bench/ > /tmp/par.jsonl 2>/dev/null
# Diff
diff /tmp/seq.jsonl /tmp/par.jsonl
```

Expected: No diff (identical output).

**Step 4: Commit**

```bash
git add src/batch.zig
git commit -m "feat(batch): parallelize file processing with thread pool"
```

---

## Task 11: MD Parallelization

**Files:**
- Modify: `src/mdpocket.zig`

**Step 1: Design frame-parallel approach**

For MD mode, the key challenge is that trajectory frames are read sequentially from the file. Strategy:

1. **List mode** (PDB file list): Embarrassingly parallel, same as batch
2. **Trajectory mode** (XTC/DCD): Pre-read frames into memory, then process in parallel

For trajectory mode, pre-read selected frames (respecting stride/start/end) into an array of coordinate snapshots, then distribute across threads.

**Step 2: Implement list mode parallelization**

Follow the same pattern as batch parallelization (Task 10). The list mode loop is structurally identical to batch mode.

**Step 3: Implement trajectory mode parallelization**

```zig
// Pre-read phase: read all frames respecting stride/start/end
var frame_coords = std.ArrayList([]f32).init(allocator);
var frame_infos = std.ArrayList(FrameInfo).init(allocator);

var frame_idx: u32 = 0;
while (true) {
    var frame = reader.readFrame() catch |err| {
        if (err == xtc.XtcError.EndOfFile) break;
        break;
    };

    if (shouldProcessFrame(frame_idx, params)) {
        // Clone coords (owned by frame_coords)
        const coords_copy = try allocator.dupe(f32, frame.coords);
        try frame_coords.append(coords_copy);
        try frame_infos.append(.{
            .frame_idx = frame_idx,
            .step = frame.step,
            .time = frame.time,
        });
    }
    frame.deinit(allocator);
    frame_idx += 1;
}

// Parallel processing phase
const n_frames = frame_coords.items.len;
const results = try allocator.alloc(MdFrameResult, n_frames);

// Use thread pool to process frames in parallel
// Each worker creates its own AtomData copy, applies coords, runs pipeline

// Sequential output phase (preserve frame order)
for (results) |result| {
    writeJsonLine(w, result);
}
```

**Step 4: Run equivalence test with PDB list mode**

```bash
# Create frame list
ls test_data/mdpocket_bench/*.pdb > /tmp/frames.txt

# Sequential
zig build run -- md --threads 1 --list /tmp/frames.txt > /tmp/md_seq.jsonl 2>/dev/null
# Parallel
zig build run -- md --threads 4 --list /tmp/frames.txt > /tmp/md_par.jsonl 2>/dev/null
# Diff
diff /tmp/md_seq.jsonl /tmp/md_par.jsonl
```

Expected: No diff.

**Step 5: Commit**

```bash
git add src/mdpocket.zig
git commit -m "feat(md): parallelize frame processing with thread pool"
```

---

## Task 12: Final Parity Verification and Cleanup

**Files:**
- All modified files

**Step 1: Full test suite**

```bash
zig build test
```

Expected: All tests PASS.

**Step 2: Full parity check (mini_bench + mdpocket_bench)**

```bash
# mini_bench
for f in test_data/mini_bench/*.pdb; do
  count=$(zig build run -- "$f" 2>/dev/null | python3 -c "import sys,json; d=json.load(sys.stdin); print(len(d['pockets']))")
  echo "$(basename $f): $count pockets"
done

# mdpocket_bench (if files exist)
for f in test_data/mdpocket_bench/*.pdb; do
  count=$(zig build run -- "$f" 2>/dev/null | python3 -c "import sys,json; d=json.load(sys.stdin); print(len(d['pockets']))")
  echo "$(basename $f): $count pockets"
done
```

Expected: All pocket counts match documented values in CLAUDE.md.

**Step 3: Batch and MD --threads 1 equivalence**

Verify `--threads 1` output is identical to current sequential output for both batch and MD modes.

**Step 4: Update CLAUDE.md performance section**

Add a note about SIMD and parallelization support:

```markdown
## Performance

- SIMD vectorized distance calculations (clustering, descriptors)
- Multi-threaded batch processing (`--threads N`)
- Multi-threaded MD frame processing (`--threads N`)
- Default: auto-detect CPU count
```

**Step 5: Commit**

```bash
git add CLAUDE.md
git commit -m "docs: update CLAUDE.md with SIMD and parallelization info"
```

---

## Task 13: Create PR

```bash
git push -u origin feature/simd-parallel
gh pr create --title "perf: SIMD vectorization and parallel batch/MD processing" --body "$(cat <<'EOF'
## Summary
- Add SIMD batch distance functions (simd.zig) with CPU feature detection
- Vectorize clustering inner loop (4-wide distance batching)
- Vectorize descriptor hot paths (pairwise stats, hydrophobic density, MC volume)
- Add generic thread pool (thread_pool.zig) with atomic work-stealing
- Parallelize batch mode (file-level parallelism)
- Parallelize MD mode (frame-level parallelism)
- Add --threads CLI option (default: auto-detect CPU count)

## Test plan
- [ ] All existing unit tests pass (`zig build test`)
- [ ] mini_bench parity: pocket counts match (1, 4, 15, 52, 151)
- [ ] mdpocket_bench parity: pocket counts match (14, 18, 20, 22, 21, 18, 18, 17, 14, 18)
- [ ] Batch --threads 1 output identical to sequential
- [ ] MD --threads 1 output identical to sequential
- [ ] Batch --threads 4 output identical to --threads 1
- [ ] MD --threads 4 output identical to --threads 1
EOF
)"
```

---
- [ ] **DONE** - Implementation plan complete
