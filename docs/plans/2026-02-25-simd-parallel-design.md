# SIMD & Parallelization Design

Date: 2026-02-25

## Goal

Optimize zpocket performance through SIMD vectorization of hot paths and
multi-threaded parallelization of batch/MD modes.

## Approach: Bottom-Up (SIMD → Threading)

1. SIMD-optimize single-file hot paths first (measurable per-stage)
2. Add thread pool infrastructure
3. Parallelize batch (file-level) and MD (frame-level) modes

## Architecture

### New Modules

| Module | Responsibility |
|--------|---------------|
| `src/simd.zig` | CPU feature detection, batch distance operations, adaptive fallback |
| `src/thread_pool.zig` | Generic ThreadPool(Context, Result) with atomic work-stealing |

### Modified Modules

| Module | Change |
|--------|--------|
| `src/clustering.zig` | Inner loop SIMD batching |
| `src/descriptors.zig` | Pairwise stats, hydrophobic density, MC volume SIMD |
| `src/batch.zig` | File-parallel processing via thread pool |
| `src/mdpocket.zig` | Frame-parallel processing via thread pool |
| CLI args | `--threads N` option (default: auto-detect CPU count) |

## Phase 1: simd.zig - SIMD Foundation

### CPU Feature Detection (comptime)

```zig
pub const cpu_features = struct {
    pub const has_neon = builtin.cpu.arch == .aarch64;
    pub const has_avx2 = ...;  // x86_64 feature check
    pub const has_avx512f = ...;
};

pub const optimal_vector_width = struct {
    pub const f64_width: comptime_int = if (has_avx512f) 8
        else if (has_avx2) 4
        else if (has_neon) 2
        else 2;
};
```

### Batch Distance Functions

Fixed-width batch distance squared (f64):

```zig
pub fn distanceSquaredBatch4(
    point: [3]f64,
    positions: [4][3]f64,
) [4]f64

pub fn distanceSquaredBatch8(
    point: [3]f64,
    positions: [8][3]f64,
) [8]f64
```

Pattern: `@splat` point xyz, gather neighbor xyz into vectors, compute
`dx*dx + dy*dy + dz*dz` in parallel.

### Within-Distance Check (with early exit)

```zig
pub fn withinDistanceBatch4(
    point: [3]f64,
    positions: [4][3]f64,
    threshold_sq: f64,
) bool
// Returns true if ANY of the 4 positions is within threshold
// Uses @reduce(.Or, dist_sq < @splat(threshold_sq))
```

### Adaptive Fallback

Call sites use: `8 -> 4 -> scalar` cascade (compile-time gated).

### Design Decisions

- f64 only (alpha sphere coordinates are f64)
- aarch64 NEON is primary target (M-series Mac: 2-wide f64)
- geometry.zig Vec3 (`@Vector(4, f64)`) unchanged
- No SoA conversion needed; gather from `[][3]f64` arrays

## Phase 2: Clustering SIMD

Current: O(n^2) scalar distance checks in upper triangle.

```
singleLinkageClustering(spheres, max_distance):
  threshold_sq = max_distance * max_distance  // pre-compute
  for (0..n) |i|:
    j = i + 1
    while (j + batch_width <= n):
      dist_sq = simd.distanceSquaredBatch(sphere_i.center, spheres[j..].centers)
      hits = dist_sq < @splat(threshold_sq)
      for each hit bit: merge(union_find, i, j + k)  // scalar (branch-dependent)
    // scalar tail for remaining elements
```

Key points:
- Distance computation is SIMD, union-find merge stays scalar
- `sqrt` eliminated by comparing `dist_sq < threshold_sq`
- Validate with existing parity tests (pocket counts must not change)

## Phase 3: Descriptors SIMD

### 3a. calcPairwiseStats

Upper-triangle pairwise distances for sum/max:
- SIMD batch distance + `@reduce(.Add)` for partial sums
- `@reduce(.Max)` for running max

### 3b. calcMeanLocalHydDensity

O(n^2) distance vs `(r_i + r_j)` comparison:
- SIMD batch `dist_sq < (r_i + r_j)^2` + `@reduce(.Add, @intFromBool(hits))`

### 3c. MC Volume

Point-in-sphere check for random sample points:
- `isPointBuriedBatch` pattern from freesasa-zig
- Batch point vs multiple spheres, OR reduction for early exit

All three share `distanceSquaredBatch` from simd.zig.

## Phase 4: thread_pool.zig

Generic thread pool following freesasa-zig pattern:

```zig
pub fn ThreadPool(comptime Context: type, comptime Result: type) type {
    return struct {
        work_fn: *const fn (Context, usize, usize) Result,
        context: Context,
        next_chunk: std.atomic.Value(usize),  // lock-free work stealing
        results: []Result,                     // disjoint writes per chunk
        // ...

        pub fn init(...) !Self
        pub fn run(self: *Self) !void       // spawn + join
        pub fn getResults() []const Result
        pub fn deinit(self: *Self) void
    };
}

pub fn parallelFor(
    Context, Result, allocator, n_threads,
    work_fn, context, total_items, chunk_size,
    reduce_fn,
) !Result
// Single-thread fastpath when n_threads <= 1 or items <= chunk_size
```

### CLI Option

`--threads N` added to batch and md subcommands (default: auto-detect via
`std.Thread.getCpuCount()`).

## Phase 5: Batch Parallelization

```
runBatch:
  results = alloc[n_files]Result
  ctx = ParallelContext{ files, params, results, next_file: atomic(0) }
  spawn workers (per-thread ArenaAllocator):
    loop:
      file_idx = next_file.fetchAdd(1, .seq_cst)
      if file_idx >= n_files: break
      results[file_idx] = detectPockets(files[file_idx])
      arena.reset(.retain_capacity)
  join all
  // Output in input order (sequential write)
  for results: writeJsonLine(result)
```

Key: disjoint writes (no locks), per-thread arena, preserve input order.

## Phase 6: MD Parallelization

```
runMd:
  frames = loadFrames(trajectory, stride, start, end)  // pre-read to memory
  results = alloc[n_frames]Result
  ctx = ParallelContext{ frames, params, results, next_frame: atomic(0) }
  spawn workers (per-thread ArenaAllocator):
    loop:
      frame_idx = next_frame.fetchAdd(1, .seq_cst)
      if frame_idx >= n_frames: break
      results[frame_idx] = detectPockets(frames[frame_idx])
      arena.reset(.retain_capacity)
  join all
  // Output in frame order
  for results: writeJsonLine(result)
  // Optional CSV aggregation
```

Note: For very large trajectories, a windowed batching strategy
(`--batch-size`) may be added later. Initial implementation reads all frames.

## Phase Dependencies

```
Phase 1 (simd.zig) ──→ Phase 2 (clustering SIMD)
                   └──→ Phase 3 (descriptors SIMD)

Phase 4 (thread_pool) ──→ Phase 5 (batch parallel)
                      └──→ Phase 6 (MD parallel)
```

Phases 1 and 4 are independent and can be developed concurrently.

## Success Criteria

- All existing parity tests pass (pocket counts unchanged)
- Measurable speedup on huge.pdb (single file)
- Batch mode scales with thread count
- MD mode scales with thread count
- `--threads 1` produces identical output to current sequential code

---
- [ ] **DONE** - Design complete
