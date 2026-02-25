# zpocket Next Steps

Current state: 15,700 LOC, 335 tests, full fpocket parity on 15 structures.
Batch mode, MD mode, SIMD vectorization, and multi-threading implemented.

## 1. Performance Benchmarking

**Goal**: Measure actual speedup from SIMD and multi-threading.

### Benchmarks to run

- [ ] Single-file: zpocket vs fpocket wall-clock on large.pdb and huge.pdb
- [ ] Batch mode: sequential (`--threads 1`) vs parallel (`--threads N`) on mini_bench (5 files)
- [ ] Batch mode: scaling curve (1, 2, 4, 8 threads) on mdpocket_bench (10 files)
- [ ] MD list mode: sequential vs parallel on mdpocket_bench as frame list
- [ ] MD trajectory mode: sequential vs parallel on real XTC/DCD if available
- [ ] Profile hotspots: identify which pipeline stage dominates (Delaunay? Descriptors? I/O?)

### Metrics to capture

- Wall-clock time (total and per-file/frame)
- Thread utilization (are workers idle? load balance)
- Memory usage (peak RSS, especially for MD pre-read)
- Verify output is byte-identical between sequential and parallel

### Potential optimizations (based on profiling)

- [ ] Delaunay: currently the dominant cost; consider spatial partitioning or incremental updates
- [ ] Memory: MD pre-read loads all frames; could use streaming with bounded buffer for large trajectories
- [ ] SIMD: extend to 8-wide batches on AVX2/AVX-512 (currently all paths use 4-wide)
- [ ] Clustering: for very large sphere counts, consider spatial grid pre-filter before O(n^2) loop
- [ ] CSV + parallel: avoid re-running pipeline by serializing descriptors in worker results

## 2. Output Formats

- [ ] PDB output: write pocket atoms as PDB file (fpocket compatibility)
- [ ] PQR output: pocket surface visualization
- [ ] PyMOL/ChimeraX visualization scripts

## 3. Testing Improvements

- [ ] Add real-world integration tests with larger proteins (>10k atoms)
- [ ] Property-based / fuzz testing for Delaunay triangulation edge cases
- [ ] Memory leak detection on full pipeline (already uses testing.allocator in unit tests)
- [ ] CI pipeline setup (GitHub Actions with Zig)

## 4. Code Quality

- [ ] Extract mdpocket.zig parallel/sequential helpers (currently 1285 lines, exceeds 800 guideline)
- [ ] Add `AtomData.clone()` method to types.zig (reduce duplication with mdpocket's `cloneAtomData`)
- [ ] Consider `ThreadPool` void result specialization (avoid allocating result array when unused)

## 5. Library API

- [ ] Stabilize `root.zig` public API for use as a Zig library
- [ ] Add build.zig package declaration for `zig fetch`
- [ ] Example usage code

## 6. Documentation

- [ ] Architecture overview document (data flow, module responsibilities)
- [ ] Contributing guide
- [ ] Descriptor field reference (what each pocket descriptor means)

---

## Priority for next session

1. **Performance benchmarking** — measure before optimizing
2. **CI setup** — catch regressions early
3. **mdpocket.zig extraction** — manage file size
