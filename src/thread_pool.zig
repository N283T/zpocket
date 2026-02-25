const std = @import("std");
const Allocator = std.mem.Allocator;

/// A generic thread pool for parallel work distribution with atomic chunk claiming.
/// Designed for batch processing where all tasks are known upfront.
///
/// Workers atomically claim chunk indices via `fetchAdd`, so chunks are
/// distributed on a first-come-first-served basis with zero contention.
pub fn ThreadPool(comptime Context: type, comptime Result: type) type {
    return struct {
        const Self = @This();

        /// Work function type: fn(context, chunk_start, chunk_end) Result
        pub const WorkFn = *const fn (Context, usize, usize) Result;

        allocator: Allocator,
        threads: []std.Thread,
        results: []Result,
        work_fn: WorkFn,
        context: Context,
        total_items: usize,
        chunk_size: usize,
        next_chunk: std.atomic.Value(usize),
        total_chunks: usize,

        /// Initialize thread pool with specified number of worker threads.
        /// The actual thread count is capped at the number of CPU cores.
        /// Returns error.InvalidChunkSize if chunk_size is 0.
        /// Returns error.InvalidThreadCount if n_threads is 0.
        pub fn init(
            allocator: Allocator,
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

        /// Start all worker threads and wait for completion.
        /// If a spawn fails partway, already-spawned threads are joined before
        /// returning the error (prevents use-after-free on pool fields).
        pub fn run(self: *Self) !void {
            var spawned: usize = 0;
            errdefer for (self.threads[0..spawned]) |thread| thread.join();

            for (self.threads) |*thread| {
                thread.* = try std.Thread.spawn(.{}, workerLoop, .{self});
                spawned += 1;
            }
            for (self.threads) |thread| {
                thread.join();
            }
        }

        /// Worker thread main loop — atomically grab chunks until exhausted.
        fn workerLoop(self: *Self) void {
            while (true) {
                const chunk_idx = self.next_chunk.fetchAdd(1, .seq_cst);
                if (chunk_idx >= self.total_chunks) break;

                const chunk_start = chunk_idx * self.chunk_size;
                const chunk_end = @min(chunk_start + self.chunk_size, self.total_items);

                self.results[chunk_idx] = self.work_fn(self.context, chunk_start, chunk_end);
            }
        }

        /// Get all results after run() completes.
        pub fn getResults(self: *const Self) []const Result {
            return self.results[0..self.total_chunks];
        }

        /// Free thread and result arrays.
        pub fn deinit(self: *Self) void {
            self.allocator.free(self.threads);
            self.allocator.free(self.results);
        }
    };
}

/// Convenience wrapper: parallel for-loop with reduction.
///
/// Splits `total_items` into chunks, runs `work_fn` on each chunk in parallel,
/// then reduces all chunk results via `reduce_fn`.
///
/// Fast-paths:
///   - `total_items == 0`: calls reduce on empty slice
///   - `n_threads <= 1` or `total_items <= chunk_size`: runs work_fn directly (no threads)
pub fn parallelFor(
    comptime Context: type,
    comptime Result: type,
    allocator: Allocator,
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

    // Single-threaded fast-path: avoid thread pool overhead entirely.
    if (n_threads <= 1 or total_items <= chunk_size) {
        const result = work_fn(context, 0, total_items);
        const single: []const Result = &.{result};
        return reduce_fn(single);
    }

    var pool = try ThreadPool(Context, Result).init(
        allocator,
        n_threads,
        work_fn,
        context,
        total_items,
        chunk_size,
    );
    defer pool.deinit();

    try pool.run();

    return reduce_fn(pool.getResults());
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

const testing = std.testing;

test "parallelFor: sum 1..100" {
    const Context = struct {
        /// 1-indexed values: data[i] = i+1
        pub fn sumRange(_: @This(), start: usize, end: usize) u64 {
            var acc: u64 = 0;
            for (start..end) |i| {
                acc += @as(u64, i) + 1; // 1-indexed
            }
            return acc;
        }
    };

    const reduce = struct {
        fn call(results: []const u64) u64 {
            var total: u64 = 0;
            for (results) |r| total += r;
            return total;
        }
    }.call;

    const result = try parallelFor(
        Context,
        u64,
        testing.allocator,
        4,
        Context.sumRange,
        Context{},
        100,
        10,
        reduce,
    );

    try testing.expectEqual(@as(u64, 5050), result);
}

test "parallelFor: single-threaded fastpath" {
    const Context = struct {
        data: []const i32,

        pub fn sum(self: @This(), start: usize, end: usize) i64 {
            var acc: i64 = 0;
            for (self.data[start..end]) |v| acc += v;
            return acc;
        }
    };

    const reduce = struct {
        fn call(results: []const i64) i64 {
            var total: i64 = 0;
            for (results) |r| total += r;
            return total;
        }
    }.call;

    const data = [_]i32{ 1, 2, 3, 4, 5 };

    const result = try parallelFor(
        Context,
        i64,
        testing.allocator,
        1, // single thread
        Context.sum,
        Context{ .data = &data },
        data.len,
        10,
        reduce,
    );

    try testing.expectEqual(@as(i64, 15), result);
}

test "parallelFor: empty input" {
    const Context = struct {
        pub fn work(_: @This(), _: usize, _: usize) u64 {
            return 0;
        }
    };

    const reduce = struct {
        fn call(results: []const u64) u64 {
            var total: u64 = 0;
            for (results) |r| total += r;
            return total;
        }
    }.call;

    const result = try parallelFor(
        Context,
        u64,
        testing.allocator,
        4,
        Context.work,
        Context{},
        0,
        10,
        reduce,
    );

    try testing.expectEqual(@as(u64, 0), result);
}

test "parallelFor: chunk size larger than items" {
    const Context = struct {
        data: []const i32,

        pub fn sum(self: @This(), start: usize, end: usize) i64 {
            var acc: i64 = 0;
            for (self.data[start..end]) |v| acc += v;
            return acc;
        }
    };

    const reduce = struct {
        fn call(results: []const i64) i64 {
            var total: i64 = 0;
            for (results) |r| total += r;
            return total;
        }
    }.call;

    const data = [_]i32{ 10, 20, 30 };

    // chunk_size=1000 > items=3, triggers fastpath
    const result = try parallelFor(
        Context,
        i64,
        testing.allocator,
        4,
        Context.sum,
        Context{ .data = &data },
        data.len,
        1000,
        reduce,
    );

    try testing.expectEqual(@as(i64, 60), result);
}

test "ThreadPool.init: invalid chunk size" {
    const Context = struct {
        pub fn work(_: @This(), _: usize, _: usize) i64 {
            return 0;
        }
    };

    const result = ThreadPool(Context, i64).init(
        testing.allocator,
        4,
        Context.work,
        Context{},
        10,
        0, // invalid
    );

    try testing.expectError(error.InvalidChunkSize, result);
}

test "ThreadPool.init: invalid thread count" {
    const Context = struct {
        pub fn work(_: @This(), _: usize, _: usize) i64 {
            return 0;
        }
    };

    const result = ThreadPool(Context, i64).init(
        testing.allocator,
        0, // invalid
        Context.work,
        Context{},
        10,
        5,
    );

    try testing.expectError(error.InvalidThreadCount, result);
}
