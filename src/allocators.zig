//! Arena-based allocator helpers for the zpocket pipeline.
//!
//! RunAllocators bundles two ArenaAllocators:
//!   • run_arena   — long-lived allocations for a single pipeline run.
//!   • pocket_arena — per-pocket allocations that can be cheaply reset
//!                    between pockets without touching run_arena memory.
//!
//! Usage pattern:
//!
//!   var allocs = RunAllocators.init();
//!   defer allocs.deinit();
//!
//!   // Allocate run-level data.
//!   const atoms = try loadAtoms(allocs.run());
//!
//!   // For each pocket:
//!   for (pockets) |p| {
//!       const tmp = try computeTemp(allocs.pocket(), p);
//!       _ = tmp;
//!       allocs.resetPocket(); // Frees all pocket-arena allocations.
//!   }

const std = @import("std");

// ===== Public Type =====

/// Paired arena allocators for run-level and per-pocket memory.
pub const RunAllocators = struct {
    /// Backing arena for data that lives for the duration of one pipeline run.
    run_arena: std.heap.ArenaAllocator,
    /// Backing arena for transient per-pocket data; reset between pockets.
    pocket_arena: std.heap.ArenaAllocator,

    /// Initialise both arenas using the system page allocator as backing store.
    pub fn init() RunAllocators {
        return .{
            .run_arena = std.heap.ArenaAllocator.init(std.heap.page_allocator),
            .pocket_arena = std.heap.ArenaAllocator.init(std.heap.page_allocator),
        };
    }

    /// Free all memory held by both arenas and return the backing pages.
    pub fn deinit(self: *RunAllocators) void {
        self.pocket_arena.deinit();
        self.run_arena.deinit();
    }

    /// Return the allocator interface for run-level (long-lived) data.
    pub fn run(self: *RunAllocators) std.mem.Allocator {
        return self.run_arena.allocator();
    }

    /// Return the allocator interface for transient per-pocket data.
    pub fn pocket(self: *RunAllocators) std.mem.Allocator {
        return self.pocket_arena.allocator();
    }

    /// Reset the pocket arena, freeing all per-pocket allocations while
    /// retaining the underlying capacity for reuse.
    pub fn resetPocket(self: *RunAllocators) void {
        _ = self.pocket_arena.reset(.retain_capacity);
    }
};

// ===== Tests =====

test "RunAllocators init/deinit does not leak" {
    // std.testing.allocator is NOT used here because RunAllocators uses
    // std.heap.page_allocator internally.  The test simply verifies that
    // init() followed by deinit() completes without a panic or hang.
    var allocs = RunAllocators.init();
    allocs.deinit();
}

test "RunAllocators run arena: allocate and use memory" {
    var allocs = RunAllocators.init();
    defer allocs.deinit();

    const slice = try allocs.run().alloc(u8, 64);
    // Write a known pattern and read it back to exercise the memory.
    for (slice, 0..) |*b, i| b.* = @intCast(i & 0xFF);
    for (slice, 0..) |b, i| {
        try std.testing.expectEqual(@as(u8, @intCast(i & 0xFF)), b);
    }
    // No explicit free needed — deinit() above reclaims everything.
}

test "RunAllocators pocket arena: alloc, reset, then alloc again" {
    var allocs = RunAllocators.init();
    defer allocs.deinit();

    // First allocation round.
    const first = try allocs.pocket().alloc(u32, 16);
    for (first, 0..) |*v, i| v.* = @intCast(i);

    // Reset clears the arena.
    allocs.resetPocket();

    // Second allocation round — same or new capacity, no error expected.
    const second = try allocs.pocket().alloc(u32, 16);
    for (second) |*v| v.* = 0xDEAD;

    try std.testing.expectEqual(@as(u32, 0xDEAD), second[0]);
}

test "RunAllocators resetPocket does not affect run arena" {
    var allocs = RunAllocators.init();
    defer allocs.deinit();

    // Allocate a sentinel in the run arena.
    const run_slice = try allocs.run().alloc(u64, 4);
    run_slice[0] = 0xCAFEBABE;

    // Allocate something in the pocket arena, then reset it.
    _ = try allocs.pocket().alloc(u8, 128);
    allocs.resetPocket();

    // The run-arena sentinel must still be intact.
    try std.testing.expectEqual(@as(u64, 0xCAFEBABE), run_slice[0]);
}
