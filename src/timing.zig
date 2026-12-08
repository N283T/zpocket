//! Optional per-stage wall-clock timing of a zpocket run.
//!
//! Code that can be timed takes a `?*Timing`. With `null` every probe is a
//! single branch, so keeping the probes in place costs nothing measurable.
//!
//!   var lap = Lap.start(timing);
//!   doWork();
//!   lap.mark(.triangulation); // adds the time since the last mark
//!
//! Stage times accumulate, so a stage that runs once per pocket reports its
//! total over all pockets.

const std = @import("std");

pub const Stage = enum {
    read,
    parse,
    parse_sasa_atoms,
    triangulation,
    alpha_spheres,
    clustering,
    pocket_assignment,
    atom_grid,
    desc_mc_volume,
    desc_pairwise,
    desc_residues,
    desc_convex_hull,
    desc_sasa_surrounding,
    desc_sasa14,
    desc_sasa22,
    scoring,
    output,

    fn label(self: Stage) []const u8 {
        return switch (self) {
            .read => "read file",
            .parse => "parse",
            .parse_sasa_atoms => "parse (+HETATM for SASA)",
            .triangulation => "triangulation",
            .alpha_spheres => "alpha spheres",
            .clustering => "clustering",
            .pocket_assignment => "pocket assignment",
            .atom_grid => "atom grid",
            .desc_mc_volume => "  MC volume",
            .desc_pairwise => "  pairwise stats",
            .desc_residues => "  atom/residue stats",
            .desc_convex_hull => "  convex hull",
            .desc_sasa_surrounding => "  SASA surrounding atoms",
            .desc_sasa14 => "  SASA 1.4",
            .desc_sasa22 => "  SASA 2.2",
            .scoring => "scoring + ranking",
            .output => "output",
        };
    }

    fn isDescriptor(self: Stage) bool {
        return @backingInt(self) >= @backingInt(Stage.desc_mc_volume) and
            @backingInt(self) <= @backingInt(Stage.desc_sasa22);
    }
};

pub const n_stages = @typeInfo(Stage).@"enum".field_names.len;

/// All stages in declaration order.
const all_stages: [n_stages]Stage = blk: {
    var out: [n_stages]Stage = undefined;
    for (&out, 0..) |*o, i| o.* = @fromBackingInt(@intCast(i));
    break :blk out;
};

pub const Counts = struct {
    atoms: usize = 0,
    tetrahedra: usize = 0,
    alpha_spheres: usize = 0,
    /// Pockets before the low-quality filter.
    pockets_scored: usize = 0,
    pockets: usize = 0,
    /// Alpha spheres in pockets that are scored (descriptor workload).
    spheres_in_pockets: usize = 0,
};

pub const Timing = struct {
    io: std.Io,
    ns: [n_stages]u64 = @splat(0),
    counts: Counts = .{},
    /// Threads of the per-pocket descriptor section (see `recordParallel`).
    threads: usize = 1,
    /// Wall time of that section and the sum of its per-pocket stage times.
    /// With more than one thread the stage rows show summed thread time, and
    /// totals count the section by its wall time.
    parallel_wall: u64 = 0,
    parallel_sum: u64 = 0,

    pub fn init(io: std.Io) Timing {
        return .{ .io = io };
    }

    pub fn get(self: *const Timing, stage: Stage) u64 {
        return self.ns[@backingInt(stage)];
    }

    /// Wall time of all stages.
    pub fn total(self: *const Timing) u64 {
        var sum: u64 = 0;
        for (self.ns) |v| sum += v;
        return self.wallAdjusted(sum);
    }

    /// Wall time of the descriptor stages.
    pub fn descriptorTotal(self: *const Timing) u64 {
        var sum: u64 = 0;
        for (all_stages) |s| {
            if (s.isDescriptor()) sum += self.get(s);
        }
        return self.wallAdjusted(sum);
    }

    fn wallAdjusted(self: *const Timing, sum: u64) u64 {
        if (self.threads <= 1) return sum;
        return sum - self.parallel_sum + self.parallel_wall;
    }

    /// Add the per-pocket timings of a section that ran on `threads`
    /// threads in `wall` nanoseconds.
    pub fn recordParallel(self: *Timing, parts: []const Timing, threads: usize, wall: u64) void {
        for (parts) |*p| {
            for (&self.ns, p.ns) |*a, b| {
                a.* += b;
                self.parallel_sum += b;
            }
        }
        self.threads = threads;
        self.parallel_wall += wall;
    }

    /// Element-wise sum, for averaging repeated runs.
    pub fn add(self: *Timing, other: *const Timing) void {
        for (&self.ns, other.ns) |*a, b| a.* += b;
        self.counts = other.counts;
        self.threads = other.threads;
        self.parallel_wall += other.parallel_wall;
        self.parallel_sum += other.parallel_sum;
    }

    /// Print the stage table. `divisor` averages accumulated runs (1 for one run).
    pub fn write(self: *const Timing, w: *std.Io.Writer, divisor: u64) std.Io.Writer.Error!void {
        const c = self.counts;
        try w.print("atoms {d}, tetrahedra {d}, alpha spheres {d}, pockets {d} scored / {d} kept, spheres in scored pockets {d}\n", .{
            c.atoms, c.tetrahedra, c.alpha_spheres, c.pockets_scored, c.pockets, c.spheres_in_pockets,
        });
        const all = self.total();
        try w.print("{s:<28} {s:>10} {s:>6}\n", .{ "stage", "ms", "%" });
        for (all_stages) |s| {
            if (s == .desc_mc_volume) try row(w, "descriptors", self.descriptorTotal(), all, divisor);
            try row(w, s.label(), self.get(s), all, divisor);
            if (s == .desc_sasa22 and self.threads > 1) {
                try w.print("  (kept pockets on {d} threads: {d:.3} ms wall; rows above are summed thread time)\n", .{
                    self.threads,
                    @as(f64, @floatFromInt(self.parallel_wall)) / @as(f64, @floatFromInt(divisor)) / 1e6,
                });
            }
        }
        try row(w, "total", all, all, divisor);
    }

    fn row(w: *std.Io.Writer, name: []const u8, ns: u64, all: u64, divisor: u64) std.Io.Writer.Error!void {
        const ms = @as(f64, @floatFromInt(ns)) / @as(f64, @floatFromInt(divisor)) / 1e6;
        const pct = if (all == 0) 0.0 else 100.0 * @as(f64, @floatFromInt(ns)) / @as(f64, @floatFromInt(all));
        try w.print("{s:<28} {d:>10.3} {d:>6.1}\n", .{ name, ms, pct });
    }
};

/// Stopwatch that charges elapsed time to stages of an optional `Timing`.
pub const Lap = struct {
    timing: ?*Timing,
    last: std.Io.Clock.Timestamp,

    pub fn start(timing: ?*Timing) Lap {
        const t = timing orelse return .{ .timing = null, .last = undefined };
        return .{ .timing = t, .last = std.Io.Clock.Timestamp.now(t.io, .awake) };
    }

    /// Add the time since the previous mark (or start) to `stage`.
    pub fn mark(self: *Lap, stage: Stage) void {
        const t = self.timing orelse return;
        const now = std.Io.Clock.Timestamp.now(t.io, .awake);
        const ns = self.last.durationTo(now).raw.nanoseconds;
        if (ns > 0) t.ns[@backingInt(stage)] += @intCast(ns);
        self.last = now;
    }
};

test "Lap: null timing is a no-op" {
    var lap = Lap.start(null);
    lap.mark(.parse);
}

test "Lap: charges elapsed time to stages" {
    var timing = Timing.init(std.testing.io);
    var lap = Lap.start(&timing);
    lap.mark(.parse);
    lap.mark(.parse);
    lap.mark(.desc_sasa14);
    try std.testing.expectEqual(timing.total(), timing.get(.parse) + timing.get(.desc_sasa14));
    try std.testing.expectEqual(timing.get(.desc_sasa14), timing.descriptorTotal());

    var buf: [4096]u8 = undefined;
    var w: std.Io.Writer = .fixed(&buf);
    try timing.write(&w, 1);
    try std.testing.expect(std.mem.indexOf(u8, w.buffered(), "SASA 1.4") != null);
}
