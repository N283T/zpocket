//! Zero-copy borrowed `StructureView` and owned `LoadedStructure`.
//!
//! `StructureView` uses only plain Zig slices and primitive types (no
//! `zbiokit_commons` types in its public layout), so callers like `zbiokit`
//! can construct a view directly from their own SoA structures without
//! diamond-dependency type collisions or temporary files.

const std = @import("std");
const Allocator = std.mem.Allocator;

/// Sentinel for an absent `label_seq_id` (e.g. non-polymer HETATM or PDB without label seq).
pub const null_seq_id: i32 = std.math.minInt(i32);

/// Zero-copy borrowed SoA view over a biomolecular structure's atoms.
/// All slices have identical length `atomCount()`.
pub const StructureView = struct {
    /// Cartesian coordinates in Angstroms.
    x: []const f64,
    y: []const f64,
    z: []const f64,
    /// Van der Waals radii in Angstroms.
    vdw_radius: []const f64,
    /// B-factors (or pLDDT on predicted models).
    bfactor: []const f64,
    /// Atomic numbers (Z = 6 for C, 7 for N, 8 for O, 16 for S, etc.).
    element: []const u8,
    /// Whether each atom is polar (Pauling EN >= threshold).
    is_polar: []const bool,
    /// Whether each atom came from a HETATM record.
    is_hetatm: []const bool,
    /// Atom names (e.g. "CA", "OD1").
    atom_name: []const []const u8,
    /// Residue / chemical component IDs (e.g. "ALA", "ATP", 5-char extended CCD).
    comp_id: []const []const u8,
    /// mmCIF `label_asym_id` (falls back to `auth_asym_id` for PDB).
    label_asym_id: []const []const u8,
    /// mmCIF `label_seq_id` (`null_seq_id` if absent / non-polymer).
    label_seq_id: []const i32,
    /// mmCIF `auth_asym_id` / PDB chain ID.
    auth_asym_id: []const []const u8,
    /// mmCIF `auth_seq_id` / PDB residue sequence number.
    auth_seq_id: []const i32,
    /// PDB insertion code (`0` = none).
    ins_code: []const u8,

    pub inline fn atomCount(self: StructureView) usize {
        return self.x.len;
    }

    pub inline fn pos(self: StructureView, i: usize) [3]f64 {
        return .{ self.x[i], self.y[i], self.z[i] };
    }

    pub fn validate(self: StructureView) void {
        const n = self.x.len;
        std.debug.assert(self.y.len == n);
        std.debug.assert(self.z.len == n);
        std.debug.assert(self.vdw_radius.len == n);
        std.debug.assert(self.bfactor.len == n);
        std.debug.assert(self.element.len == n);
        std.debug.assert(self.is_polar.len == n);
        std.debug.assert(self.is_hetatm.len == n);
        std.debug.assert(self.atom_name.len == n);
        std.debug.assert(self.comp_id.len == n);
        std.debug.assert(self.label_asym_id.len == n);
        std.debug.assert(self.label_seq_id.len == n);
        std.debug.assert(self.auth_asym_id.len == n);
        std.debug.assert(self.auth_seq_id.len == n);
        std.debug.assert(self.ins_code.len == n);
    }
};

/// Single-atom input record for `OwnedAtomsBuilder`.
pub const AtomRecord = struct {
    x: f64,
    y: f64,
    z: f64,
    vdw_radius: f64,
    bfactor: f64 = 0.0,
    element: u8,
    is_polar: bool,
    is_hetatm: bool = false,
    atom_name: []const u8,
    comp_id: []const u8,
    label_asym_id: []const u8,
    label_seq_id: i32 = null_seq_id,
    auth_asym_id: []const u8,
    auth_seq_id: i32 = 0,
    ins_code: u8 = 0,
};

/// Owned SoA atom storage backed by a single string pool.
/// Exposes a zero-copy `StructureView` via `.view()`.
pub const OwnedAtoms = struct {
    allocator: Allocator,
    str_pool: []u8 = &.{},

    x: []f64 = &.{},
    y: []f64 = &.{},
    z: []f64 = &.{},
    vdw_radius: []f64 = &.{},
    bfactor: []f64 = &.{},
    element: []u8 = &.{},
    is_polar: []bool = &.{},
    is_hetatm: []bool = &.{},
    atom_name: [][]const u8 = &.{},
    comp_id: [][]const u8 = &.{},
    label_asym_id: [][]const u8 = &.{},
    label_seq_id: []i32 = &.{},
    auth_asym_id: [][]const u8 = &.{},
    auth_seq_id: []i32 = &.{},
    ins_code: []u8 = &.{},

    pub fn atomCount(self: *const OwnedAtoms) usize {
        return self.x.len;
    }

    pub fn view(self: *const OwnedAtoms) StructureView {
        return .{
            .x = self.x,
            .y = self.y,
            .z = self.z,
            .vdw_radius = self.vdw_radius,
            .bfactor = self.bfactor,
            .element = self.element,
            .is_polar = self.is_polar,
            .is_hetatm = self.is_hetatm,
            .atom_name = self.atom_name,
            .comp_id = self.comp_id,
            .label_asym_id = self.label_asym_id,
            .label_seq_id = self.label_seq_id,
            .auth_asym_id = self.auth_asym_id,
            .auth_seq_id = self.auth_seq_id,
            .ins_code = self.ins_code,
        };
    }

    pub fn deinit(self: *OwnedAtoms) void {
        const a = self.allocator;
        if (self.str_pool.len > 0) a.free(self.str_pool);
        if (self.x.len > 0) a.free(self.x);
        if (self.y.len > 0) a.free(self.y);
        if (self.z.len > 0) a.free(self.z);
        if (self.vdw_radius.len > 0) a.free(self.vdw_radius);
        if (self.bfactor.len > 0) a.free(self.bfactor);
        if (self.element.len > 0) a.free(self.element);
        if (self.is_polar.len > 0) a.free(self.is_polar);
        if (self.is_hetatm.len > 0) a.free(self.is_hetatm);
        if (self.atom_name.len > 0) a.free(self.atom_name);
        if (self.comp_id.len > 0) a.free(self.comp_id);
        if (self.label_asym_id.len > 0) a.free(self.label_asym_id);
        if (self.label_seq_id.len > 0) a.free(self.label_seq_id);
        if (self.auth_asym_id.len > 0) a.free(self.auth_asym_id);
        if (self.auth_seq_id.len > 0) a.free(self.auth_seq_id);
        if (self.ins_code.len > 0) a.free(self.ins_code);
        self.* = undefined;
    }
};

const StrSpan = struct { off: u32, len: u16 };

/// Growable builder for `OwnedAtoms` that interns strings into a single pool
/// and resolves slices once on `toOwned()`.
pub const OwnedAtomsBuilder = struct {
    pool: std.ArrayList(u8) = .empty,
    intern_map: std.StringHashMapUnmanaged(StrSpan) = .empty,

    x: std.ArrayList(f64) = .empty,
    y: std.ArrayList(f64) = .empty,
    z: std.ArrayList(f64) = .empty,
    vdw_radius: std.ArrayList(f64) = .empty,
    bfactor: std.ArrayList(f64) = .empty,
    element: std.ArrayList(u8) = .empty,
    is_polar: std.ArrayList(bool) = .empty,
    is_hetatm: std.ArrayList(bool) = .empty,
    atom_name: std.ArrayList(StrSpan) = .empty,
    comp_id: std.ArrayList(StrSpan) = .empty,
    label_asym_id: std.ArrayList(StrSpan) = .empty,
    label_seq_id: std.ArrayList(i32) = .empty,
    auth_asym_id: std.ArrayList(StrSpan) = .empty,
    auth_seq_id: std.ArrayList(i32) = .empty,
    ins_code: std.ArrayList(u8) = .empty,

    pub fn len(self: *const OwnedAtomsBuilder) usize {
        return self.x.items.len;
    }

    pub fn ensureTotalCapacity(self: *OwnedAtomsBuilder, allocator: Allocator, n: usize) Allocator.Error!void {
        try self.x.ensureTotalCapacity(allocator, n);
        try self.y.ensureTotalCapacity(allocator, n);
        try self.z.ensureTotalCapacity(allocator, n);
        try self.vdw_radius.ensureTotalCapacity(allocator, n);
        try self.bfactor.ensureTotalCapacity(allocator, n);
        try self.element.ensureTotalCapacity(allocator, n);
        try self.is_polar.ensureTotalCapacity(allocator, n);
        try self.is_hetatm.ensureTotalCapacity(allocator, n);
        try self.atom_name.ensureTotalCapacity(allocator, n);
        try self.comp_id.ensureTotalCapacity(allocator, n);
        try self.label_asym_id.ensureTotalCapacity(allocator, n);
        try self.label_seq_id.ensureTotalCapacity(allocator, n);
        try self.auth_asym_id.ensureTotalCapacity(allocator, n);
        try self.auth_seq_id.ensureTotalCapacity(allocator, n);
        try self.ins_code.ensureTotalCapacity(allocator, n);
    }

    fn intern(self: *OwnedAtomsBuilder, allocator: Allocator, s: []const u8) Allocator.Error!StrSpan {
        if (s.len == 0) return .{ .off = 0, .len = 0 };
        const clamped_len: u16 = @intCast(@min(s.len, std.math.maxInt(u16)));
        const slice = s[0..clamped_len];
        if (self.intern_map.get(slice)) |existing| return existing;

        const prev_cap = self.pool.capacity;
        const off: u32 = @intCast(self.pool.items.len);
        try self.pool.appendSlice(allocator, slice);
        const span = StrSpan{ .off = off, .len = clamped_len };

        if (self.pool.capacity != prev_cap) {
            var new_map: std.StringHashMapUnmanaged(StrSpan) = .empty;
            errdefer new_map.deinit(allocator);
            try new_map.ensureTotalCapacity(allocator, self.intern_map.count() + 1);
            var it = self.intern_map.valueIterator();
            while (it.next()) |val| {
                new_map.putAssumeCapacity(self.pool.items[val.off .. val.off + val.len], val.*);
            }
            self.intern_map.deinit(allocator);
            self.intern_map = new_map;
        }
        try self.intern_map.put(allocator, self.pool.items[off .. off + clamped_len], span);
        return span;
    }

    pub fn append(self: *OwnedAtomsBuilder, allocator: Allocator, atom: AtomRecord) Allocator.Error!void {
        const an = try self.intern(allocator, atom.atom_name);
        const ci = try self.intern(allocator, atom.comp_id);
        const la = try self.intern(allocator, atom.label_asym_id);
        const aa = try self.intern(allocator, atom.auth_asym_id);

        try self.x.append(allocator, atom.x);
        try self.y.append(allocator, atom.y);
        try self.z.append(allocator, atom.z);
        try self.vdw_radius.append(allocator, atom.vdw_radius);
        try self.bfactor.append(allocator, atom.bfactor);
        try self.element.append(allocator, atom.element);
        try self.is_polar.append(allocator, atom.is_polar);
        try self.is_hetatm.append(allocator, atom.is_hetatm);
        try self.atom_name.append(allocator, an);
        try self.comp_id.append(allocator, ci);
        try self.label_asym_id.append(allocator, la);
        try self.label_seq_id.append(allocator, atom.label_seq_id);
        try self.auth_asym_id.append(allocator, aa);
        try self.auth_seq_id.append(allocator, atom.auth_seq_id);
        try self.ins_code.append(allocator, atom.ins_code);
    }

    pub fn deinit(self: *OwnedAtomsBuilder, allocator: Allocator) void {
        self.pool.deinit(allocator);
        self.intern_map.deinit(allocator);
        self.x.deinit(allocator);
        self.y.deinit(allocator);
        self.z.deinit(allocator);
        self.vdw_radius.deinit(allocator);
        self.bfactor.deinit(allocator);
        self.element.deinit(allocator);
        self.is_polar.deinit(allocator);
        self.is_hetatm.deinit(allocator);
        self.atom_name.deinit(allocator);
        self.comp_id.deinit(allocator);
        self.label_asym_id.deinit(allocator);
        self.label_seq_id.deinit(allocator);
        self.auth_asym_id.deinit(allocator);
        self.auth_seq_id.deinit(allocator);
        self.ins_code.deinit(allocator);
        self.* = undefined;
    }

    fn resolveSpans(allocator: Allocator, pool: []const u8, spans: []const StrSpan) Allocator.Error![][]const u8 {
        const out = try allocator.alloc([]const u8, spans.len);
        for (spans, out) |sp, *dst| {
            dst.* = if (sp.len == 0) "" else pool[sp.off .. sp.off + sp.len];
        }
        return out;
    }

    pub fn toOwned(self: *OwnedAtomsBuilder, allocator: Allocator) Allocator.Error!OwnedAtoms {
        self.intern_map.deinit(allocator);
        self.intern_map = .empty;

        const str_pool = try self.pool.toOwnedSlice(allocator);
        errdefer if (str_pool.len > 0) allocator.free(str_pool);

        const atom_name = try resolveSpans(allocator, str_pool, self.atom_name.items);
        errdefer if (atom_name.len > 0) allocator.free(atom_name);
        const comp_id = try resolveSpans(allocator, str_pool, self.comp_id.items);
        errdefer if (comp_id.len > 0) allocator.free(comp_id);
        const label_asym_id = try resolveSpans(allocator, str_pool, self.label_asym_id.items);
        errdefer if (label_asym_id.len > 0) allocator.free(label_asym_id);
        const auth_asym_id = try resolveSpans(allocator, str_pool, self.auth_asym_id.items);
        errdefer if (auth_asym_id.len > 0) allocator.free(auth_asym_id);

        self.atom_name.clearAndFree(allocator);
        self.comp_id.clearAndFree(allocator);
        self.label_asym_id.clearAndFree(allocator);
        self.auth_asym_id.clearAndFree(allocator);

        const x = try self.x.toOwnedSlice(allocator);
        errdefer if (x.len > 0) allocator.free(x);
        const y = try self.y.toOwnedSlice(allocator);
        errdefer if (y.len > 0) allocator.free(y);
        const z = try self.z.toOwnedSlice(allocator);
        errdefer if (z.len > 0) allocator.free(z);
        const vdw = try self.vdw_radius.toOwnedSlice(allocator);
        errdefer if (vdw.len > 0) allocator.free(vdw);
        const bf = try self.bfactor.toOwnedSlice(allocator);
        errdefer if (bf.len > 0) allocator.free(bf);
        const elem = try self.element.toOwnedSlice(allocator);
        errdefer if (elem.len > 0) allocator.free(elem);
        const pol = try self.is_polar.toOwnedSlice(allocator);
        errdefer if (pol.len > 0) allocator.free(pol);
        const het = try self.is_hetatm.toOwnedSlice(allocator);
        errdefer if (het.len > 0) allocator.free(het);
        const lseq = try self.label_seq_id.toOwnedSlice(allocator);
        errdefer if (lseq.len > 0) allocator.free(lseq);
        const aseq = try self.auth_seq_id.toOwnedSlice(allocator);
        errdefer if (aseq.len > 0) allocator.free(aseq);
        const ins = try self.ins_code.toOwnedSlice(allocator);
        errdefer if (ins.len > 0) allocator.free(ins);

        return .{
            .allocator = allocator,
            .str_pool = str_pool,
            .x = x,
            .y = y,
            .z = z,
            .vdw_radius = vdw,
            .bfactor = bf,
            .element = elem,
            .is_polar = pol,
            .is_hetatm = het,
            .atom_name = atom_name,
            .comp_id = comp_id,
            .label_asym_id = label_asym_id,
            .label_seq_id = lseq,
            .auth_asym_id = auth_asym_id,
            .auth_seq_id = aseq,
            .ins_code = ins,
        };
    }
};

/// A loaded biomolecular structure with both the detection atom set (ATOM)
/// and the surrounding-atom burial set (ATOM + non-water HETATM).
/// When no HETATM records were present, `sasa_atoms` is null and `sasaView()`
/// shares `detection` with zero extra memory.
pub const LoadedStructure = struct {
    allocator: Allocator,
    entry_id: []u8 = &.{},
    detection: OwnedAtoms,
    sasa_atoms: ?OwnedAtoms = null,

    pub fn detectionView(self: *const LoadedStructure) StructureView {
        return self.detection.view();
    }

    pub fn sasaView(self: *const LoadedStructure) StructureView {
        return if (self.sasa_atoms) |*sa| sa.view() else self.detection.view();
    }

    pub fn deinit(self: *LoadedStructure) void {
        if (self.entry_id.len > 0) self.allocator.free(self.entry_id);
        self.detection.deinit();
        if (self.sasa_atoms) |*sa| sa.deinit();
        self.* = undefined;
    }
};

// ===== Tests =====

test "OwnedAtomsBuilder round-trip and StructureView" {
    const alloc = std.testing.allocator;
    var b: OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);

    try b.append(alloc, .{
        .x = 1.0,
        .y = 2.0,
        .z = 3.0,
        .vdw_radius = 1.70,
        .bfactor = 15.5,
        .element = 6,
        .is_polar = false,
        .atom_name = "CA",
        .comp_id = "ALA",
        .label_asym_id = "A",
        .label_seq_id = 1,
        .auth_asym_id = "A",
        .auth_seq_id = 42,
        .ins_code = 'B',
    });
    try b.append(alloc, .{
        .x = 4.0,
        .y = 5.0,
        .z = 6.0,
        .vdw_radius = 1.52,
        .bfactor = 18.0,
        .element = 8,
        .is_polar = true,
        .atom_name = "O",
        .comp_id = "ALA",
        .label_asym_id = "A",
        .label_seq_id = 1,
        .auth_asym_id = "A",
        .auth_seq_id = 42,
    });

    var owned = try b.toOwned(alloc);
    defer owned.deinit();

    const v = owned.view();
    v.validate();
    try std.testing.expectEqual(@as(usize, 2), v.atomCount());
    try std.testing.expectEqualStrings("CA", v.atom_name[0]);
    try std.testing.expectEqualStrings("ALA", v.comp_id[1]);
    try std.testing.expectEqual(@as(i32, 1), v.label_seq_id[0]);
    try std.testing.expectEqual(@as(i32, 42), v.auth_seq_id[0]);
    try std.testing.expectEqual(@as(u8, 'B'), v.ins_code[0]);
    // Interned strings share the exact same backing pointer.
    try std.testing.expectEqual(v.comp_id[0].ptr, v.comp_id[1].ptr);
}
