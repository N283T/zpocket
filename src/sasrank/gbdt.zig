//! Zero-Dependency Pure-Zig Flat-Array GBDT Inference Engine for `zpocket sasrank`.
//!
//! Layout per decision tree (`Tree`):
//!   - `feature_idx: []const u16`  — internal node split feature index
//!   - `threshold:   []const f32`  — internal node split threshold (`<=` goes left)
//!   - `left_child:  []const i32`  — `>= 0`: internal node index; `< 0`: `-(leaf_idx + 1)`
//!   - `right_child: []const i32`  — `>= 0`: internal node index; `< 0`: `-(leaf_idx + 1)`
//!   - `leaf_values: []const f32`  — leaf output contributions
//!
//! Supports BOTH:
//!   1. Compile-time embedded `const Model` (zero runtime file loading or heap allocation)
//!   2. Runtime JSON loading (`loadJsonFile` / `parseJsonModel`) accepting BOTH:
//!      - Compact flat-array JSON (`{"format": "zpocket_gbdt_v1", "base_score": ..., "trees": [...]}`)
//!      - Native LightGBM `booster.dump_model()` JSON (`{"tree_info": [{"tree_structure": ...}]}`)
//!
//! Mathematical equivalence with LightGBM `f64` split thresholds on `f32` feature inputs:
//!   `floorToF32(t64)` selects the largest `f32` value `t32` with `@as(f64, t32) <= t64`,
//!   so `x_f32 <= floorToF32(t64)` is mathematically identical to `@as(f64, x_f32) <= t64`
//!   for every finite `f32` feature value (zero threshold boundary flips).
//!
//! Leaf sums are accumulated in exact `f64` with `base_score`, followed by the
//! numerically stable logistic sigmoid `1 / (1 + exp(-margin))` (proven bounded in `(0, 1)`
//! and strictly monotone in `proofs/ZpocketProofs/SasRank.lean`).

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;

pub const Error = error{
    InvalidModelJson,
    InvalidTreeStructure,
    MissingField,
    OutOfMemory,
};

/// Immutable view of a single flat-array GBDT decision tree.
pub const Tree = struct {
    feature_idx: []const u16,
    threshold: []const f32,
    left_child: []const i32,
    right_child: []const i32,
    leaf_values: []const f32,

    pub fn validate(self: Tree) Error!void {
        const n_int = self.feature_idx.len;
        if (self.threshold.len != n_int or self.left_child.len != n_int or self.right_child.len != n_int) {
            return error.InvalidTreeStructure;
        }
        if (self.leaf_values.len == 0) return error.InvalidTreeStructure;
        for (0..n_int) |i| {
            try validateChild(self.left_child[i], n_int, self.leaf_values.len);
            try validateChild(self.right_child[i], n_int, self.leaf_values.len);
        }
    }
};

fn validateChild(child: i32, n_int: usize, n_leaves: usize) Error!void {
    if (child >= 0) {
        if (@as(usize, @intCast(child)) >= n_int) return error.InvalidTreeStructure;
    } else {
        const leaf_i: i64 = -@as(i64, child) - 1;
        if (leaf_i < 0 or @as(usize, @intCast(leaf_i)) >= n_leaves) return error.InvalidTreeStructure;
    }
}

/// Immutable view of a GBDT ensemble (usable directly as compile-time `const Model`
/// or via `OwnedModel.view()`).
pub const Model = struct {
    name: []const u8 = "sasrank",
    n_features: u16 = 40,
    use_physics: bool = false,
    base_score: f64 = 0.0,
    default_point_threshold: f64 = 0.35,
    trees: []const Tree,

    pub fn validate(self: Model) Error!void {
        if (!math.isFinite(self.base_score)) return error.InvalidModelJson;
        if (!math.isFinite(self.default_point_threshold)) return error.InvalidModelJson;
        for (self.trees) |t| try t.validate();
    }
};

/// Largest `f32` value `t32` satisfying `@as(f64, t32) <= t64`, guaranteeing that
/// `x_f32 <= floorToF32(t64)` is mathematically identical to `@as(f64, x_f32) <= t64`
/// for every finite `x_f32`.
pub fn floorToF32(t64: f64) f32 {
    if (math.isNan(t64)) return math.nan(f32);
    if (t64 >= math.floatMax(f32)) return math.inf(f32);
    if (t64 < -math.floatMax(f32)) return -math.inf(f32);
    const t32: f32 = @floatCast(t64);
    if (@as(f64, t32) > t64) {
        return math.nextAfter(f32, t32, -math.inf(f32));
    }
    return t32;
}

/// Evaluate a single flat-array GBDT tree on feature slice `features`.
/// Bounded by `tree.feature_idx.len` steps so traversal is strictly terminating and deterministic.
pub inline fn evalTree(tree: Tree, features: []const f32) f64 {
    const n_int = tree.feature_idx.len;
    if (n_int == 0) {
        return if (tree.leaf_values.len > 0) @as(f64, tree.leaf_values[0]) else 0.0;
    }
    var node: i32 = 0;
    var step: usize = 0;
    while (node >= 0 and step < n_int) : (step += 1) {
        const idx: usize = @intCast(node);
        if (idx >= n_int) return 0.0;
        const fi: usize = tree.feature_idx[idx];
        const val: f32 = if (fi < features.len) features[fi] else 0.0;
        node = if (val <= tree.threshold[idx]) tree.left_child[idx] else tree.right_child[idx];
    }
    if (node < 0) {
        const leaf_i: usize = @intCast(-(node + 1));
        if (leaf_i < tree.leaf_values.len) {
            return @as(f64, tree.leaf_values[leaf_i]);
        }
    }
    return 0.0;
}

/// Evaluate raw log-odds margin `base_score + sum_t evalTree(tree_t, features)` in exact `f64`.
pub fn evalMargin(model: Model, features: []const f32) f64 {
    var margin: f64 = model.base_score;
    for (model.trees) |tree| {
        margin += evalTree(tree, features);
    }
    return margin;
}

/// Numerically stable logistic sigmoid `1 / (1 + exp(-x))` in `(0, 1)`.
pub inline fn logisticSigmoid(x: f64) f64 {
    if (!math.isFinite(x)) {
        if (math.isNan(x)) return 0.5;
        return if (x > 0.0) 1.0 else 0.0;
    }
    if (x >= 0.0) {
        const e = @exp(-x);
        return 1.0 / (1.0 + e);
    } else {
        const e = @exp(x);
        return e / (1.0 + e);
    }
}

/// Evaluate ensemble probability `sigmoid(base_score + sum_t evalTree(tree_t, features))`.
pub fn predictProbability(model: Model, features: []const f32) f64 {
    return logisticSigmoid(evalMargin(model, features));
}

/// Heap-owned GBDT model loaded at runtime from JSON (`--model <path.json>`).
pub const OwnedModel = struct {
    allocator: Allocator,
    name: []u8,
    n_features: u16,
    use_physics: bool,
    base_score: f64,
    default_point_threshold: f64,
    trees: []Tree,

    pub fn view(self: *const OwnedModel) Model {
        return .{
            .name = self.name,
            .n_features = self.n_features,
            .use_physics = self.use_physics,
            .base_score = self.base_score,
            .default_point_threshold = self.default_point_threshold,
            .trees = self.trees,
        };
    }

    pub fn deinit(self: *OwnedModel) void {
        for (self.trees) |t| {
            if (t.feature_idx.len > 0) self.allocator.free(t.feature_idx);
            if (t.threshold.len > 0) self.allocator.free(t.threshold);
            if (t.left_child.len > 0) self.allocator.free(t.left_child);
            if (t.right_child.len > 0) self.allocator.free(t.right_child);
            if (t.leaf_values.len > 0) self.allocator.free(t.leaf_values);
        }
        if (self.trees.len > 0) self.allocator.free(self.trees);
        if (self.name.len > 0) self.allocator.free(self.name);
        self.* = undefined;
    }
};

fn jsonFloat(v: std.json.Value) Error!f64 {
    return switch (v) {
        .float => |f| f,
        .integer => |i| @floatFromInt(i),
        .number_string => |s| std.fmt.parseFloat(f64, s) catch return error.InvalidModelJson,
        else => error.InvalidModelJson,
    };
}

fn jsonInt(v: std.json.Value) Error!i64 {
    return switch (v) {
        .integer => |i| i,
        .float => |f| @intFromFloat(f),
        else => error.InvalidModelJson,
    };
}

fn parseFlatTree(allocator: Allocator, obj: std.json.ObjectMap) Error!Tree {
    const f_arr = (obj.get("feature_idx") orelse return error.MissingField);
    const t_arr = (obj.get("threshold") orelse return error.MissingField);
    const l_arr = (obj.get("left_child") orelse return error.MissingField);
    const r_arr = (obj.get("right_child") orelse return error.MissingField);
    const v_arr = (obj.get("leaf_values") orelse return error.MissingField);

    if (f_arr != .array or t_arr != .array or l_arr != .array or r_arr != .array or v_arr != .array) {
        return error.InvalidTreeStructure;
    }
    const n_int = f_arr.array.items.len;
    if (t_arr.array.items.len != n_int or l_arr.array.items.len != n_int or r_arr.array.items.len != n_int) {
        return error.InvalidTreeStructure;
    }
    const n_leaves = v_arr.array.items.len;
    if (n_leaves == 0) return error.InvalidTreeStructure;

    const feature_idx = try allocator.alloc(u16, n_int);
    errdefer allocator.free(feature_idx);
    const threshold = try allocator.alloc(f32, n_int);
    errdefer allocator.free(threshold);
    const left_child = try allocator.alloc(i32, n_int);
    errdefer allocator.free(left_child);
    const right_child = try allocator.alloc(i32, n_int);
    errdefer allocator.free(right_child);
    const leaf_values = try allocator.alloc(f32, n_leaves);
    errdefer allocator.free(leaf_values);

    for (0..n_int) |i| {
        const fi = try jsonInt(f_arr.array.items[i]);
        if (fi < 0 or fi > math.maxInt(u16)) return error.InvalidTreeStructure;
        feature_idx[i] = @intCast(fi);
        threshold[i] = floorToF32(try jsonFloat(t_arr.array.items[i]));
        const lc = try jsonInt(l_arr.array.items[i]);
        const rc = try jsonInt(r_arr.array.items[i]);
        if (lc < math.minInt(i32) or lc > math.maxInt(i32) or rc < math.minInt(i32) or rc > math.maxInt(i32)) {
            return error.InvalidTreeStructure;
        }
        left_child[i] = @intCast(lc);
        right_child[i] = @intCast(rc);
    }

    for (0..n_leaves) |i| {
        const lv = try jsonFloat(v_arr.array.items[i]);
        if (!math.isFinite(lv)) return error.InvalidTreeStructure;
        leaf_values[i] = @floatCast(lv);
    }

    const tree = Tree{
        .feature_idx = feature_idx,
        .threshold = threshold,
        .left_child = left_child,
        .right_child = right_child,
        .leaf_values = leaf_values,
    };
    try tree.validate();
    return tree;
}

const FlatBuilder = struct {
    feature_idx: std.ArrayList(u16) = .empty,
    threshold: std.ArrayList(f32) = .empty,
    left_child: std.ArrayList(i32) = .empty,
    right_child: std.ArrayList(i32) = .empty,
    leaf_values: std.ArrayList(f32) = .empty,

    fn deinit(self: *FlatBuilder, allocator: Allocator) void {
        self.feature_idx.deinit(allocator);
        self.threshold.deinit(allocator);
        self.left_child.deinit(allocator);
        self.right_child.deinit(allocator);
        self.leaf_values.deinit(allocator);
    }

    fn addLgbNode(self: *FlatBuilder, allocator: Allocator, val: std.json.Value) Error!i32 {
        if (val != .object) return error.InvalidTreeStructure;
        const obj = val.object;
        if (obj.get("leaf_value")) |lv_val| {
            const lv = try jsonFloat(lv_val);
            if (!math.isFinite(lv)) return error.InvalidTreeStructure;
            const leaf_idx: i32 = @intCast(self.leaf_values.items.len);
            try self.leaf_values.append(allocator, @floatCast(lv));
            return -(leaf_idx + 1);
        }
        const sf_val = obj.get("split_feature") orelse return error.MissingField;
        const th_val = obj.get("threshold") orelse return error.MissingField;
        const lc_val = obj.get("left_child") orelse return error.MissingField;
        const rc_val = obj.get("right_child") orelse return error.MissingField;

        const sf = try jsonInt(sf_val);
        if (sf < 0 or sf > math.maxInt(u16)) return error.InvalidTreeStructure;
        const th = floorToF32(try jsonFloat(th_val));

        const node_idx: usize = self.feature_idx.items.len;
        try self.feature_idx.append(allocator, @intCast(sf));
        try self.threshold.append(allocator, th);
        try self.left_child.append(allocator, 0);
        try self.right_child.append(allocator, 0);

        const lc = try self.addLgbNode(allocator, lc_val);
        const rc = try self.addLgbNode(allocator, rc_val);
        self.left_child.items[node_idx] = lc;
        self.right_child.items[node_idx] = rc;
        return @intCast(node_idx);
    }
};

fn parseLgbTree(allocator: Allocator, tree_info_val: std.json.Value) Error!Tree {
    if (tree_info_val != .object) return error.InvalidTreeStructure;
    const structure = tree_info_val.object.get("tree_structure") orelse return error.MissingField;

    var fb: FlatBuilder = .{};
    defer fb.deinit(allocator);
    _ = try fb.addLgbNode(allocator, structure);

    const feature_idx = try fb.feature_idx.toOwnedSlice(allocator);
    errdefer allocator.free(feature_idx);
    const threshold = try fb.threshold.toOwnedSlice(allocator);
    errdefer allocator.free(threshold);
    const left_child = try fb.left_child.toOwnedSlice(allocator);
    errdefer allocator.free(left_child);
    const right_child = try fb.right_child.toOwnedSlice(allocator);
    errdefer allocator.free(right_child);
    const leaf_values = try fb.leaf_values.toOwnedSlice(allocator);
    errdefer allocator.free(leaf_values);

    const tree = Tree{
        .feature_idx = feature_idx,
        .threshold = threshold,
        .left_child = left_child,
        .right_child = right_child,
        .leaf_values = leaf_values,
    };
    try tree.validate();
    return tree;
}

/// Parse a runtime GBDT model from JSON bytes.
/// Accepts BOTH compact `zpocket_gbdt_v1` flat-array JSON (`trees`) and native LightGBM `dump_model()` JSON (`tree_info`).
pub fn parseJsonModel(allocator: Allocator, json_bytes: []const u8) Error!OwnedModel {
    var parsed = std.json.parseFromSlice(std.json.Value, allocator, json_bytes, .{}) catch return error.InvalidModelJson;
    defer parsed.deinit();

    if (parsed.value != .object) return error.InvalidModelJson;
    const root = parsed.value.object;

    const name_str = if (root.get("name")) |nv| switch (nv) {
        .string => |s| s,
        else => "sasrank_json",
    } else "sasrank_json";

    const n_features: u16 = if (root.get("n_features")) |nfv| blk: {
        const n = try jsonInt(nfv);
        if (n <= 0 or n > math.maxInt(u16)) return error.InvalidModelJson;
        break :blk @intCast(n);
    } else if (root.get("max_feature_idx")) |mfv| blk: {
        const m = try jsonInt(mfv);
        if (m < 0 or m + 1 > math.maxInt(u16)) return error.InvalidModelJson;
        break :blk @intCast(m + 1);
    } else 40;

    const use_physics: bool = if (root.get("use_physics")) |pv| switch (pv) {
        .bool => |b| b,
        else => false,
    } else false;

    const base_score: f64 = if (root.get("base_score")) |bv| try jsonFloat(bv) else 0.0;
    if (!math.isFinite(base_score)) return error.InvalidModelJson;

    const point_thresh: f64 = if (root.get("point_threshold")) |tv|
        try jsonFloat(tv)
    else if (root.get("default_point_threshold")) |tv|
        try jsonFloat(tv)
    else
        0.35;
    if (!math.isFinite(point_thresh)) return error.InvalidModelJson;

    var tree_list: std.ArrayList(Tree) = .empty;
    errdefer {
        for (tree_list.items) |t| {
            if (t.feature_idx.len > 0) allocator.free(t.feature_idx);
            if (t.threshold.len > 0) allocator.free(t.threshold);
            if (t.left_child.len > 0) allocator.free(t.left_child);
            if (t.right_child.len > 0) allocator.free(t.right_child);
            if (t.leaf_values.len > 0) allocator.free(t.leaf_values);
        }
        tree_list.deinit(allocator);
    }

    if (root.get("trees")) |trees_val| {
        if (trees_val != .array) return error.InvalidModelJson;
        try tree_list.ensureTotalCapacity(allocator, trees_val.array.items.len);
        for (trees_val.array.items) |tv| {
            if (tv != .object) return error.InvalidTreeStructure;
            tree_list.appendAssumeCapacity(try parseFlatTree(allocator, tv.object));
        }
    } else if (root.get("tree_info")) |ti_val| {
        if (ti_val != .array) return error.InvalidModelJson;
        try tree_list.ensureTotalCapacity(allocator, ti_val.array.items.len);
        for (ti_val.array.items) |tv| {
            tree_list.appendAssumeCapacity(try parseLgbTree(allocator, tv));
        }
    } else {
        return error.MissingField;
    }

    const owned_name = try allocator.dupe(u8, name_str);
    errdefer allocator.free(owned_name);
    const owned_trees = try tree_list.toOwnedSlice(allocator);

    return .{
        .allocator = allocator,
        .name = owned_name,
        .n_features = n_features,
        .use_physics = use_physics,
        .base_score = base_score,
        .default_point_threshold = point_thresh,
        .trees = owned_trees,
    };
}

/// Load a runtime GBDT JSON model from disk.
pub fn loadJsonFile(allocator: Allocator, io: std.Io, path: []const u8) !OwnedModel {
    const bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(64 * 1024 * 1024));
    defer allocator.free(bytes);
    return parseJsonModel(allocator, bytes);
}

// ===== Tests =====

test "gbdt: hand-crafted multi-tree inference and exact logistic probability" {
    // Tree 0: if f[0] <= 10.0 -> leaf 0 (-0.5) else if f[1] <= 0.5 -> leaf 1 (0.2) else leaf 2 (1.2)
    const t0 = Tree{
        .feature_idx = &.{ 0, 1 },
        .threshold = &.{ 10.0, 0.5 },
        .left_child = &.{ -1, -2 },
        .right_child = &.{ 1, -3 },
        .leaf_values = &.{ -0.5, 0.2, 1.2 },
    };
    // Tree 1: single-split if f[2] <= -1.0 -> leaf 0 (0.8) else leaf 1 (-0.3)
    const t1 = Tree{
        .feature_idx = &.{2},
        .threshold = &.{-1.0},
        .left_child = &.{-1},
        .right_child = &.{-2},
        .leaf_values = &.{ 0.8, -0.3 },
    };
    const model = Model{
        .name = "test_handcrafted",
        .n_features = 4,
        .base_score = 0.1,
        .trees = &.{ t0, t1 },
    };
    try model.validate();

    // Case A: f0=5.0 (<=10 -> -0.5), f2=-2.0 (<=-1 -> +0.8), margin = 0.1 - 0.5 + f32(0.8) ~= 0.4
    const f_a = [_]f32{ 5.0, 0.9, -2.0, 0.0 };
    const m_a = evalMargin(model, &f_a);
    const exact_m_a: f64 = 0.1 + @as(f64, @as(f32, -0.5)) + @as(f64, @as(f32, 0.8));
    try std.testing.expectApproxEqAbs(exact_m_a, m_a, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.4), m_a, 1e-7);
    try std.testing.expectApproxEqAbs(1.0 / (1.0 + @exp(-exact_m_a)), predictProbability(model, &f_a), 1e-12);
    try std.testing.expectApproxEqAbs(1.0 / (1.0 + @exp(-0.4)), predictProbability(model, &f_a), 1e-7);

    // Case B: f0=12.0 (>10), f1=0.5 (<=0.5 -> +0.2), f2=0.0 (>-1 -> -0.3), margin = 0.1 + f32(0.2) + f32(-0.3) ~= 0.0
    const f_b = [_]f32{ 12.0, 0.5, 0.0, 0.0 };
    const exact_m_b: f64 = 0.1 + @as(f64, @as(f32, 0.2)) + @as(f64, @as(f32, -0.3));
    try std.testing.expectApproxEqAbs(exact_m_b, evalMargin(model, &f_b), 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), predictProbability(model, &f_b), 1e-7);

    // Case C: f0=12.0 (>10), f1=0.6 (>0.5 -> +1.2), f2=-1.0 (<=-1 -> +0.8), margin ~= 2.1
    const f_c = [_]f32{ 12.0, 0.6, -1.0, 0.0 };
    const exact_m_c: f64 = 0.1 + @as(f64, @as(f32, 1.2)) + @as(f64, @as(f32, 0.8));
    try std.testing.expectApproxEqAbs(exact_m_c, evalMargin(model, &f_c), 1e-12);
    try std.testing.expectApproxEqAbs(1.0 / (1.0 + @exp(-2.1)), predictProbability(model, &f_c), 1e-7);
}

test "gbdt: flat JSON and LightGBM dump_model JSON loaders produce identical predictions" {
    const alloc = std.testing.allocator;

    const flat_json =
        \\{
        \\  "format": "zpocket_gbdt_v1",
        \\  "name": "flat_test",
        \\  "n_features": 4,
        \\  "use_physics": false,
        \\  "base_score": 0.1,
        \\  "point_threshold": 0.35,
        \\  "trees": [
        \\    {
        \\      "feature_idx": [0, 1],
        \\      "threshold": [10.0, 0.5],
        \\      "left_child": [-1, -2],
        \\      "right_child": [1, -3],
        \\      "leaf_values": [-0.5, 0.2, 1.2]
        \\    },
        \\    {
        \\      "feature_idx": [2],
        \\      "threshold": [-1.0],
        \\      "left_child": [-1],
        \\      "right_child": [-2],
        \\      "leaf_values": [0.8, -0.3]
        \\    }
        \\  ]
        \\}
    ;

    const lgb_json =
        \\{
        \\  "name": "lgb_test",
        \\  "max_feature_idx": 3,
        \\  "base_score": 0.1,
        \\  "tree_info": [
        \\    {
        \\      "tree_structure": {
        \\        "split_feature": 0,
        \\        "threshold": 10.0,
        \\        "left_child": { "leaf_value": -0.5 },
        \\        "right_child": {
        \\          "split_feature": 1,
        \\          "threshold": 0.5,
        \\          "left_child": { "leaf_value": 0.2 },
        \\          "right_child": { "leaf_value": 1.2 }
        \\        }
        \\      }
        \\    },
        \\    {
        \\      "tree_structure": {
        \\        "split_feature": 2,
        \\        "threshold": -1.0,
        \\        "left_child": { "leaf_value": 0.8 },
        \\        "right_child": { "leaf_value": -0.3 }
        \\      }
        \\    }
        \\  ]
        \\}
    ;

    var m_flat = try parseJsonModel(alloc, flat_json);
    defer m_flat.deinit();
    var m_lgb = try parseJsonModel(alloc, lgb_json);
    defer m_lgb.deinit();

    const probes = [_][4]f32{
        .{ 5.0, 0.9, -2.0, 0.0 },
        .{ 12.0, 0.5, 0.0, 0.0 },
        .{ 12.0, 0.6, -1.0, 0.0 },
        .{ 10.0, 0.50001, -0.99999, 1.0 },
    };
    for (probes) |x| {
        const p1 = predictProbability(m_flat.view(), &x);
        const p2 = predictProbability(m_lgb.view(), &x);
        try std.testing.expectApproxEqAbs(p1, p2, 1e-12);
    }
}

test "gbdt: floorToF32 preserves exact f64 threshold inequality for all boundary cases" {
    // Choose a value just below 1.0_f32 that rounds UP to 1.0_f32 under normal @floatCast.
    const t64: f64 = 1.0 - 1e-10;
    const t32 = floorToF32(t64);
    try std.testing.expect(@as(f64, t32) <= t64);
    const x_eq_1: f32 = 1.0;
    // In f64: 1.0 <= (1.0 - 1e-10) is FALSE; in f32: x_eq_1 <= t32 must also be FALSE.
    try std.testing.expectEqual(@as(f64, x_eq_1) <= t64, x_eq_1 <= t32);
    const x_below: f32 = math.nextAfter(f32, 1.0, 0.0);
    try std.testing.expectEqual(@as(f64, x_below) <= t64, x_below <= t32);
}
