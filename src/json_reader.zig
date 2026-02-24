//! JSON reader for zpocket atom data.
//!
//! Parses a Structure-of-Arrays JSON format into an AtomData value.
//! The input schema is:
//!
//! ```json
//! {
//!   "atoms": {
//!     "x":            [f64, ...],
//!     "y":            [f64, ...],
//!     "z":            [f64, ...],
//!     "vdw_radius":   [f64, ...],
//!     "bfactor":      [f64, ...],
//!     "atom_name":    [string, ...],
//!     "residue_name": [string, ...],
//!     "chain_id":     [string, ...],
//!     "residue_num":  [i64, ...],
//!     "element":      [u8, ...]
//!   }
//! }
//! ```
//!
//! `is_polar` is derived from each atom's element atomic number using
//! `periodic_table.electronegativity(element) >= 2.8`.

const std = @import("std");
const types = @import("types.zig");
const periodic_table = @import("periodic_table.zig");

/// Errors specific to atom data parsing.
pub const ParseError = error{
    /// A required field in the "atoms" object is absent.
    MissingField,
    /// Not all atom arrays have the same length.
    ArrayLengthMismatch,
    /// A coordinate value is NaN or infinite.
    InvalidCoordinate,
    /// An element value is out of the valid u8 range or not an integer.
    InvalidElement,
    /// A string field (atom_name, residue_name, chain_id) exceeds its fixed-size limit.
    StringTooLong,
    /// A residue_num value is outside the representable i32 range.
    InvalidResidueNum,
};

/// Parse atom data from a JSON byte slice.
///
/// The caller owns the returned `AtomData` and must call `deinit()` on it.
/// On success every slice inside `AtomData` is allocated with `allocator`.
pub fn parseAtomData(
    allocator: std.mem.Allocator,
    json_bytes: []const u8,
) (ParseError || std.mem.Allocator.Error || std.json.ParseError(std.json.Scanner))!types.AtomData {
    // Parse into a dynamic Value so we can inspect the structure at runtime.
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, json_bytes, .{});
    defer parsed.deinit();

    const root = parsed.value;

    // Root must be an object.
    const root_obj = switch (root) {
        .object => |o| o,
        else => return ParseError.MissingField,
    };

    // Locate the "atoms" object.
    const atoms_val = root_obj.get("atoms") orelse return ParseError.MissingField;
    const atoms_obj = switch (atoms_val) {
        .object => |o| o,
        else => return ParseError.MissingField,
    };

    // Helper: extract a JSON array for a named field.
    const x_arr = try getArray(&atoms_obj, "x");
    const y_arr = try getArray(&atoms_obj, "y");
    const z_arr = try getArray(&atoms_obj, "z");
    const vdw_arr = try getArray(&atoms_obj, "vdw_radius");
    const bfac_arr = try getArray(&atoms_obj, "bfactor");
    const aname_arr = try getArray(&atoms_obj, "atom_name");
    const rname_arr = try getArray(&atoms_obj, "residue_name");
    const chain_arr = try getArray(&atoms_obj, "chain_id");
    const rnum_arr = try getArray(&atoms_obj, "residue_num");
    const elem_arr = try getArray(&atoms_obj, "element");

    // All arrays must share the same length.
    const n = x_arr.items.len;
    if (y_arr.items.len != n or
        z_arr.items.len != n or
        vdw_arr.items.len != n or
        bfac_arr.items.len != n or
        aname_arr.items.len != n or
        rname_arr.items.len != n or
        chain_arr.items.len != n or
        rnum_arr.items.len != n or
        elem_arr.items.len != n)
    {
        return ParseError.ArrayLengthMismatch;
    }

    // Allocate output slices.  Use errdefer to free on any failure below.
    const x_out = try allocator.alloc(f64, n);
    errdefer allocator.free(x_out);
    const y_out = try allocator.alloc(f64, n);
    errdefer allocator.free(y_out);
    const z_out = try allocator.alloc(f64, n);
    errdefer allocator.free(z_out);
    const vdw_out = try allocator.alloc(f64, n);
    errdefer allocator.free(vdw_out);
    const bfac_out = try allocator.alloc(f64, n);
    errdefer allocator.free(bfac_out);
    const aname_out = try allocator.alloc(types.FixedString4, n);
    errdefer allocator.free(aname_out);
    const rname_out = try allocator.alloc(types.FixedString5, n);
    errdefer allocator.free(rname_out);
    const chain_out = try allocator.alloc(types.FixedString4, n);
    errdefer allocator.free(chain_out);
    const rnum_out = try allocator.alloc(i32, n);
    errdefer allocator.free(rnum_out);
    const elem_out = try allocator.alloc(u8, n);
    errdefer allocator.free(elem_out);
    const polar_out = try allocator.alloc(bool, n);
    errdefer allocator.free(polar_out);

    // Fill each slice, validating as we go.
    for (0..n) |i| {
        // Coordinates must be finite f64 values.
        x_out[i] = try jsonToF64(x_arr.items[i]);
        y_out[i] = try jsonToF64(y_arr.items[i]);
        z_out[i] = try jsonToF64(z_arr.items[i]);
        if (!std.math.isFinite(x_out[i]) or
            !std.math.isFinite(y_out[i]) or
            !std.math.isFinite(z_out[i]))
        {
            return ParseError.InvalidCoordinate;
        }
        vdw_out[i] = try jsonToF64(vdw_arr.items[i]);
        if (!std.math.isFinite(vdw_out[i])) return ParseError.InvalidCoordinate;
        bfac_out[i] = try jsonToF64(bfac_arr.items[i]);
        if (!std.math.isFinite(bfac_out[i])) return ParseError.InvalidCoordinate;

        aname_out[i] = types.FixedString4.fromSliceChecked(try jsonToString(aname_arr.items[i])) catch
            return ParseError.StringTooLong;
        rname_out[i] = types.FixedString5.fromSliceChecked(try jsonToString(rname_arr.items[i])) catch
            return ParseError.StringTooLong;
        chain_out[i] = types.FixedString4.fromSliceChecked(try jsonToString(chain_arr.items[i])) catch
            return ParseError.StringTooLong;

        rnum_out[i] = try jsonToI32(rnum_arr.items[i]);

        const elem_u8 = try jsonToU8(elem_arr.items[i]);
        elem_out[i] = elem_u8;
        polar_out[i] = periodic_table.electronegativity(elem_u8) >= 2.8;
    }

    return types.AtomData{
        .x = x_out,
        .y = y_out,
        .z = z_out,
        .vdw_radius = vdw_out,
        .bfactor = bfac_out,
        .atom_name = aname_out,
        .residue_name = rname_out,
        .chain_id = chain_out,
        .residue_num = rnum_out,
        .element = elem_out,
        .is_polar = polar_out,
        .allocator = allocator,
    };
}

// ===== Internal helpers =====

/// Extract a JSON array from an object field, returning MissingField if absent.
fn getArray(
    obj: *const std.json.ObjectMap,
    key: []const u8,
) ParseError!std.json.Array {
    const val = obj.get(key) orelse return ParseError.MissingField;
    return switch (val) {
        .array => |a| a,
        else => ParseError.MissingField,
    };
}

/// Convert a `std.json.Value` to an f64.
fn jsonToF64(v: std.json.Value) ParseError!f64 {
    return switch (v) {
        .float => |f| f,
        .integer => |i| @floatFromInt(i),
        .number_string => |s| std.fmt.parseFloat(f64, s) catch return ParseError.InvalidCoordinate,
        else => ParseError.InvalidCoordinate,
    };
}

/// Convert a `std.json.Value` to a string slice (borrowed from the parsed value).
fn jsonToString(v: std.json.Value) ParseError![]const u8 {
    return switch (v) {
        .string => |s| s,
        else => ParseError.MissingField,
    };
}

/// Convert a `std.json.Value` to an i32.
fn jsonToI32(v: std.json.Value) ParseError!i32 {
    const i = switch (v) {
        .integer => |i| i,
        else => return ParseError.MissingField,
    };
    if (i < std.math.minInt(i32) or i > std.math.maxInt(i32)) return ParseError.InvalidResidueNum;
    return @intCast(i);
}

/// Convert a `std.json.Value` to a u8 element (atomic number).
fn jsonToU8(v: std.json.Value) ParseError!u8 {
    const i = switch (v) {
        .integer => |i| i,
        else => return ParseError.InvalidElement,
    };
    if (i < 0 or i > 255) return ParseError.InvalidElement;
    return @intCast(i);
}

// ===== Tests =====

test "parseAtomData: valid fixture" {
    const allocator = std.testing.allocator;

    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0, 2.0, 3.0, 4.0],
        \\    "y": [0.0, 0.0, 1.0, 1.0],
        \\    "z": [0.0, 0.0, 0.0, 0.0],
        \\    "vdw_radius": [1.7, 1.55, 1.52, 1.7],
        \\    "bfactor": [15.0, 20.0, 25.0, 30.0],
        \\    "atom_name": ["CA", "N", "O", "CB"],
        \\    "residue_name": ["ALA", "ALA", "ALA", "ALA"],
        \\    "chain_id": ["A", "A", "A", "A"],
        \\    "residue_num": [1, 1, 1, 1],
        \\    "element": [6, 7, 8, 6]
        \\  }
        \\}
    ;

    var data = try parseAtomData(allocator, json);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 4), data.atomCount());

    // Check coordinates.
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), data.x[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0), data.x[1], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), data.x[2], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), data.x[3], 1e-10);

    // Check VDW radii.
    try std.testing.expectApproxEqAbs(@as(f64, 1.7), data.vdw_radius[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 1.55), data.vdw_radius[1], 1e-10);

    // Check string fields.
    try std.testing.expectEqualStrings("CA", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("N", data.atom_name[1].slice());
    try std.testing.expectEqualStrings("O", data.atom_name[2].slice());
    try std.testing.expectEqualStrings("CB", data.atom_name[3].slice());

    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
    try std.testing.expectEqualStrings("A", data.chain_id[0].slice());

    // Check residue numbers.
    try std.testing.expectEqual(@as(i32, 1), data.residue_num[0]);

    // Check element values.
    try std.testing.expectEqual(@as(u8, 6), data.element[0]); // C
    try std.testing.expectEqual(@as(u8, 7), data.element[1]); // N
    try std.testing.expectEqual(@as(u8, 8), data.element[2]); // O
    try std.testing.expectEqual(@as(u8, 6), data.element[3]); // C
}

test "parseAtomData: is_polar computed correctly" {
    // C(6): EN=2.55 < 2.8 -> false
    // N(7): EN=3.04 >= 2.8 -> true
    // O(8): EN=3.44 >= 2.8 -> true
    const allocator = std.testing.allocator;

    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0, 2.0, 3.0, 4.0],
        \\    "y": [0.0, 0.0, 1.0, 1.0],
        \\    "z": [0.0, 0.0, 0.0, 0.0],
        \\    "vdw_radius": [1.7, 1.55, 1.52, 1.7],
        \\    "bfactor": [15.0, 20.0, 25.0, 30.0],
        \\    "atom_name": ["CA", "N", "O", "CB"],
        \\    "residue_name": ["ALA", "ALA", "ALA", "ALA"],
        \\    "chain_id": ["A", "A", "A", "A"],
        \\    "residue_num": [1, 1, 1, 1],
        \\    "element": [6, 7, 8, 6]
        \\  }
        \\}
    ;

    var data = try parseAtomData(allocator, json);
    defer data.deinit();

    // C is apolar.
    try std.testing.expectEqual(false, data.is_polar[0]);
    // N is polar.
    try std.testing.expectEqual(true, data.is_polar[1]);
    // O is polar.
    try std.testing.expectEqual(true, data.is_polar[2]);
    // C is apolar.
    try std.testing.expectEqual(false, data.is_polar[3]);
}

test "parseAtomData: invalid JSON returns error" {
    const allocator = std.testing.allocator;
    const bad_json = "not valid json {{{";
    const result = parseAtomData(allocator, bad_json);
    try std.testing.expectError(error.SyntaxError, result);
}

test "parseAtomData: array length mismatch returns error" {
    const allocator = std.testing.allocator;

    // "y" has only 2 elements while all others have 3.
    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0, 2.0, 3.0],
        \\    "y": [0.0, 0.0],
        \\    "z": [0.0, 0.0, 0.0],
        \\    "vdw_radius": [1.7, 1.55, 1.52],
        \\    "bfactor": [15.0, 20.0, 25.0],
        \\    "atom_name": ["CA", "N", "O"],
        \\    "residue_name": ["ALA", "ALA", "ALA"],
        \\    "chain_id": ["A", "A", "A"],
        \\    "residue_num": [1, 1, 1],
        \\    "element": [6, 7, 8]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.ArrayLengthMismatch, result);
}

test "parseAtomData: missing field returns MissingField" {
    const allocator = std.testing.allocator;

    // Missing "element" array entirely.
    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["CA"],
        \\    "residue_name": ["ALA"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [1]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.MissingField, result);
}

test "parseAtomData: missing atoms object returns MissingField" {
    const allocator = std.testing.allocator;
    const json =
        \\{"not_atoms": {}}
    ;
    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.MissingField, result);
}

test "parseAtomData: non-finite coordinate returns InvalidCoordinate" {
    const allocator = std.testing.allocator;

    // NaN represented as a string that parseFloat would parse, but we pass a
    // non-numeric string to trigger the else branch → InvalidCoordinate.
    const json =
        \\{
        \\  "atoms": {
        \\    "x": ["not_a_number"],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["CA"],
        \\    "residue_name": ["ALA"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [1],
        \\    "element": [6]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.InvalidCoordinate, result);
}

test "parseAtomData: invalid element returns InvalidElement" {
    const allocator = std.testing.allocator;

    // Element value 999 is out of u8 range.
    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["CA"],
        \\    "residue_name": ["ALA"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [1],
        \\    "element": [999]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.InvalidElement, result);
}

test "parseAtomData: negative element returns InvalidElement" {
    const allocator = std.testing.allocator;

    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["CA"],
        \\    "residue_name": ["ALA"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [1],
        \\    "element": [-1]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.InvalidElement, result);
}

test "parseAtomData: string too long returns StringTooLong" {
    const allocator = std.testing.allocator;

    // atom_name "TOOLONG" exceeds FixedString4 limit of 4.
    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["TOOLONG"],
        \\    "residue_name": ["ALA"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [1],
        \\    "element": [6]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.StringTooLong, result);
}

test "parseAtomData: residue_name too long returns StringTooLong" {
    const allocator = std.testing.allocator;

    // residue_name "ABCDEF" exceeds FixedString5 limit of 5.
    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["CA"],
        \\    "residue_name": ["ABCDEF"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [1],
        \\    "element": [6]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.StringTooLong, result);
}

test "parseAtomData: i32 overflow returns InvalidResidueNum" {
    const allocator = std.testing.allocator;

    // residue_num exceeds i32 max (2147483647).
    const json =
        \\{
        \\  "atoms": {
        \\    "x": [1.0],
        \\    "y": [0.0],
        \\    "z": [0.0],
        \\    "vdw_radius": [1.7],
        \\    "bfactor": [15.0],
        \\    "atom_name": ["CA"],
        \\    "residue_name": ["ALA"],
        \\    "chain_id": ["A"],
        \\    "residue_num": [9999999999],
        \\    "element": [6]
        \\  }
        \\}
    ;

    const result = parseAtomData(allocator, json);
    try std.testing.expectError(ParseError.InvalidResidueNum, result);
}

test "parseAtomData: empty atoms produces empty AtomData" {
    const allocator = std.testing.allocator;

    const json =
        \\{
        \\  "atoms": {
        \\    "x": [],
        \\    "y": [],
        \\    "z": [],
        \\    "vdw_radius": [],
        \\    "bfactor": [],
        \\    "atom_name": [],
        \\    "residue_name": [],
        \\    "chain_id": [],
        \\    "residue_num": [],
        \\    "element": []
        \\  }
        \\}
    ;

    var data = try parseAtomData(allocator, json);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 0), data.atomCount());
}
