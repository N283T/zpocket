//! Fixed-width integer fields for PDB-style text output.
//!
//! `std.fmt` prints a '+' on signed integers formatted with a width, and a
//! value wider than its buffer made `bufPrint` fail. These helpers never
//! fail: a value is right-aligned in its column with no '+', negative values
//! keep their '-', and a value too wide for the column is reduced
//! deterministically (see each function).

const std = @import("std");

/// Right-aligned decimal `value` in exactly `width` characters.
///
/// Too wide for the column: a non-negative value keeps its lowest `width`
/// digits; a negative value keeps the '-' and its lowest `width - 1` digits.
pub fn int(comptime width: usize, buf: *[width]u8, value: i64) []const u8 {
    comptime std.debug.assert(width >= 2);
    @memset(buf, ' ');
    var mag: u64 = @abs(value);
    const negative = value < 0;
    const room: usize = if (negative) width - 1 else width;
    var pos: usize = width;
    var written: usize = 0;
    while (written < room) {
        pos -= 1;
        buf[pos] = @intCast('0' + mag % 10);
        mag /= 10;
        written += 1;
        if (mag == 0) break;
    }
    if (negative) {
        pos -= 1;
        buf[pos] = '-';
    }
    return buf;
}

/// fpocket's convention for serial and residue numbers: decimal while it
/// fits in `width` digits, otherwise lowercase hexadecimal, zero-padded and
/// reduced modulo 16^width. Negative values are decimal as in `int`.
pub fn decimalOrHex(comptime width: usize, buf: *[width]u8, value: i64) []const u8 {
    const limit = comptime std.math.pow(i64, 10, width);
    if (value < limit) return int(width, buf, value);
    var v: u64 = @intCast(value);
    var pos: usize = width;
    while (pos > 0) {
        pos -= 1;
        buf[pos] = "0123456789abcdef"[@intCast(v & 0xf)];
        v >>= 4;
    }
    return buf;
}

test "int: right-aligned without plus sign" {
    var b: [4]u8 = undefined;
    try std.testing.expectEqualStrings("   5", int(4, &b, 5));
    try std.testing.expectEqualStrings("  53", int(4, &b, 53));
    try std.testing.expectEqualStrings("1000", int(4, &b, 1000));
    try std.testing.expectEqualStrings("9999", int(4, &b, 9999));
    try std.testing.expectEqualStrings("   0", int(4, &b, 0));
    try std.testing.expectEqualStrings("  -5", int(4, &b, -5));
    try std.testing.expectEqualStrings("-999", int(4, &b, -999));
}

test "int: too wide values are reduced deterministically" {
    var b: [4]u8 = undefined;
    try std.testing.expectEqualStrings("2345", int(4, &b, 12345));
    try std.testing.expectEqualStrings("-234", int(4, &b, -1234));
    var b5: [5]u8 = undefined;
    try std.testing.expectEqualStrings("    7", int(5, &b5, 7));
    try std.testing.expectEqualStrings("-3648", int(5, &b5, std.math.minInt(i32)));
}

test "decimalOrHex: decimal then hexadecimal" {
    var b: [4]u8 = undefined;
    try std.testing.expectEqualStrings("1000", decimalOrHex(4, &b, 1000));
    try std.testing.expectEqualStrings("2710", decimalOrHex(4, &b, 10000));
    try std.testing.expectEqualStrings("ffff", decimalOrHex(4, &b, 65535));
    try std.testing.expectEqualStrings("0000", decimalOrHex(4, &b, 65536));
    try std.testing.expectEqualStrings("  -7", decimalOrHex(4, &b, -7));
    var b5: [5]u8 = undefined;
    try std.testing.expectEqualStrings("99999", decimalOrHex(5, &b5, 99999));
    try std.testing.expectEqualStrings("186a0", decimalOrHex(5, &b5, 100000));
}
