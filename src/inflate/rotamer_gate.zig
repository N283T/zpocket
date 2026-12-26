//! Fast Zero-MD Top8000 / Penultimate Side-Chain Rotamer Gate Opener for `ProbeInflate`.
//!
//! Clean-room MIT Zig implementation using canonical discrete `(chi1, chi2, P_rot)`
//! rotamer modes published in Lovell et al. (*Proteins* 40:389–408, 2000) and
//! Hintze et al. (*Proteins* 84:1177–1189, 2016, Top8000) for all 14 gatekeeper
//! sidechains:
//!   `ARG, HIS, LYS, MET, PHE, TRP, TYR, ASP, ASN, GLU, GLN, LEU, ILE, VAL`.
//!
//! Guarantees:
//! - Exact Rodrigues rigid dihedral rotation about `CA -> CB` (`chi1`) and
//!   `CB -> X_gamma` (`chi2`), preserving every intra-residue covalent bond
//!   length and bond angle identically to `< 1e-12 A`.
//! - Softened Lennard-Jones 12-6 steric clash energy `dE_steric` against rigid
//!   rest-of-protein accelerated via `zbiokit_commons.spatial.AutoGrid`.
//! - Thermodynamic rotamer cost `dE_rot = max(0, -0.593 * ln(P_rot / P_apo) + dE_steric)`.
//! - Measures newly unlocked clearance `dr_rot`, newly unlocked cavity volume
//!   `dV_rot` (A^3), and newly exposed apolar wall surface `dSASA_hydro` (A^2).
//! - Aggregates the top 1–2 mutually clash-free gatekeepers per seed locus into
//!   a single `RotamerPatch` ready for single-shot physical probe inflation.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const sv = @import("../model/structure_view.zig");
const candidate = @import("../model/candidate.zig");
const electroneg = @import("../chem/electroneg.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");

pub const kbt_kcal: f64 = 0.593; // RT at 298 K (kcal/mol)
pub const probe_water_r: f64 = 1.4;
pub const max_sidechain_atoms: usize = 16;

/// Canonical discrete sidechain rotamer mode (Lovell 2000 / Top8000 2016).
pub const CanonicalRotamer = struct {
    name: []const u8,
    chi1_deg: f64,
    chi2_deg: f64 = 0.0,
    has_chi2: bool = false,
    /// Empirical Boltzmann rotamer probability `P_rot in (0, 1]`.
    prob: f64,
};

/// Gatekeeper residue specification for exact chi1/chi2 dihedral rotation.
pub const GatekeeperSpec = struct {
    comp_id: []const u8,
    chi1_gamma: []const u8,
    chi2_delta: ?[]const u8,
    /// Whether chi2 is 180-degree symmetric (PHE/TYR aromatic rings, ASP carboxylate).
    sym_chi2_180: bool,
    rotamers: []const CanonicalRotamer,
};

// ===== Canonical Top8000 / Lovell Rotamer Tables (14 Gatekeepers) =====

const rot_VAL = [_]CanonicalRotamer{
    .{ .name = "t", .chi1_deg = 175.0, .prob = 0.73 },
    .{ .name = "m", .chi1_deg = -60.0, .prob = 0.20 },
    .{ .name = "p", .chi1_deg = 63.0, .prob = 0.06 },
};
const rot_LEU = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -65.0, .chi2_deg = 175.0, .has_chi2 = true, .prob = 0.59 },
    .{ .name = "tp", .chi1_deg = -177.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.29 },
    .{ .name = "tt", .chi1_deg = -172.0, .chi2_deg = 145.0, .has_chi2 = true, .prob = 0.04 },
    .{ .name = "mp", .chi1_deg = -85.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.03 },
    .{ .name = "pp", .chi1_deg = 62.0, .chi2_deg = 80.0, .has_chi2 = true, .prob = 0.02 },
};
const rot_ILE = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -63.0, .chi2_deg = 169.0, .has_chi2 = true, .prob = 0.60 },
    .{ .name = "mm", .chi1_deg = -60.0, .chi2_deg = -60.0, .has_chi2 = true, .prob = 0.15 },
    .{ .name = "pt", .chi1_deg = 62.0, .chi2_deg = 170.0, .has_chi2 = true, .prob = 0.13 },
    .{ .name = "tt", .chi1_deg = -170.0, .chi2_deg = 168.0, .has_chi2 = true, .prob = 0.07 },
    .{ .name = "tp", .chi1_deg = -168.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.03 },
    .{ .name = "mp", .chi1_deg = -64.0, .chi2_deg = 95.0, .has_chi2 = true, .prob = 0.02 },
};
const rot_PHE = [_]CanonicalRotamer{
    .{ .name = "m-85", .chi1_deg = -65.0, .chi2_deg = -85.0, .has_chi2 = true, .prob = 0.44 },
    .{ .name = "t80", .chi1_deg = -177.0, .chi2_deg = 80.0, .has_chi2 = true, .prob = 0.33 },
    .{ .name = "p90", .chi1_deg = 63.0, .chi2_deg = 90.0, .has_chi2 = true, .prob = 0.13 },
    .{ .name = "m-30", .chi1_deg = -65.0, .chi2_deg = -30.0, .has_chi2 = true, .prob = 0.09 },
};
const rot_TYR = [_]CanonicalRotamer{
    .{ .name = "m-85", .chi1_deg = -65.0, .chi2_deg = -85.0, .has_chi2 = true, .prob = 0.45 },
    .{ .name = "t80", .chi1_deg = -177.0, .chi2_deg = 80.0, .has_chi2 = true, .prob = 0.34 },
    .{ .name = "p90", .chi1_deg = 63.0, .chi2_deg = 90.0, .has_chi2 = true, .prob = 0.13 },
    .{ .name = "m-30", .chi1_deg = -65.0, .chi2_deg = -30.0, .has_chi2 = true, .prob = 0.08 },
};
const rot_TRP = [_]CanonicalRotamer{
    .{ .name = "m95", .chi1_deg = -65.0, .chi2_deg = 95.0, .has_chi2 = true, .prob = 0.32 },
    .{ .name = "t-105", .chi1_deg = -177.0, .chi2_deg = -105.0, .has_chi2 = true, .prob = 0.18 },
    .{ .name = "t90", .chi1_deg = -177.0, .chi2_deg = 90.0, .has_chi2 = true, .prob = 0.17 },
    .{ .name = "p-90", .chi1_deg = 63.0, .chi2_deg = -90.0, .has_chi2 = true, .prob = 0.11 },
    .{ .name = "m-90", .chi1_deg = -65.0, .chi2_deg = -90.0, .has_chi2 = true, .prob = 0.10 },
    .{ .name = "p90", .chi1_deg = 63.0, .chi2_deg = 90.0, .has_chi2 = true, .prob = 0.06 },
    .{ .name = "m0", .chi1_deg = -65.0, .chi2_deg = -5.0, .has_chi2 = true, .prob = 0.05 },
};
const rot_MET = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -66.0, .chi2_deg = 178.0, .has_chi2 = true, .prob = 0.42 },
    .{ .name = "mm", .chi1_deg = -66.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.23 },
    .{ .name = "tt", .chi1_deg = -176.0, .chi2_deg = 178.0, .has_chi2 = true, .prob = 0.18 },
    .{ .name = "tp", .chi1_deg = -176.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.10 },
    .{ .name = "pt", .chi1_deg = 64.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.07 },
};
const rot_HIS = [_]CanonicalRotamer{
    .{ .name = "m-70", .chi1_deg = -65.0, .chi2_deg = -70.0, .has_chi2 = true, .prob = 0.32 },
    .{ .name = "t-80", .chi1_deg = -177.0, .chi2_deg = -80.0, .has_chi2 = true, .prob = 0.18 },
    .{ .name = "m80", .chi1_deg = -65.0, .chi2_deg = 80.0, .has_chi2 = true, .prob = 0.15 },
    .{ .name = "t60", .chi1_deg = -177.0, .chi2_deg = 60.0, .has_chi2 = true, .prob = 0.14 },
    .{ .name = "m170", .chi1_deg = -65.0, .chi2_deg = 170.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "p-80", .chi1_deg = 63.0, .chi2_deg = -80.0, .has_chi2 = true, .prob = 0.07 },
    .{ .name = "p80", .chi1_deg = 63.0, .chi2_deg = 80.0, .has_chi2 = true, .prob = 0.05 },
};
const rot_ASP = [_]CanonicalRotamer{
    .{ .name = "m-20", .chi1_deg = -69.0, .chi2_deg = -20.0, .has_chi2 = true, .prob = 0.47 },
    .{ .name = "t0", .chi1_deg = -174.0, .chi2_deg = 0.0, .has_chi2 = true, .prob = 0.24 },
    .{ .name = "p-10", .chi1_deg = 62.0, .chi2_deg = -10.0, .has_chi2 = true, .prob = 0.15 },
    .{ .name = "t70", .chi1_deg = -174.0, .chi2_deg = 70.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "m-80", .chi1_deg = -69.0, .chi2_deg = 160.0, .has_chi2 = true, .prob = 0.05 },
};
const rot_ASN = [_]CanonicalRotamer{
    .{ .name = "m-20", .chi1_deg = -66.0, .chi2_deg = -20.0, .has_chi2 = true, .prob = 0.34 },
    .{ .name = "m-80", .chi1_deg = -66.0, .chi2_deg = -80.0, .has_chi2 = true, .prob = 0.16 },
    .{ .name = "t30", .chi1_deg = -174.0, .chi2_deg = 30.0, .has_chi2 = true, .prob = 0.14 },
    .{ .name = "t-20", .chi1_deg = -174.0, .chi2_deg = -20.0, .has_chi2 = true, .prob = 0.12 },
    .{ .name = "p-10", .chi1_deg = 62.0, .chi2_deg = -10.0, .has_chi2 = true, .prob = 0.09 },
    .{ .name = "m120", .chi1_deg = -66.0, .chi2_deg = 120.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "p30", .chi1_deg = 62.0, .chi2_deg = 30.0, .has_chi2 = true, .prob = 0.06 },
};
const rot_GLU = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -66.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.35 },
    .{ .name = "tt", .chi1_deg = -176.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.23 },
    .{ .name = "mm", .chi1_deg = -66.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.14 },
    .{ .name = "tp", .chi1_deg = -176.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.10 },
    .{ .name = "pt", .chi1_deg = 65.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "mp", .chi1_deg = -66.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.05 },
    .{ .name = "tm", .chi1_deg = -176.0, .chi2_deg = -70.0, .has_chi2 = true, .prob = 0.04 },
};
const rot_GLN = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -65.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.38 },
    .{ .name = "tt", .chi1_deg = -176.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.24 },
    .{ .name = "mm", .chi1_deg = -65.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.12 },
    .{ .name = "tp", .chi1_deg = -176.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.09 },
    .{ .name = "pt", .chi1_deg = 64.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.07 },
    .{ .name = "mp", .chi1_deg = -65.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.05 },
    .{ .name = "pm", .chi1_deg = 64.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.04 },
};
const rot_LYS = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -66.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.41 },
    .{ .name = "tt", .chi1_deg = -176.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.26 },
    .{ .name = "mm", .chi1_deg = -66.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.09 },
    .{ .name = "tp", .chi1_deg = -176.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "pt", .chi1_deg = 64.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "mp", .chi1_deg = -66.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.04 },
    .{ .name = "tm", .chi1_deg = -176.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.03 },
};
const rot_ARG = [_]CanonicalRotamer{
    .{ .name = "mt", .chi1_deg = -66.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.39 },
    .{ .name = "tt", .chi1_deg = -176.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.27 },
    .{ .name = "mm", .chi1_deg = -66.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.10 },
    .{ .name = "tp", .chi1_deg = -176.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "pt", .chi1_deg = 64.0, .chi2_deg = 180.0, .has_chi2 = true, .prob = 0.08 },
    .{ .name = "mp", .chi1_deg = -66.0, .chi2_deg = 65.0, .has_chi2 = true, .prob = 0.04 },
    .{ .name = "pm", .chi1_deg = 64.0, .chi2_deg = -65.0, .has_chi2 = true, .prob = 0.03 },
};

pub const gatekeeper_specs = [_]GatekeeperSpec{
    .{ .comp_id = "ARG", .chi1_gamma = "CG", .chi2_delta = "CD", .sym_chi2_180 = false, .rotamers = &rot_ARG },
    .{ .comp_id = "HIS", .chi1_gamma = "CG", .chi2_delta = "ND1", .sym_chi2_180 = false, .rotamers = &rot_HIS },
    .{ .comp_id = "LYS", .chi1_gamma = "CG", .chi2_delta = "CD", .sym_chi2_180 = false, .rotamers = &rot_LYS },
    .{ .comp_id = "MET", .chi1_gamma = "CG", .chi2_delta = "SD", .sym_chi2_180 = false, .rotamers = &rot_MET },
    .{ .comp_id = "PHE", .chi1_gamma = "CG", .chi2_delta = "CD1", .sym_chi2_180 = true, .rotamers = &rot_PHE },
    .{ .comp_id = "TRP", .chi1_gamma = "CG", .chi2_delta = "CD1", .sym_chi2_180 = false, .rotamers = &rot_TRP },
    .{ .comp_id = "TYR", .chi1_gamma = "CG", .chi2_delta = "CD1", .sym_chi2_180 = true, .rotamers = &rot_TYR },
    .{ .comp_id = "ASP", .chi1_gamma = "CG", .chi2_delta = "OD1", .sym_chi2_180 = true, .rotamers = &rot_ASP },
    .{ .comp_id = "ASN", .chi1_gamma = "CG", .chi2_delta = "OD1", .sym_chi2_180 = false, .rotamers = &rot_ASN },
    .{ .comp_id = "GLU", .chi1_gamma = "CG", .chi2_delta = "CD", .sym_chi2_180 = false, .rotamers = &rot_GLU },
    .{ .comp_id = "GLN", .chi1_gamma = "CG", .chi2_delta = "CD", .sym_chi2_180 = false, .rotamers = &rot_GLN },
    .{ .comp_id = "LEU", .chi1_gamma = "CG", .chi2_delta = "CD1", .sym_chi2_180 = false, .rotamers = &rot_LEU },
    .{ .comp_id = "ILE", .chi1_gamma = "CG1", .chi2_delta = "CD1", .sym_chi2_180 = false, .rotamers = &rot_ILE },
    .{ .comp_id = "VAL", .chi1_gamma = "CG1", .chi2_delta = null, .sym_chi2_180 = false, .rotamers = &rot_VAL },
};

/// Normalize non-standard protonation/tautomer synonyms (HID/HIE/HIP -> HIS, MSE -> MET, etc.)
/// and return the matching `GatekeeperSpec` if the residue is one of the 14 gatekeepers.
pub fn specForComp(comp_raw: []const u8) ?*const GatekeeperSpec {
    const comp = std.mem.trim(u8, comp_raw, " ");
    const norm: []const u8 = if (std.ascii.eqlIgnoreCase(comp, "HID") or
        std.ascii.eqlIgnoreCase(comp, "HIE") or
        std.ascii.eqlIgnoreCase(comp, "HIP") or
        std.ascii.eqlIgnoreCase(comp, "HSD") or
        std.ascii.eqlIgnoreCase(comp, "HSE") or
        std.ascii.eqlIgnoreCase(comp, "HSP"))
        "HIS"
    else if (std.ascii.eqlIgnoreCase(comp, "MSE"))
        "MET"
    else if (std.ascii.eqlIgnoreCase(comp, "ASH"))
        "ASP"
    else if (std.ascii.eqlIgnoreCase(comp, "GLH"))
        "GLU"
    else
        comp;

    for (&gatekeeper_specs) |*sp| {
        if (std.ascii.eqlIgnoreCase(norm, sp.comp_id)) return sp;
    }
    return null;
}

// ===== Exact 3D Rigid Dihedral Geometry =====

inline fn sub3(a: [3]f64, b: [3]f64) [3]f64 {
    return .{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}
inline fn add3(a: [3]f64, b: [3]f64) [3]f64 {
    return .{ a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}
inline fn scale3(a: [3]f64, s: f64) [3]f64 {
    return .{ a[0] * s, a[1] * s, a[2] * s };
}
inline fn dot3(a: [3]f64, b: [3]f64) f64 {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline fn cross3(a: [3]f64, b: [3]f64) [3]f64 {
    return .{
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    };
}
inline fn distSq3(a: [3]f64, b: [3]f64) f64 {
    const d = sub3(a, b);
    return dot3(d, d);
}
inline fn norm3(a: [3]f64) f64 {
    return @sqrt(dot3(a, a));
}

/// Exact IUPAC dihedral angle in radians in `[-pi, pi]` for ordered 4-atom chain `(p0, p1, p2, p3)`.
pub fn dihedralRad(p0: [3]f64, p1: [3]f64, p2: [3]f64, p3: [3]f64) ?f64 {
    const b1 = sub3(p1, p0);
    const b2 = sub3(p2, p1);
    const b3 = sub3(p3, p2);
    const b2_len = norm3(b2);
    if (b2_len < 1e-12) return null;
    const n1 = cross3(b1, b2);
    const n2 = cross3(b2, b3);
    if (dot3(n1, n1) < 1e-20 or dot3(n2, n2) < 1e-20) return null;
    const y = b2_len * dot3(b1, n2);
    const x = dot3(n1, n2);
    return math.atan2(y, x);
}

/// Exact Rodrigues rotation of point `p` by `angle_rad` around directed axis `origin -> axis_end`.
/// Strictly preserves all distances and angles within any rotated rigid subtree (`< 1e-12 A`).
pub fn rotateAroundAxis(p: [3]f64, origin: [3]f64, axis_end: [3]f64, angle_rad: f64) [3]f64 {
    const axis = sub3(axis_end, origin);
    const a_len = norm3(axis);
    if (a_len < 1e-12) return p;
    const k = scale3(axis, 1.0 / a_len);
    const v = sub3(p, origin);
    const c = @cos(angle_rad);
    const s = @sin(angle_rad);
    const kxv = cross3(k, v);
    const kdv = dot3(k, v);
    const rot = add3(add3(scale3(v, c), scale3(kxv, s)), scale3(k, kdv * (1.0 - c)));
    return add3(origin, rot);
}

inline fn wrapDeg(d_in: f64) f64 {
    var d = d_in;
    while (d > 180.0) d -= 360.0;
    while (d < -180.0) d += 360.0;
    return d;
}

inline fn wrapDegSym180(d_in: f64) f64 {
    var d = d_in;
    while (d > 90.0) d -= 180.0;
    while (d < -90.0) d += 180.0;
    return d;
}

inline fn degToRad(deg: f64) f64 {
    return deg * (math.pi / 180.0);
}

inline fn radToDeg(rad: f64) f64 {
    return rad * (180.0 / math.pi);
}

inline fn isBackboneAtomName(name_raw: []const u8) bool {
    const name = std.mem.trim(u8, name_raw, " ");
    return std.mem.eql(u8, name, "N") or
        std.mem.eql(u8, name, "CA") or
        std.mem.eql(u8, name, "C") or
        std.mem.eql(u8, name, "O") or
        std.mem.eql(u8, name, "OXT");
}

// ===== Prepared Sidechain Atom Topology & Context =====

/// Compact atom topology for a single gatekeeper residue enabling zero-allocation
/// rotamer sweeps inside parallel locus threads.
pub const PreparedGatekeeper = struct {
    res_idx: usize,
    spec: *const GatekeeperSpec,
    n_idx: u32,
    ca_idx: u32,
    cb_idx: u32,
    gamma_idx: u32,
    delta_idx: ?u32,
    /// Mobile sidechain heavy atoms (all non-backbone, non-CB heavy atoms in this residue).
    sc_atoms: [max_sidechain_atoms]u32 = @splat(0),
    /// Bit `k` is true if `sc_atoms[k]` moves under `chi2` rotation around `CB -> X_gamma`.
    moves_chi2: [max_sidechain_atoms]bool = @splat(false),
    n_sc: u8 = 0,
    chi1_apo_deg: f64,
    chi2_apo_deg: ?f64,
    apo_rotamer_name: []const u8,
    p_apo: f64,
    apo_steric_energy: f64,
    /// Apo sidechain centroid for fast coarse distance filtering.
    sc_centroid: [3]f64,
};

/// Parameters controlling sidechain rotamer gate opening.
pub const RotamerParams = struct {
    /// Maximum distance (A) from seed locus `c` to any mobile sidechain heavy atom (default: 5.0 A).
    search_radius: f64 = 5.0,
    /// Softened VdW clash tolerance factor (`r_eq = clash_scale * (vdw_a + vdw_b)`, default: 0.85).
    clash_scale: f64 = 0.85,
    /// Maximum tolerated new steric clash energy `dE_steric` (kcal/mol, default: 6.0).
    max_steric_cost: f64 = 6.0,
    /// Maximum tolerated total rotamer free-energy cost `dE_rot` (kcal/mol, default: 8.0).
    max_rotamer_cost: f64 = 8.0,
    /// Minimum unlocked clearance `dr_rot` (A) OR volume `dV_rot` (A^3) to count as a gate opening.
    min_dr_open: f64 = 0.15,
    min_dv_open: f64 = 6.0,
    /// Maximum number of mutually non-clashing gatekeepers aggregated per locus (default: 2).
    max_gatekeepers_per_locus: u8 = 2,

    pub fn validate(self: RotamerParams) error{InvalidParams}!void {
        if (!math.isFinite(self.search_radius) or self.search_radius <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.clash_scale) or self.clash_scale <= 0.0 or self.clash_scale > 1.2) return error.InvalidParams;
        if (!math.isFinite(self.max_steric_cost) or self.max_steric_cost < 0.0) return error.InvalidParams;
        if (!math.isFinite(self.max_rotamer_cost) or self.max_rotamer_cost < 0.0) return error.InvalidParams;
    }
};

/// Best single-residue rotamer gate opening move for a seed locus.
pub const GatekeeperMove = struct {
    res_idx: usize,
    residue: candidate.ResidueRef,
    apo_rotamer: []const u8,
    open_rotamer: []const u8,
    p_apo: f64,
    p_rot: f64,
    /// New steric clash energy `dE_steric >= 0` (kcal/mol).
    dE_steric: f64,
    /// Signed Boltzmann + steric cost `-0.593 * ln(P_rot / P_apo) + dE_steric` (kcal/mol).
    dE_rot_raw: f64,
    /// Non-negative rotamer transition cost `max(0, dE_rot_raw)` (kcal/mol).
    dE_rot: f64,
    /// Newly unlocked clearance at seed locus / vacated gate region (A).
    dr_rot: f64,
    /// Newly unlocked cavity volume proxy (A^3).
    dV_rot: f64,
    /// Newly exposed hydrophobic/apolar wall surface area (A^2).
    dSASA_hydro: f64,
    /// Gate quality score combining unlocked clearance, volume, apolar exposure, and Boltzmann cost.
    gate_score: f64,
    /// Number of moved sidechain heavy atoms.
    n_atoms: u8,
    /// Atom indices in `StructureView` for the moved sidechain.
    atom_indices: [max_sidechain_atoms]u32 = @splat(0),
    /// Exact rotated Cartesian coordinates for the moved sidechain.
    rotated_coords: [max_sidechain_atoms][3]f64 = @splat(.{ 0, 0, 0 }),
};

/// Combined clash-free 1–2 gatekeeper rotamer opening patch for one seed locus.
pub const RotamerPatch = struct {
    n_moves: u8 = 0,
    moves: [2]GatekeeperMove = undefined,
    total_dE_steric: f64 = 0.0,
    total_dE_rot: f64 = 0.0,
    total_dr_rot: f64 = 0.0,
    total_dV_rot: f64 = 0.0,
    total_dSASA_hydro: f64 = 0.0,
    rotamer_score: f64 = 0.0,

    pub fn slice(self: *const RotamerPatch) []const GatekeeperMove {
        return self.moves[0..self.n_moves];
    }

    /// Apply this rotamer patch to mutable coordinate arrays `(x, y, z)`.
    pub fn applyToCoords(self: *const RotamerPatch, x: []f64, y: []f64, z: []f64) void {
        for (self.slice()) |m| {
            for (0..m.n_atoms) |k| {
                const ai = m.atom_indices[k];
                x[ai] = m.rotated_coords[k][0];
                y[ai] = m.rotated_coords[k][1];
                z[ai] = m.rotated_coords[k][2];
            }
        }
    }
};

/// Pre-indexed receptor context for fast read-only parallel rotamer evaluation across all seed loci.
pub const RotamerContext = struct {
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    heavy_coords: [][3]f64,
    heavy_vdw: []f64,
    heavy_apolar: []bool,
    heavy_res: []usize,
    heavy_to_atom: []u32,
    grid: ?spatial.AutoGrid,
    gatekeepers: []PreparedGatekeeper,
    /// Map residue index -> index in `gatekeepers` (`null` if not a valid gatekeeper).
    res_to_gk: []?u32,

    pub fn init(
        allocator: Allocator,
        atoms: sv.StructureView,
        res_map: *const ensemble_mod.ResidueMap,
        params: RotamerParams,
    ) !RotamerContext {
        atoms.validate();
        const n_all = atoms.atomCount();
        var hc_list: std.ArrayList([3]f64) = .empty;
        errdefer hc_list.deinit(allocator);
        var hv_list: std.ArrayList(f64) = .empty;
        errdefer hv_list.deinit(allocator);
        var ha_list: std.ArrayList(bool) = .empty;
        errdefer ha_list.deinit(allocator);
        var hr_list: std.ArrayList(usize) = .empty;
        errdefer hr_list.deinit(allocator);
        var h2a_list: std.ArrayList(u32) = .empty;
        errdefer h2a_list.deinit(allocator);

        for (0..n_all) |ai| {
            if (atoms.element[ai] == 1) continue;
            try hc_list.append(allocator, .{ atoms.x[ai], atoms.y[ai], atoms.z[ai] });
            try hv_list.append(allocator, if (atoms.vdw_radius[ai] > 0.1) atoms.vdw_radius[ai] else 1.70);
            const is_ap = !atoms.is_polar[ai] or electroneg.electronegativity(atoms.element[ai]) < 2.8;
            try ha_list.append(allocator, is_ap);
            try hr_list.append(allocator, res_map.residue_of_atom[ai]);
            try h2a_list.append(allocator, @intCast(ai));
        }

        const heavy_coords = try hc_list.toOwnedSlice(allocator);
        errdefer allocator.free(heavy_coords);
        const heavy_vdw = try hv_list.toOwnedSlice(allocator);
        errdefer allocator.free(heavy_vdw);
        const heavy_apolar = try ha_list.toOwnedSlice(allocator);
        errdefer allocator.free(heavy_apolar);
        const heavy_res = try hr_list.toOwnedSlice(allocator);
        errdefer allocator.free(heavy_res);
        const heavy_to_atom = try h2a_list.toOwnedSlice(allocator);
        errdefer allocator.free(heavy_to_atom);

        // 5.5 A reach covers both softened LJ clash cutoff (~4.0 A) and apolar SASA contact cutoff (~5.0 A).
        var grid = try spatial.AutoGrid.init(allocator, heavy_coords, 5.5);
        errdefer if (grid) |*g| g.deinit(allocator);

        const n_res = res_map.residueCount();
        const res_to_gk = try allocator.alloc(?u32, n_res);
        errdefer allocator.free(res_to_gk);
        @memset(res_to_gk, null);

        var gk_list: std.ArrayList(PreparedGatekeeper) = .empty;
        errdefer gk_list.deinit(allocator);

        const grid_ptr: ?*const spatial.AutoGrid = if (grid) |*g| g else null;

        for (0..n_res) |r| {
            const spec = specForComp(res_map.residues[r].comp_id.slice()) orelse continue;
            const members = res_map.residueAtoms(r);
            var n_idx: ?u32 = null;
            var ca_idx: ?u32 = null;
            var cb_idx: ?u32 = null;
            var gamma_idx: ?u32 = null;
            var delta_idx: ?u32 = null;

            for (members) |ai| {
                if (atoms.element[ai] == 1) continue;
                const an = std.mem.trim(u8, atoms.atom_name[ai], " ");
                if (std.mem.eql(u8, an, "N")) n_idx = ai else if (std.mem.eql(u8, an, "CA")) ca_idx = ai else if (std.mem.eql(u8, an, "CB")) cb_idx = ai else if (std.mem.eql(u8, an, spec.chi1_gamma)) gamma_idx = ai else if (spec.chi2_delta) |dn| {
                    if (std.mem.eql(u8, an, dn)) delta_idx = ai;
                }
            }

            if (n_idx == null or ca_idx == null or cb_idx == null or gamma_idx == null) continue;

            var sc_atoms: [max_sidechain_atoms]u32 = @splat(0);
            var moves_chi2: [max_sidechain_atoms]bool = @splat(false);
            var n_sc: u8 = 0;
            var sx: f64 = 0.0;
            var sy: f64 = 0.0;
            var sz: f64 = 0.0;

            for (members) |ai| {
                if (atoms.element[ai] == 1) continue;
                const an = std.mem.trim(u8, atoms.atom_name[ai], " ");
                if (isBackboneAtomName(an) or std.mem.eql(u8, an, "CB")) continue;
                if (n_sc >= max_sidechain_atoms) break;
                sc_atoms[n_sc] = ai;
                // Under chi2 (CB -> X_gamma), all distal sidechain atoms except X_gamma (and CG2 on ILE) rotate.
                const is_fixed_chi2 = std.mem.eql(u8, an, spec.chi1_gamma) or
                    (std.mem.eql(u8, spec.comp_id, "ILE") and std.mem.eql(u8, an, "CG2"));
                moves_chi2[n_sc] = (spec.chi2_delta != null and delta_idx != null and !is_fixed_chi2);
                sx += atoms.x[ai];
                sy += atoms.y[ai];
                sz += atoms.z[ai];
                n_sc += 1;
            }
            if (n_sc == 0) continue;

            const pN = atoms.pos(n_idx.?);
            const pCA = atoms.pos(ca_idx.?);
            const pCB = atoms.pos(cb_idx.?);
            const pG = atoms.pos(gamma_idx.?);
            const chi1_rad = dihedralRad(pN, pCA, pCB, pG) orelse continue;
            const chi1_deg = radToDeg(chi1_rad);
            const chi2_deg: ?f64 = if (delta_idx) |di| blk: {
                const c2 = dihedralRad(pCA, pCB, pG, atoms.pos(di)) orelse break :blk null;
                break :blk radToDeg(c2);
            } else null;

            const nearest = nearestRotamer(spec, chi1_deg, chi2_deg);
            const inv_n = 1.0 / @as(f64, @floatFromInt(n_sc));

            var apo_sc_coords: [max_sidechain_atoms][3]f64 = undefined;
            for (0..n_sc) |k| apo_sc_coords[k] = atoms.pos(sc_atoms[k]);
            const apo_steric = computeSidechainStericEnergy(
                atoms,
                r,
                sc_atoms[0..n_sc],
                apo_sc_coords[0..n_sc],
                heavy_coords,
                heavy_vdw,
                heavy_res,
                grid_ptr,
                params.clash_scale,
            );

            const gk_idx: u32 = @intCast(gk_list.items.len);
            res_to_gk[r] = gk_idx;
            try gk_list.append(allocator, .{
                .res_idx = r,
                .spec = spec,
                .n_idx = n_idx.?,
                .ca_idx = ca_idx.?,
                .cb_idx = cb_idx.?,
                .gamma_idx = gamma_idx.?,
                .delta_idx = delta_idx,
                .sc_atoms = sc_atoms,
                .moves_chi2 = moves_chi2,
                .n_sc = n_sc,
                .chi1_apo_deg = chi1_deg,
                .chi2_apo_deg = chi2_deg,
                .apo_rotamer_name = nearest.name,
                .p_apo = @max(nearest.prob, 0.01),
                .apo_steric_energy = apo_steric,
                .sc_centroid = .{ sx * inv_n, sy * inv_n, sz * inv_n },
            });
        }

        return .{
            .allocator = allocator,
            .atoms = atoms,
            .res_map = res_map,
            .heavy_coords = heavy_coords,
            .heavy_vdw = heavy_vdw,
            .heavy_apolar = heavy_apolar,
            .heavy_res = heavy_res,
            .heavy_to_atom = heavy_to_atom,
            .grid = grid,
            .gatekeepers = try gk_list.toOwnedSlice(allocator),
            .res_to_gk = res_to_gk,
        };
    }

    pub fn deinit(self: *RotamerContext) void {
        if (self.grid) |*g| g.deinit(self.allocator);
        self.allocator.free(self.heavy_coords);
        self.allocator.free(self.heavy_vdw);
        self.allocator.free(self.heavy_apolar);
        self.allocator.free(self.heavy_res);
        self.allocator.free(self.heavy_to_atom);
        self.allocator.free(self.gatekeepers);
        self.allocator.free(self.res_to_gk);
        self.* = undefined;
    }
};

fn nearestRotamer(spec: *const GatekeeperSpec, chi1_deg: f64, chi2_deg: ?f64) CanonicalRotamer {
    var best = spec.rotamers[0];
    var best_d2: f64 = math.inf(f64);
    for (spec.rotamers) |rot| {
        const d1 = wrapDeg(chi1_deg - rot.chi1_deg);
        const d2 = if (rot.has_chi2 and chi2_deg != null) blk: {
            const diff2 = if (spec.sym_chi2_180)
                wrapDegSym180(chi2_deg.? - rot.chi2_deg)
            else
                wrapDeg(chi2_deg.? - rot.chi2_deg);
            break :blk d1 * d1 + diff2 * diff2;
        } else d1 * d1;
        if (d2 < best_d2) {
            best_d2 = d2;
            best = rot;
        }
    }
    return best;
}

/// Apply exact rigid `(chi1, chi2)` rotation to gatekeeper `gk`, writing the rotated
/// coordinates of `gk.sc_atoms[0..gk.n_sc]` into `out_coords`.
pub fn rotateGatekeeperSidechain(
    atoms: sv.StructureView,
    gk: *const PreparedGatekeeper,
    target_chi1_deg: f64,
    target_chi2_deg: ?f64,
    out_coords: *[max_sidechain_atoms][3]f64,
) void {
    const pCA = atoms.pos(gk.ca_idx);
    const pCB = atoms.pos(gk.cb_idx);
    const d_chi1 = degToRad(wrapDeg(target_chi1_deg - gk.chi1_apo_deg));

    // Step 1: Rotate all mobile sidechain atoms around CA -> CB by d_chi1.
    var pG_rot = atoms.pos(gk.gamma_idx);
    var pD_rot: [3]f64 = .{ 0, 0, 0 };
    for (0..gk.n_sc) |k| {
        const ai = gk.sc_atoms[k];
        const rot1 = rotateAroundAxis(atoms.pos(ai), pCA, pCB, d_chi1);
        out_coords[k] = rot1;
        if (ai == gk.gamma_idx) pG_rot = rot1;
        if (gk.delta_idx != null and ai == gk.delta_idx.?) pD_rot = rot1;
    }

    // Step 2: Rotate distal chi2 subtree around CB -> X_gamma_rot by d_chi2.
    if (target_chi2_deg != null and gk.delta_idx != null) {
        if (dihedralRad(pCA, pCB, pG_rot, pD_rot)) |cur_chi2_rad| {
            const cur_chi2_deg = radToDeg(cur_chi2_rad);
            const raw_diff = if (gk.spec.sym_chi2_180)
                wrapDegSym180(target_chi2_deg.? - cur_chi2_deg)
            else
                wrapDeg(target_chi2_deg.? - cur_chi2_deg);
            const d_chi2 = degToRad(raw_diff);
            for (0..gk.n_sc) |k| {
                if (gk.moves_chi2[k]) {
                    out_coords[k] = rotateAroundAxis(out_coords[k], pCB, pG_rot, d_chi2);
                }
            }
        }
    }
}

/// Softened repulsive Lennard-Jones 12-6 steric clash energy (kcal/mol) for a sidechain
/// conformation against rigid rest-of-protein heavy atoms.
pub fn computeSidechainStericEnergy(
    atoms: sv.StructureView,
    res_idx: usize,
    sc_atoms: []const u32,
    sc_coords: []const [3]f64,
    heavy_coords: []const [3]f64,
    heavy_vdw: []const f64,
    heavy_res: []const usize,
    grid: ?*const spatial.AutoGrid,
    clash_scale: f64,
) f64 {
    var energy: f64 = 0.0;

    const pairClash = struct {
        inline fn eval(p: [3]f64, vdw_a: f64, q: [3]f64, vdw_b: f64, scale: f64) f64 {
            const r_eq = scale * (vdw_a + vdw_b);
            const dx = p[0] - q[0];
            const dy = p[1] - q[1];
            const dz = p[2] - q[2];
            const d2 = dx * dx + dy * dy + dz * dz;
            if (d2 >= r_eq * r_eq) return 0.0;
            const d = @max(@sqrt(d2), 0.85);
            const u = r_eq / d;
            const u_sq = u * u;
            const u_6 = u_sq * u_sq * u_sq;
            const diff = u_6 - 1.0;
            return @min(10.0, 0.15 * diff * diff);
        }
    }.eval;

    for (sc_atoms, sc_coords) |ai, pos| {
        const vdw_a = if (atoms.vdw_radius[ai] > 0.1) atoms.vdw_radius[ai] else 1.70;
        if (grid) |g| {
            if (g.neighbors(pos)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    if (heavy_res[j] == res_idx) continue;
                    energy += pairClash(pos, vdw_a, heavy_coords[j], heavy_vdw[j], clash_scale);
                }
                continue;
            }
        }
        for (0..heavy_coords.len) |j| {
            if (heavy_res[j] == res_idx) continue;
            energy += pairClash(pos, vdw_a, heavy_coords[j], heavy_vdw[j], clash_scale);
        }
    }
    return energy;
}

/// Pairwise softened steric clash energy between two moved gatekeeper sidechains.
fn pairwiseSidechainClash(
    atoms: sv.StructureView,
    m1: *const GatekeeperMove,
    m2: *const GatekeeperMove,
    clash_scale: f64,
) f64 {
    var e: f64 = 0.0;
    for (0..m1.n_atoms) |i| {
        const va = if (atoms.vdw_radius[m1.atom_indices[i]] > 0.1) atoms.vdw_radius[m1.atom_indices[i]] else 1.70;
        const pa = m1.rotated_coords[i];
        for (0..m2.n_atoms) |j| {
            const vb = if (atoms.vdw_radius[m2.atom_indices[j]] > 0.1) atoms.vdw_radius[m2.atom_indices[j]] else 1.70;
            const pb = m2.rotated_coords[j];
            const r_eq = clash_scale * (va + vb);
            const d2 = distSq3(pa, pb);
            if (d2 >= r_eq * r_eq) continue;
            const d = @max(@sqrt(d2), 0.85);
            const u = r_eq / d;
            const u_sq = u * u;
            const u_6 = u_sq * u_sq * u_sq;
            const diff = u_6 - 1.0;
            e += @min(10.0, 0.15 * diff * diff);
        }
    }
    return e;
}

/// Evaluate newly unlocked clearance `dr_rot`, newly unlocked cavity volume `dV_rot` (A^3),
/// and newly exposed apolar wall surface area `dSASA_hydro` (A^2) when gatekeeper `gk` flips
/// from apo to `rot_coords`.
fn measureGateOpening(
    ctx: *const RotamerContext,
    gk: *const PreparedGatekeeper,
    locus_center: [3]f64,
    rot_coords: []const [3]f64,
) struct { dr_rot: f64, dV_rot: f64, dSASA_hydro: f64 } {
    const atoms = ctx.atoms;
    const grid_ptr: ?*const spatial.AutoGrid = if (ctx.grid) |*g| g else null;

    // 1. Direct clearance change at locus center `c` + vacated sidechain core clearance.
    var clear_other_c: f64 = math.inf(f64);
    if (grid_ptr) |g| {
        if (g.neighbors(locus_center)) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                if (ctx.heavy_res[j] == gk.res_idx) continue;
                const cl = @sqrt(distSq3(locus_center, ctx.heavy_coords[j])) - ctx.heavy_vdw[j];
                if (cl < clear_other_c) clear_other_c = cl;
            }
        }
    }
    if (!math.isFinite(clear_other_c)) {
        for (0..ctx.heavy_coords.len) |j| {
            if (ctx.heavy_res[j] == gk.res_idx) continue;
            const cl = @sqrt(distSq3(locus_center, ctx.heavy_coords[j])) - ctx.heavy_vdw[j];
            if (cl < clear_other_c) clear_other_c = cl;
        }
    }
    if (!math.isFinite(clear_other_c)) clear_other_c = 10.0;

    var clear_apo_r: f64 = math.inf(f64);
    var clear_rot_r: f64 = math.inf(f64);
    var aabb_min: [3]f64 = @splat(math.inf(f64));
    var aabb_max: [3]f64 = @splat(-math.inf(f64));
    var n_moved_far: usize = 0;

    var apo_coords: [max_sidechain_atoms][3]f64 = undefined;
    var sc_vdws: [max_sidechain_atoms]f64 = undefined;
    for (0..gk.n_sc) |k| {
        const ai = gk.sc_atoms[k];
        apo_coords[k] = atoms.pos(ai);
        sc_vdws[k] = if (atoms.vdw_radius[ai] > 0.1) atoms.vdw_radius[ai] else 1.70;
        const c_apo = @sqrt(distSq3(locus_center, apo_coords[k])) - sc_vdws[k];
        const c_rot = @sqrt(distSq3(locus_center, rot_coords[k])) - sc_vdws[k];
        if (c_apo < clear_apo_r) clear_apo_r = c_apo;
        if (c_rot < clear_rot_r) clear_rot_r = c_rot;
        if (distSq3(apo_coords[k], rot_coords[k]) >= 1.2 * 1.2) {
            n_moved_far += 1;
            inline for (0..3) |d| {
                aabb_min[d] = @min(aabb_min[d], apo_coords[k][d] - sc_vdws[k]);
                aabb_max[d] = @max(aabb_max[d], apo_coords[k][d] + sc_vdws[k]);
            }
        }
    }

    const dr_center = @max(0.0, @min(clear_other_c, clear_rot_r) - @min(clear_other_c, clear_apo_r));

    // Also measure clearance newly vacated at moved apo sidechain positions facing the locus!
    var max_vac_clear: f64 = 0.0;
    for (0..gk.n_sc) |k| {
        if (distSq3(apo_coords[k], rot_coords[k]) < 1.5 * 1.5) continue;
        // Only count vacated space near the seed locus (within 6.0 A).
        if (distSq3(apo_coords[k], locus_center) > 6.0 * 6.0) continue;
        const p = apo_coords[k];
        var min_cl: f64 = math.inf(f64);
        // Check against rotated sidechain of this residue.
        for (0..gk.n_sc) |m| {
            const cl = @sqrt(distSq3(p, rot_coords[m])) - sc_vdws[m];
            if (cl < min_cl) min_cl = cl;
        }
        // Check against rest of protein.
        if (grid_ptr) |g| {
            if (g.neighbors(p)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    if (ctx.heavy_res[j] == gk.res_idx) continue;
                    const cl = @sqrt(distSq3(p, ctx.heavy_coords[j])) - ctx.heavy_vdw[j];
                    if (cl < min_cl) min_cl = cl;
                }
            }
        } else {
            for (0..ctx.heavy_coords.len) |j| {
                if (ctx.heavy_res[j] == gk.res_idx) continue;
                const cl = @sqrt(distSq3(p, ctx.heavy_coords[j])) - ctx.heavy_vdw[j];
                if (cl < min_cl) min_cl = cl;
            }
        }
        if (math.isFinite(min_cl) and min_cl > max_vac_clear) {
            max_vac_clear = min_cl;
        }
    }

    const dr_rot = @max(dr_center, max_vac_clear);

    // 2. Exact non-overlapping vacated cavity volume `dV_rot` (A^3) on a compact 1.0 A local box
    //    covering the apo positions of sidechain atoms that moved away by >= 1.2 A.
    var dV_rot: f64 = 0.0;
    if (n_moved_far > 0 and dr_rot > 0.05) {
        const h: f64 = 1.0;
        const dv = h * h * h;
        // Clamp box to <= 6 A around locus_center so volume only counts the pocket region.
        inline for (0..3) |d| {
            aabb_min[d] = @max(aabb_min[d], locus_center[d] - 6.0);
            aabb_max[d] = @min(aabb_max[d], locus_center[d] + 6.0);
        }
        if (aabb_max[0] > aabb_min[0] and aabb_max[1] > aabb_min[1] and aabb_max[2] > aabb_min[2]) {
            const nx: usize = @min(14, @as(usize, @intFromFloat(@ceil((aabb_max[0] - aabb_min[0]) / h))));
            const ny: usize = @min(14, @as(usize, @intFromFloat(@ceil((aabb_max[1] - aabb_min[1]) / h))));
            const nz: usize = @min(14, @as(usize, @intFromFloat(@ceil((aabb_max[2] - aabb_min[2]) / h))));
            var n_vac_vox: usize = 0;
            for (0..nx) |ix| {
                const gx = aabb_min[0] + (@as(f64, @floatFromInt(ix)) + 0.5) * h;
                for (0..ny) |iy| {
                    const gy = aabb_min[1] + (@as(f64, @floatFromInt(iy)) + 0.5) * h;
                    for (0..nz) |iz| {
                        const gz = aabb_min[2] + (@as(f64, @floatFromInt(iz)) + 0.5) * h;
                        const gp = [3]f64{ gx, gy, gz };
                        // Must have been occupied by apo sidechain (within vdw + 0.3 A).
                        var in_apo = false;
                        for (0..gk.n_sc) |k| {
                            const r_occ = sc_vdws[k] + 0.3;
                            if (distSq3(gp, apo_coords[k]) <= r_occ * r_occ) {
                                in_apo = true;
                                break;
                            }
                        }
                        if (!in_apo) continue;
                        // Must now be clear of rotated sidechain (outside vdw).
                        var in_rot = false;
                        for (0..gk.n_sc) |k| {
                            const r_occ = sc_vdws[k];
                            if (distSq3(gp, rot_coords[k]) <= r_occ * r_occ) {
                                in_rot = true;
                                break;
                            }
                        }
                        if (in_rot) continue;
                        // Must also not be inside any rigid rest-of-protein heavy atom.
                        var in_prot = false;
                        if (grid_ptr) |g| {
                            if (g.neighbors(gp)) |it_const| {
                                var it = it_const;
                                while (it.next()) |j| {
                                    if (ctx.heavy_res[j] == gk.res_idx) continue;
                                    const rj = ctx.heavy_vdw[j];
                                    if (distSq3(gp, ctx.heavy_coords[j]) <= rj * rj) {
                                        in_prot = true;
                                        break;
                                    }
                                }
                            }
                        }
                        if (!in_prot) n_vac_vox += 1;
                    }
                }
            }
            dV_rot = @as(f64, @floatFromInt(n_vac_vox)) * dv;
        }
    }

    // 3. Newly exposed hydrophobic/apolar surface area `dSASA_hydro` (A^2):
    //    Analytical spherical-cap exposure of rigid apolar wall atoms within 5.5 A of
    //    the apo sidechain that were occluded by apo `gk` and become unoccluded after rotation.
    var dSASA_hydro: f64 = 0.0;
    if (n_moved_far > 0 and dr_rot > 0.05) {
        // Track up to 64 unique apolar heavy atom indices near the apo sidechain centroid.
        var seen_j: [64]u32 = undefined;
        var n_seen: usize = 0;

        for (0..gk.n_sc) |k| {
            if (distSq3(apo_coords[k], rot_coords[k]) < 1.2 * 1.2) continue;
            const pa = apo_coords[k];
            if (grid_ptr) |g| {
                if (g.neighbors(pa)) |it_const| {
                    var it = it_const;
                    while (it.next()) |j| {
                        if (ctx.heavy_res[j] == gk.res_idx) continue;
                        if (!ctx.heavy_apolar[j]) continue;
                        // Deduplicate `j`.
                        var dup = false;
                        for (seen_j[0..n_seen]) |sj| {
                            if (sj == j) {
                                dup = true;
                                break;
                            }
                        }
                        if (dup) continue;
                        if (n_seen < seen_j.len) {
                            seen_j[n_seen] = j;
                            n_seen += 1;
                        }
                    }
                }
            } else {
                for (0..ctx.heavy_coords.len) |j| {
                    if (ctx.heavy_res[j] == gk.res_idx) continue;
                    if (!ctx.heavy_apolar[j]) continue;
                    if (distSq3(pa, ctx.heavy_coords[j]) > 5.5 * 5.5) continue;
                    var dup = false;
                    for (seen_j[0..n_seen]) |sj| {
                        if (sj == j) {
                            dup = true;
                            break;
                        }
                    }
                    if (dup) continue;
                    if (n_seen < seen_j.len) {
                        seen_j[n_seen] = @intCast(j);
                        n_seen += 1;
                    }
                }
            }
        }

        for (seen_j[0..n_seen]) |j| {
            const pj = ctx.heavy_coords[j];
            const Rj = ctx.heavy_vdw[j] + probe_water_r;
            // Compute max spherical-cap occlusion from apo sidechain vs rotated sidechain.
            var max_cap_apo: f64 = 0.0;
            var max_cap_rot: f64 = 0.0;
            for (0..gk.n_sc) |k| {
                const Rk = sc_vdws[k] + probe_water_r;
                const d_apo = @sqrt(distSq3(pj, apo_coords[k]));
                if (d_apo > 1e-6 and d_apo < Rj + Rk) {
                    const cos_t = math.clamp((d_apo * d_apo + Rj * Rj - Rk * Rk) / (2.0 * d_apo * Rj), -1.0, 1.0);
                    const cap = 2.0 * math.pi * Rj * Rj * (1.0 - cos_t);
                    if (cap > max_cap_apo) max_cap_apo = cap;
                }
                const d_rot = @sqrt(distSq3(pj, rot_coords[k]));
                if (d_rot > 1e-6 and d_rot < Rj + Rk) {
                    const cos_t = math.clamp((d_rot * d_rot + Rj * Rj - Rk * Rk) / (2.0 * d_rot * Rj), -1.0, 1.0);
                    const cap = 2.0 * math.pi * Rj * Rj * (1.0 - cos_t);
                    if (cap > max_cap_rot) max_cap_rot = cap;
                }
            }
            if (max_cap_apo > max_cap_rot) {
                // Cap per-atom exposure at 35 A^2 to account for partial shielding by other neighbors.
                dSASA_hydro += @min(35.0, max_cap_apo - max_cap_rot);
            }
        }
    }

    return .{
        .dr_rot = dr_rot,
        .dV_rot = dV_rot,
        .dSASA_hydro = dSASA_hydro,
    };
}

/// Evaluate all gatekeeper residues within `params.search_radius` (5.0 A) of `locus_center`
/// and return the best clash-free 1–2 gatekeeper `RotamerPatch`.
/// Thread-safe, zero heap allocation, 100% deterministic.
pub fn evaluateLocusRotamerGates(
    ctx: *const RotamerContext,
    locus_center: [3]f64,
    params: RotamerParams,
) RotamerPatch {
    var patch: RotamerPatch = .{};
    const r_sq = params.search_radius * params.search_radius;
    const coarse_r_sq = (params.search_radius + 5.5) * (params.search_radius + 5.5);
    const grid_ptr: ?*const spatial.AutoGrid = if (ctx.grid) |*g| g else null;

    var cand_moves: [16]GatekeeperMove = undefined;
    var n_cand: usize = 0;

    // Fast O(1) AutoGrid lookup of unique nearby gatekeeper indices (falls back to linear scan
    // only when grid is unavailable or search_radius exceeds the 5.5 A grid reach).
    var near_gks: [48]u32 = undefined;
    var n_near_gks: usize = 0;
    var used_grid_lookup = false;

    if (grid_ptr != null and params.search_radius <= 5.5) {
        if (grid_ptr.?.neighbors(locus_center)) |it_const| {
            used_grid_lookup = true;
            var it = it_const;
            while (it.next()) |j| {
                if (distSq3(ctx.heavy_coords[j], locus_center) > r_sq) continue;
                const r = ctx.heavy_res[j];
                const gk_idx = ctx.res_to_gk[r] orelse continue;
                var dup = false;
                for (near_gks[0..n_near_gks]) |existing| {
                    if (existing == gk_idx) {
                        dup = true;
                        break;
                    }
                }
                if (!dup and n_near_gks < near_gks.len) {
                    near_gks[n_near_gks] = gk_idx;
                    n_near_gks += 1;
                }
            }
            // Sort deterministically by gatekeeper index so evaluation order never depends on grid hash.
            std.mem.sort(u32, near_gks[0..n_near_gks], {}, std.sort.asc(u32));
        }
    }

    const n_iter: usize = if (used_grid_lookup) n_near_gks else ctx.gatekeepers.len;
    for (0..n_iter) |iter_i| {
        const gk = if (used_grid_lookup) &ctx.gatekeepers[near_gks[iter_i]] else &ctx.gatekeepers[iter_i];
        if (!used_grid_lookup) {
            if (distSq3(gk.sc_centroid, locus_center) > coarse_r_sq) continue;
        }

        // Exact check: does any mobile sidechain heavy atom lie within `search_radius` of `locus_center`?
        var near = false;
        for (0..gk.n_sc) |k| {
            if (distSq3(ctx.atoms.pos(gk.sc_atoms[k]), locus_center) <= r_sq) {
                near = true;
                break;
            }
        }
        if (!near) continue;

        var best_move: ?GatekeeperMove = null;
        var rot_coords: [max_sidechain_atoms][3]f64 = undefined;

        for (gk.spec.rotamers) |rot| {
            // Skip rotamer nearly identical to apo (< 20 deg in chi1 and chi2).
            const d1 = @abs(wrapDeg(gk.chi1_apo_deg - rot.chi1_deg));
            const d2 = if (rot.has_chi2 and gk.chi2_apo_deg != null) blk: {
                const diff2 = if (gk.spec.sym_chi2_180)
                    @abs(wrapDegSym180(gk.chi2_apo_deg.? - rot.chi2_deg))
                else
                    @abs(wrapDeg(gk.chi2_apo_deg.? - rot.chi2_deg));
                break :blk diff2;
            } else 0.0;
            if (d1 < 20.0 and d2 < 25.0) continue;

            rotateGatekeeperSidechain(
                ctx.atoms,
                gk,
                rot.chi1_deg,
                if (rot.has_chi2) rot.chi2_deg else null,
                &rot_coords,
            );

            const rot_steric = computeSidechainStericEnergy(
                ctx.atoms,
                gk.res_idx,
                gk.sc_atoms[0..gk.n_sc],
                rot_coords[0..gk.n_sc],
                ctx.heavy_coords,
                ctx.heavy_vdw,
                ctx.heavy_res,
                grid_ptr,
                params.clash_scale,
            );
            const dE_steric = @max(0.0, rot_steric - gk.apo_steric_energy);
            if (dE_steric > params.max_steric_cost) continue;

            const p_rot = @max(rot.prob, 0.01);
            const dE_rot_raw = -kbt_kcal * @log(p_rot / gk.p_apo) + dE_steric;
            const dE_rot = @max(0.0, dE_rot_raw);
            if (dE_rot > params.max_rotamer_cost) continue;

            const open = measureGateOpening(ctx, gk, locus_center, rot_coords[0..gk.n_sc]);
            if (open.dr_rot < params.min_dr_open and open.dV_rot < params.min_dv_open) continue;

            // Thermodynamic gate score: unlocked clearance + volume + hydrophobic exposure
            // weighted by Boltzmann accessibility exp(-dE_rot / 2.5).
            const gain = (0.45 * (open.dr_rot / (open.dr_rot + 1.5)) +
                0.30 * (open.dV_rot / (open.dV_rot + 35.0)) +
                0.25 * (open.dSASA_hydro / (open.dSASA_hydro + 45.0)));
            const boltz = @exp(-dE_rot / 2.5);
            const score = gain * boltz;

            const is_better = if (best_move) |bm|
                (score > bm.gate_score or (score == bm.gate_score and dE_rot < bm.dE_rot))
            else
                true;

            if (is_better) {
                var mv = GatekeeperMove{
                    .res_idx = gk.res_idx,
                    .residue = ctx.res_map.residues[gk.res_idx],
                    .apo_rotamer = gk.apo_rotamer_name,
                    .open_rotamer = rot.name,
                    .p_apo = gk.p_apo,
                    .p_rot = p_rot,
                    .dE_steric = dE_steric,
                    .dE_rot_raw = dE_rot_raw,
                    .dE_rot = dE_rot,
                    .dr_rot = open.dr_rot,
                    .dV_rot = open.dV_rot,
                    .dSASA_hydro = open.dSASA_hydro,
                    .gate_score = score,
                    .n_atoms = gk.n_sc,
                };
                for (0..gk.n_sc) |k| {
                    mv.atom_indices[k] = gk.sc_atoms[k];
                    mv.rotated_coords[k] = rot_coords[k];
                }
                best_move = mv;
            }
        }

        if (best_move) |bm| {
            if (n_cand < cand_moves.len) {
                cand_moves[n_cand] = bm;
                n_cand += 1;
            } else {
                // Replace lowest-scoring slot if strictly better.
                var worst_i: usize = 0;
                for (1..cand_moves.len) |ci| {
                    if (cand_moves[ci].gate_score < cand_moves[worst_i].gate_score) worst_i = ci;
                }
                if (bm.gate_score > cand_moves[worst_i].gate_score) {
                    cand_moves[worst_i] = bm;
                }
            }
        }
    }

    if (n_cand == 0) return patch;

    // Deterministic sort of candidate gatekeepers by descending `gate_score` (tie-break: `res_idx`).
    const MoveSort = struct {
        fn lessThan(_: void, a: GatekeeperMove, b: GatekeeperMove) bool {
            if (a.gate_score != b.gate_score) return a.gate_score > b.gate_score;
            return a.res_idx < b.res_idx;
        }
    };
    std.mem.sort(GatekeeperMove, cand_moves[0..n_cand], {}, MoveSort.lessThan);

    const max_gk: usize = @min(@as(usize, params.max_gatekeepers_per_locus), 2);
    for (cand_moves[0..n_cand]) |cm| {
        if (patch.n_moves >= max_gk) break;
        // Verify mutual clash-freedom against previously selected gatekeeper in the patch.
        var mutually_clashes = false;
        for (patch.slice()) |*prev| {
            if (pairwiseSidechainClash(ctx.atoms, prev, &cm, params.clash_scale) > 2.0) {
                mutually_clashes = true;
                break;
            }
        }
        if (mutually_clashes) continue;

        patch.moves[patch.n_moves] = cm;
        patch.n_moves += 1;
        patch.total_dE_steric += cm.dE_steric;
        patch.total_dE_rot += cm.dE_rot;
        patch.total_dr_rot += cm.dr_rot;
        patch.total_dV_rot += cm.dV_rot;
        patch.total_dSASA_hydro += cm.dSASA_hydro;
    }

    // Aggregate bounded patch score in [0, 1).
    if (patch.n_moves > 0) {
        const gain = 0.45 * (patch.total_dr_rot / (patch.total_dr_rot + 1.8)) +
            0.30 * (patch.total_dV_rot / (patch.total_dV_rot + 45.0)) +
            0.25 * (patch.total_dSASA_hydro / (patch.total_dSASA_hydro + 55.0));
        patch.rotamer_score = gain * @exp(-patch.total_dE_rot / 3.0);
    }

    return patch;
}

/// Maximum intra-residue covalent bond-length error (Angstroms) between `atoms` and rotated
/// coordinates `(x_rot, y_rot, z_rot)` over all heavy-atom pairs within `res_idx`.
pub fn maxIntraResidueDistError(
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    res_idx: usize,
    x_rot: []const f64,
    y_rot: []const f64,
    z_rot: []const f64,
) f64 {
    const members = res_map.residueAtoms(res_idx);
    var max_err: f64 = 0.0;
    for (0..members.len) |i| {
        const ai = members[i];
        const pi0 = atoms.pos(ai);
        const pi1 = [3]f64{ x_rot[ai], y_rot[ai], z_rot[ai] };
        for (i + 1..members.len) |j| {
            const aj = members[j];
            // Only covalent bonds (apo distance <= 1.95 A).
            const d0 = @sqrt(distSq3(pi0, atoms.pos(aj)));
            if (d0 > 1.95) continue;
            const pj1 = [3]f64{ x_rot[aj], y_rot[aj], z_rot[aj] };
            const d1 = @sqrt(distSq3(pi1, pj1));
            const err = @abs(d1 - d0);
            if (err > max_err) max_err = err;
        }
    }
    return max_err;
}

// ===== Tests =====

test "rotamer_gate: all 14 gatekeeper specs present and exact chi1/chi2 rotation preserves bonds < 1e-12 A" {
    const alloc = std.testing.allocator;
    const expected = [_][]const u8{
        "ARG", "HIS", "LYS", "MET", "PHE", "TRP", "TYR",
        "ASP", "ASN", "GLU", "GLN", "LEU", "ILE", "VAL",
    };
    for (expected) |nm| {
        const sp = specForComp(nm);
        try std.testing.expect(sp != null);
        try std.testing.expect(sp.?.rotamers.len >= 3);
    }

    // Build an ideal PHE residue from standard covalent geometry and verify every canonical
    // rotamer lands on the exact target (chi1, chi2) with < 1e-12 A covalent bond error.
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);
    const phe_atoms = [_]struct { name: []const u8, elem: u8, pos: [3]f64 }{
        .{ .name = "N", .elem = 7, .pos = .{ 1.317, 0.962, 1.014 } },
        .{ .name = "CA", .elem = 6, .pos = .{ -0.020, 0.426, 1.300 } },
        .{ .name = "C", .elem = 6, .pos = .{ -0.109, 0.047, 2.756 } },
        .{ .name = "O", .elem = 8, .pos = .{ 0.879, -0.317, 3.346 } },
        .{ .name = "CB", .elem = 6, .pos = .{ -0.270, -0.809, 0.434 } },
        .{ .name = "CG", .elem = 6, .pos = .{ -0.181, -0.430, -1.020 } },
        .{ .name = "CD1", .elem = 6, .pos = .{ 1.031, -0.498, -1.680 } },
        .{ .name = "CD2", .elem = 6, .pos = .{ -1.314, -0.018, -1.698 } },
        .{ .name = "CE1", .elem = 6, .pos = .{ 1.112, -0.150, -3.015 } },
        .{ .name = "CE2", .elem = 6, .pos = .{ -1.231, 0.333, -3.032 } },
        .{ .name = "CZ", .elem = 6, .pos = .{ -0.018, 0.265, -3.691 } },
    };
    for (phe_atoms) |pa| {
        try b.append(alloc, .{
            .x = pa.pos[0],
            .y = pa.pos[1],
            .z = pa.pos[2],
            .vdw_radius = 1.70,
            .element = pa.elem,
            .is_polar = (pa.elem != 6),
            .atom_name = pa.name,
            .comp_id = "PHE",
            .label_asym_id = "A",
            .label_seq_id = 1,
            .auth_asym_id = "A",
            .auth_seq_id = 1,
        });
    }
    var owned = try b.toOwned(alloc);
    defer owned.deinit();
    const view = owned.view();

    var res_map = try ensemble_mod.extractResidueMap(alloc, view);
    defer res_map.deinit();

    var rctx = try RotamerContext.init(alloc, view, &res_map, .{});
    defer rctx.deinit();

    try std.testing.expectEqual(@as(usize, 1), rctx.gatekeepers.len);
    const gk = &rctx.gatekeepers[0];

    const rx = try alloc.alloc(f64, view.atomCount());
    defer alloc.free(rx);
    const ry = try alloc.alloc(f64, view.atomCount());
    defer alloc.free(ry);
    const rz = try alloc.alloc(f64, view.atomCount());
    defer alloc.free(rz);

    for (gk.spec.rotamers) |rot| {
        var out_c: [max_sidechain_atoms][3]f64 = undefined;
        rotateGatekeeperSidechain(view, gk, rot.chi1_deg, rot.chi2_deg, &out_c);
        @memcpy(rx, view.x);
        @memcpy(ry, view.y);
        @memcpy(rz, view.z);
        for (0..gk.n_sc) |k| {
            const ai = gk.sc_atoms[k];
            rx[ai] = out_c[k][0];
            ry[ai] = out_c[k][1];
            rz[ai] = out_c[k][2];
        }

        // Exact covalent bond-length preservation < 1e-12 A.
        const bond_err = maxIntraResidueDistError(view, &res_map, 0, rx, ry, rz);
        try std.testing.expect(bond_err < 1e-12);

        // Verify achieved (chi1, chi2) matches canonical target to < 1e-9 deg.
        const pN = [3]f64{ rx[gk.n_idx], ry[gk.n_idx], rz[gk.n_idx] };
        const pCA = [3]f64{ rx[gk.ca_idx], ry[gk.ca_idx], rz[gk.ca_idx] };
        const pCB = [3]f64{ rx[gk.cb_idx], ry[gk.cb_idx], rz[gk.cb_idx] };
        const pG = [3]f64{ rx[gk.gamma_idx], ry[gk.gamma_idx], rz[gk.gamma_idx] };
        const pD = [3]f64{ rx[gk.delta_idx.?], ry[gk.delta_idx.?], rz[gk.delta_idx.?] };

        const c1 = radToDeg(dihedralRad(pN, pCA, pCB, pG).?);
        const c2 = radToDeg(dihedralRad(pCA, pCB, pG, pD).?);
        try std.testing.expect(@abs(wrapDeg(c1 - rot.chi1_deg)) < 1e-9);
        try std.testing.expect(@abs(wrapDegSym180(c2 - rot.chi2_deg)) < 1e-9);
    }
}
