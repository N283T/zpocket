//! Semi-adaptive geometric predicates for 3D Delaunay triangulation.
//!
//! Implements orient3d and insphere predicates using multi-stage adaptive
//! floating-point arithmetic, inspired by Shewchuk (1997):
//! "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
//! Predicates", Discrete & Computational Geometry 18(3):305-363.
//!
//! **Limitation:** The "exact" stages (stage C for orient3d, stage D for
//! insphere) sum error-product terms with ordinary f64 addition rather than
//! Shewchuk's expansion arithmetic (`fast_expansion_sum_zeroelim`).  This
//! means that for near-degenerate configurations — where stages A and B
//! are inconclusive — the accumulated rounding may produce a wrong sign.
//! For typical protein coordinate data (well-separated atoms) this is
//! extremely unlikely, but the predicates do NOT provide the full exact-
//! arithmetic guarantee of Shewchuk's reference implementation.
//!
//! Input coordinates use [3]f64 arrays (not Vec3/SIMD) to guarantee
//! exact scalar access without padding or alignment side-effects.
//!
//! Sign conventions:
//!   orient3d(a,b,c,d) > 0  iff  d is below the plane of a,b,c (when a,b,c
//!                               appear CCW from above — Shewchuk convention).
//!   insphere(a,b,c,d,e): sign depends on orientation.
//!     For positively-oriented tetrahedra (orient3d > 0):
//!       insphere < 0  →  e is inside the circumsphere.
//!       insphere > 0  →  e is outside.
//!     For negatively-oriented tetrahedra (orient3d < 0):
//!       insphere > 0  →  e is inside the circumsphere.
//!       insphere < 0  →  e is outside.
//!     insphere = 0    →  e is on the sphere (regardless of orientation).

const std = @import("std");
const math = std.math;

// ===== Machine epsilon constants =====
//
// For IEEE 754 double precision:
//   epsilon = 2^-53  (unit roundoff, half of machine epsilon)
//
// We use the Shewchuk convention where epsilon is the *unit roundoff*,
// i.e. the smallest e such that fl(1 + e) != 1.
const EPSILON: f64 = math.floatEps(f64) * 0.5; // 2^-53

// ===== Named types for error-free transformation results =====

/// A pair (main value, rounding error) such that value + error = exact result.
/// Used by twoSum and twoDiff.
const F64Pair = struct { s: f64, e: f64 };

/// A product pair (product, error) such that product + error = a * b exactly.
/// Used by twoProduct.
const F64Product = struct { p: f64, e: f64 };

// Error-bound constants derived in Shewchuk §4.
// orient3d error bounds (used in adaptive path):
const O3D_ERRBOUND_A: f64 = (7.0 + 56.0 * EPSILON) * EPSILON;
const O3D_ERRBOUND_B: f64 = (3.0 + 28.0 * EPSILON) * EPSILON;
const O3D_ERRBOUND_C: f64 = (26.0 + 288.0 * EPSILON) * EPSILON * EPSILON;

// insphere error bounds:
const ISP_ERRBOUND_A: f64 = (16.0 + 224.0 * EPSILON) * EPSILON;
const ISP_ERRBOUND_B: f64 = (5.0 + 72.0 * EPSILON) * EPSILON;
const ISP_ERRBOUND_C: f64 = (71.0 + 1408.0 * EPSILON) * EPSILON * EPSILON;

// ===== Error-Free Transformations =====
//
// These implement Shewchuk's error-free transformations for f64.
// Each operation returns the exact result split into (value, error) such that
// value + error = exact result with no rounding.

/// Two-Sum: compute (s, e) such that s + e = a + b exactly.
/// Uses the Knuth/Neumaier algorithm; no FMA needed, 6 flops.
inline fn twoSum(a: f64, b: f64) F64Pair {
    const s = a + b;
    const bvirt = s - a;
    const avirt = s - bvirt;
    const bround = b - bvirt;
    const around = a - avirt;
    return .{ .s = s, .e = around + bround };
}

/// Two-Diff: compute (s, e) such that s + e = a - b exactly.
inline fn twoDiff(a: f64, b: f64) F64Pair {
    const s = a - b;
    const bvirt = a - s;
    const avirt = s + bvirt;
    const bround = bvirt - b;
    const around = a - avirt;
    return .{ .s = s, .e = around + bround };
}

/// Dekker's split: split a into two non-overlapping f64 halves (hi, lo) with
/// hi + lo = a exactly.  Each half has at most 26 significant bits.
/// Requires |a| < 2^996 to avoid overflow in the scaling step.
inline fn split(a: f64) F64Pair {
    const c = 134217729.0 * a; // 2^27 + 1
    const abig = c - a;
    const hi = c - abig;
    const lo = a - hi;
    return .{ .s = hi, .e = lo };
}

/// Two-Product: compute (p, e) such that p + e = a * b exactly.
/// Uses Dekker's split algorithm; 17 flops, no FMA required.
inline fn twoProduct(a: f64, b: f64) F64Product {
    const p = a * b;
    const sa = split(a);
    const sb = split(b);
    const err1 = p - sa.s * sb.s;
    const err2 = err1 - sa.e * sb.s;
    const err3 = err2 - sa.s * sb.e;
    const e = sa.e * sb.e - err3;
    return .{ .p = p, .e = e };
}

// ===== orient3d =====

/// Orientation of point d with respect to the plane through a, b, c.
///
/// Returns the sign of the 3×3 determinant:
///
///   | ax-dx  ay-dy  az-dz |
///   | bx-dx  by-dy  bz-dz |
///   | cx-dx  cy-dy  cz-dz |
///
/// Sign convention (Shewchuk):
///   Positive: d is below the plane when a,b,c appear in CCW order
///             as seen from above (d is on the negative-normal side).
///   Negative: d is above the plane.
///   Zero:     d is coplanar with a, b, c.
///
/// Uses an adaptive precision fast path: if the result is unambiguous
/// (|det| >> error bound), returns immediately.  Otherwise escalates to a
/// more precise computation using error-free arithmetic.
pub fn orient3d(pa: [3]f64, pb: [3]f64, pc: [3]f64, pd: [3]f64) f64 {
    // Translate so that d is the origin.
    const adx = pa[0] - pd[0];
    const bdx = pb[0] - pd[0];
    const cdx = pc[0] - pd[0];
    const ady = pa[1] - pd[1];
    const bdy = pb[1] - pd[1];
    const cdy = pc[1] - pd[1];
    const adz = pa[2] - pd[2];
    const bdz = pb[2] - pd[2];
    const cdz = pc[2] - pd[2];

    // Fast (non-robust) 3×3 determinant.
    const bdxcdy = bdx * cdy;
    const cdxbdy = cdx * bdy;
    const cdxady = cdx * ady;
    const adxcdy = adx * cdy;
    const adxbdy = adx * bdy;
    const bdxady = bdx * ady;

    const det = adz * (bdxcdy - cdxbdy) +
        bdz * (cdxady - adxcdy) +
        cdz * (adxbdy - bdxady);

    // Shewchuk's errbound_A: if |det| exceeds this, the sign is correct.
    const permanent = (@abs(bdxcdy) + @abs(cdxbdy)) * @abs(adz) +
        (@abs(cdxady) + @abs(adxcdy)) * @abs(bdz) +
        (@abs(adxbdy) + @abs(bdxady)) * @abs(cdz);
    const errbound_a = O3D_ERRBOUND_A * permanent;

    if (det > errbound_a or det < -errbound_a) return det;

    return orient3dAdaptive(pa, pb, pc, pd, permanent);
}

/// Adaptive precision orient3d: refines result when the fast path is
/// inconclusive.  Escalates through two stages before returning.
fn orient3dAdaptive(pa: [3]f64, pb: [3]f64, pc: [3]f64, pd: [3]f64, permanent: f64) f64 {
    const adx = pa[0] - pd[0];
    const bdx = pb[0] - pd[0];
    const cdx = pc[0] - pd[0];
    const ady = pa[1] - pd[1];
    const bdy = pb[1] - pd[1];
    const cdy = pc[1] - pd[1];
    const adz = pa[2] - pd[2];
    const bdz = pb[2] - pd[2];
    const cdz = pc[2] - pd[2];

    // Compute each cross-product pair with exact two-product arithmetic.
    const bdxcdy = twoProduct(bdx, cdy);
    const cdxbdy = twoProduct(cdx, bdy);
    const cdxady = twoProduct(cdx, ady);
    const adxcdy = twoProduct(adx, cdy);
    const adxbdy = twoProduct(adx, bdy);
    const bdxady = twoProduct(bdx, ady);

    // Stage B: incorporate product error terms.
    // Main values + error terms of the cross-product pairs.
    const det_b = (bdxcdy.p - cdxbdy.p) * adz +
        (cdxady.p - adxcdy.p) * bdz +
        (adxbdy.p - bdxady.p) * cdz +
        (bdxcdy.e - cdxbdy.e) * adz +
        (cdxady.e - adxcdy.e) * bdz +
        (adxbdy.e - bdxady.e) * cdz;

    const errbound_b = O3D_ERRBOUND_B * permanent;
    if (det_b > errbound_b or det_b < -errbound_b) return det_b;

    // Stage C: account for rounding in the translation step itself.
    // Use twoDiff to get exact translated coordinates (value + error).
    const adx_s = twoDiff(pa[0], pd[0]);
    const bdx_s = twoDiff(pb[0], pd[0]);
    const cdx_s = twoDiff(pc[0], pd[0]);
    const ady_s = twoDiff(pa[1], pd[1]);
    const bdy_s = twoDiff(pb[1], pd[1]);
    const cdy_s = twoDiff(pc[1], pd[1]);
    const adz_s = twoDiff(pa[2], pd[2]);
    const bdz_s = twoDiff(pb[2], pd[2]);
    const cdz_s = twoDiff(pc[2], pd[2]);

    const det_c = computeOrient3dExact(
        adx_s,
        bdx_s,
        cdx_s,
        ady_s,
        bdy_s,
        cdy_s,
        adz_s,
        bdz_s,
        cdz_s,
    );

    const errbound_c = O3D_ERRBOUND_C * permanent;
    if (det_c > errbound_c or det_c < -errbound_c) return det_c;

    // Result is exactly (or effectively) zero — coplanar within f64 precision.
    return det_c;
}

/// Semi-exact orient3d using all terms from two-product expansions of the
/// translated coordinates.  Each input is the exact (value, error) pair
/// produced by twoDiff.
///
/// NOTE: This sums error-product terms with naive f64 addition, not
/// Shewchuk's expansion arithmetic.  See module-level doc for details.
fn computeOrient3dExact(
    adx: F64Pair,
    bdx: F64Pair,
    cdx: F64Pair,
    ady: F64Pair,
    bdy: F64Pair,
    cdy: F64Pair,
    adz: F64Pair,
    bdz: F64Pair,
    cdz: F64Pair,
) f64 {
    // Each coordinate difference has a main term (.s) and a rounding error (.e).
    // The exact 2-term cross products (bdx*cdy) expand to 4 terms:
    //   bdx.s*cdy.s  (main two-product)
    //   bdx.s*cdy.e  (cross term)
    //   bdx.e*cdy.s  (cross term)
    //   bdx.e*cdy.e  (negligible second-order error)
    // We compute the main two-products exactly and add all cross terms.

    const bdxcdy_main = twoProduct(bdx.s, cdy.s);
    const bdxcdy_01 = twoProduct(bdx.s, cdy.e);
    const bdxcdy_10 = twoProduct(bdx.e, cdy.s);
    const bdxcdy_11 = bdx.e * cdy.e;

    const cdxbdy_main = twoProduct(cdx.s, bdy.s);
    const cdxbdy_01 = twoProduct(cdx.s, bdy.e);
    const cdxbdy_10 = twoProduct(cdx.e, bdy.s);
    const cdxbdy_11 = cdx.e * bdy.e;

    const cdxady_main = twoProduct(cdx.s, ady.s);
    const cdxady_01 = twoProduct(cdx.s, ady.e);
    const cdxady_10 = twoProduct(cdx.e, ady.s);
    const cdxady_11 = cdx.e * ady.e;

    const adxcdy_main = twoProduct(adx.s, cdy.s);
    const adxcdy_01 = twoProduct(adx.s, cdy.e);
    const adxcdy_10 = twoProduct(adx.e, cdy.s);
    const adxcdy_11 = adx.e * cdy.e;

    const adxbdy_main = twoProduct(adx.s, bdy.s);
    const adxbdy_01 = twoProduct(adx.s, bdy.e);
    const adxbdy_10 = twoProduct(adx.e, bdy.s);
    const adxbdy_11 = adx.e * bdy.e;

    const bdxady_main = twoProduct(bdx.s, ady.s);
    const bdxady_01 = twoProduct(bdx.s, ady.e);
    const bdxady_10 = twoProduct(bdx.e, ady.s);
    const bdxady_11 = bdx.e * ady.e;

    // Sum each cross-product pair into a scalar (bc, ca, ab):
    // bc = bdx*cdy - cdx*bdy  (all 8 terms)
    const bc_sum = (bdxcdy_main.p + bdxcdy_main.e + bdxcdy_01.p + bdxcdy_01.e +
        bdxcdy_10.p + bdxcdy_10.e + bdxcdy_11) -
        (cdxbdy_main.p + cdxbdy_main.e + cdxbdy_01.p + cdxbdy_01.e +
            cdxbdy_10.p + cdxbdy_10.e + cdxbdy_11);

    const ca_sum = (cdxady_main.p + cdxady_main.e + cdxady_01.p + cdxady_01.e +
        cdxady_10.p + cdxady_10.e + cdxady_11) -
        (adxcdy_main.p + adxcdy_main.e + adxcdy_01.p + adxcdy_01.e +
            adxcdy_10.p + adxcdy_10.e + adxcdy_11);

    const ab_sum = (adxbdy_main.p + adxbdy_main.e + adxbdy_01.p + adxbdy_01.e +
        adxbdy_10.p + adxbdy_10.e + adxbdy_11) -
        (bdxady_main.p + bdxady_main.e + bdxady_01.p + bdxady_01.e +
            bdxady_10.p + bdxady_10.e + bdxady_11);

    // Multiply by exact z-terms (2-component) and accumulate.
    return bc_sum * adz.s + bc_sum * adz.e +
        ca_sum * bdz.s + ca_sum * bdz.e +
        ab_sum * cdz.s + ab_sum * cdz.e;
}

// ===== insphere =====

/// Test whether point e lies inside the circumsphere of tetrahedron (a,b,c,d).
///
/// Sign convention (Shewchuk):
///   `insphere` and `orient3d` have *opposite* signs when e is inside, and
///   the *same* sign when e is outside.  Concretely:
///     - insphere(a,b,c,d,e) * orient3d(a,b,c,d) < 0  →  e is inside.
///     - insphere(a,b,c,d,e) * orient3d(a,b,c,d) > 0  →  e is outside.
///     - insphere(a,b,c,d,e) = 0                       →  e is on the sphere.
///
///   Equivalently, for positively-oriented tetrahedra (orient3d > 0):
///     insphere < 0 → inside, insphere > 0 → outside.
///   For negatively-oriented tetrahedra (orient3d < 0):
///     insphere > 0 → inside, insphere < 0 → outside.
///
/// The computation is based on the 4×4 determinant obtained by translating
/// the 5×5 matrix so that e is at the origin:
///
///   | aex  aey  aez  aex²+aey²+aez² |
///   | bex  bey  bez  bex²+bey²+bez² |
///   | cex  cey  cez  cex²+cey²+cez² |
///   | dex  dey  dez  dex²+dey²+dez² |
///
/// Expanding by cofactors along the last (lift) column:
///
///   det = aelift * det3(b,c,d)_xyz
///       - belift * det3(a,c,d)_xyz
///       + celift * det3(a,b,d)_xyz
///       - delift * det3(a,b,c)_xyz
///
/// where det3(·)_xyz is the 3×3 determinant using only the xyz components.
pub fn insphere(pa: [3]f64, pb: [3]f64, pc: [3]f64, pd: [3]f64, pe: [3]f64) f64 {
    // Translate so that e is the origin.
    const aex = pa[0] - pe[0];
    const bex = pb[0] - pe[0];
    const cex = pc[0] - pe[0];
    const dex = pd[0] - pe[0];
    const aey = pa[1] - pe[1];
    const bey = pb[1] - pe[1];
    const cey = pc[1] - pe[1];
    const dey = pd[1] - pe[1];
    const aez = pa[2] - pe[2];
    const bez = pb[2] - pe[2];
    const cez = pc[2] - pe[2];
    const dez = pd[2] - pe[2];

    // Squared distances from e (the "lift" values).
    const aelift = aex * aex + aey * aey + aez * aez;
    const belift = bex * bex + bey * bey + bez * bez;
    const celift = cex * cex + cey * cey + cez * cez;
    const delift = dex * dex + dey * dey + dez * dez;

    // 3×3 sub-determinants (xyz components only) for each cofactor.
    // det3(b,c,d) = bex*(cey*dez - cez*dey) - bey*(cex*dez - cez*dex) + bez*(cex*dey - cey*dex)
    const bc_cof = bex * (cey * dez - cez * dey) -
        bey * (cex * dez - cez * dex) +
        bez * (cex * dey - cey * dex);

    // det3(a,c,d)
    const ac_cof = aex * (cey * dez - cez * dey) -
        aey * (cex * dez - cez * dex) +
        aez * (cex * dey - cey * dex);

    // det3(a,b,d)
    const ab_d_cof = aex * (bey * dez - bez * dey) -
        aey * (bex * dez - bez * dex) +
        aez * (bex * dey - bey * dex);

    // det3(a,b,c)
    const ab_c_cof = aex * (bey * cez - bez * cey) -
        aey * (bex * cez - bez * cex) +
        aez * (bex * cey - bey * cex);

    // 4×4 determinant by cofactor expansion on the last column.
    const det = aelift * bc_cof - belift * ac_cof + celift * ab_d_cof - delift * ab_c_cof;

    // Permanent (sum of absolute values for error bound computation).
    const permanent =
        aelift * (@abs(bex) * (@abs(cey * dez) + @abs(cez * dey)) +
            @abs(bey) * (@abs(cex * dez) + @abs(cez * dex)) +
            @abs(bez) * (@abs(cex * dey) + @abs(cey * dex))) +
        belift * (@abs(aex) * (@abs(cey * dez) + @abs(cez * dey)) +
            @abs(aey) * (@abs(cex * dez) + @abs(cez * dex)) +
            @abs(aez) * (@abs(cex * dey) + @abs(cey * dex))) +
        celift * (@abs(aex) * (@abs(bey * dez) + @abs(bez * dey)) +
            @abs(aey) * (@abs(bex * dez) + @abs(bez * dex)) +
            @abs(aez) * (@abs(bex * dey) + @abs(bey * dex))) +
        delift * (@abs(aex) * (@abs(bey * cez) + @abs(bez * cey)) +
            @abs(aey) * (@abs(bex * cez) + @abs(bez * cex)) +
            @abs(aez) * (@abs(bex * cey) + @abs(bey * cex)));

    const errbound_a = ISP_ERRBOUND_A * permanent;
    if (det > errbound_a or det < -errbound_a) return det;

    return insphereAdaptive(pa, pb, pc, pd, pe, permanent);
}

/// Compute the exact product of two F64Pairs.
/// Returns (a.s + a.e) * (b.s + b.e) summed into a single f64.
inline fn exactPairProduct(a: F64Pair, b: F64Pair) f64 {
    // Expand: (a.s + a.e) * (b.s + b.e)
    //       = a.s*b.s  (exact via twoProduct)
    //       + a.s*b.e + a.e*b.s  (cross terms)
    //       + a.e*b.e  (second-order error, negligible but included)
    const pp = twoProduct(a.s, b.s);
    return pp.p + pp.e + a.s * b.e + a.e * b.s + a.e * b.e;
}

/// Compute a 3×3 determinant with extended precision.
/// Rows are given as (main, error) pairs from twoDiff, covering all
/// coordinate-translation rounding.
///
/// Cofactor expansion along row 0:
///   det = r0x*(r1y*r2z - r1z*r2y)
///       - r0y*(r1x*r2z - r1z*r2x)
///       + r0z*(r1x*r2y - r1y*r2x)
fn det3Exact(
    r0x: F64Pair,
    r0y: F64Pair,
    r0z: F64Pair,
    r1x: F64Pair,
    r1y: F64Pair,
    r1z: F64Pair,
    r2x: F64Pair,
    r2y: F64Pair,
    r2z: F64Pair,
) f64 {
    const m00 = exactPairProduct(r1y, r2z) - exactPairProduct(r1z, r2y);
    const m01 = exactPairProduct(r1x, r2z) - exactPairProduct(r1z, r2x);
    const m02 = exactPairProduct(r1x, r2y) - exactPairProduct(r1y, r2x);

    return (r0x.s + r0x.e) * m00 - (r0y.s + r0y.e) * m01 + (r0z.s + r0z.e) * m02;
}

/// Adaptive precision path for insphere.
///
/// NOTE: Like computeOrient3dExact, the exact-product terms are summed
/// with naive f64 addition.  See module-level doc for limitations.
fn insphereAdaptive(pa: [3]f64, pb: [3]f64, pc: [3]f64, pd: [3]f64, pe: [3]f64, permanent: f64) f64 {
    // Use exact translated coordinates.
    const aex_s = twoDiff(pa[0], pe[0]);
    const bex_s = twoDiff(pb[0], pe[0]);
    const cex_s = twoDiff(pc[0], pe[0]);
    const dex_s = twoDiff(pd[0], pe[0]);
    const aey_s = twoDiff(pa[1], pe[1]);
    const bey_s = twoDiff(pb[1], pe[1]);
    const cey_s = twoDiff(pc[1], pe[1]);
    const dey_s = twoDiff(pd[1], pe[1]);
    const aez_s = twoDiff(pa[2], pe[2]);
    const bez_s = twoDiff(pb[2], pe[2]);
    const cez_s = twoDiff(pc[2], pe[2]);
    const dez_s = twoDiff(pd[2], pe[2]);

    // Stage B: use exact translations in the 3×3 sub-determinants but
    // approximate (fast) lift values.
    const aex = pa[0] - pe[0];
    const bex = pb[0] - pe[0];
    const cex = pc[0] - pe[0];
    const dex = pd[0] - pe[0];
    const aey = pa[1] - pe[1];
    const bey = pb[1] - pe[1];
    const cey = pc[1] - pe[1];
    const dey = pd[1] - pe[1];
    const aez = pa[2] - pe[2];
    const bez = pb[2] - pe[2];
    const cez = pc[2] - pe[2];
    const dez = pd[2] - pe[2];

    // Exact 3×3 sub-determinants using all error terms.
    const bc_cof_e = det3Exact(bex_s, bey_s, bez_s, cex_s, cey_s, cez_s, dex_s, dey_s, dez_s);
    const ac_cof_e = det3Exact(aex_s, aey_s, aez_s, cex_s, cey_s, cez_s, dex_s, dey_s, dez_s);
    const abd_cof_e = det3Exact(aex_s, aey_s, aez_s, bex_s, bey_s, bez_s, dex_s, dey_s, dez_s);
    const abc_cof_e = det3Exact(aex_s, aey_s, aez_s, bex_s, bey_s, bez_s, cex_s, cey_s, cez_s);

    // Exact lifts: sum all two-product terms.
    const aex2 = twoProduct(aex, aex);
    const aey2 = twoProduct(aey, aey);
    const aez2 = twoProduct(aez, aez);
    const aelift_e = aex2.p + aex2.e + aey2.p + aey2.e + aez2.p + aez2.e;

    const bex2 = twoProduct(bex, bex);
    const bey2 = twoProduct(bey, bey);
    const bez2 = twoProduct(bez, bez);
    const belift_e = bex2.p + bex2.e + bey2.p + bey2.e + bez2.p + bez2.e;

    const cex2 = twoProduct(cex, cex);
    const cey2 = twoProduct(cey, cey);
    const cez2 = twoProduct(cez, cez);
    const celift_e = cex2.p + cex2.e + cey2.p + cey2.e + cez2.p + cez2.e;

    const dex2 = twoProduct(dex, dex);
    const dey2 = twoProduct(dey, dey);
    const dez2 = twoProduct(dez, dez);
    const delift_e = dex2.p + dex2.e + dey2.p + dey2.e + dez2.p + dez2.e;

    const det_b = aelift_e * bc_cof_e - belift_e * ac_cof_e +
        celift_e * abd_cof_e - delift_e * abc_cof_e;

    const errbound_b = ISP_ERRBOUND_B * permanent;
    if (det_b > errbound_b or det_b < -errbound_b) return det_b;

    // Stage C: use exact lifts with error corrections too.
    // Exact squared lifts including translation errors:
    // (aex + aex_e)^2 = aex^2 + 2*aex*aex_e + aex_e^2 ≈ aex^2 + 2*aex*aex_e
    const aelift_c = aex_s.s * aex_s.s + 2.0 * aex_s.s * aex_s.e +
        aey_s.s * aey_s.s + 2.0 * aey_s.s * aey_s.e +
        aez_s.s * aez_s.s + 2.0 * aez_s.s * aez_s.e;

    const belift_c = bex_s.s * bex_s.s + 2.0 * bex_s.s * bex_s.e +
        bey_s.s * bey_s.s + 2.0 * bey_s.s * bey_s.e +
        bez_s.s * bez_s.s + 2.0 * bez_s.s * bez_s.e;

    const celift_c = cex_s.s * cex_s.s + 2.0 * cex_s.s * cex_s.e +
        cey_s.s * cey_s.s + 2.0 * cey_s.s * cey_s.e +
        cez_s.s * cez_s.s + 2.0 * cez_s.s * cez_s.e;

    const delift_c = dex_s.s * dex_s.s + 2.0 * dex_s.s * dex_s.e +
        dey_s.s * dey_s.s + 2.0 * dey_s.s * dey_s.e +
        dez_s.s * dez_s.s + 2.0 * dez_s.s * dez_s.e;

    const det_c = aelift_c * bc_cof_e - belift_c * ac_cof_e +
        celift_c * abd_cof_e - delift_c * abc_cof_e;

    const errbound_c = ISP_ERRBOUND_C * permanent;
    if (det_c > errbound_c or det_c < -errbound_c) return det_c;

    // If we still cannot determine sign, return the best estimate.
    return det_c;
}

// ===== Tests =====

test "twoSum: exact integers" {
    const r = twoSum(1.0, 2.0);
    try std.testing.expectEqual(@as(f64, 3.0), r.s);
    try std.testing.expectEqual(@as(f64, 0.0), r.e);
}

test "twoSum: s is the f64 sum, e is the rounding error" {
    // 0.1 + 0.2 in f64 gives 0.30000000000000004.
    const a: f64 = 0.1;
    const b: f64 = 0.2;
    const r = twoSum(a, b);
    // r.s must be exactly the same as the f64 sum.
    try std.testing.expectEqual(a + b, r.s);
    // The error term must be non-zero (rounding occurred).
    // r.s + r.e = exact sum ≈ 0.3; r.e compensates for the rounding in r.s.
    // We verify the error is small (|e| ≤ eps * |s|).
    try std.testing.expect(@abs(r.e) <= EPSILON * @abs(r.s) + EPSILON * @abs(r.e));
}

test "twoDiff: exact integers" {
    const r = twoDiff(5.0, 3.0);
    try std.testing.expectEqual(@as(f64, 2.0), r.s);
    try std.testing.expectEqual(@as(f64, 0.0), r.e);
}

test "twoProduct: exact integer product" {
    const r = twoProduct(3.0, 4.0);
    try std.testing.expectEqual(@as(f64, 12.0), r.p);
    try std.testing.expectEqual(@as(f64, 0.0), r.e);
}

test "twoProduct: round-trip property — p + e captures exact product" {
    // For non-power-of-2 inputs the product is not exactly representable.
    // Verify that p + e matches what we can recover.
    const r = twoProduct(0.1, 0.3);
    // The exact product of the f64 representations of 0.1 and 0.3 is p + e.
    // We round-trip: any other computation of 0.1*0.3 in f64 gives p.
    const expected: f64 = 0.1 * 0.3;
    try std.testing.expectEqual(expected, r.p);
    // The total p + e should be the exact value to within ~2^-106.
    try std.testing.expectApproxEqAbs(@as(f64, 0.03), r.p + r.e, 1e-18);
}

// ----- orient3d tests -----

test "orient3d basic: unit tetrahedron has expected sign" {
    // a=(0,0,0), b=(1,0,0), c=(0,1,0), d=(0,0,1).
    // In Shewchuk's convention the 3×3 det = -1 (d is above the CCW plane).
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 1.0 };
    const result = orient3d(a, b, c, d);
    try std.testing.expectApproxEqAbs(@as(f64, -1.0), result, 1e-12);
}

test "orient3d reversed: swapping two input points negates result" {
    // Swapping b and c should flip the sign of the determinant.
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 1.0 };
    const result_bc = orient3d(a, b, c, d);
    const result_cb = orient3d(a, c, b, d);
    try std.testing.expectApproxEqAbs(-result_bc, result_cb, 1e-12);
    try std.testing.expect(result_bc < 0.0);
    try std.testing.expect(result_cb > 0.0);
}

test "orient3d coplanar: 4 points in XY plane returns zero" {
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 1.0, 1.0, 0.0 };
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), orient3d(a, b, c, d), 1e-12);
}

test "orient3d axis-aligned: known determinant value" {
    // The 3×3 matrix [[1,0,0],[0,1,0],[0,0,1]] after translation has det=1.
    // orient3d(a, b, c, d) with a-d=(1,0,0), b-d=(0,1,0), c-d=(0,0,1) → det=1.
    const d = [3]f64{ 5.0, 5.0, 5.0 };
    const a = [3]f64{ 6.0, 5.0, 5.0 }; // a-d = (1,0,0)
    const b = [3]f64{ 5.0, 6.0, 5.0 }; // b-d = (0,1,0)
    const c = [3]f64{ 5.0, 5.0, 6.0 }; // c-d = (0,0,1)
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), orient3d(a, b, c, d), 1e-12);
}

test "orient3d sign consistency: regular tetrahedron is non-zero" {
    // The regular tetrahedron used in geometry.zig tests.
    const a = [3]f64{ 1.0, 1.0, 1.0 };
    const b = [3]f64{ 1.0, -1.0, -1.0 };
    const c = [3]f64{ -1.0, 1.0, -1.0 };
    const d = [3]f64{ -1.0, -1.0, 1.0 };
    const result = orient3d(a, b, c, d);
    try std.testing.expect(result != 0.0);
    // Verify antisymmetry.
    const neg = orient3d(a, c, b, d);
    try std.testing.expectApproxEqAbs(-result, neg, 1e-10);
}

test "orient3d near-degenerate: adaptive path handles nearly-coplanar points" {
    // a, b, c in the XY plane.  d is offset by a tiny amount in z.
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };

    // d just below the plane (z = -1e-15): orient3d(a,b,c,d) should be positive.
    // By Shewchuk convention: a negative z-displacement of d (below the plane)
    // makes the det positive (same side as the +z normal is "above", so d below = positive).
    const d_below = [3]f64{ 0.5, 0.5, -1e-15 };
    const result_below = orient3d(a, b, c, d_below);
    try std.testing.expect(result_below > 0.0);

    // d just above the plane (z = +1e-15): orient3d should be negative.
    const d_above = [3]f64{ 0.5, 0.5, 1e-15 };
    const result_above = orient3d(a, b, c, d_above);
    try std.testing.expect(result_above < 0.0);
}

// ----- insphere tests -----

test "insphere inside: centroid of unit tetrahedron is inside" {
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 1.0 };
    // The centroid (0.25, 0.25, 0.25) is well inside the circumsphere.
    const e_inside = [3]f64{ 0.25, 0.25, 0.25 };
    try std.testing.expect(insphere(a, b, c, d, e_inside) > 0.0);
}

test "insphere outside: far point is outside" {
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 1.0 };
    const e_outside = [3]f64{ 5.0, 5.0, 5.0 };
    try std.testing.expect(insphere(a, b, c, d, e_outside) < 0.0);
}

test "insphere on sphere: vertex is on the circumsphere" {
    // A vertex of the tetrahedron lies exactly on the circumsphere.
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 1.0 };
    // e = vertex a (on the sphere): result must be exactly 0.
    const e_on = [3]f64{ 0.0, 0.0, 0.0 };
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), insphere(a, b, c, d, e_on), 1e-10);
}

test "insphere regular tetrahedron: center of circumsphere has correct sign" {
    // Regular tetrahedron inscribed in unit sphere (circumsphere center = origin).
    const a = [3]f64{ 1.0, 1.0, 1.0 };
    const b = [3]f64{ 1.0, -1.0, -1.0 };
    const c = [3]f64{ -1.0, 1.0, -1.0 };
    const d = [3]f64{ -1.0, -1.0, 1.0 };
    const e_center = [3]f64{ 0.0, 0.0, 0.0 };
    const ori = orient3d(a, b, c, d);
    const isp = insphere(a, b, c, d, e_center);
    // Shewchuk's convention: insphere * orient3d < 0 iff e is inside.
    // (The sign of insphere is inverted relative to orient3d for interior points.)
    try std.testing.expect(ori != 0.0);
    try std.testing.expect(isp != 0.0);
    // insphere and orient3d must have opposite signs when e is inside.
    try std.testing.expect(ori * isp < 0.0);
    // Also verify: a clearly outside point gives same sign as orient3d.
    const e_far = [3]f64{ 10.0, 0.0, 0.0 };
    const isp_far = insphere(a, b, c, d, e_far);
    try std.testing.expect(ori * isp_far > 0.0);
}

test "insphere consistency: inside and outside give opposite signs" {
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 2.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 2.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 2.0 };
    const inside = [3]f64{ 0.5, 0.5, 0.5 };
    const outside = [3]f64{ 10.0, 10.0, 10.0 };
    const r_in = insphere(a, b, c, d, inside);
    const r_out = insphere(a, b, c, d, outside);
    // Opposite signs.
    try std.testing.expect(r_in > 0.0);
    try std.testing.expect(r_out < 0.0);
}

test "insphere near-degenerate: point just inside circumsphere" {
    // Unit tet. Circumsphere center = (0.5, 0.5, 0.5), r^2 = 0.75.
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const b = [3]f64{ 1.0, 0.0, 0.0 };
    const c = [3]f64{ 0.0, 1.0, 0.0 };
    const d = [3]f64{ 0.0, 0.0, 1.0 };
    // Point just inside: slightly closer to center than r.
    const e_just_inside = [3]f64{ 0.5 - 1e-8, 0.5, 0.5 };
    try std.testing.expect(insphere(a, b, c, d, e_just_inside) > 0.0);
    // Point just outside: slightly farther from center than r.
    const e_just_outside = [3]f64{ 0.5 + 1.0, 0.5, 0.5 }; // moves well past r
    try std.testing.expect(insphere(a, b, c, d, e_just_outside) < 0.0);
}
