// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! Bivariate Bernstein tools and the convexity certificate of a G1 fill (the fork's
//! `sm_SbT*`, `sm_SbFundamentals`, `sm_SbAffinePatch`, `sm_SbAffineFundamentals`,
//! `sm_SbSurface`, `sm_SbCertifiedConvex`; tangency-labs/smlib 590a7f3, 08d4b02, f1d81f4;
//! smlib#104).
//!
//! Deviations: `sm_SbTNonneg` recurses to its `depth` argument (at most
//! [`super::graph::GRAPH_DEPTH`] from its callers), the fork's own bound.
//! `std::min_element` is the first least coefficient by `<`, as the fork's.
//! `sm_SbTMulFast`'s binomials are read from a table ([`Binomials`]) built by the same
//! function, a factor shared by many products is scaled by them once ([`t_scaled`]), and
//! `sm_SbTDet4`'s minors of rows that recur are taken once ([`det4_minors`]): the same
//! operations on the same values in the same order, so the same bits, without evaluating
//! two binomials per coefficient of every factor and product.

use super::{
    binomial, corner_step, el, el_mut, el_ref, euclid, past_table, smax, tensor_elevate, Face, Net,
    Tensor,
};
use crate::error::blend::CornerStep;
use crate::error::Result;
use crate::math::Vec3;
use crate::nurbs::b_spline_curve::KnotType;
use crate::nurbs::b_spline_surface::{BSplineSurface, BSplineSurfaceForm, CanonicalSurfaceData};

/// `sm_SbTMake`: the zero polynomial of degree `(p, q)`.
pub(super) fn t_make(p: usize, q: usize) -> Tensor {
    Tensor {
        p,
        q,
        c: vec![0.0; (p + 1) * (q + 1)],
    }
}

/// `sm_SbTAxpy`: `a + s b`, both raised to the larger degrees.
pub(super) fn t_axpy(a: &Tensor, s: f64, b: &Tensor) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `smos_Max` on sizes.
fn smax_usize(a: usize, b: usize) -> usize {
    if a > b {
        a
    } else {
        b
    }
}

/// `sm_SbTDu`.
pub(super) fn t_du(a: &Tensor) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbTDv`.
pub(super) fn t_dv(a: &Tensor) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbTSplit`: the halves at `u = 1/2` (`dir` 0) or `v = 1/2` (`dir` 1), by de
/// Casteljau.
pub(super) fn t_split(a: &Tensor, dir: u8) -> Result<(Tensor, Tensor)> { panic!("not supported in this build (Molding)") }

/// `sm_SbTPieces`: the pieces of `a` after `levels` halvings each way, in a fixed order.
pub(super) fn t_pieces(a: &Tensor, levels: usize) -> Result<Vec<Tensor>> { panic!("not supported in this build (Molding)") }

/// The binomial coefficients `C(n, i)` for `i` in `0 ..= n`, each as [`binomial`] gives it,
/// kept per `n` once asked: the products' scalings read them per coefficient.
#[derive(Debug, Default)]
pub(super) struct Binomials {
    rows: Vec<Vec<f64>>,
    /// The [`binomial`] evaluations made (the work the table saves is counted, never timed).
    evaluations: usize,
}

impl Binomials {
    /// The row `C(n, 0 ..= n)`.
    fn row(&mut self, n: usize) -> Result<&[f64]> { panic!("not supported in this build (Molding)") }
}

/// A polynomial's coefficients scaled by their binomials, `c[i, j] C(p, i) C(q, j)`, as
/// [`t_mul_fast`] scales its factors: a factor used in many products is scaled once.
pub(super) struct ScaledTensor {
    p: usize,
    q: usize,
    c: Vec<f64>,
}

/// `a`'s coefficients scaled by their binomials (`sm_SbTMulFast`'s first step).
pub(super) fn t_scaled(a: &Tensor, binomials: &mut Binomials) -> Result<ScaledTensor> { panic!("not supported in this build (Molding)") }

/// Row `i` of coefficients `c` stored `width` to a row.
fn row(c: &[f64], i: usize, width: usize) -> Result<&[f64]> {
    let start = i * width;
    c.get(start..start + width).ok_or_else(past_table)
}

/// The product of two scaled polynomials, convolved and unscaled (`sm_SbTMulFast`'s
/// second and third steps): the same operations, in the same order, as [`t_mul_fast`].
pub(super) fn t_mul_scaled(
    a: &ScaledTensor,
    b: &ScaledTensor,
    binomials: &mut Binomials,
) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbTMulFast`: `a b`, as `sm_SbTMul` but the binomials taken once: the coefficients
/// scaled by them, convolved, and unscaled.
pub(super) fn t_mul_fast(a: &Tensor, b: &Tensor) -> Result<Tensor> {
    t_mul_with(a, b, &mut Binomials::default())
}

/// [`t_mul_fast`] with its binomials from `binomials`.
fn t_mul_with(a: &Tensor, b: &Tensor, binomials: &mut Binomials) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbTDet3`: the determinant of a 3 x 3 matrix of polynomials.
pub(super) fn t_det3(m: [[&Tensor; 3]; 3]) -> Result<Tensor> {
    t_det3_with(m, &mut Binomials::default())
}

/// [`t_det3`] with its binomials from `binomials`.
fn t_det3_with(m: [[&Tensor; 3]; 3], binomials: &mut Binomials) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbTNonneg`: whether `a >= -eps` on the whole square, certified: 1 (every coefficient
/// of each piece `>= -eps`, halving each way up to `depth` times), 0 (a corner of a piece, a
/// value of `a`, below `-eps`), -1 (undecided at that depth).
pub(super) fn t_nonneg(a: &Tensor, eps: f64, depth: usize) -> Result<i32> { panic!("not supported in this build (Molding)") }

/// `sm_SbTScale`: the largest coefficient's size.
pub(super) fn t_scale(a: &Tensor) -> f64 {
    let mut d = 0.0;
    for &x in &a.c {
        d = smax(d, x.abs());
    }
    d
}

/// The four components of a net as polynomials, and their first and second derivatives:
/// `h`, `hu`, `hv`, `huu`, `huv`, `hvv`, and `(e, 0)` as constants.
struct Rows {
    h: [Tensor; 4],
    hu: [Tensor; 4],
    hv: [Tensor; 4],
    hx: [[Tensor; 4]; 3],
    one: [Tensor; 4],
}

fn rows_of(net: &Net, e: Vec3) -> Result<Rows> { panic!("not supported in this build (Molding)") }

/// The 3 x 3 minor of rows `rows` without column `c`.
pub(super) fn minor_without<'a>(
    rows: [&'a [Tensor; 4]; 3],
    c: usize,
) -> Result<[[&'a Tensor; 3]; 3]> { panic!("not supported in this build (Molding)") }

/// `sm_SbTDet4`'s minors: the 3 x 3 minors of the first three rows `rows` of a 4 x 4 matrix
/// of polynomials, column `c` struck out in minor `c`.
fn det4_minors(rows: [&[Tensor; 4]; 3], binomials: &mut Binomials) -> Result<[Tensor; 4]> { panic!("not supported in this build (Molding)") }

/// `sm_SbTDet4`: the determinant along its last row `last`, from the minors of its other
/// rows ([`det4_minors`]): a determinant whose first three rows recur takes their minors
/// once.
fn t_det4_along(
    last: &[Tensor; 4],
    minors: &[Tensor; 4],
    binomials: &mut Binomials,
) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbFundamentals`: a homogeneous net's `(x w, y w, z w, w)` curvature determinants:
/// `l = det(H, Hu, Hv, Huu)`, `m = det(H, Hu, Hv, Huv)`, `n = det(H, Hu, Hv, Hvv)` (each
/// `-w^4 (Pu x Pv) . P..` for `P = H / w`) and `o = det(H, Hu, Hv, (e, 0))`
/// (`-w^3 (Pu x Pv) . e`).
pub(super) fn fundamentals(net: &Net, e: Vec3) -> Result<[Tensor; 4]> { panic!("not supported in this build (Molding)") }

/// `sm_SbAffinePatch`: a patch whose control points move only along one direction e,
/// linearly in the unknowns: its net is `base + sum_j y_j Z_j (e, 0)`, `Z_j` (`z`, of the
/// net's degrees) for the unknowns `index`. Its projection along e (and its weights) never
/// moves.
#[derive(Debug, Clone, Default)]
pub(super) struct AffinePatch {
    /// `m_sBase`.
    pub base: Net,
    /// `m_vIndex`.
    pub index: Vec<usize>,
    /// `m_vZ`.
    pub z: Vec<Tensor>,
}

/// `sm_SbAffineNet`: the patch's net at the unknowns `y`.
pub(super) fn affine_net(p: &AffinePatch, y: &[f64], e: Vec3) -> Result<Net> { panic!("not supported in this build (Molding)") }

/// `sm_SbSurface`: a net's patch as a rational (or polynomial, all weights 1) Bezier surface
/// over `[0, 1]^2`.
pub(super) fn net_surface(net: &Net) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

/// What [`affine_fundamentals`] works out.
pub(super) struct AffineFundamentals {
    /// `rQ0[k]`: `l`, `m`, `n` (k = 0, 1, 2) at `y = 0`.
    pub q0: [Tensor; 3],
    /// `rQj[k][t]`: the share of unknown `index[t]` in each.
    pub qj: [Vec<Tensor>; 3],
    /// `rO`: `o` (fixed).
    pub o: Tensor,
}

/// `sm_SbAffineFundamentals`: an affine patch's curvature determinants `l`, `m`, `n` as
/// affine functions of the unknowns, and `o` (fixed). With `H = H0 + Z (e, 0)` and
/// `E = (e, 0)`, `det(H, Hu, Hv, X) = det(H0, H0u, H0v, X0) + sum_r Z_r det(.., E in row r,
/// ..)` (two rows along E give 0): affine in Z.
pub(super) fn affine_fundamentals(p: &AffinePatch, e: Vec3) -> Result<AffineFundamentals> {
    affine_fundamentals_with(p, e, &mut Binomials::default())
}

/// [`affine_fundamentals`] with its binomials from `binomials`. Every product is
/// [`t_mul_fast`]'s, in its order, but a factor in many products is scaled by its binomials
/// once (the cofactors, each unknown's share and its partials), the minors of `H, Hu, Hv`
/// are taken once for `o`, `l`, `m` and `n`, and the binomials are read from the table: the
/// same operations on the same values, so the same bits.
fn affine_fundamentals_with(
    p: &AffinePatch,
    e: Vec3,
    binomials: &mut Binomials,
) -> Result<AffineFundamentals> { panic!("not supported in this build (Molding)") }

/// The largest distance from its plane that [`sides_on_planes`] still reads as the
/// construction's planarity, relative to the control point's scale. The graph
/// construction puts a planar side's first two columns on the plane exactly (every one
/// of the box corners' G1 fills' 960 deviations measures 0.0), and a frame not aligned
/// with the plane leaves the dot product's own rounding, a few `1e-16 scale`; this
/// covers that with an order of margin. The fork's `1e-12` also took sides merely near
/// a plane, whose normal-curvature truth along them is the size the checks' own
/// tolerance accepts: a saddle referenced to a plane through its first column was
/// certified that way (#13775).
const PLANE_SIDE_ROUNDING: f64 = 1.0e-14;

/// `sm_SbSidesOnPlanes` (smlib#125 3e10318): the sides of the setback patches (nets
/// `0 .. n - 1`) G1 to a plane by construction: patch `m`'s side `v = 0` on face `m`,
/// `v = 1` on face `m + 1` (`cycle_face`: the cycle's faces), each marked where its first
/// two columns of control points (the side and its cross derivative) lie on that face's
/// plane to [`PLANE_SIDE_ROUNDING`] of their scale - the construction's own rounding
/// and nothing larger, since [`certified_convex`] reads the mark as the identity
/// `L = M = 0` along the side, which needs the columns exactly on the plane. Two flags
/// per net, `false` for every other net and side.
pub(super) fn sides_on_planes(
    nets: &[Net],
    n: usize,
    faces: &[Face],
    cycle_face: &[usize],
) -> Vec<bool> { panic!("not supported in this build (Molding)") }

/// `sm_SbCertifiedConvex`: the fill's shape certified from its nets: on every patch
/// `o = det(H, Hu, Hv, (e, 0))` of one sign s and `s l`, `s n`, `l n - m^2 >= 0` (each to
/// `1e-12` of its coefficients' scale), from Bernstein coefficients halving up to `depth`
/// times. `Err(patch)` (`rlPatch`): the first patch not certified.
///
/// `plane_sides[2 p + e]` (`e = 0`: side `v = 0`, `e = 1`: side `v = 1`; smlib#125
/// 3e10318) marks a side of patch `p` that is G1 to a plane by the patch's construction
/// ([`sides_on_planes`]). Along such a side the normal is the plane's, so `N_u = 0`, and
/// `L = -S_u . N_u` and `M = -S_v . N_u` vanish identically: their Bernstein
/// coefficients on that side are set to exactly 0 rather than read from rounding. Every
/// other side keeps its computed coefficients.
pub(super) fn certified_convex(
    nets: &[Net],
    plane_sides: &[bool],
    e: Vec3,
    depth: usize,
) -> Result<core::result::Result<(), usize>> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::super::graph::GRAPH_DEPTH;
    use super::*;
    use crate::math::det;
    use crate::math::Point3;
    use std::cell::Cell;

    thread_local! {
        /// The binomials the reference products evaluate.
        static EVALUATIONS: Cell<usize> = const { Cell::new(0) };
    }

    fn counted_binomial(n: usize, k: usize) -> f64 {
        EVALUATIONS.with(|e| e.set(e.get() + 1));
        binomial(n, k).unwrap()
    }

    /// `sm_SbTMulFast` as it was ported before the table: each coefficient's binomials
    /// evaluated where it is scaled and unscaled.
    fn reference_mul(a: &Tensor, b: &Tensor) -> Tensor {
        let mut c = t_make(a.p + b.p, a.q + b.q);
        let mut sa = vec![0.0; a.c.len()];
        let mut sb = vec![0.0; b.c.len()];
        for i in 0..=a.p {
            for j in 0..=a.q {
                sa[i * (a.q + 1) + j] =
                    a.c[i * (a.q + 1) + j] * counted_binomial(a.p, i) * counted_binomial(a.q, j);
            }
        }
        for i in 0..=b.p {
            for j in 0..=b.q {
                sb[i * (b.q + 1) + j] =
                    b.c[i * (b.q + 1) + j] * counted_binomial(b.p, i) * counted_binomial(b.q, j);
            }
        }
        for i in 0..=a.p {
            for j in 0..=a.q {
                let av = sa[i * (a.q + 1) + j];
                if av == 0.0 {
                    continue;
                }
                for k in 0..=b.p {
                    let row = (i + k) * (c.q + 1) + j;
                    for l in 0..=b.q {
                        c.c[row + l] += av * sb[k * (b.q + 1) + l];
                    }
                }
            }
        }
        for i in 0..=c.p {
            for j in 0..=c.q {
                let f = counted_binomial(c.p, i) * counted_binomial(c.q, j);
                c.c[i * (c.q + 1) + j] /= f;
            }
        }
        c
    }

    fn reference_det3(m: [[&Tensor; 3]; 3]) -> Tensor {
        let mut s = t_make(0, 0);
        for j in 0..3 {
            let (j1, j2) = ((j + 1) % 3, (j + 2) % 3);
            let [r0, r1, r2] = m;
            let minor = t_axpy(
                &reference_mul(r1[j1], r2[j2]),
                -1.0,
                &reference_mul(r1[j2], r2[j1]),
            )
            .unwrap();
            s = t_axpy(&s, 1.0, &reference_mul(r0[j], &minor)).unwrap();
        }
        s
    }

    fn reference_det4(m: [&[Tensor; 4]; 4]) -> Tensor {
        let mut s = t_make(0, 0);
        let [r0, r1, r2, r3] = m;
        for (c, last) in r3.iter().enumerate() {
            let pm = minor_without([r0, r1, r2], c).unwrap();
            let sign = if (3 + c) % 2 == 0 { 1.0 } else { -1.0 };
            s = t_axpy(&s, sign, &reference_mul(last, &reference_det3(pm))).unwrap();
        }
        s
    }

    /// `sm_SbAffineFundamentals` as it was ported before the table: every product of every
    /// determinant and of every unknown's share taken afresh.
    fn reference_affine_fundamentals(p: &AffinePatch, e: Vec3) -> AffineFundamentals {
        let rows = rows_of(&p.base, e).unwrap();
        let o = reference_det4([&rows.h, &rows.hu, &rows.hv, &rows.one]);
        let mut q0: [Tensor; 3] = Default::default();
        let mut qj: [Vec<Tensor>; 3] = Default::default();
        for k in 0..3 {
            let prows = [&rows.h, &rows.hu, &rows.hv, &rows.hx[k]];
            q0[k] = reference_det4(prows);
            let mut cof: [Tensor; 4] = Default::default();
            for r in 0..3 {
                let mut pr = prows;
                pr[r] = &rows.one;
                cof[r] = reference_det4(pr);
            }
            cof[3] = o.clone();
            for zt in &p.z {
                let zu = t_du(zt).unwrap();
                let zv = t_dv(zt).unwrap();
                let zx = match k {
                    0 => t_du(&zu).unwrap(),
                    1 => t_dv(&zu).unwrap(),
                    _ => t_dv(&zv).unwrap(),
                };
                let mut s = reference_mul(zt, &cof[0]);
                s = t_axpy(&s, 1.0, &reference_mul(&zu, &cof[1])).unwrap();
                s = t_axpy(&s, 1.0, &reference_mul(&zv, &cof[2])).unwrap();
                s = t_axpy(&s, 1.0, &reference_mul(&zx, &cof[3])).unwrap();
                qj[k].push(s);
            }
        }
        AffineFundamentals { q0, qj, o }
    }

    /// A fixed-seed generator of coefficients in [-1, 1), with exact zeros (both signs)
    /// sprinkled in: the products skip a zero scaled coefficient.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let x = ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0;
            match self.0 % 11 {
                0 => 0.0,
                1 => -0.0,
                _ => x,
            }
        }

        fn tensor(&mut self, p: usize, q: usize) -> Tensor {
            let mut t = t_make(p, q);
            for c in &mut t.c {
                *c = self.next();
            }
            t
        }
    }

    fn same_bits(a: &Tensor, b: &Tensor) {
        assert_eq!((a.p, a.q), (b.p, b.q));
        for (x, y) in a.c.iter().zip(&b.c) {
            assert_eq!(x.to_bits(), y.to_bits(), "{x} vs {y}");
        }
    }

    #[test]
    fn products_from_the_table_are_the_per_coefficient_products_bit_for_bit() {
        let mut rng = Lcg(1557);
        let mut binomials = Binomials::default();
        for (p, q, r, s) in [
            (0, 0, 0, 0),
            (0, 3, 2, 0),
            (1, 1, 9, 9),
            (3, 9, 12, 27),
            (9, 9, 9, 9),
            (2, 5, 0, 7),
        ] {
            let (a, b) = (rng.tensor(p, q), rng.tensor(r, s));
            let want = reference_mul(&a, &b);
            same_bits(&t_mul_fast(&a, &b).unwrap(), &want);
            same_bits(&t_mul_with(&a, &b, &mut binomials).unwrap(), &want);
            let (sa, sb) = (
                t_scaled(&a, &mut binomials).unwrap(),
                t_scaled(&b, &mut binomials).unwrap(),
            );
            same_bits(&t_mul_scaled(&sa, &sb, &mut binomials).unwrap(), &want);
        }
    }

    /// A rational net of degree (3, 7) about a point away from the origin, its weights in
    /// [0.5, 1.5], moved along e by five unknowns (four dense shares, one a single
    /// coefficient), as the setback fill's patches are.
    fn rational_patch(rng: &mut Lcg) -> AffinePatch {
        let (p, q) = (3, 7);
        let mut pts = Vec::new();
        for i in 0..=p {
            for j in 0..=q {
                let w = 1.0 + 0.5 * rng.next();
                let (x, y, z) = (
                    f64::from(i as u32) + 0.1 * rng.next(),
                    f64::from(j as u32) + 0.1 * rng.next(),
                    0.3 * rng.next(),
                );
                pts.push([(x + 20.0) * w, (y - 7.0) * w, (z + 3.0) * w, w]);
            }
        }
        let mut z: Vec<Tensor> = (0..4).map(|_| rng.tensor(p, q)).collect();
        let mut single = t_make(p, q);
        single.c[9] = 1.0;
        z.push(single);
        AffinePatch {
            base: Net { p, q, pts },
            index: (0..z.len()).collect(),
            z,
        }
    }

    #[test]
    fn affine_fundamentals_are_the_forks_bit_for_bit_with_each_binomial_evaluated_once() {
        let mut rng = Lcg(14460);
        let patch = rational_patch(&mut rng);
        let e = Vec3::new(0.3, -0.2, 1.0);
        EVALUATIONS.with(|c| c.set(0));
        let want = reference_affine_fundamentals(&patch, e);
        let forks = EVALUATIONS.with(Cell::get);
        let mut binomials = Binomials::default();
        let got = affine_fundamentals_with(&patch, e, &mut binomials).unwrap();
        same_bits(&got.o, &want.o);
        for k in 0..3 {
            same_bits(&got.q0[k], &want.q0[k]);
            assert_eq!(got.qj[k].len(), want.qj[k].len());
            for (a, b) in got.qj[k].iter().zip(&want.qj[k]) {
                same_bits(a, b);
            }
        }
        // The work counted, never timed: one evaluation per binomial up to the products'
        // largest degree, where the fork's evaluates two per coefficient of every factor and
        // of every product.
        let largest = [&got.o, &got.q0[0], &got.q0[1], &got.q0[2]]
            .iter()
            .map(|t| t.p.max(t.q))
            .max()
            .unwrap();
        assert!(
            binomials.evaluations <= (largest + 1) * (largest + 2) / 2,
            "{} evaluations",
            binomials.evaluations
        );
        assert!(
            forks > 500 * binomials.evaluations,
            "{forks} against {}",
            binomials.evaluations
        );
        // and the curvature determinants of the net itself
        let net = &patch.base;
        let rows = rows_of(net, e).unwrap();
        let [huu, huv, hvv] = &rows.hx;
        let got = fundamentals(net, e).unwrap();
        for (k, last) in [huu, huv, hvv, &rows.one].into_iter().enumerate() {
            same_bits(
                &got[k],
                &reference_det4([&rows.h, &rows.hu, &rows.hv, last]),
            );
        }
    }

    /// A biquadratic net of the height `a[(u + u^2) v + 128 v^2]` over the `(u, v)`
    /// plane, `a = 2^-42`: its first column lies exactly on the plane `z = 0` and its
    /// second is `a` off it (`1.1e-13` of its scale, inside the fork's `1e-12` mark and
    /// a hundred times any rounding), and its Gaussian curvature is negative over the
    /// strip `v < (1 + 2u)^2 / 512` (the height's Hessian determinant is
    /// `a^2 (512 v - (1 + 2u)^2)`). Under the fork's mark the side was read as
    /// planar-by-construction, its `L` and `M` boundary coefficients zeroed, and the
    /// saddle certified,
    /// while the same net against a parallel plane a unit away was refused: the
    /// reference plane alone decided. The mark now takes only the construction's
    /// rounding, and the saddle is refused at either plane (#13775).
    #[test]
    fn a_side_only_near_its_plane_keeps_its_curvature() {
        let a = det::powi(2f64, -42);
        let u = [0.0, 0.5, 2.0];
        let v = [0.0, 0.0, 1.0];
        let mut pts = Vec::new();
        for (i, &cu) in u.iter().enumerate() {
            for (j, &dv) in v.iter().enumerate() {
                let (x, y) = (f64::from(i as u32) * 0.5, f64::from(j as u32) * 0.5);
                pts.push([x, y, a * (cu * y + 128.0 * dv), 1.0]);
            }
        }
        let net = Net { p: 2, q: 2, pts };
        let e = Vec3::new(0.0, 0.0, 1.0);
        for z in [0.0, 1.0] {
            let plane = Face::plane(Point3::new(0.0, 0.0, z), e);
            let on = sides_on_planes(std::slice::from_ref(&net), 1, &[plane], &[0]);
            assert_eq!(on, vec![false, false], "the saddle counts as on z = {z}");
            assert_eq!(
                certified_convex(std::slice::from_ref(&net), &on, e, GRAPH_DEPTH).unwrap(),
                Err(0),
                "the saddle was certified against z = {z}"
            );
        }
    }

    /// The construction's own sides stay marked: the graph fill puts a planar side's
    /// first two columns on the plane exactly (every one of the box corners' G1 fills'
    /// 960 deviations measures 0.0), and along such a side the normal is the plane's,
    /// so `L = M = 0` there and [`certified_convex`] zeroes their boundary coefficients
    /// instead of reading rounding. A patch of two exact columns and a convex remainder
    /// (`z = v^2`) marks its side and is certified through it.
    #[test]
    fn a_side_exactly_on_its_plane_is_marked_and_certified() {
        let mut pts = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                let (x, y) = (f64::from(i as u32) * 0.5, f64::from(j as u32) * 0.5);
                pts.push([x, y, if j < 2 { 0.0 } else { 1.0 }, 1.0]);
            }
        }
        let net = Net { p: 2, q: 2, pts };
        let e = Vec3::new(0.0, 0.0, 1.0);
        let plane = Face::plane(Point3::new(0.0, 0.0, 0.0), e);
        let on = sides_on_planes(std::slice::from_ref(&net), 1, &[plane], &[0]);
        assert_eq!(on, vec![true, false]);
        assert_eq!(
            certified_convex(std::slice::from_ref(&net), &on, e, GRAPH_DEPTH).unwrap(),
            Ok(())
        );
    }
}
