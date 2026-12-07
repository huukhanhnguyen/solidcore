// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The exact surface of a constant round whose spine is a plane conic (opt-in, not
//! upstream): the spine as rational quadratic segments lying on both offsets, the contacts
//! and the ball's arc between them as Bernstein polynomials in the spine's parameter, and
//! the round as the rational B-spline surface they make.
//!
//! The nodal quartic of two offsets touching at one point is swept the same way, as
//! rational quartic segments.
//!
//! Not in the pinned upstream: the SolidCraft fork's `source/SMLib/src/SmFilletExact.cpp`
//! and `source/SMLib/inc/SmFilletSolver.h` (tangency-labs/smlib@0061c41, with the conic-pair
//! dispatch of tangency-labs/smlib@1b5f1e7 and the nodal quartic and conic span direction
//! of tangency-labs/smlib@dda3b5d), behind
//! [`UpstreamFixes::fillet_exact_round_classes`](crate::kernel::UpstreamFixes::fillet_exact_round_classes)
//! (WR-669).
//!
//! | Rust                                   | Fork                                              |
//! |----------------------------------------|---------------------------------------------------|
//! | `spine_geom::calc_rational_spine_fillet_geom` | `SmFilletSolver::CalcRationalSpineFilletGeom`     |
//! | `Poly`, `VPoly`, `Segment` (private)   | `sm_Poly`, `sm_VPoly`, `sm_Segment`               |
//! | `binom`, `elevate`, `mul`, `add`, `scale`, `eval`, `split` (private) | `sm_Binom`, `sm_Elevate`, `sm_Mul`, `sm_Add`, `sm_Scale`, `sm_Eval`, `sm_Split` |
//! | `v_const`, `v_add`, `v_mul`, `v_scale`, `dot`, `dot_const`, `v_eval` (private) | `sm_VConst`, `sm_VAdd`, `sm_VMul`, `sm_VScale`, `sm_Dot`, `sm_DotConst`, `sm_VEval` |
//! | `Contact`, `contact_of` (private)      | `sm_Contact`, `sm_ContactOf`                      |
//! | `round_rows` (private)                 | `sm_RoundRows`                                    |
//! | `ConicKind`, `Conic`, `plane_section`, `conic_point`, `conic_param`, `conic_segment` (private) | `sm_ConicKind`, `sm_Conic`, `sm_PlaneSection`, `sm_ConicPoint`, `sm_ConicParam`, `sm_ConicSegment` |
//! | `nodal_quartic`, `NodalArc` (private)  | `sm_NodalQuartic` (its out-params)                |
//! | `bil` (private)                       | `sm_NodalQuartic`'s `bil` lambda                  |
//!
//! Failures (#15034): [`BlendFailure::SectionNotConic`],
//! [`BlendFailure::NodalArcUnavailable`], [`BlendFailure::CurveProjectionEmpty`],
//! [`BlendFailure::RationalWeightsUnavailable`] and
//! [`BlendFailure::RationalRoundOutOfTolerance`] carry their measurements;
//! [`BlendFailure::InputMissing`] names caller inputs. Defects explain a zero nodal
//! gradient excluded by classification, the
//! rejection of a pure cross-term tangent cone with two real branches, or a successful
//! order-1 evaluation missing its promised derivative. Impossible checks are deleted:
//! branch choices have two values, builders supply nonempty positive-degree rows,
//! segment spans iterate consecutive knots, and the two rails are built as an array.
//!
//! Deviations:
//! - **A chamfer's two offsets (not the fork, #2950).** `round_rows` takes the spine's offset
//!   from each face: the fork takes one, so an unequal chamfer's rail missed its face.
//! - **Out-params.** `sm_NodalQuartic` returns its construction and branch tangents.
//!   The polynomial helpers return their results; `sm_RoundRows` returns
//!   its rows.
//! - **Storing.** The surface, rails and spine are built first and stored together; the
//!   fork stores the surface and rails before it builds the spine, so a failure of the
//!   spine's `CreateCanonical` leaves them stored before the error propagates (the
//!   fillet operation fails either way).
//! - **Segment count bounded.** A non-finite span, or one needing more than
//!   [`MAX_SPINE_SEGMENTS`] segments, is `SM_ERR` (the fork's `ULONG` conversion of a
//!   non-finite count is undefined and a huge one exhausts memory); geometry never gets
//!   near it (a hyperbola's parameter is an `asinh`).
//! - **Where the edge's middle lies on an ellipse (not the fork's, #18824).** The spine
//!   runs from the trace's first centre to its last the way round an ellipse that passes the
//!   edge's middle. The fork read the middle off the ellipse by its angle about the
//!   ellipse's centre, in the ellipse's plane; here it is read by its angle round the
//!   cylinder's or cone's axis (`ellipse_param_about_axis`), which the edge and the spine
//!   share. A chamfer whose ball nearly fills a 1 mm round has a spine ellipse 0.07 mm
//!   across, its plane 0.97 mm off the edge along a tilted axis: the fork's reading put the
//!   middle outside the short arc, and the round ran the long way round, its rails off
//!   their faces.
//! - No recursion: the weight-positivity halving is the fork's work list (left half
//!   first), at most 6 levels deep, as the fork bounds it.
//! - **Nodal arithmetic.** The nodal quartic is constructed directly in Bernstein form
//!   on each segment, from the cone direction's symmetric bilinear polar form. Its
//!   homogeneous quartic is never expanded in powers and converted back: that lost
//!   precision by cancellation near the last end. This changes its numerics for
//!   correctness; the rational construction and its degree are unchanged.
//! - **Conic arithmetic.** The quadric is restricted in the cutting plane's local
//!   principal frame. Its coefficients and centred constant follow directly from
//!   the rotational quadratic form, avoiding cancellation on shallow cones.

use crate::math::det;
use std::collections::VecDeque;

#[cfg(test)]
use crate::blend::fillet_exact::class::BlendSpine;
use crate::blend::fillet_exact::class::{BlendQuadric, ExactBlend, QuadricKind};
use crate::curve::curve::Curve;
use crate::error::blend::{BlendFailure, NodalArc as NodalArcReason, SectionShape, WeightStep};
use crate::error::{Result, SolidError};
use crate::geom::extent1d::Extent1d;
use crate::geom::vector2d::Point2;
use crate::kernel::Kernel;
#[cfg(test)]
use crate::math::PI;
use crate::math::{max2, min2, Point3, Vec3, BIG_DOUBLE, EFF_ZERO};
use crate::nurbs::b_spline_curve::{BSplineCurve, BSplineCurveForm, CanonicalData, KnotType};
use crate::nurbs::b_spline_surface::{
    BSplineSurface, BSplineSurfaceForm, CanonicalSurfaceData, SurfParamType,
};
use crate::surface::surface::Surface;

/// The operation this module's failures name.
pub const OP: &str = "blend::fillet_exact::rational";

/// The most spine segments a conic is cut into before the weights are made positive.
pub const MAX_SPINE_SEGMENTS: f64 = 1.0e5;

/// `sm_Poly`: a polynomial by its Bernstein coefficients on `[0, 1]`.
type Poly = Vec<f64>;

/// `sm_VPoly`: three polynomials, a vector's coordinates.
#[derive(Debug, Clone, Default)]
pub(crate) struct VPoly {
    a: [Poly; 3],
}

/// `sm_Segment`: a rational Bezier segment, homogeneous `(M, w)`.
#[derive(Debug, Clone, Default)]
pub struct Segment {
    m: VPoly,
    w: Poly,
}

/// Coefficient `i` (the fork's `[i]`, always in range where it reads).
fn at(p: &[f64], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(0.0)
}

/// Sets coefficient `i` (the fork's `[i] =`).
fn put(p: &mut [f64], i: usize, v: f64) {
    if let Some(x) = p.get_mut(i) {
        *x = v;
    }
}

/// `x > 0.0` (`!positive` is the fork's `!( x > 0.0 )`, true for NaN).
pub fn positive(x: f64) -> bool {
    x.partial_cmp(&0.0) == Some(std::cmp::Ordering::Greater)
}

/// The degree of `p` (`size() - 1`, `0` for none).
fn degree(p: &[f64]) -> usize {
    p.len().saturating_sub(1)
}

/// `sm_Binom`.
fn binom(n: usize, k: usize) -> f64 { panic!("not supported in this build (Molding)") }

/// `sm_Elevate`: `p` degree-elevated to `to`.
fn elevate(p: &[f64], to: usize) -> Poly { panic!("not supported in this build (Molding)") }

/// `sm_Mul`.
fn mul(a: &[f64], b: &[f64]) -> Poly { panic!("not supported in this build (Molding)") }

/// `sm_Add(crA, crB, dB)`: `a + db b`.
fn add(a: &[f64], b: &[f64], db: f64) -> Poly { panic!("not supported in this build (Molding)") }

/// `sm_Scale`.
fn scale(a: &[f64], d: f64) -> Poly {
    a.iter().map(|&x| x * d).collect()
}

/// `sm_Eval`: de Casteljau at `t`.
fn eval(p: &[f64], t: f64) -> f64 { panic!("not supported in this build (Molding)") }

/// `sm_Split`: the halves of a polynomial (de Casteljau at 1/2).
fn split(p: &[f64]) -> (Poly, Poly) { panic!("not supported in this build (Molding)") }

/// `sm_Const`.
fn konst(d: f64) -> Poly {
    vec![d]
}

/// `sm_VConst`.
fn v_const(v: Vec3) -> VPoly {
    VPoly {
        a: [konst(v.x), konst(v.y), konst(v.z)],
    }
}

/// `sm_VAdd(crA, crB, dB)`.
fn v_add(a: &VPoly, b: &VPoly, db: f64) -> VPoly { panic!("not supported in this build (Molding)") }

/// `sm_VMul`.
fn v_mul(a: &VPoly, b: &[f64]) -> VPoly {
    let [a0, a1, a2] = &a.a;
    VPoly {
        a: [mul(a0, b), mul(a1, b), mul(a2, b)],
    }
}

/// `sm_VScale`.
fn v_scale(a: &VPoly, d: f64) -> VPoly {
    let [a0, a1, a2] = &a.a;
    VPoly {
        a: [scale(a0, d), scale(a1, d), scale(a2, d)],
    }
}

/// `sm_Dot`.
pub(crate) fn dot(a: &VPoly, b: &VPoly) -> Poly { panic!("not supported in this build (Molding)") }

/// `sm_DotConst`.
fn dot_const(a: &VPoly, v: Vec3) -> Poly { panic!("not supported in this build (Molding)") }

/// `sm_VEval`.
fn v_eval(a: &VPoly, t: f64) -> Point3 {
    let [a0, a1, a2] = &a.a;
    Point3::new(eval(a0, t), eval(a1, t), eval(a2, t))
}

/// `sm_Contact`: the contact of the ball with one face along a spine segment, the unit
/// direction from the centre to it `E / D`. `bw`: `D` is the spine's own weight (or 1).
#[derive(Debug, Clone)]
struct Contact {
    e: VPoly,
    d: Poly,
    bw: bool,
    plane: bool,
}

/// `sm_ContactOf(crO, dContact, crS)`.
fn contact_of(o: &BlendQuadric, contact: f64, s: &Segment) -> Contact { panic!("not supported in this build (Molding)") }

/// `sm_RoundRows(crA, crB, crS, dR, bArc, rX, rW)`: the homogeneous rows `(X, W)` of the
/// round over one spine segment from contact `a` to contact `b`: three for the ball's arc
/// (the rational quadratic through the meeting point of its end tangents, weights
/// `2 G L`, `G L`, `Da Db L` with `G = Da Db (1 + cos)`), two for a chamfer's line. Face
/// `a` is a plane, sphere or cylinder when either is. `radii` are the spine's offsets from
/// `a` and `b`: the ball's radius twice for an arc; a chamfer's two (the fork takes one).
fn round_rows(
    a: &Contact,
    b: &Contact,
    s: &Segment,
    radii: [f64; 2],
    arc: bool,
) -> (Vec<VPoly>, Vec<Poly>) { panic!("not supported in this build (Molding)") }

/// `sm_ConicKind`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConicKind {
    /// `C + cos t A1 + sin t A2`.
    Ellipse,
    /// `C + s (cosh t A1 + sinh t A2)` on the branch `s`.
    Hyperbola,
    /// `C + t A2 + t^2 A1`.
    Parabola,
}

/// `sm_Conic`: ellipse `C + cos t A1 + sin t A2`, hyperbola `C + s (cosh t A1 + sinh t A2)`
/// on the branch `s = +-1`, parabola `C + t A2 + t^2 A1`.
#[derive(Debug, Clone, Copy)]
pub struct Conic {
    /// Which conic.
    pub kind: ConicKind,
    /// The centre `C` (a parabola's vertex).
    pub c: Point3,
    /// The axis `A1`.
    pub a1: Vec3,
    a2: Vec3,
    /// A hyperbola's branch `s = +-1`.
    pub branch: f64,
}

/// `sm_PlaneSection(crPoint, crNormal, crQ, rConic)`: the conic in which the plane through
/// `point` with unit `normal` meets the quadric `q`.
///
/// In the principal frame, with `p = q.point - point`, the restriction is
/// `R (x-pu)^2 + L (y-pv)^2 - 2 B pn (y-pv) + N pn^2 - k0`.
/// Here `L = R t² + H s²`, `B = (H-R) st`, `N = R s² + H t²`,
/// and `s²+t² = 1`. Thus `L N - B² = R H`: completing the square gives
/// the centred constant `R H pn²/L - k0` directly, without a matrix eigensolve.
///
/// # Errors
///
/// As [`plane_section_near`].
pub fn plane_section(point: Point3, normal: Vec3, q: &BlendQuadric) -> Result<Conic> {
    plane_section_near(point, normal, q, point)
}

/// [`plane_section`] anchored near `near`: when `L` is below `EFF_ZERO * dscale` (a
/// near-parabolic section, e.g. a shallow cone cut parallel to a generator), the small-`L`
/// linearization expands `(y - pv)^2` around `near` projected onto the plane instead of
/// around `point`, so the dropped `L y^2` remainder stays local to `near` and does not depend
/// on where `point` lies in the plane (#25714).
///
/// # Errors
///
/// [`BlendFailure::SectionNotConic`] when the plane and quadric do not meet in a conic, or
/// unitisation errors on degenerate directions.
#[allow(clippy::many_single_char_names)]
pub fn plane_section_near(
    point: Point3,
    normal: Vec3,
    q: &BlendQuadric,
    near: Point3,
) -> Result<Conic> { panic!("not supported in this build (Molding)") }

/// `sm_ConicPoint`.
pub fn conic_point(k: &Conic, t: f64) -> Point3 { panic!("not supported in this build (Molding)") }

/// `sm_ConicParam`: the conic's parameter of a point on it (or near it).
pub fn conic_param(k: &Conic, x: Point3) -> f64 { panic!("not supported in this build (Molding)") }

/// The parameter of an ellipse `k` on the plane through `at` with unit normal `normal`, a
/// section of `q`, the offset of `face`, that `x` stands at round `q`'s axis: `x` moved
/// along a cylinder's or cone's axis onto the plane, and the conic's point on the half-line
/// to it from where the axis crosses the plane (both keep the angle about the axis, which
/// the conic's points, the faces' and their edges' share). A cylinder offset past its axis
/// (a ball larger than a convex face's radius) lies the other way round it, its `side`
/// turned: there the ball's centre is half a turn from its contact, and `x` is read on the
/// half-line the other way. Not the fork's, which read `x` off the conic about
/// its centre: a point of the edge, far from a small conic against its size, reads there at
/// an angle that has nothing to do with where it lies round the axis. Of another quadric,
/// and of an axis along the plane, `x` is read about the conic's centre
/// ([`conic_param`]).
///
/// # Errors
/// [`BlendFailure::ExactBlendAxisCannotPlaceEdge`], a check of the caller's input with status
/// `SM_ERR`, when the half-line has no direction (`x` on the axis) or does not cross the
/// conic ahead of the axis (the axis crosses the plane outside it, which a plane section of
/// the axis's own cylinder or cone never does): the exact blend given is then not the one of
/// the edge, the way round is unknown, and is not read about the conic's centre instead.
pub fn ellipse_param_about_axis(
    k: &Conic,
    at: Point3,
    normal: Vec3,
    q: &BlendQuadric,
    face: &BlendQuadric,
    x: Point3,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// `sm_ConicSegment`: one rational quadratic segment of the conic from `t0` to `t1`.
pub fn conic_segment(k: &Conic, t0: f64, t1: f64) -> Segment { panic!("not supported in this build (Molding)") }

/// `x^T M y`, summed row by row as the fork's `bil`.
fn bil(m: &[[f64; 3]; 3], x: &[f64; 3], y: &[f64; 3]) -> f64 { panic!("not supported in this build (Molding)") }

/// A nodal quartic's rational cone construction and both branch tangents at its node.
pub struct NodalArc {
    quadric: [[f64; 3]; 3],
    cone: [[f64; 3]; 3],
    node: Point3,
    gradient: Vec3,
    ray: Vec3,
    from: Vec3,
    to: Vec3,
    /// The two branch directions through the node.
    pub branch: [Vec3; 2],
}

impl NodalArc {
    /// The line through the base ray in the cone's projective plane.
    fn direction(&self, t: f64) -> Vec3 {
        self.from * (1.0 - t) + self.to * t
    }

    /// The symmetric bilinear polar form of
    /// `V(w) = (w.C.w) ray - 2 (ray.C.w) w`, so `V(w)` lies on the cone.
    fn polar(&self, u: Vec3, v: Vec3) -> Vec3 { panic!("not supported in this build (Molding)") }

    /// `G = gradient.V` and `W = V.A.V`, evaluated without power coefficients.
    pub fn gw(&self, t: f64) -> (f64, f64) { panic!("not supported in this build (Molding)") }

    /// The exact rational quartic on `[a, b]`, constructed in its own Bernstein basis.
    /// The quadratic direction has controls `polar(u,u), polar(u,v), polar(v,v)`;
    /// Bernstein products give `W = V.A.V` and `M = node W - 2 (gradient.V) V`.
    fn segment(&self, a: f64, b: f64) -> Segment { panic!("not supported in this build (Molding)") }
    /// The builder's 16 nodal segments, with their homogeneous sign chosen at the midpoint.
    pub fn segments(&self, s0: f64, s1: f64) -> Vec<Segment> { panic!("not supported in this build (Molding)") }
}

/// `sm_NodalQuartic(crO1, crO2, crNode, crFrom, crTo, iBase, aBranch, aX, rW, rG)`: the
/// nodal quartic two offsets meet in, through `node` where they touch, from the direction
/// `from` (from the node) to `to`: the second point of the line from the node along each
/// direction of the cone of directions the two quadrics share there. `second_base` picks
/// the second branch as the sweep's base ray instead of the first.
///
/// `Q1(q + s v) = 2 s g1.v + s^2 v.A1.v` and `Q2` likewise with `g2 = k g1` at the node:
/// they meet again where `v.(A2 - k A1).v = 0`, a cone, swept rationally by the second
/// point on it of the lines through one of its rays `v0` (a branch's tangent there) in
/// the directions `w(s) = (1 - s) from + s to`; the point of the quartic along `v` is
/// `q - 2 (g1.v) / (v.A1.v) v`.
pub fn nodal_quartic(
    o1: &BlendQuadric,
    o2: &BlendQuadric,
    node: Point3,
    from: Vec3,
    to: Vec3,
    second_base: bool,
) -> Result<NodalArc> { panic!("not supported in this build (Molding)") }

/// Build the surface, rails and leader from the rational spine's segments.
///
/// Both the solver and the mixed-quadric regressions use this construction, including
/// endpoint-weight normalization, bounded positive-weight subdivision and knot placement.
/// All arithmetic and traversal orders are preserved from the original builder.
///
/// # Errors
///
/// Those of the original construction: nonpositive or excessive weight ranges, invalid
/// canonical data, a surface off its ball or supports, and curve/surface evaluations.
pub fn rational_spine_parts(
    k: &Kernel,
    blend: &ExactBlend,
    mut segs: Vec<Segment>,
    arc: bool,
    tol: f64,
) -> Result<FilletGeomParts> { panic!("not supported in this build (Molding)") }

/// Balances the weights of a round's `nseg` Bézier segments of degree `deg` in u (`nv`
/// rows in v; `wts[(kk * deg + i) * nv + j]`, all positive) without changing the surface.
/// Each segment is reparametrised in u by t -> c t / ((1 - t) + c t), which multiplies its
/// weight i by c^i and leaves the control points, then scaled by a constant to meet the
/// segment before it at their shared joint; the whole surface is reparametrised in v the
/// same way, row j times d^j, which keeps its rails (v at its ends) and every u
/// section. In logarithms every weight is then its own plus a linear function of the
/// factors, so the spread (the largest minus the smallest) is convex in them: it is
/// brought down coordinate by coordinate, from the factors that make each segment's end
/// weights equal. Returns each segment's c (the u reparametrisation the spine and the
/// round's checks must follow); a non-positive weight leaves everything as it was.
fn balance_segment_weights(wts: &mut [f64], nseg: usize, deg: usize, nv: usize) -> Vec<f64> { panic!("not supported in this build (Molding)") }

/// The analytic fillet geometry a `Calc*FilletGeom` method builds before storing it into
/// the fillet geometry: the fillet surface (`m_pFilletSurface`), the rail curves
/// (`GetRail(i)->SetCurve`) with the interval each rail edge gets (`SetInterval`, `None`
/// where upstream sets none) and the centre line (`m_pCenterLineCurve`, `None` where
/// upstream sets none).
#[derive(Debug, Clone)]
pub struct FilletGeomParts {
    /// The fillet surface.
    pub surface: Surface,
    /// The rail curves.
    pub rails: [Curve; 2],
    /// The rail edge intervals.
    pub rail_intervals: [Option<Extent1d>; 2],
    /// The centre line.
    pub center_line: Option<Curve>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blend::fillet_exact::class::{classify_supports, ClassInputs};
    use crate::curve::curve::CurveKind;
    use crate::geom::axis2_placement::Axis2Placement;
    use crate::surface::cone::Cone;
    use crate::surface::procedural_blend::convert::{exact_rebuild, exact_to_record};
    use crate::surface::procedural_blend::exact::{ExactClass, ExactRound};
    use crate::surface::sphere::Sphere;

    /// Balancing a round's segment weights (#23831) keeps the round: each row of each
    /// segment, reparametrised by the segment's factor, gives the same points, and the
    /// weight range shrinks from one past the limit to near 1.
    #[test]
    fn balanced_segment_weights_keep_the_round_and_shrink_the_range() {
        let (deg, nv, nseg) = (2usize, 2usize, 2usize);
        // two quadratic segments sharing their joint; weights swinging 1 -> 1e5
        let points = [0.0, 1.0, 3.0, 4.0, 7.0];
        let rows = [[1.0, 3e2, 1e5, 1e3, 1e1], [2.0, 6e2, 2e5, 2e3, 2e1]];
        let mut wts = vec![0.0; (nseg * deg + 1) * nv];
        for lu in 0..=nseg * deg {
            for (j, row) in rows.iter().enumerate() {
                wts[lu * nv + j] = row[lu];
            }
        }
        let original = wts.clone();
        let factors = balance_segment_weights(&mut wts, nseg, deg, nv);
        let value = |w: &[f64], kk: usize, j: usize, t: f64| {
            let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
            let (mut num, mut den) = (0.0, 0.0);
            for (i, bi) in b.iter().enumerate() {
                let lu = kk * deg + i;
                num += points[lu] * w[lu * nv + j] * bi;
                den += w[lu * nv + j] * bi;
            }
            num / den
        };
        for (kk, &c) in factors.iter().enumerate() {
            for j in 0..nv {
                for a in 0..=8 {
                    let t = f64::from(a) / 8.0;
                    let s = c * t / ((1.0 - t) + c * t);
                    let (now, before) = (value(&wts, kk, j, t), value(&original, kk, j, s));
                    assert!(
                        (now - before).abs() < 1e-9,
                        "segment {kk} row {j} t {t}: {now} vs {before}"
                    );
                }
            }
        }
        let range = |w: &[f64]| {
            w.iter().fold(0.0_f64, |m, &x| m.max(x)) / w.iter().fold(f64::MAX, |m, &x| m.min(x))
        };
        assert!(range(&original) > 1e4);
        assert!(range(&wts) < 1e2, "{}", range(&wts));
    }

    /// A homogeneous quartic segment as the canonical curve the identity checker reads.
    fn segment_curve(segment: &Segment) -> BSplineCurve {
        let [mx, my, mz] = &segment.m.a;
        let points: Vec<_> = segment
            .w
            .iter()
            .enumerate()
            .map(|(j, &weight)| Point3::new(mx[j], my[j], mz[j]) / weight)
            .collect();
        let maximum = segment.w.iter().copied().fold(0.0_f64, f64::max);
        let weights: Vec<_> = segment.w.iter().map(|w| w / maximum).collect();
        BSplineCurve::create_canonical(&CanonicalData {
            dim: 3,
            degree: 4,
            control_points: &points,
            form: BSplineCurveForm::Unspecified,
            knot_multiplicities: &[5, 5],
            knots: &[0.0, 1.0],
            knot_type: KnotType::PiecewiseBezierKnots,
            weights: Some(&weights),
            trim: None,
        })
        .unwrap()
    }

    #[test]
    fn bernstein_products_and_halves() {
        // (1 - t + 2t) = 1 + t ; squared = 1 + 2t + t^2 -> Bernstein [1, 2, 4]
        let p = vec![1.0, 2.0];
        let q = mul(&p, &p);
        assert_eq!(q, vec![1.0, 2.0, 4.0]);
        assert!((eval(&q, 0.5) - 2.25).abs() < 1e-15);
        let (l, r) = split(&q);
        assert!((eval(&l, 1.0) - 2.25).abs() < 1e-15);
        assert!((eval(&r, 0.0) - 2.25).abs() < 1e-15);
        assert!((eval(&l, 0.5) - eval(&q, 0.25)).abs() < 1e-15);
        let e = elevate(&q, 4);
        assert!((eval(&e, 0.3) - eval(&q, 0.3)).abs() < 1e-15);
        assert_eq!(add(&p, &konst(1.0), 1.0), vec![2.0, 3.0]);
    }

    #[test]
    fn a_tilted_cylinder_cut_by_a_plane_is_an_ellipse_its_segments_on_it() {
        for tau in [0.0_f64, f64::EPSILON, 0.5] {
            let q = BlendQuadric {
                kind: QuadricKind::Cylinder,
                point: Point3::ZERO,
                dir: Vec3::new(0.0, -det::sin(tau), det::cos(tau)),
                radius: 4.0,
                angle: 0.0,
                side: 1.0,
                tube: 0.0,
            };
            let kc =
                plane_section(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), &q).unwrap();
            assert_eq!(kc.kind, ConicKind::Ellipse);
            for i in 0..8 {
                let t = f64::from(i);
                let s = conic_segment(&kc, t, t + 0.7);
                for j in 0..=10 {
                    let x =
                        v_eval(&s.m, f64::from(j) / 10.0) * (1.0 / eval(&s.w, f64::from(j) / 10.0));
                    assert!((x.z - 1.0).abs() < 1e-13);
                    assert!(q.distance(x).abs() < 1e-13, "{}", q.distance(x));
                }
                let p = conic_point(&kc, t);
                assert!((conic_param(&kc, p) - det::atan2(det::sin(t), det::cos(t))).abs() < 1e-12);
            }
        }
    }

    /// A shallow revolved cone cut by a plane has a hyperbolic round. Its exact
    /// certificate must survive rebuilding the supports from their rational forms.
    #[test]
    fn a_shallow_cone_round_keeps_its_certificate_through_its_record() {
        shallow_cone_round_at(&Axis2Placement::default(), false);
    }

    /// A quarter turn: the placement's axes are exact in floating point, so the plane
    /// parallel to the cone's axis stays exactly parallel to it.
    #[test]
    fn a_rotated_shallow_cone_round_keeps_its_certificate_through_its_record() {
        shallow_cone_round_at(
            &Axis2Placement::new(
                Point3::ZERO,
                Vec3::new(0.0, 0.0, -1.0),
                Vec3::new(0.0, 1.0, 0.0),
            ),
            false,
        );
    }

    /// The 3-4-5 rotation has axes that are not floats, and the cone's apex is 19200 from
    /// its section: the hyperbola's centre is then known to 4e-12 along the plane's normal,
    /// and the exact check of the spine against the plane's offset (about 2e-13 here) refuses
    /// it. The round is refused, never built off its faces.
    #[test]
    fn a_shallow_cone_round_in_a_rotation_of_inexact_axes_is_refused() {
        shallow_cone_round_at(
            &Axis2Placement::new(
                Point3::ZERO,
                Vec3::new(3.0 / 5.0, 0.0, -4.0 / 5.0),
                Vec3::new(0.0, 1.0, 0.0),
            ),
            true,
        );
    }

    #[test]
    fn a_shallow_cone_round_whose_placement_is_a_nanoradian_off_keeps_its_certificate() {
        shallow_cone_round_at(
            &Axis2Placement::new(
                Point3::new(60.0, 0.0, 0.0),
                Vec3::new(-1.0, 1e-9, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ),
            false,
        );
    }

    fn shallow_cone_round_at(placement: &Axis2Placement, refused: bool) {
        use crate::surface::plane::Plane;

        let k = Kernel::default();
        let radius = 0.4;
        let slope = 1.0_f64 / 320.0;
        let cone = Surface::from(
            Cone::create_canonical_with_semi_angle(
                &k,
                placement,
                60.0,
                det::atan(slope).to_degrees(),
                Some(6.0),
                false,
                false,
            )
            .unwrap(),
        );
        let cone_uv = cone.natural_uv_domain_with_nurb(&k).unwrap().mid();
        let quadric = BlendQuadric::from_surface(&k, &cone, cone_uv, 1e-5).unwrap();
        let generator = BSplineCurve::create_canonical(&CanonicalData {
            dim: 3,
            degree: 1,
            control_points: &[
                placement.transform_point(Point3::new(60.0, 0.0, 0.0)),
                placement.transform_point(Point3::new(60.0 + 6.0 * slope, 0.0, 6.0)),
            ],
            form: BSplineCurveForm::Unspecified,
            knot_multiplicities: &[2, 2],
            knots: &[0.0, 1.0],
            knot_type: KnotType::PiecewiseBezierKnots,
            weights: None,
            trim: None,
        })
        .unwrap();
        assert!(
            crate::surface::implicit::curve_on_quadrics(&generator, &[quadric.implicit(); 2],)
                .unwrap(),
            "the exact generator lies on its cone's implicit equation"
        );
        let plane = Surface::from(
            Plane::create_canonical(&Axis2Placement::new(
                placement.transform_point(Point3::ZERO),
                placement.transform_vector(Vec3::new(0.0, 1.0, 0.0)),
                placement.transform_vector(Vec3::new(0.0, 0.0, 1.0)),
            ))
            .unwrap(),
        );
        let inputs = ClassInputs {
            uv: [
                plane.natural_uv_domain_with_nurb(&k).unwrap().mid(),
                cone.natural_uv_domain_with_nurb(&k).unwrap().mid(),
            ],
            offsets: [-radius, -radius],
            centre: placement.transform_point(Point3::new(-0.4, 59.6, 0.0)),
            tol: 1e-5,
            ball_on_collapsed: false,
            radii_can_change: false,
        };
        let blend = classify_supports(&k, [&plane, &cone], &inputs).unwrap();
        assert_eq!(blend.spine, BlendSpine::Conic);
        let mut conic = plane_section(blend.point, blend.dir, &blend.offsets[1]).unwrap();
        assert_eq!(conic.kind, ConicKind::Hyperbola);
        if (inputs.centre - conic.c).dot(conic.a1) < 0.0 {
            conic.branch = -1.0;
        }
        let t = conic_param(&conic, inputs.centre);
        let parts = rational_spine_parts(
            &k,
            &blend,
            vec![
                conic_segment(&conic, t - 0.0001, t),
                conic_segment(&conic, t, t + 0.0001),
            ],
            true,
            inputs.tol,
        )
        .unwrap();
        let CurveKind::BSpline(leader) = parts.center_line.as_ref().unwrap().kind() else {
            panic!("the conic leader is a rational quadratic");
        };
        let round = ExactRound::create(
            &k,
            ExactClass::Conic,
            [&plane, &cone],
            radius,
            Some(leader),
            inputs,
        )
        .unwrap();
        let mut net = parts.surface;
        let certified = round.recertify(&k, &net);
        if refused {
            let error = certified.unwrap_err();
            assert!(
                matches!(
                    error,
                    SolidError::InvalidInput { reason, .. }
                        if reason == "the spine is off the faces' offsets"
                ),
                "{error:?}"
            );
            return;
        }
        assert_eq!(certified.unwrap(), 0.0);
        net.set_exact_round(Some(round));
        let record = exact_to_record(&k, &net).unwrap();
        let rebuilt = exact_rebuild(&k, &record).unwrap();
        assert_eq!(
            rebuilt.procedural_blend().unwrap().recertify(&k).unwrap(),
            0.0
        );
        let mut off = record;
        let leader = off.leader.as_mut().unwrap();
        let normal = placement.x_axis();
        for (p, w) in leader
            .points
            .iter_mut()
            .zip(leader.weights.as_ref().unwrap())
        {
            p[0] += 0.001 * normal.x * w;
            p[1] += 0.001 * normal.y * w;
            p[2] += 0.001 * normal.z * w;
        }
        let error = exact_rebuild(&k, &off).unwrap_err();
        assert!(
            matches!(
                error,
                SolidError::InvalidInput { reason, .. }
                    if reason == "the spine is off the faces' offsets"
            ),
            "a spine off its plane is refused as off the offsets: {error:?}"
        );
    }

    /// A parabola stays a parabola when the plane's origin slides along the plane: a 45 degree
    /// cone about Z with its apex at the origin, cut by a plane parallel to a generator.
    #[test]
    fn a_parabola_is_found_wherever_the_planes_origin_lies_in_the_plane() {
        let cone = BlendQuadric {
            kind: QuadricKind::Cone,
            point: Point3::ZERO,
            dir: Vec3::new(0.0, 0.0, 1.0),
            radius: 0.0,
            angle: PI / 4.0,
            side: 1.0,
            tube: 0.0,
        };
        let normal = Vec3::new(1.0, 0.0, 1.0).unitize().unwrap();
        let near = det::powi(2.0_f64, -26);
        for slide in [0.0, 65536.0] {
            let conic = plane_section(Point3::new(near, slide, near), normal, &cone).unwrap();
            assert_eq!(conic.kind, ConicKind::Parabola, "origin slid by {slide}");
        }
    }

    /// #25714: a shallow cone (e.g. a 1.5° drafted cylinder whose apex lies ~2000 mm away) cut by
    /// a plane parallel to a generator (same 1.5° draft angle) produces a parabola whose NURBS
    /// segment near the part must pass `curve_on_quadrics` despite sub-ULP rounding in `l1`.
    #[test]
    fn a_shallow_cone_parabola_stays_on_the_cones_implicit_near_the_plane_origin() {
        use crate::surface::implicit::curve_on_quadrics;
        for deg in [1.5_f64, 0.5_f64] {
            let alpha = deg.to_radians();
            // Perturb the cone half-angle by 1 ULP, as `atan(tan(alpha))` round-trip does.
            let cone_angle = alpha + 1.5e-16;
            let apex_y = 55.0 / det::tan(cone_angle);
            let cone = BlendQuadric {
                kind: QuadricKind::Cone,
                point: Point3::new(0.0, apex_y, 0.0),
                dir: Vec3::new(0.0, -1.0, 0.0),
                radius: 0.0,
                angle: cone_angle,
                side: 1.0,
                tube: 0.0,
            };
            let plane_normal = Vec3::new(det::cos(alpha), det::sin(alpha), 0.0)
                .unitize()
                .unwrap();
            let plane_point = Point3::new(25.0, 0.0, 40.0);
            let plane_q = BlendQuadric {
                kind: QuadricKind::Plane,
                point: plane_point,
                dir: plane_normal,
                radius: 0.0,
                angle: 0.0,
                side: 1.0,
                tube: 0.0,
            };
            let conic = plane_section(plane_point, plane_normal, &cone).unwrap();
            assert_eq!(conic.kind, ConicKind::Parabola, "deg={deg}");
            let t0 = conic_param(&conic, plane_point);
            let seg = conic_segment(&conic, t0 - 2.0, t0 + 2.0);
            let [m0, m1, m2] = &seg.m.a;
            let cps: Vec<Point3> = (0..=2)
                .map(|i| {
                    let w = at(&seg.w, i);
                    Point3::new(at(m0, i) / w, at(m1, i) / w, at(m2, i) / w)
                })
                .collect();
            let spine = BSplineCurve::create_canonical(&CanonicalData {
                dim: 3,
                degree: 2,
                control_points: &cps,
                form: BSplineCurveForm::Unspecified,
                knot_multiplicities: &[3, 3],
                knots: &[0.0, 1.0],
                knot_type: KnotType::PiecewiseBezierKnots,
                weights: Some(&seg.w),
                trim: None,
            })
            .unwrap();
            assert!(
                curve_on_quadrics(&spine, &[plane_q.implicit(), cone.implicit()]).unwrap(),
                "parabola spine off shallow {deg}° cone offset"
            );

            // Moving the plane's stored origin far from the traced section along either
            // in-plane axis must leave `plane_section_near` on both quadrics.
            let in_plane_v = Vec3::new(-det::sin(alpha), det::cos(alpha), 0.0)
                .unitize()
                .unwrap();
            let in_plane_u = plane_normal.cross(in_plane_v).unitize().unwrap();
            for &(su, sv) in &[
                (100_000.0_f64, 0.0),
                (0.0, 100_000.0),
                (-100_000.0, -100_000.0),
            ] {
                let far_point = plane_point + in_plane_u * su + in_plane_v * sv;
                let far_conic =
                    plane_section_near(far_point, plane_normal, &cone, plane_point).unwrap();
                assert_eq!(far_conic.kind, ConicKind::Parabola);
                let ft0 = conic_param(&far_conic, plane_point);
                let fseg = conic_segment(&far_conic, ft0 - 2.0, ft0 + 2.0);
                let [fm0, fm1, fm2] = &fseg.m.a;
                let fcps: Vec<Point3> = (0..=2)
                    .map(|i| {
                        let w = at(&fseg.w, i);
                        Point3::new(at(fm0, i) / w, at(fm1, i) / w, at(fm2, i) / w)
                    })
                    .collect();
                let far_spine = BSplineCurve::create_canonical(&CanonicalData {
                    dim: 3,
                    degree: 2,
                    control_points: &fcps,
                    form: BSplineCurveForm::Unspecified,
                    knot_multiplicities: &[3, 3],
                    knots: &[0.0, 1.0],
                    knot_type: KnotType::PiecewiseBezierKnots,
                    weights: Some(&fseg.w),
                    trim: None,
                })
                .unwrap();
                assert!(
                    curve_on_quadrics(&far_spine, &[plane_q.implicit(), cone.implicit()]).unwrap(),
                    "parabola spine off shallow {deg}° cone with plane origin shifted ({su}, {sv})"
                );
            }
        }
    }

    /// A plane square to the axis up to rounding cuts a circle, whichever way the rounding
    /// goes: the frame of the section is not read from the rounding of `n x axis` (the 3-4-5
    /// axis, a few ulps off the plane's normal in each coordinate, and 1e-14 off).
    #[test]
    fn a_plane_square_to_the_axis_up_to_rounding_cuts_a_circle() {
        let normal = Vec3::new(0.6, 0.0, 0.8);
        let u = f64::EPSILON;
        let steps = [
            (0.0, 0.0),
            (u, 0.0),
            (-u, 0.0),
            (0.0, u),
            (0.0, -u),
            (u, -u),
            (-u, u),
            (3.0 * u, 2.0 * u),
            (1e-14, -1e-14),
        ];
        for (dx, dz) in steps {
            let dir = Vec3::new(0.6 + dx, 0.0, 0.8 + dz);
            let plane_point = Point3::ZERO + normal * 5.0;
            let cylinder = BlendQuadric {
                kind: QuadricKind::Cylinder,
                point: Point3::ZERO,
                dir,
                radius: 4.0,
                angle: 0.0,
                side: 1.0,
                tube: 0.0,
            };
            let cone = BlendQuadric {
                kind: QuadricKind::Cone,
                point: Point3::ZERO,
                dir,
                radius: 0.0,
                angle: 0.3,
                side: 1.0,
                tube: 0.0,
            };
            for (q, radius) in [(cylinder, 4.0), (cone, 5.0 * det::tan(0.3_f64))] {
                let kc = plane_section(plane_point, normal, &q).unwrap();
                assert_eq!(kc.kind, ConicKind::Ellipse, "{dx:e} {dz:e}");
                assert!((kc.a1.length() - radius).abs() < 1e-9, "{dx:e} {dz:e}");
                assert!((kc.a2.length() - radius).abs() < 1e-9, "{dx:e} {dz:e}");
                assert!(kc.a1.dot(kc.a2).abs() < 1e-9, "{dx:e} {dz:e}");
                assert!((kc.c - plane_point).length() < 1e-9, "{dx:e} {dz:e}");
                for i in 0..8 {
                    let p = conic_point(&kc, f64::from(i));
                    assert!((p - plane_point).dot(normal).abs() < 1e-12, "{dx:e} {dz:e}");
                    assert!(
                        ((p - plane_point).length() - radius).abs() < 1e-9,
                        "{dx:e} {dz:e}"
                    );
                }
            }
        }
    }

    /// A point of a tilted convex cylinder, far along the axis from the plane of the spine
    /// ellipse, reads at the spine parameter of the ball's centre for that point: the same
    /// angle round the axis where the ball is smaller than the cylinder's radius, half a turn
    /// on where it is larger and the offset lies past the axis (#18824).
    #[test]
    fn a_point_of_the_face_reads_where_its_balls_centre_lies_on_the_spine_ellipse() {
        let tau = 0.7f64;
        let axis = Vec3::new(0.0, det::sin(tau), det::cos(tau));
        let e1 = Vec3::new(1.0, 0.0, 0.0);
        let e2 = axis.cross(e1);
        let face = BlendQuadric {
            kind: QuadricKind::Cylinder,
            point: Point3::ZERO,
            dir: axis,
            radius: 1.0,
            angle: 0.0,
            side: 1.0,
            tube: 0.0,
        };
        let normal = Vec3::new(0.0, 1.0, 0.0);
        for ball in [0.3, 0.966, 1.4] {
            let q = face.offset(-ball, 1e-12);
            assert_eq!(q.side < 0.0, ball > 1.0);
            let at = Point3::new(0.0, 0.5, 0.0);
            let kc = plane_section(at, normal, &q).unwrap();
            assert_eq!(kc.kind, ConicKind::Ellipse);
            for i in 0..12 {
                let phi = 0.3 + 0.5 * f64::from(i);
                let radial = e1 * det::cos(phi) + e2 * det::sin(phi);
                // a point of the face 3 along the axis from the plane, and its ball's centre
                // moved along the axis onto the plane
                let x = axis * 3.0 + radial;
                let centre = x - radial * ball;
                let on_plane = centre - axis * ((centre - at).dot(normal) / axis.dot(normal));
                let truth = conic_param(&kc, on_plane);
                let read = ellipse_param_about_axis(&kc, at, normal, &q, &face, x).unwrap();
                let off = det::sin(read - truth).abs() + (1.0 - det::cos(read - truth));
                assert!(
                    off < 1e-12,
                    "ball {ball} phi {phi}: read {read} truth {truth}"
                );
            }
        }
    }

    /// A point the axis reading cannot place is refused as the caller's input, with status
    /// `SM_ERR`, not read about the conic's centre: one on the axis (the half-line from the
    /// axis has no direction) and one read against a cylinder whose axis crosses the plane
    /// outside the conic (the half-line misses it, or crosses it behind the axis).
    #[test]
    fn a_point_the_axis_reading_cannot_place_is_refused() {
        let face = BlendQuadric {
            kind: QuadricKind::Cylinder,
            point: Point3::ZERO,
            dir: Vec3::new(0.0, 0.6, 0.8),
            radius: 1.0,
            angle: 0.0,
            side: 1.0,
            tube: 0.0,
        };
        let q = face.offset(-0.3, 1e-12);
        let (at, normal) = (Point3::new(0.0, 0.5, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let kc = plane_section(at, normal, &q).unwrap();
        // the refusal's numbers: (length, discriminant, crossing)
        let refused = |r: Result<f64>| -> (f64, f64, Option<f64>) {
            let e = r.unwrap_err();
            assert_eq!(e.kind(), crate::error::ErrorKind::InvalidInput, "{e:?}");
            assert_eq!(e.sm_status(), Some(crate::error::SM_ERR), "{e:?}");
            match e.blend_failure() {
                Some(BlendFailure::ExactBlendAxisCannotPlaceEdge {
                    length,
                    discriminant,
                    crossing,
                }) => (*length, *discriminant, *crossing),
                other => panic!("{other:?}"),
            }
        };
        // on the axis, 3 along it from the origin: no direction, no crossing computed
        let (length, _, crossing) = refused(ellipse_param_about_axis(
            &kc,
            at,
            normal,
            &q,
            &face,
            face.dir * 3.0,
        ));
        assert!(length <= EFF_ZERO, "{length}");
        assert_eq!(crossing, None);
        // a cylinder 10 off to the side: its axis crosses the plane outside the conic; a
        // point further out reads along a half-line pointing away from the conic (its line
        // crosses the conic behind the axis), and one off sideways along a half-line that
        // passes the conic by
        let mut far = q;
        far.point = Point3::new(10.0, 0.0, 0.0);
        let read = |x: Point3| {
            refused(ellipse_param_about_axis(
                &kc,
                at,
                normal,
                &far,
                &face,
                x + face.dir * 3.0,
            ))
        };
        let (_, discriminant, crossing) = read(Point3::new(12.0, 0.0, 0.0));
        assert!(discriminant >= 0.0, "{discriminant}");
        assert!(crossing.is_some_and(|mu| mu <= 0.0), "{crossing:?}");
        let (_, discriminant, crossing) = read(Point3::new(10.0, 0.0, 5.0));
        assert!(discriminant < 0.0, "{discriminant}");
        assert_eq!(crossing, None);
    }

    /// A plane that meets the quadric in no conic says how it fails, with status `SM_ERR`.
    #[test]
    fn planes_missing_a_sphere_or_an_axial_cylinder_report_empty_sections() {
        let quadric = |kind: QuadricKind| BlendQuadric {
            kind,
            point: Point3::ZERO,
            dir: Vec3::new(0.0, 0.0, 1.0),
            radius: 4.0,
            angle: 0.0,
            side: 1.0,
            tube: 0.0,
        };
        let missed = plane_section(
            Point3::new(0.0, 0.0, 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            &quadric(QuadricKind::Sphere),
        )
        .unwrap_err();
        assert_eq!(
            missed.blend_failure(),
            Some(&BlendFailure::SectionNotConic {
                reason: SectionShape::Empty,
                quadratic_scale: 1.0,
                discriminant: None,
                centered_value: Some(84.0),
            })
        );
        assert_eq!(missed.sm_status(), Some(crate::error::SM_ERR));
        // a plane along the cylinder's axis, outside it
        let missed_cylinder = plane_section(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            &quadric(QuadricKind::Cylinder),
        )
        .unwrap_err();
        // y^2 + 84 = 0 has discriminant -336: this is empty, not lines.
        assert_eq!(
            missed_cylinder.blend_failure(),
            Some(&BlendFailure::SectionNotConic {
                reason: SectionShape::Empty,
                quadratic_scale: 1.0,
                discriminant: Some(-336.0),
                centered_value: None,
            })
        );
        assert_eq!(missed_cylinder.sm_status(), Some(crate::error::SM_ERR));
    }

    /// Closed forms distinguish unsupported sections, real lines, and a tangent point.
    #[test]
    fn unusable_sections_distinguish_lines_a_point_and_no_quadratic_form() {
        let sphere = BlendQuadric {
            kind: QuadricKind::Sphere,
            point: Point3::ZERO,
            dir: Vec3::Z,
            radius: 4.0,
            ..BlendQuadric::default()
        };
        let cylinder = BlendQuadric {
            kind: QuadricKind::Cylinder,
            ..sphere
        };
        let cone = BlendQuadric {
            kind: QuadricKind::Cone,
            angle: PI / 4.0,
            ..sphere
        };
        let plane = BlendQuadric {
            kind: QuadricKind::Plane,
            ..sphere
        };
        for (q, point, normal, reason, discriminant, centered_value) in [
            // y^2 - 16 = 0 gives two axial lines, discriminant 64.
            (
                cylinder,
                Point3::ZERO,
                Vec3::X,
                SectionShape::Lines,
                Some(64.0),
                None,
            ),
            // y^2 = 0 gives the cylinder's one tangent line.
            (
                cylinder,
                Vec3::X * 4.0,
                Vec3::X,
                SectionShape::Lines,
                Some(0.0),
                None,
            ),
            // x^2 + y^2 = 0 at the sphere's north pole is a point.
            (
                sphere,
                Vec3::Z * 4.0,
                Vec3::Z,
                SectionShape::Point,
                None,
                Some(0.0),
            ),
            (
                plane,
                Point3::ZERO,
                Vec3::Z,
                SectionShape::NoQuadraticForm,
                None,
                None,
            ),
            // A cone through its apex cut by an axial plane is two lines, not a point.
            (
                cone,
                Point3::ZERO,
                Vec3::X,
                SectionShape::Lines,
                None,
                Some(0.0),
            ),
        ] {
            let result = plane_section(point, normal, &q);
            assert!(result.is_err());
            if let Err(e) = result {
                assert!(
                    matches!(
                        e.blend_failure(),
                        Some(BlendFailure::SectionNotConic {
                            reason: actual,
                            discriminant: actual_discriminant,
                            centered_value: actual_centered,
                            ..
                        }) if *actual == reason && *actual_discriminant == discriminant
                            && *actual_centered == centered_value
                    ),
                    "{e:?}"
                );
                assert_eq!(e.sm_status(), Some(crate::error::SM_ERR));
            }
        }
    }

    /// The three tangent-cone stops stay failures, but no longer share an isolated-node phrase.
    #[test]
    fn nodal_tangent_cones_distinguish_isolated_higher_order_and_pure_cross_terms() {
        let sphere = BlendQuadric {
            kind: QuadricKind::Sphere,
            point: Point3::ZERO,
            radius: 1.0,
            ..BlendQuadric::default()
        };
        let other_sphere = BlendQuadric {
            point: Vec3::Z * 2.0,
            ..sphere
        };
        let diagonal = std::f64::consts::FRAC_1_SQRT_2;
        let cylinder = BlendQuadric {
            kind: QuadricKind::Cylinder,
            dir: Vec3::new(diagonal, diagonal, 0.0),
            ..sphere
        };
        let other_cylinder = BlendQuadric {
            dir: Vec3::new(diagonal, -diagonal, 0.0),
            ..cylinder
        };
        let cases = [
            // At z=1 the spheres' gradients oppose, C=2I and d=-4.
            (sphere, other_sphere, Vec3::Z, BlendFailure::NodalArcUnavailable {
                reason: NodalArcReason::IsolatedNode,
                discriminant: Some(-4.0),
                candidates: 0,
            }),
            // Identical quadrics have C=0 on the tangent plane.
            (sphere, sphere, Vec3::Z, BlendFailure::NodalArcUnavailable {
                reason: NodalArcReason::HigherOrderContact,
                discriminant: Some(0.0),
                candidates: 0,
            }),
            // Equal diagonal terms cancel exactly; the xy terms have opposite signs.
            (cylinder, other_cylinder, Vec3::Z, BlendFailure::Defect {
                why: "forming the nodal branch tangents rejected a pure cross-term form, whose \
                      positive discriminant gives two real branch tangents",
            }),
            (sphere, sphere, Point3::ZERO, BlendFailure::Defect {
                why: "forming the nodal quartic's tangent cone found a zero gradient on its first \
                      offset, though the nodal classification excludes collapsed sphere and \
                      cylinder offsets and a cone's apex",
            }),
        ];
        for (a, b, node, cause) in cases {
            let result = nodal_quartic(&a, &b, node, Vec3::X, Vec3::Y, false);
            assert!(result.is_err());
            if let Err(e) = result {
                assert_eq!(e.blend_failure(), Some(&cause));
                assert_eq!(e.kind(), cause.class());
                assert_eq!(e.sm_status(), Some(crate::error::SM_ERR));
            }
        }
    }

    /// The original nodal pair satisfies both offset equations, including its last end.
    #[test]
    fn two_touching_cylinders_meet_in_a_nodal_quartic_its_segments_on_both() {
        // r3.5 about z and r1.5 about x through (0, 2, 0): touching at (0, 3.5, 0)
        let cyl = |point: Point3, dir: Vec3, radius: f64| BlendQuadric {
            kind: QuadricKind::Cylinder,
            point,
            dir,
            radius,
            angle: 0.0,
            side: 1.0,
            tube: 0.0,
        };
        let a = cyl(Point3::ZERO, Vec3::new(0.0, 0.0, 1.0), 3.5);
        let b = cyl(Point3::new(0.0, 2.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.5);
        let node = Point3::new(0.0, 3.5, 0.0);
        let on = |phi: f64| {
            let y = 2.0 + 1.5 * det::cos(phi);
            Point3::new((3.5f64 * 3.5 - y * y).sqrt(), y, 1.5 * det::sin(phi))
        };
        let arc = nodal_quartic(
            &a,
            &b,
            node,
            on(0.3) - node,
            on(2.0 * PI - 0.3) - node,
            false,
        )
        .unwrap();
        // the ends where they were asked for, every point on both
        let end = |s: f64| {
            let point = arc.segment(s, s);
            v_eval(&point.m, 0.0) / eval(&point.w, 0.0)
        };
        let mut worst = 0.0f64;
        for i in 0..=64 {
            let x = end(f64::from(i) / 64.0);
            worst = worst.max(a.distance(x).abs()).max(b.distance(x).abs());
        }
        let seg = arc.segment(0.25, 0.5);
        assert!((v_eval(&seg.m, 0.5) / eval(&seg.w, 0.5)).distance(end(0.375)) < 1e-13);
        // A rational exact-class spine must satisfy the offsets to rounding, including
        // the last end, where the old power-basis construction lost about 1e-10.
        let rounding = crate::nurbs::math::gamma(64) * a.radius;
        assert!(worst < rounding, "{worst:e} exceeds {rounding:e}");
        assert!(end(0.0).distance(on(0.3)) < 1e-14);
        // The supplied end direction is itself rounded and its projection near the
        // cone's base ray is ill-conditioned. Keep the original endpoint-match bar;
        // exactness is proved on both offsets, coefficient by coefficient below.
        assert!(end(1.0).distance(on(2.0 * PI - 0.3)) < 1e-9);
        for i in 0..16 {
            let lo = f64::from(i) / 16.0;
            let hi = f64::from(i + 1) / 16.0;
            let curve = segment_curve(&arc.segment(lo, hi));
            assert!(
                crate::surface::implicit::curve_on_quadrics(&curve, &[a.implicit(), b.implicit()])
                    .unwrap(),
                "segment {i} is not identically on both offsets"
            );
        }
    }

    /// The identities survive changes of scale, frame, ordering and projective chart.
    #[test]
    fn nodal_quartic_identities_hold_at_other_scales_frames_and_directions() {
        for size in [1e-3, 1.0, 1e3] {
            for angle in [0.0_f64, 0.7] {
                let origin = Point3::new(7.0, -4.0, 2.0) * size;
                let rotate = |v: Vec3| {
                    Vec3::new(
                        det::cos(angle) * v.x - det::sin(angle) * v.y,
                        det::sin(angle) * v.x + det::cos(angle) * v.y,
                        v.z,
                    )
                };
                let cylinder = |point: Point3, dir: Vec3, radius: f64| BlendQuadric {
                    kind: QuadricKind::Cylinder,
                    point,
                    dir,
                    radius,
                    angle: 0.0,
                    side: 1.0,
                    tube: 0.0,
                };
                for (r, rho) in [(3.5, 1.5), (7.0, 1.0)] {
                    let a = cylinder(origin, Vec3::new(0.0, 0.0, 1.0), r * size);
                    let b = cylinder(
                        origin + rotate(Vec3::new(0.0, r - rho, 0.0)) * size,
                        rotate(Vec3::new(1.0, 0.0, 0.0)),
                        rho * size,
                    );
                    let node = origin + rotate(Vec3::new(0.0, r, 0.0)) * size;
                    let from_node = |phi: f64| {
                        let y = r - rho + rho * det::cos(phi);
                        rotate(Vec3::new(
                            (r * r - y * y).sqrt(),
                            y - r,
                            rho * det::sin(phi),
                        )) * size
                    };
                    for (first, second) in [(a, b), (b, a)] {
                        for reversed in [false, true] {
                            let (from, to) = if reversed {
                                (from_node(2.0 * PI - 0.3), from_node(0.3))
                            } else {
                                (from_node(0.3), from_node(2.0 * PI - 0.3))
                            };
                            for base in [false, true] {
                                let arc =
                                    nodal_quartic(&first, &second, node, from, to, base).unwrap();
                                for i in 0..16 {
                                    let lo = f64::from(i) / 16.0;
                                    let hi = f64::from(i + 1) / 16.0;
                                    let curve = segment_curve(&arc.segment(lo, hi));
                                    assert!(
                                        crate::surface::implicit::curve_on_quadrics(&curve, &[first.implicit(), second.implicit()]).unwrap(),
                                        "size {size}, angle {angle}, radii {r}/{rho}, reversed {reversed}, base {base}, segment {i}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Non-cylinder pairs with independent closed-form intersection points.
    ///
    /// The cylinder/sphere has x²+y²=4 and z²=8-4x. For the cone/sphere,
    /// x²+y²=z² and x=-z²/2+3z-2. The cylinder/cone uses the circle
    /// (x-1)²+(z-3)²=2 and y²=z²-x². For the two cones, l=z+x, h=z-x
    /// give lh=y² and l(l-4)²=2√2 y²(y+4); t=(l-4)/y parametrizes them.
    /// Their normals agree at the stated nodes; the two cone axes are skew.
    fn other_nodal_pairs() -> [([BlendQuadric; 2], Point3, [Point3; 2]); 4] {
        let cylinder = |point, dir, radius| BlendQuadric {
            kind: QuadricKind::Cylinder,
            point,
            dir,
            radius,
            ..BlendQuadric::default()
        };
        let sphere = |point, radius| BlendQuadric {
            kind: QuadricKind::Sphere,
            point,
            radius,
            ..BlendQuadric::default()
        };
        let cone = BlendQuadric {
            kind: QuadricKind::Cone,
            dir: Vec3::new(0.0, 0.0, 1.0),
            angle: PI / 4.0,
            ..BlendQuadric::default()
        };
        let cylinder_sphere = |phi: f64| {
            let x = 2.0 * det::cos(phi);
            Point3::new(x, 2.0 * det::sin(phi), (8.0 - 4.0 * x).sqrt())
        };
        let cone_sphere = |z: f64| {
            let x = -0.5 * z * z + 3.0 * z - 2.0;
            Point3::new(x, (z * z - x * x).sqrt(), z)
        };
        let cylinder_cone = |phi: f64| {
            let x = 1.0 + 2.0_f64.sqrt() * det::cos(phi);
            let z = 3.0 + 2.0_f64.sqrt() * det::sin(phi);
            Point3::new(x, (z * z - x * x).sqrt(), z)
        };
        let cone_cone = |t: f64| {
            let c = 2.0 * 2.0_f64.sqrt();
            let y = 4.0 * (c - t * t) / (t * t * t - c);
            let l = 4.0 + t * y;
            let h = y * y / l;
            Point3::new(0.5 * (l - h), y, 0.5 * (l + h))
        };
        [
            (
                [
                    sphere(Point3::new(-2.0, 0.0, 0.0), 4.0),
                    cylinder(Point3::ZERO, Vec3::new(0.0, 0.0, 1.0), 2.0),
                ],
                Point3::new(2.0, 0.0, 0.0),
                [cylinder_sphere(0.4), cylinder_sphere(1.2)],
            ),
            (
                [sphere(Point3::new(-2.0, 0.0, 6.0), 32.0_f64.sqrt()), cone],
                Point3::new(2.0, 0.0, 2.0),
                [cone_sphere(2.6), cone_sphere(3.4)],
            ),
            (
                [
                    cylinder(
                        Point3::new(1.0, 0.0, 3.0),
                        Vec3::new(0.0, 1.0, 0.0),
                        2.0_f64.sqrt(),
                    ),
                    cone,
                ],
                Point3::new(2.0, 0.0, 2.0),
                [
                    cylinder_cone(-PI / 4.0 + 0.3),
                    cylinder_cone(-PI / 4.0 + 0.9),
                ],
            ),
            (
                [
                    cone,
                    BlendQuadric {
                        point: Point3::new(2.0, -4.0, 2.0),
                        dir: Vec3::new(-0.5, std::f64::consts::FRAC_1_SQRT_2, 0.5),
                        ..cone
                    },
                ],
                Point3::new(2.0, 0.0, 2.0),
                [cone_cone(1.6), cone_cone(1.64)],
            ),
        ]
    }

    /// Each accepted mixed pair's quartic is identically on both quadrics in either chart.
    #[test]
    fn nodal_sphere_and_cone_pairs_satisfy_both_offset_identities() {
        for (offsets, node, ends) in other_nodal_pairs() {
            for q in offsets {
                assert!(q.distance(node) < 1e-14);
                for end in ends {
                    assert!(q.distance(end) < 1e-14);
                }
            }
            for reversed in [false, true] {
                let [a, b] = if reversed {
                    [offsets[1], offsets[0]]
                } else {
                    offsets
                };
                let mut blend = ExactBlend {
                    offsets: [a, b],
                    radius: 0.125,
                    ..ExactBlend::default()
                };
                crate::blend::fillet_exact::class::classify_blend_spine(ends[0], 1e-7, &mut blend);
                assert_eq!(blend.spine, BlendSpine::NodalQuartic, "{a:?}, {b:?}");
                assert!(blend.point.distance(node) < 1e-14);
                for base in [false, true] {
                    for [from, to] in [ends, [ends[1], ends[0]]] {
                        let arc =
                            nodal_quartic(&a, &b, node, from - node, to - node, base).unwrap();
                        // The original nodal test's endpoint-correspondence bar: the
                        // supplied ray is rounded. These checks also exclude a constant
                        // node, which would satisfy both quadric equations vacuously.
                        for (t, expected) in [(0.0, from), (1.0, to)] {
                            let end = arc.segment(t, t);
                            let actual = v_eval(&end.m, 0.0) / eval(&end.w, 0.0);
                            assert!(
                                actual.distance(expected) < 1e-9,
                                "{a:?}, {b:?}, base {base}, end {t}"
                            );
                        }
                        for i in 0..16 {
                            let curve = segment_curve(
                                &arc.segment(f64::from(i) / 16.0, f64::from(i + 1) / 16.0),
                            );
                            assert!(
                                crate::surface::implicit::curve_on_quadrics(
                                    &curve,
                                    &[a.implicit(), b.implicit()]
                                )
                                .unwrap(),
                                "{a:?}, {b:?}, base {base}, segment {i}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// The analytic support with the quadric's normal, plus a regular UV for classification.
    fn quadric_support(k: &Kernel, q: BlendQuadric) -> (Surface, Point2) {
        let axis = if q.kind == QuadricKind::Sphere {
            Vec3::new(0.0, 0.0, 1.0)
        } else {
            q.dir
        };
        let x = if axis.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let x = (x - axis * x.dot(axis)).unitize().unwrap();
        let origin = if q.kind == QuadricKind::Cone {
            q.point + axis
        } else {
            q.point
        };
        let frame = Axis2Placement::new(origin, x, axis.cross(x));
        let mut surface = match q.kind {
            QuadricKind::Sphere => {
                Surface::from(Sphere::create_canonical(k, &frame, q.radius).unwrap())
            }
            QuadricKind::Cylinder => {
                Surface::from(Cone::create_canonical_cylinder(k, &frame, q.radius).unwrap())
            }
            QuadricKind::Cone => Surface::from(
                Cone::create_canonical_with_semi_angle(
                    k,
                    &frame,
                    det::tan(q.angle),
                    q.angle * 180.0 / PI,
                    Some(6.0),
                    false,
                    false,
                )
                .unwrap(),
            ),
            _ => panic!("a mixed nodal support is a sphere, cylinder or cone"),
        };
        if q.side < 0.0 {
            surface.reverse(k, SurfParamType::U).unwrap();
        }
        let uv = surface.natural_uv_domain_with_nurb(k).unwrap().mid();
        let read = BlendQuadric::from_surface(k, &surface, uv, 1e-7).unwrap();
        assert_eq!(read.kind, q.kind);
        assert_eq!(read.side, q.side);
        (surface, uv)
    }

    /// Mixed pairs retain certified definitions for both contact directions and all normal signs.
    #[test]
    fn nodal_sphere_and_cone_rounds_keep_zero_bound_definitions() {
        let k = Kernel::default();
        let radius = 0.125;
        for (offsets, node, [from, to]) in other_nodal_pairs() {
            for swapped in [false, true] {
                let offsets = if swapped {
                    [offsets[1], offsets[0]]
                } else {
                    offsets
                };
                for sides in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
                    for toward in [1.0, -1.0] {
                        let offsets = [
                            BlendQuadric {
                                side: sides[0],
                                ..offsets[0]
                            },
                            BlendQuadric {
                                side: sides[1],
                                ..offsets[1]
                            },
                        ];
                        let contact = sides.map(|side| toward * side);
                        let signed = contact.map(|sign| -radius * sign);
                        let faces = [
                            offsets[0].offset(-signed[0], 1e-7),
                            offsets[1].offset(-signed[1], 1e-7),
                        ];
                        let [(a, uv_a), (b, uv_b)] = faces.map(|face| quadric_support(&k, face));
                        let inputs = ClassInputs {
                            uv: [uv_a, uv_b],
                            offsets: signed,
                            centre: from,
                            tol: 1e-7,
                            ball_on_collapsed: false,
                            radii_can_change: false,
                        };
                        let blend = classify_supports(&k, [&a, &b], &inputs).unwrap();
                        assert_eq!(
                            blend.spine,
                            BlendSpine::NodalQuartic,
                            "{offsets:?}, {contact:?}"
                        );
                        assert_eq!(blend.contact, contact);
                        assert_eq!(blend.faces.map(|face| face.side), sides);
                        assert!(blend.point.distance(node) < inputs.tol);
                        let arc = nodal_quartic(
                            &blend.offsets[0],
                            &blend.offsets[1],
                            blend.point,
                            from - blend.point,
                            to - blend.point,
                            false,
                        )
                        .unwrap();
                        let parts = rational_spine_parts(
                            &k,
                            &blend,
                            arc.segments(0.0, 1.0),
                            true,
                            inputs.tol,
                        )
                        .unwrap();
                        let mut net = parts.surface;
                        let center_line = parts.center_line.unwrap();
                        let CurveKind::BSpline(leader) = center_line.kind() else {
                            panic!("the nodal leader is a rational quartic");
                        };
                        let domain = net.natural_uv_domain_with_nurb(&k).unwrap();
                        let round = ExactRound::create(
                            &k,
                            ExactClass::NodalQuartic,
                            [&a, &b],
                            radius,
                            Some(leader),
                            inputs,
                        )
                        .unwrap();
                        if let Err(e) = round.recertify(&k, &net) {
                            panic!("{offsets:?}, {contact:?}: {e}");
                        }
                        net.set_exact_round(Some(round));
                        assert_eq!(
                            net.procedural_blend().unwrap().exact().unwrap().bound(),
                            0.0
                        );
                        assert_eq!(net.procedural_blend().unwrap().recertify(&k).unwrap(), 0.0);
                        for i in 0..=4 {
                            let u = domain.evaluate(f64::from(i) / 4.0, 0.0).x;
                            let centre = leader.evaluate_point(u).unwrap();
                            for j in 0..=4 {
                                let p = net
                                    .evaluate_point(
                                        &k,
                                        Point2::new(u, domain.evaluate(0.0, f64::from(j) / 4.0).y),
                                    )
                                    .unwrap();
                                assert!((p.distance(centre) - radius).abs() < 1e-13);
                                if j == 0 {
                                    assert!(faces[0].distance(p) < 1e-13);
                                }
                                if j == 4 {
                                    assert!(faces[1].distance(p) < 1e-13);
                                }
                            }
                        }
                        let record = exact_to_record(&k, &net).unwrap();
                        let bytes = serde_json::to_vec(&record).unwrap();
                        let record = serde_json::from_slice(&bytes).unwrap();
                        let rebuilt = exact_rebuild(&k, &record).unwrap();
                        assert_eq!(
                            rebuilt.procedural_blend().unwrap().recertify(&k).unwrap(),
                            0.0
                        );
                    }
                }
            }
        }
    }
}
