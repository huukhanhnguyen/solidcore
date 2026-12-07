// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The setback corner: where rounds meet at a vertex and stop short of it, each at its
//! setback, the hole they leave is filled by patches that meet the rounds and the faces to
//! the order asked (tangent, G1, or curvature continuous, G2).
//!
//! Not in the pinned upstream: the SolidCraft fork's `source/SMLib/src/SmBlendSetback.cpp`
//! and `source/SMLib/inc/SmBlendSetback.h` (tangency-labs/smlib PR #79: `870c970` the module,
//! the setback distances and the ease moved out of the executive; `beba428` the fill by the
//! setback split; `3fdb76b` a refusal's reason handed back; `52da453` a setback patch leaves its
//! round at the speed of its whole spoke). tangency-labs/solidcore#2273.
//!
//! The pieces, each usable on its own:
//! - [`distances`]: each round's setback, by the owner's rule (the larger of `1.5 r` and the
//!   least setback, where the rails of the rounds beside it cross on their common face, plus
//!   `0.25 r`);
//! - [`ease_surface`]: a round's sections eased from its own into another section (the
//!   curvature continuous one a G2 fill needs) over a stretch of its rails;
//! - [`fill_hole`]: the hole's patches, by the setback split: one setback patch per round,
//!   between its end section, the two faces and an inner curve, and an n-sided interior region
//!   within the inner curves, split into n quadrilaterals at its centre.
//!
//! The interior region is one polynomial map F of a regular n-gon (the domain) into space,
//! and each of its quadrilaterals F composed with the bilinear map of a quarter of the n-gon
//! onto the unit square: the interior parts meet each other as one surface (no conditions
//! between them, at their centre neither). A setback patch, of degree `2k + 1` across the hole
//! (k the order), takes its first `k + 1` rows from the round's own homogeneous derivatives at
//! its end section and its last `k + 1` from F's derivatives across the n-gon's edge, F
//! composed with the map `(u, v) -> e(v) + (1 - u) d(v)` (e the edge, d a field of directions
//! out of the n-gon along it, the two fields at an n-gon vertex opposite): it meets the round
//! to order k in homogeneous coordinates and the interior parts to order k by that map, both
//! exactly. It meets the faces to order k where its first `k + 1` columns lie on the face's
//! plane: on the round's side the round's do (it meets the face to that order), on the
//! interior's side F is held to it, linear conditions on F's coefficients. F is otherwise the
//! one of least bending energy (the sum over the patches of the integral of
//! `|R_uu|^2 + 2 |R_uv|^2 + |R_vv|^2`), at the least degree whose conditions can be met: the
//! conditions are met exactly, the energy only chooses among the maps that meet them.
//!
//! [`fill_hole_to`] takes the order at the rounds (and between the fill's own parts) and the
//! order at the faces apart ([`FillOrders`]): a circular round meets its faces only to G1, so no
//! regular patch through its end section is G2 to a face where the two meet (Meusnier). A fill
//! of a higher order at the rounds than at the faces takes the rounds' rows from their geometry,
//! the arc about the ball's centre (`geometric_rows`), not their parametrization. A fill G2 to
//! the faces as well takes rounds eased into a curvature-continuous section first
//! ([`ease_surface`]).
//!
//! A round's jets come in the section's standard form across (`round_jets`): a round is one
//! rational span across, so its section is its rows only up to a Moebius map of the parameter
//! across (`w_j -> w_j c^j`) and a reversal; the standard form (the row's end weights equal, at
//! every rail parameter, to the jets' order) removes the map, the cycle the reversal. With the
//! rails' mean arc length along, two parametrizations of one round give the same jets. The
//! planar fills take them as their rounds' rows, except where the fill's order at the rounds is
//! above its faces': there rows 0 to 2 come from `geometric_rows`. The fill beside a curved
//! face takes rows 0 and 1 from its own `geometric_rows` and these jets for the round's
//! curvature. A G2 fill's setback patch measures its spoke on the rows it takes.
//!
//! Faces are planes (a curved face is not filled here yet). Every patch lies in the convex
//! hull of its control points (all weights positive), so [`containment`]'s bound is certified.
//!
//! Nothing in the kernel calls [`distances`], [`fill_hole`] or [`containment`] (neither does
//! anything in the fork's SMLib at `5e8c9c1`: only its capi tests do), so they change no
//! existing result. [`ease_surface`] is the fork's `sm_EaseSurface` moved here unchanged; the
//! executive's ease (`FilletSession::set_corner_ease`) calls it as before.
//!
//! | Rust                         | Fork (`SmBlendSetback`)                    |
//! |------------------------------|--------------------------------------------|
//! | [`EaseRamp`]                 | `SmEaseRamp`                               |
//! | [`ease_surface`]             | `SmBlendSetback::EaseSurface`              |
//! | `split_bezier` (private)     | `sm_SplitBezier`                           |
//! | `restrict_bezier` (private)  | `sm_RestrictBezier`                        |
//! | `ease_law_on_span` (private) | `sm_EaseLawOnSpan`                         |
//! | `binomial` (private)         | `sm_Binomial`                              |
//! | `raise_knot` (private)       | `sm_RaiseKnot`                             |
//! | [`Face`], [`Edge`]           | `SmBlendSetback::Face`, `SmBlendSetback::Edge` |
//! | [`distances`], [`Setbacks`]  | `SmBlendSetback::Distances` (its out-params) |
//! | [`Refusal`]                  | a status with `Fill::m_pReason` / `*ppReason` (`SM_SB_FAIL`) |
//! | [`Round`]                    | `SmBlendSetback::Round`                    |
//! | [`Fill`]                     | `SmBlendSetback::Fill`                     |
//! | [`fill_hole`]                | `SmBlendSetback::FillHole`                 |
//! | [`containment`]              | `SmBlendSetback::Containment`              |
//! | `Hom`, `axpy` (private)      | `sm_SbH`, `sm_SbZero`, `sm_SbAxpy`         |
//! | `bern_mul`, `bern_elevate` (private) | `sm_SbMul`, `sm_SbElevate`         |
//! | `Tensor`, `tensor_mul`, `tensor_elevate` (private) | `sm_SbT`, `sm_SbTMul`, `sm_SbTElevate` |
//! | `basis` (private)            | `sm_SbBasis`                               |
//! | `Net`, `second`, `first` (private) | `sm_SbNet`, `sm_SbSecond`, `sm_SbFirst` |
//! | `round_jets` (private)       | `sm_SbRoundJets`                           |
//! | `monomials`, `along_line`, `over_patch` (private) | `sm_SbMonomials`, `sm_SbAlong`, `sm_SbOver` |
//! | `GX`, `GW` (private)         | `SM_SB_GX`, `SM_SB_GW`                     |
//! | `affine_solutions` (private) | `sm_SbAffineSolutions`                     |
//! | `least_squares` (private)    | `sm_SbLeastSquares`                        |
//!
//! Deviations: out-params are return values; a refusal's status and reason are one
//! [`Refusal`] (the fork's `Fill` is cleared on refusal, so no fill is returned then);
//! `SER`/`NER` of a call is that call's error, with no reason. The context argument of
//! `EaseSurface` is dropped (it uses it only to copy and build surfaces); `FillHole`,
//! `FillHoleProbe` and `CertifiedScale` take the kernel (smlib#104 evaluates the rounds
//! through it). A round's surface is a [`Surface`] that has a B-spline part (the fork's
//! `const SmBSplineSurface *`, of which an exact round's cylinder, cone or torus and a
//! procedural blend are kinds): its evaluations are its own kind's, as the fork's virtual
//! calls are, and its jets come from a copy of its B-spline part. The
//! orientation test of `sm_EaseSurface` evaluates the B-spline (#1376). Where the fork's
//! unsigned arithmetic would wrap into an out-of-bounds read (an index or row below what it
//! subtracts) the port returns `SM_ERR`, and a least-squares system with fewer rows than
//! columns (where the fork would allocate a wrapped size) is not solvable (`FALSE`); the
//! fork's cases never reach these. The moved ease's errors name this module as their
//! operation; their statuses are unchanged. Not the fork's (tangency-labs/solidcore#2697):
//! `round_jets` puts its rows in the section's standard form across and returns no
//! `rdDtDs`; the G2 fill's spokes are measured on the rows the patch takes, not on the round's own
//! evaluation at the middle of its parameter across. Not the fork's (#16408): a G2 fill's
//! interior map is taken at the least degree that meets its conditions and leaves no patch
//! whose control net turns back (`check_brep`'s `SmBSplineSurface` test #5), and is refused
//! with [`SETBACK_G2_NET_TURNS_BACK`] where no degree up to 9 does. No recursion.

#![allow(clippy::neg_cmp_op_on_partial_ord)] // the fork's NaN-safe tests

use crate::error::blend::{BlendFailure, CornerInput, CornerStep, EaseStop};
use crate::error::{Failure, Result, SolidError, SM_ERR_NULL_POINTER};
use crate::geom::extent2d::Extent2d;
use crate::geom::vector2d::{Point2, Vec2};
use crate::geom::vector3d::sqrt;
use crate::kernel::Kernel;
use crate::math::det;
use crate::math::{Point3, Vec3, EFF_ZERO, PI};
use crate::nurbs::b_spline_curve::KnotType;
use crate::nurbs::b_spline_surface::{
    BSplineSurface, BSplineSurfaceForm, CanonicalSurfaceData, SurfParamType,
};
use crate::surface::surface::assert_valid::grid_has_non_monotonic_points_to_rounding;
use crate::surface::surface::{Surface, SurfaceKind};

mod certify;
mod convexity;
mod curved;
mod face_plane;
mod graph;
mod qp;
mod saddle;
mod scale;
mod spring;

pub use curved::{no_more_concave, round_end_curvature};
pub use face_plane::{FacePlane, Hom2};
pub use spring::{spring_curve, SpringCurve, SpringHalf};

pub use scale::{bisect_thousandths, model_rounds, unequal_radii};
pub use scale::{certified_scale, CertifiedScale};

const OP: &str = "blend::blend_setback";

/// An index or size past a table of the setback fill ([`WHY_TABLE`], status `SM_ERR`): one
/// condition at every index helper and size step of the fill and its child modules. Cold
/// and out of line, so that the helpers ([`el`], [`el_ref`], [`el_mut`]) stay small enough to
/// inline into the fill's coefficient loops.
#[cold]
#[inline(never)]
#[track_caller]
fn past_table() -> SolidError {
    defect(WHY_TABLE)
}

/// The setback fill's tables (its jets, nets, Bernstein and tensor coefficients, programme
/// rows and the per-round and per-face lists) are built at the sizes its order, degrees
/// and round count give, from the canonical B-spline data of its rounds and patches. The
/// indices a caller passes into a list are checked on entry: an edge's faces
/// ([`distances`], `model_rounds`), a fill's faces ([`containment_kept`]). A caller's fill
/// patch need not hold the points a one-span net of its degrees has (a NURBS net built as
/// given does not bound a knot's multiplicity by the degree): where its points are read into
/// such a net ([`containment`]'s plane bound, the curved containment, `first` and `comps`)
/// a count past it is [`CornerInput::FillNotFromSetbackSplit`] instead.
const WHY_TABLE: &str = "an index or size is past a table of the setback fill, though every table is built at the size its order, degrees and round count give, from the canonical B-spline data of its rounds and patches, the indices a caller passes (an edge's faces, a fill's faces) checked on entry and a caller's fill patches' point counts checked where they are read";

/// `round_jets` inserts the round's end parameter to the round's degree (`raise_knot`,
/// which takes a knot within `param_tol` as that knot) once the end is checked inside the
/// rails' interval, so a knot within `param_tol` of it is there, with one before it when
/// the corner lies above the end.
const WHY_END_KNOT: &str = "a round's end parameter is a knot of its rails once raise_knot has inserted it to the round's degree, with a knot before it when the corner lies above it, the end checked inside the rails' interval just before";

/// The setback corner's construction has no result at `step` for its geometry
/// ([`BlendFailure::CornerUnbuildable`], status `SM_ERR`), with no reason given.
#[track_caller]
fn corner_step(step: CornerStep) -> SolidError {
    SolidError::blend(OP, BlendFailure::CornerUnbuildable(step))
}

/// A defect of the setback corner (`why`: why no caller reaches it), status `SM_ERR`.
#[track_caller]
fn defect(why: &'static str) -> SolidError {
    SolidError::blend(OP, BlendFailure::Defect { why })
}

/// [`defect`] with the `SM_ERR_NULL_POINTER` status of the `NER` it replaces.
#[track_caller]
fn missing_defect(why: &'static str) -> SolidError { panic!("not supported in this build (Molding)") }

/// A fill given to [`containment`] or [`containment_kept`] that is not one [`fill_hole`]
/// builds ([`CornerInput::FillNotFromSetbackSplit`], status `SM_ERR`): the functions are
/// public and take the fill as it is.
#[track_caller]
fn fill_not_from_split() -> SolidError { panic!("not supported in this build (Molding)") }

/// An ease of the setback corner that stops at `stop` ([`BlendFailure::EaseNotBuilt`],
/// status `SM_ERR`).
#[track_caller]
fn ease_stop(stop: EaseStop) -> SolidError {
    SolidError::blend(OP, BlendFailure::EaseNotBuilt(stop))
}

/// [`fill_hole_counted`] refuses an order other than 1 or 2, and its rounds' jets are taken
/// to at most 2 and hold a row per order.
const WHY_ORDER: &str =
    "the setback fill's order, checked on entry, is 1 or 2, and its jets are taken to it";
/// [`affine_solutions`]'s one caller sizes `b` with a row per row of `A`, and the pivot row
/// is one of them.
const WHY_PIVOT: &str =
    "the setback fill's conditions give b one entry per row of A, and the pivot row is one of those rows";

// ---- the ease of a round into another section before its setback ----------------------

/// `SmEaseRamp`: a stretch of a fillet surface's rail parameter over which its sections ease:
/// `w = 0` at `from` (the round's own section), `w = 1` at `to` (the curvature-continuous
/// one), by the C2 law `w(s) = 10 s^3 - 15 s^4 + 6 s^5` (its Bernstein coefficients
/// `0, 0, 0, 1, 1, 1`), which is flat to second order at both ends; `w` stays 1 beyond `to`.
#[derive(Debug, Clone, Copy)]
pub struct EaseRamp {
    /// Where `w = 0`: the round's own section (`m_dFrom`).
    pub from: f64,
    /// Where `w = 1`: the section eased into (`m_dTo`).
    pub to: f64,
}

fn at(v: &[f64], i: usize) -> Result<f64> {
    v.get(i).copied().ok_or_else(past_table)
}

fn put(v: &mut [f64], i: usize, x: f64) -> Result<()> {
    *v.get_mut(i).ok_or_else(past_table)? = x;
    Ok(())
}

/// `sm_SplitBezier`: the Bezier coefficients `coef` (degree `coef.len() - 1`) split at `t`
/// by de Casteljau: the left part on `[0, t]`, the right on `[t, 1]`.
fn split_bezier(coef: &[f64], t: f64) -> Result<(Vec<f64>, Vec<f64>)> { panic!("not supported in this build (Molding)") }

/// `sm_RestrictBezier`: the Bernstein coefficients on `[s0, s1]` (`0 <= s0 < s1 <= 1`) of the
/// polynomial whose coefficients on `[0, 1]` are `coef`: its part left of `s1`, then that
/// part's right of `s0 / s1`.
fn restrict_bezier(coef: &mut Vec<f64>, s0: f64, s1: f64) -> Result<()> { panic!("not supported in this build (Molding)") }

/// `sm_EaseLawOnSpan`: the law's Bernstein coefficients (degree 5) on the span `[a, b]` of the
/// rail parameter, given the ramps: on a span inside one ramp its smoothstep restricted
/// there; elsewhere the constant `w` is 1 on the side of a ramp's `to`, 0 on the side of its
/// `from`, the largest over the ramps. A span where two ramps disagree (one easing, another
/// already 1) is refused (`SM_ERR`).
fn ease_law_on_span(ramps: &[EaseRamp], a: f64, b: f64) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

/// `sm_Binomial`: `n` choose `k` as a double, by the running product.
fn binomial(n: usize, k: usize) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// `sm_RaiseKnot`: inserts into `surf`, in direction `dir`, the knot `knot` up to
/// multiplicity `mult` (counting knots within `tol` of it as the same).
fn raise_knot(
    surf: &mut BSplineSurface,
    dir: SurfParamType,
    knot: f64,
    mult: usize,
    tol: f64,
) -> Result<()> { panic!("not supported in this build (Molding)") }

/// The interval of `domain` in `dir` (u for [`SurfParamType::U`], else v).
pub fn interval_in(domain: &Extent2d, dir: SurfParamType) -> crate::geom::extent1d::Extent1d {
    if dir == SurfParamType::U {
        domain.u_interval()
    } else {
        domain.v_interval()
    }
}

/// The UV point at `along` in the rails' direction `dir` and `across` in the other.
pub fn uv_at(dir: SurfParamType, along: f64, across: f64) -> Point2 { panic!("not supported in this build (Molding)") }

/// `SmBlendSetback::EaseSurface` (the fork's `sm_EaseSurface`, moved here unchanged): the
/// surface whose sections ease from `from`'s to `to`'s over the ramps along `along`, the
/// rails' direction, in which both run over the same interval with the same rail parameter: `P = (1 - w) From + w To` in homogeneous coordinates, `w` the C2 law,
/// so `P` is `From` to second order where `w` is 0 and `To` where it is 1. Exact: both
/// surfaces are raised to common degrees and knots, put in Bezier form along the rails, and
/// each span's net multiplied by the law's Bernstein form. The span ends keep their knots at
/// the new degree's multiplicity.
///
/// # Errors
/// `SM_ERR` where the fork `SER(SM_ERR)`s, each an [`EaseStop`]
/// ([`BlendFailure::EaseNotBuilt`]): other rail intervals, a turned `to` that does not
/// turn, a ramp end outside the surface, nets that do not match, an interior knot below full
/// multiplicity, two ramps over one span or a weight not above `SM_EFF_ZERO`; those of the
/// surface operations.
#[allow(clippy::too_many_lines)] // one fork routine
pub fn ease_surface(
    from: &BSplineSurface,
    to: &BSplineSurface,
    along: SurfParamType,
    ramps: &[EaseRamp],
) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

/// [`ease_surface`] of two fillet surfaces that may be the fork's procedural blends
/// (`SmProceduralBlend`): the fork's `EaseSurface`
/// takes them as `SmBSplineSurface`s, and its copies' `Reparameterize`, `Reverse` and
/// `EvaluatePoint` are a blend's own (its map follows, its points are its
/// definition's); the ease itself is made of the nets. Surfaces that are not blends go
/// through [`ease_surface`] on their B-spline parts, as before.
///
/// # Errors
///
/// Those of [`ease_surface`]; `SM_ERR_NULL_POINTER` for a surface with no B-spline part.
pub fn ease_surface_of(
    k: &Kernel,
    from: &Surface,
    to: &Surface,
    along: SurfParamType,
    ramps: &[EaseRamp],
) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

/// A surface `EaseSurface` orients: a B-spline, or a procedural blend whose
/// reparametrization, reversal and points are its own.
enum EaseSide<'k> {
    /// An `SmBSplineSurface` (or the B-spline part of an analytic one).
    Net(Box<BSplineSurface>),
    /// The fork's `SmProceduralBlend`.
    Blend(&'k Kernel, Box<Surface>),
}

impl EaseSide<'_> {
    fn natural_uv_domain(&self) -> Result<Extent2d> { panic!("not supported in this build (Molding)") }

    fn reparameterize(&mut self, domain: &Extent2d) -> Result<()> { panic!("not supported in this build (Molding)") }

    fn reverse(&mut self, dir: SurfParamType) -> Result<()> { panic!("not supported in this build (Molding)") }

    fn evaluate_point(&self, uv: Point2) -> Result<Point3> { panic!("not supported in this build (Molding)") }

    /// The net the ease is made of.
    fn into_net(self) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }
}

/// `EaseSurface`'s first block: `to` on `from`'s domain, turned across when it runs the
/// other way; returns the two nets.
fn ease_prologue(
    a: EaseSide<'_>,
    mut b: EaseSide<'_>,
    along: SurfParamType,
    across: SurfParamType,
) -> Result<(BSplineSurface, BSplineSurface)> { panic!("not supported in this build (Molding)") }

/// The rest of `EaseSurface`, on the two nets.
fn ease_nets(
    mut a: BSplineSurface,
    mut b: BSplineSurface,
    along: SurfParamType,
    across: SurfParamType,
    ramps: &[EaseRamp],
) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

// ---- the setback distances ------------------------------------------------------------

/// `smos_Max`: the larger, `b` when they compare false (NaN).
/// `smos_Max` on sizes.
fn smax_usize(a: usize, b: usize) -> usize {
    if a > b {
        a
    } else {
        b
    }
}

fn smax(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}

/// `smos_Min`: the smaller, `b` when they compare false (NaN).
fn smin(a: f64, b: f64) -> f64 {
    if a < b {
        a
    } else {
        b
    }
}

/// An element of a slice, [`past_table`] past its end.
#[inline]
fn el<T: Copy>(v: &[T], i: usize) -> Result<T> {
    v.get(i).copied().ok_or_else(past_table)
}

/// A reference to an element of a slice, [`past_table`] past its end.
#[inline]
fn el_ref<T>(v: &[T], i: usize) -> Result<&T> {
    v.get(i).ok_or_else(past_table)
}

/// A mutable reference to an element of a slice, [`past_table`] past its end.
#[inline]
fn el_mut<T>(v: &mut [T], i: usize) -> Result<&mut T> {
    v.get_mut(i).ok_or_else(past_table)
}

/// Why the setback corner refused, or the failure of a call it made (`SM_SB_FAIL`: the
/// status the fork returns and the reason it leaves in `Fill::m_pReason` or `*ppReason`).
#[derive(Debug, Clone, PartialEq)]
pub struct Refusal {
    /// The status: `SM_ERR_INVALID_INPUT` ([`SolidError::InvalidInput`], with the reason) or
    /// `SM_ERR` for a refusal; that of the call for a failure of one (`SER`, `NER`).
    pub error: SolidError,
    /// The refusal's reason; `None` for the failure of a call (the fork leaves it `NULL`).
    pub reason: Option<&'static str>,
}

impl From<SolidError> for Refusal {
    fn from(error: SolidError) -> Self {
        Self {
            error,
            reason: None,
        }
    }
}

impl Refusal {
    /// `SM_SB_FAIL(.., SM_ERR_INVALID_INPUT, reason)`.
    fn invalid(reason: &'static str) -> Self { panic!("not supported in this build (Molding)") }

    /// `SM_SB_FAIL(.., SM_ERR, reason)` where the corner's construction has no result for
    /// its geometry (`step`, [`BlendFailure::CornerUnbuildable`]); the reason is kept.
    fn unbuildable(step: CornerStep, reason: &'static str) -> Self { panic!("not supported in this build (Molding)") }
}

/// `SmBlendSetback::Kind`: what a face at the corner is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FaceKind {
    /// `SM_SB_PLANE`: a plane through the face's point, its normal the face's.
    #[default]
    Plane,
    /// `SM_SB_CYLINDER`: about the axis through the face's point along its unit axis, of
    /// its radius.
    Cylinder,
    /// `SM_SB_CONE`: about the axis through the face's point along its unit axis, of radius
    /// `radius + slope h` at `h` along the axis.
    Cone,
    /// `SM_SB_SPHERE`: about the face's point, of its radius.
    Sphere,
}

/// `SmBlendSetback::Face`: a face at the corner, a plane through `point`, `normal` its unit
/// normal out of the material; or a natural quadric ([`FaceKind`]): a cylinder or cone about
/// the axis through `point` along the unit `axis`, of `radius` there and `radius + slope h`
/// at `h` along the axis (a cylinder's slope 0), or a sphere about `point` of `radius`;
/// `side` `+1` where the material is inside it, `-1` outside. (`normal` is a curved face's
/// normal out of the material at the corner's vertex.)
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Face {
    /// A point of the plane; a quadric's axis point or centre (`m_sPoint`).
    pub point: Point3,
    /// Its unit normal out of the material (`m_sNormal`; a quadric's at the vertex).
    pub normal: Vec3,
    /// What it is (`m_eKind`).
    pub kind: FaceKind,
    /// A cylinder's or cone's unit axis (`m_sAxis`).
    pub axis: Vec3,
    /// A quadric's radius at `point` (`m_dRadius`).
    pub radius: f64,
    /// A cone's change of radius along its axis (`m_dSlope`).
    pub slope: f64,
    /// `+1` where the material is inside the quadric, `-1` outside (`m_dSide`).
    pub side: f64,
}

impl Default for Face {
    /// The fork's member initialisers: a plane, the axis `(0, 0, 1)`, radius and slope 0,
    /// side `+1`.
    fn default() -> Self { panic!("not supported in this build (Molding)") }
}

impl Face {
    /// A plane through `point`, `normal` its unit normal out of the material.
    #[must_use]
    pub fn plane(point: Point3, normal: Vec3) -> Self {
        Self {
            point,
            normal,
            ..Self::default()
        }
    }

    /// `SmBlendSetback::Distance`: the face's signed distance at `x` (negative in the
    /// material; a cone's in the plane through its axis) and its unit normal out of the
    /// material there (zero on a quadric's centre or axis).
    #[must_use]
    pub fn distance(&self, x: Point3) -> (f64, Vec3) { panic!("not supported in this build (Molding)") }

    /// Whether the face is a natural quadric, not a plane.
    #[must_use]
    pub fn is_curved(&self) -> bool {
        self.kind != FaceKind::Plane
    }
}

/// `SmBlendSetback::Edge`: a rounded edge at the corner, for the setbacks.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Edge {
    /// Its unit direction away from the vertex (`m_sAway`).
    pub away: Vec3,
    /// The round's radius there (`m_dRadius`).
    pub radius: f64,
    /// Its two faces, indices into the faces (`m_alFaces`).
    pub faces: [usize; 2],
}

/// What [`distances`] works out, one per edge in the edges' order.
#[derive(Debug, Clone, PartialEq)]
pub struct Setbacks {
    /// Each edge's setback (`rvSetbacks`).
    pub setbacks: Vec<f64>,
    /// Each edge's least setback (`*pvLeast`).
    pub least: Vec<f64>,
}

/// `SmBlendSetback::Distances`: each edge's setback, the owner's rule: the larger of `1.5 r`
/// and its least setback plus `0.25 r`. Its least setback is the farthest along it, over its
/// two faces, that its rail crosses the rail of the other edge on that face: a round between
/// planes whose normals are `psi` apart has its rails `r tan(psi / 2)` from its edge, and on a
/// face where edges i, j meet at the angle `alpha`, rails `d_i`, `d_j` from them cross
/// `(d_j + d_i cos alpha) / sin alpha` along edge i.
///
/// # Errors
/// [`Refusal`] with `SM_ERR_INVALID_INPUT` and its reason: an edge whose faces are not two of
/// the faces given or whose radius is not positive and finite, a face not shared by exactly
/// two of the edges, two edges along one line on a face.
pub fn distances(faces: &[Face], edges: &[Edge]) -> core::result::Result<Setbacks, Refusal> { panic!("not supported in this build (Molding)") }

// ---- the hole's fill ------------------------------------------------------------------

/// `sm_SbH`: a point in homogeneous coordinates `(x w, y w, z w, w)`.
type Hom = [f64; 4];

/// `sm_SbZero`.
const HOM_ZERO: Hom = [0.0; 4];

/// `sm_SbAxpy`: `y + s x`.
fn axpy(y: &Hom, s: f64, x: &Hom) -> Hom {
    let mut h = *y;
    for (hc, xc) in h.iter_mut().zip(x) {
        *hc += s * xc;
    }
    h
}

/// The Euclidean point of a homogeneous one.
fn euclid(h: &Hom) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// `sm_SbB`: Bernstein coefficients of a polynomial on `[0, 1]` (degree `len - 1`).
type Bern = Vec<f64>;

/// `sm_SbMul`: the product of two Bernstein polynomials.
fn bern_mul(a: &[f64], b: &[f64]) -> Result<Bern> { panic!("not supported in this build (Molding)") }

/// `sm_SbElevate`: raised to degree `deg` (at least its own).
fn bern_elevate(a: &[f64], deg: usize) -> Result<Bern> { panic!("not supported in this build (Molding)") }

/// `sm_SbT`: tensor-product Bernstein coefficients, degree `(p, q)`, `c[i (q + 1) + j]`.
#[derive(Debug, Clone, Default)]
struct Tensor {
    p: usize,
    q: usize,
    c: Vec<f64>,
}

/// `sm_SbTMul`: the product of two tensor-product Bernstein polynomials.
fn tensor_mul(a: &Tensor, b: &Tensor) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbTElevate`: raised to degree `(lp, lq)`.
fn tensor_elevate(a: &Tensor, lp: usize, lq: usize) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbBasis`: the Bernstein basis of degree `p` at `t`, and its first and second
/// derivatives.
fn basis(p: usize, t: f64) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> { panic!("not supported in this build (Molding)") }

/// `sm_SbNet`: a homogeneous tensor-product Bezier net, `(p + 1) x (q + 1)` points,
/// `pts[i (q + 1) + j]`, i along u.
#[derive(Debug, Clone, Default)]
struct Net {
    p: usize,
    q: usize,
    pts: Vec<Hom>,
}

/// The first three components of a homogeneous point, as a vector.
fn xyz(h: &Hom) -> Vec3 {
    Vec3::new(h[0], h[1], h[2])
}

/// `sm_SbSecond`: the second derivatives `R_uu`, `R_uv`, `R_vv` (Euclidean) at `(u, v)`.
fn second(net: &Net, u: f64, v: f64) -> Result<[Vec3; 3]> { panic!("not supported in this build (Molding)") }

/// `sm_SbFirst`: the point and its first derivatives (Euclidean) at `(u, v)`.
/// [`CornerInput::FillNotFromSetbackSplit`] for a net with fewer points than its degrees
/// give: only a caller's fill patch ([`containment_kept`]) can be one, the kernel's nets
/// being built at their size.
fn first(net: &Net, u: f64, v: f64) -> Result<(Vec3, Vec3, Vec3)> { panic!("not supported in this build (Molding)") }

/// A round's homogeneous jets at its end section (`sm_SbRoundJets`'s out-params).
struct RoundJets {
    /// `H[j]` (`j = 0 ..= k`): the across Bezier curve of the j-th derivative by s, the mean
    /// arc length of its rails, columns from its across start, in the section's standard
    /// form across ([`standard_form_across`]).
    h: Vec<Vec<Hom>>,
    /// Its across degree.
    q: usize,
}

/// `sm_SbRoundJets`: a round's homogeneous derivatives along its rails at its end section,
/// to order `k`, by the mean arc length of its rails, and its across degree; the rows in the
/// section's standard form across, so that they are the round's geometry's, not its
/// parametrization's (not the fork's, tangency-labs/solidcore#2697).
fn round_jets(
    kernel: &Kernel,
    round: &Round<'_>,
    k: usize,
) -> core::result::Result<RoundJets, Refusal> { panic!("not supported in this build (Molding)") }

/// Whether the built round runs across its end opposite to the model.
/// Returns no orientation if the boundary jets do not agree to working roundoff.
pub fn model_end_reversal(
    kernel: &Kernel,
    model: &Round<'_>,
    actual: &Round<'_>,
    origin: Point3,
) -> core::result::Result<Option<bool>, Refusal> { panic!("not supported in this build (Molding)") }

/// A round's raw jets at its end (`h[d][j]`: column j's d-th homogeneous derivative along,
/// `d = 0 ..= k`, `k <= 2`) put in the section's standard form across at every rail parameter,
/// to order k: column j times `c^j`, `c = (W_0 / W_q)^(1 / q)` the ratio of the row's end
/// weights, its derivatives along by Leibniz' rule, so that both end weights are `W_0` all
/// along. A one-span rational section of degree q is its rows only up to a Moebius map of its
/// parameter across (the weights `w_j c^j`), so two parametrizations of one round give the
/// same rows. Where the end weights are equal to order k the rows are kept as they are.
///
/// # Errors
/// [`Refusal`] with `SM_ERR_INVALID_INPUT` for an end weight that is not positive;
/// [`CornerInput::RoundOfDegreeZeroAcross`] (`SM_ERR`) for a section of degree 0; a
/// `Defect` (`SM_ERR`) for jets past the second order.
fn standard_form_across(
    h: &mut [Vec<Hom>],
    q: usize,
    k: usize,
) -> core::result::Result<(), Refusal> { panic!("not supported in this build (Molding)") }

/// A row's homogeneous point at the middle of its parameter across: its Bernstein mean,
/// `sum_j C(q, j) / 2^q H_j`.
fn row_middle(row: &[Hom]) -> Result<Hom> { panic!("not supported in this build (Molding)") }

/// A circular round's end rows to order `k` (at most 2) from its GEOMETRY, not its
/// parametrization (the role of the fork's `sm_SbGeometricRows`, archive/wip/85c-curved-setback,
/// extended to the second row): `jets` (a round's jets at its end, [`round_jets`]'s, of across
/// degree `q`) give way to its end section as the rational quadratic arc about its ball's centre
/// C (raised to the degree of the derivative's), its derivative across the end `T + beta(t)
/// V(t)` (T the unit normal of the section's plane toward the rails' increasing parameter, V
/// the arc's homogeneous tangent, beta linear, set so that it runs along the rails at the ends),
/// and for `k = 2` the second derivative 0: the round is a straight sweep of its end section
/// there, so its normal curvature along `T + beta V` is that of the section at `beta^2`, and
/// beta is 0 (the rails square to the section). Two parametrizations of one round give the same
/// rows. Returns the rows and their across degree.
///
/// # Errors
/// [`Refusal`] with `SM_ERR_INVALID_INPUT` and its reason: an end section that is not a circular
/// arc or spans half its ball or more, a rail that turns back across the end, and for `k = 2` a
/// round that is not a straight sweep of its end section there or whose rails are not square
/// to it.
fn geometric_rows(
    jets: &[Vec<Hom>],
    q: usize,
    k: usize,
) -> core::result::Result<(Vec<Vec<Hom>>, usize), Refusal> { panic!("not supported in this build (Molding)") }

/// `sm_SbMonomials`: the monomials `x^a y^b`, `a + b <= d`, in a fixed order.
fn monomials(d: usize) -> Vec<(usize, usize)> { panic!("not supported in this build (Molding)") }

/// `sm_SbAlong`: `x^a y^b` along the line `(x(v), y(v))` (Bernstein, degree 1 each), raised
/// to degree `deg`.
fn along_line(a: usize, b: usize, x: &[f64], y: &[f64], deg: usize) -> Result<Bern> { panic!("not supported in this build (Molding)") }

/// `sm_SbOver`: `x^a y^b` over the bilinear patch `(x(s, t), y(s, t))`, raised to degree
/// `(deg, deg)`.
fn over_patch(a: usize, b: usize, x: &Tensor, y: &Tensor, deg: usize) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `SM_SB_GX`: Gauss-Legendre, 8 points on `[0, 1]`.
const GX: [f64; 8] = [
    0.019855071751231856,
    0.10166676129318664,
    0.2372337950418355,
    0.4082826787521751,
    0.5917173212478249,
    0.7627662049581645,
    0.8983332387068134,
    0.9801449282487681,
];

/// `SM_SB_GW`: their weights.
const GW: [f64; 8] = [
    0.05061426814518813,
    0.11119051722668724,
    0.15685332293894363,
    0.18134189168918100,
    0.18134189168918100,
    0.15685332293894363,
    0.11119051722668724,
    0.05061426814518813,
];

/// The solutions of `A x = b` ([`affine_solutions`]): `x = x0 + Z y`, the columns of `Z`
/// (`n - rank` of them).
struct Affine {
    x0: Vec<f64>,
    z: Vec<Vec<f64>>,
}

/// `sm_SbAffineSolutions`: the rows of `A` (`m x n`, row-major) reduced by Gaussian
/// elimination with complete pivoting: the solutions of `A x = b`. `None` (`FALSE`) when the
/// equations are inconsistent beyond `tol` (rows scaled to unit largest entry).
fn affine_solutions(
    mut a: Vec<f64>,
    mut b: Vec<f64>,
    m: usize,
    n: usize,
    tol: f64,
) -> Result<Option<Affine>> { panic!("not supported in this build (Molding)") }

/// `sm_SbLeastSquares`: the least squares solution of `M y = c` (`rows x cols`, row-major,
/// `rows >= cols`) by Householder QR; `None` (`FALSE`) when `M`'s columns are dependent
/// (relative to `tol`), and for fewer rows than columns.
fn least_squares(
    mut mm: Vec<f64>,
    mut c: Vec<f64>,
    rows: usize,
    cols: usize,
    tol: f64,
) -> Result<Option<Vec<f64>>> { panic!("not supported in this build (Molding)") }

/// `SmBlendSetback::Round`: a round at the corner, ending at its setback. The round must
/// meet its faces to the fill's order at the faces at its end section (a G1 round eased first
/// for a fill G2 to the faces).
#[derive(Debug, Clone, Copy)]
pub struct Round<'a> {
    /// Its surface, one Bezier span across its rails, any along them (`m_pSurface`, a
    /// `const SmBSplineSurface *`): a B-spline, or an analytic surface or procedural blend
    /// upstream derives from it, which evaluates as its own kind.
    pub surface: &'a Surface,
    /// Its rails' direction (`m_eAlong`).
    pub along: SurfParamType,
    /// The rail parameter of its end section (`m_dEnd`).
    pub end: f64,
    /// Whether the corner lies at rail parameters above `end`, the round below
    /// (`m_bCornerAbove`).
    pub corner_above: bool,
}

/// `SmBlendSetback::Fill`: the patches of a filled hole, in the cycle's order: rounds
/// `m = 0 .. n - 1` round the vertex, round m between faces m and `m + 1` (mod n).
///
/// `patches[m]`, `m < n`, round m's setback patch, `(u, v)` in `[0, 1]^2`:
/// - `u = 0`: round m's end section, v running from face m to face `m + 1`
///   (`reversed[m]`: its across parameter runs the other way);
/// - `v = 0`: on face m (a spring curve's half), `v = 1`: on face `m + 1`;
/// - `u = 1`: the inner curve from face m's base point (`v = 0`) to face `m + 1`'s
///   (`v = 1`), its half `v <= 1/2` interior part m's side `s = 1` (`t = 1 - 2 v`), its half
///   `v >= 1/2` interior part `m + 1`'s side `t = 1` (`s = 2 v - 1`).
///
/// `patches[n + q]`, interior part q, `(s, t)` in `[0, 1]^2`: `(0, 0)` the centre, `(1, 1)`
/// face q's base point; `t = 0` the spoke to the middle of inner curve q, which interior part
/// `q + 1` has as its side `s = 0` (its t the same as part q's s).
#[derive(Debug, Clone, Default)]
pub struct Fill {
    /// The setback patches, then the interior parts (`m_vPatches`).
    pub patches: Vec<BSplineSurface>,
    /// The caller's index of the cycle's round m (`m_vRound`).
    pub round: Vec<usize>,
    /// The caller's index of face m (`m_vFace`).
    pub face: Vec<usize>,
    /// Whether round m's across parameter runs from face `m + 1` to face m (`m_vReversed`).
    pub reversed: Vec<bool>,
    /// The interior map's degree (`m_lDegree`).
    pub degree: usize,
}

/// `SmBlendSetback::FillHole`: the hole the rounds leave at a corner of the faces, filled to
/// `order` (1: G1, 2: G2) by the setback split (module docs). `tol`: the length the faces and
/// the rounds' ends are matched to (the rounds' rails on their faces, their end rows' first
/// columns on the faces' planes). The fill is not held to the faces' half-spaces here:
/// [`containment`] bounds that.
///
/// The cycle: round m between faces m (its setback patch's `v = 0`) and `m + 1`. The domain:
/// the regular n-gon with vertices `B_m = (cos 2 pi m / n, sin 2 pi m / n)`, `B_m` the base
/// point of face m; its edge m from `B_m` to `B_m+1` is the inner curve of setback patch m; at
/// `B_m` the direction field of edge m starts as `sigma_m = t_m + t_m-1` (t the edges' unit
/// directions) and that of edge `m - 1` ends as `-sigma_m`, so the two setback patches leave
/// face m's base point along one line (the spring curve is tangent there).
///
/// # Errors
/// [`Refusal`] with `SM_ERR_INVALID_INPUT` and its reason: rounds that do not close round the
/// vertex face to face, a round with more than one span across, a round that does not meet
/// its faces to `order` at its end, an order other than 1 or 2. With `SM_ERR` and its reason:
/// conditions on the interior map no degree up to 9 can meet, or a fill that folds. A failing
/// call's error, without a reason.
pub fn fill_hole(
    kernel: &Kernel,
    faces: &[Face],
    rounds: &[Round<'_>],
    order: usize,
    tol: f64,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }

/// The orders a fill meets its neighbours to: the rounds (and its own parts to each other)
/// and the faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FillOrders {
    /// The order at the rounds' end sections, the inner curves and the spokes (1: G1, 2: G2).
    pub rounds: usize,
    /// The order at the faces (1: G1, 2: G2), at most `rounds`.
    pub faces: usize,
}

/// [`fill_hole`] to the orders `orders`. A circular round meets its faces only to G1 (its
/// curvature across is `1/r` against a plane's 0), so where its end section meets a face a
/// patch through that section has normal curvature `1/r` along it (Meusnier) and cannot
/// meet the plane to G2 there: beside circular rounds a curvature-continuous fill is G2 to the
/// rounds and to itself and G1 to the faces (`rounds: 2, faces: 1`), as the rounds are. Its
/// rounds' rows then come from their geometry (`geometric_rows`: the arc about the ball's centre,
/// curvature `1/r` across). For a fill G2 everywhere, ease the rounds into a curvature-continuous
/// section before their ends ([`ease_surface`]) and fill to order 2 at the faces too.
///
/// # Errors
/// As [`fill_hole`]'s; [`Refusal`] with `SM_ERR_INVALID_INPUT` for orders other than 1 or 2
/// or a face order above the rounds', and for a round that does not meet its faces to
/// `orders.faces` at its end.
pub fn fill_hole_to(
    kernel: &Kernel,
    faces: &[Face],
    rounds: &[Round<'_>],
    orders: FillOrders,
    tol: f64,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }

/// [`fill_hole`], with its work and whether a G1 fill was refused as uncertified
/// (`stats`; the fork's `Fill::m_bUncertified`, which the corner reads on refusal).
///
/// # Errors
/// As [`fill_hole`]'s.
pub fn fill_hole_counted(
    kernel: &Kernel,
    faces: &[Face],
    rounds: &[Round<'_>],
    order: usize,
    tol: f64,
    certify_convexity: bool,
    stats: &mut FillStats,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }

/// `SmBlendSetback::Probe` (the fork's 250cb3f, f1d81f4): [`certified_scale`]'s probe of a
/// G1 fill at degree 9: whether its conditions can be met (`feasible`), and the least
/// uniform violation of its normalized sector conditions over the heights (`margin_value`:
/// `<= 0` where met; `margin` asks it), one quadratic programme each; or (`fill`) the fill as
/// [`fill_hole`]'s, its degrees tried in the same order.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
#[allow(clippy::struct_excessive_bools)] // the fork's three switches and solidcore's margin
pub struct Probe {
    /// `m_bFill`: the fill itself, its degrees in [`fill_hole`]'s order: between planes 9
    /// first, and where 9 proves the conditions unmet no other (the fork's 3843ddb);
    /// beside a curved face from the least degree up.
    pub fill: bool,
    /// `m_bMargin`.
    pub margin: bool,
    /// `m_bFeasible`.
    pub feasible: bool,
    /// `m_dMargin`.
    pub margin_value: f64,
    /// Beside a curved face (#2343, not the fork): the fill certified only where its
    /// certificate holds by more than its own rounding bound, so that the same corner built
    /// afresh is certified too (the growth names its setback so).
    pub rounding_margin: bool,
}

/// The fork's `Fill::m_lSolves` and `m_bUncertified` (f1d81f4), kept on refusal too, and the
/// work of a fill beside a curved face (the fork's process-wide `CurvedCounts`, 37c9e1d, kept
/// per fill here: counts, never timings).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FillStats {
    /// `m_lSolves`: the quadratic programmes a G1 fill solved (its count, not its time).
    pub solves: usize,
    /// `m_bUncertified`: the G1 fill was refused as no fill up to degree 9 is certified
    /// convex (beside a curved face: no more concave than its faces).
    pub uncertified: bool,
    /// `CurvedCounts[0]`: the fills made beside a curved face (0 or 1).
    pub curved_fills: usize,
    /// `CurvedCounts[1]`: their degrees tried, one quadratic programme each.
    pub curved_degrees: usize,
    /// Exact sector-row construction attempts for curved fills, including skipped rows.
    /// Counts violation scans and selection; a row rebuilt later is counted again,
    /// unlike the former stored-row count. Work is retained on refusal or error.
    pub curved_rows: usize,
    /// Exact row construction attempts in planar, curved and margin-probe solvers.
    /// Includes skipped rows and repeated construction during scans and selection;
    /// cheap-bound rejections do not count. Work is retained on refusal or error.
    pub qp_rows_built: usize,
    /// Maximum number of constraint rows retained in a solver's working set.
    pub qp_peak_rows_held: usize,
    /// Dual active-set iterations across the fill's quadratic programmes.
    pub qp_steps: usize,
}

impl FillStats {
    fn record_qp_work(&mut self, work: qp::QpStats) { panic!("not supported in this build (Molding)") }
}

/// `SmBlendSetback::FillHoleProbe`: the G1 fill (order 1) probed as `probe` asks, or built
/// (`probe.fill`). A probe that asks no fill returns an empty one.
///
/// # Errors
/// As [`fill_hole`]'s.
pub fn fill_hole_probe(
    kernel: &Kernel,
    faces: &[Face],
    rounds: &[Round<'_>],
    tol: f64,
    probe: &mut Probe,
    stats: &mut FillStats,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }

/// [`fill_hole_probe`] to `orders` (a corner's growth tries its own fill's order, not only
/// the G1's, #13775).
pub fn fill_hole_probe_orders(
    kernel: &Kernel,
    faces: &[Face],
    rounds: &[Round<'_>],
    orders: FillOrders,
    tol: f64,
    probe: &mut Probe,
    stats: &mut FillStats,
) -> core::result::Result<Fill, Refusal> {
    fill_hole_with(kernel, faces, rounds, orders, tol, Some(probe), true, stats)
}

/// `sm_SbFillHole`: [`fill_hole`] with the probe and the statistics.
fn fill_hole_with(
    kernel: &Kernel,
    faces: &[Face],
    rounds: &[Round<'_>],
    orders: FillOrders,
    tol: f64,
    probe: Option<&mut Probe>,
    certify_convexity: bool,
    stats: &mut FillStats,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }

/// The refusal of a G2 fill whose every interior map up to degree 9 that meets the setback
/// patches' conditions leaves a patch whose control net turns back (#16408).
pub const SETBACK_G2_NET_TURNS_BACK: &str =
    "SmBlendSetback: every G2 fill up to degree 9 has a patch whose control net turns back";

/// Whether no patch has a control net whose rows or columns turn back: the predicate of
/// `check_brep`'s `SmBSplineSurface` test #5
/// ([`grid_has_non_monotonic_points_to_rounding`]), each patch open both ways.
fn nets_never_turn_back(patches: &[BSplineSurface]) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// `SmBlendSetback::Containment`: the most any patch of `fill` stands past a face out of the
/// corner (positive: past it): out of the material for a convex corner (`convex`), into it
/// for a concave one. A certified bound: every patch lies in the convex hull of its control
/// points (weights positive). Not the fork (solidcore#2904): where that hull stands more than
/// `tol` past a plane, the bound is tightened on the patch itself ([`plane_bound`], polling
/// `k`'s cancel token), so a fill on the material's side is not refused for its control net. Beside a curved face
/// (solidcore#2343): 0 where every patch is certified on the material's side of every face,
/// by the faces' implicit forms, else `f64::INFINITY` (the fork's `HUGE_VAL`, 37c9e1d).
///
/// # Errors
/// `SM_ERR_INVALID_INPUT` for an empty fill; [`CornerInput::FillNotFromSetbackSplit`]
/// (`SM_ERR`) for a patch with a weight not positive or with more control points than a
/// one-span net holds (beside a curved face also: of more than one span, with fewer control
/// points than that net, or of degree below 2 across a face it lies on).
pub fn containment(k: &Kernel, fill: &Fill, faces: &[Face], convex: bool, tol: f64) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// Not the fork's (owner, 2026-11-13): [`containment`] at a corner of any convexity mix, each
/// round's convexity read from the fill (its setback patch's end section's middle on the
/// material's side of its first face: convex). Where every round has one convexity, it is
/// [`containment`]'s. Else each face is held by the rounds beside it: past its plane on
/// their side ([`containment`]'s bound) where they agree; where a convex and a concave round
/// meet on it the fill has no side of it to keep to, and is certified off its kept part
/// instead (`saddle::clear_of_kept_face`), 0 where it is and `f64::INFINITY` where not. A
/// corner of mixed convexity beside a curved face is not taken (`f64::INFINITY`): its kept
/// parts have no test yet.
///
/// # Errors
/// As [`containment`]'s; [`CornerInput::FillNotFromSetbackSplit`] for a fill that is not the
/// setback split's (`2n` patches of one span, its faces among those given),
/// [`CornerStep::SetbackFacesMeetInNoPoint`] (`SM_ERR`) for faces that meet in no one point.
pub fn containment_kept(k: &Kernel, fill: &Fill, faces: &[Face], tol: f64) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// A one-span patch's homogeneous net (a stage failure for more than one span or a weight
/// not positive).
fn net_of(patch: &BSplineSurface) -> Result<Net> { panic!("not supported in this build (Molding)") }

/// A certified bound of how far a one-span patch (`canonical`, weights positive) stands past
/// the plane `face` on `side`, tighter than its control net's: the distance is `f / w`, `f`
/// the homogeneous form `w ((X - X0) . N) side` and `w` the weight, both in Bernstein form.
/// Each piece's coefficients bound it there (`f_k / w_k`, the weights positive); a piece
/// bounded past `tol` is halved each way by de Casteljau, up to [`graph::GRAPH_DEPTH`] times,
/// so the bound converges on the patch's own distance [48]. Past `tol` at that depth the bound
/// stands, and the fill is refused by its caller. The pieces are kept on a stack of at most
/// `3 GRAPH_DEPTH + 1`, each polling the kernel's cancel token.
///
/// The bound carries its rounding. With `M` the largest `w_k sum_c |P_kc - X0_c| |N_c|` and
/// `K = 8 + GRAPH_DEPTH (p + q)`: each coefficient of `f` is computed in 8 operations on
/// terms of at most `M`, and a halving's de Casteljau takes `n` rounded sums of convex pairs
/// along a direction of degree `n` (its products by 1/2 exact), so every piece's `f_k` is
/// within `gamma_K M` of its exact value and its `w_k`, convex combinations of the positive
/// weights, within a relative `gamma_K`, at least `w_min (1 - gamma_K)`. The ratio, its
/// division and the final sum then move at most `3 gamma_(K + 2) M / (w_min (1 - gamma_K))`.
/// A computed weight not positive refuses the bound (`f64::INFINITY`).
fn plane_bound(
    k: &Kernel,
    canonical: &crate::nurbs::b_spline_surface::p1::SurfaceCanonical,
    face: &Face,
    side: f64,
    tol: f64,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;

    fn smoothstep(s: f64) -> f64 {
        10.0 * s * s * s - 15.0 * s * s * s * s + 6.0 * s * s * s * s * s
    }

    fn bernstein(coef: &[f64], s: f64) -> f64 {
        let n = coef.len() - 1;
        coef.iter()
            .enumerate()
            .map(|(i, c)| {
                c * binomial(n, i).unwrap()
                    * det::powi(s, i as i32)
                    * det::powi(1.0 - s, (n - i) as i32)
            })
            .sum()
    }

    /// A quarter of the unit circle about the z axis from (1, 0) to (0, 1), as the rational
    /// quadratic arc, carried up z from 0 to 1: a one-span patch of degree (2, 1).
    fn quarter_cylinder() -> BSplineSurface {
        let h = 0.5f64.sqrt();
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for (x, y, w) in [(1.0, 0.0, 1.0), (1.0, 1.0, h), (0.0, 1.0, 1.0)] {
            for z in [0.0, 1.0] {
                pts.push(Point3::new(x, y, z));
                ws.push(w);
            }
        }
        BSplineSurface::create_canonical(&CanonicalSurfaceData {
            u_degree: 2,
            v_degree: 1,
            control_points: &pts,
            form: BSplineSurfaceForm::Unspecified,
            u_multiplicities: &[3, 3],
            v_multiplicities: &[2, 2],
            u_knots: &[0.0, 1.0],
            v_knots: &[0.0, 1.0],
            knot_type: KnotType::Unspecified,
            weights: Some(ws.as_slice()),
            uv_domain: None,
        })
        .unwrap()
    }

    /// The quarter cylinder stands at most 1 past the plane through the axis square to
    /// (1, 1, 0) / sqrt 2 (at 45 degrees), its control net sqrt 2 (the arc's middle point). The
    /// bound is the net's where that is within the tolerance; past it, it is taken on the patch:
    /// never below the patch's own 1, within a tolerance a thousandth above 1 (the halved nets
    /// close in on the arc quadratically), and still past one below.
    #[test]
    fn a_patch_past_a_plane_is_bounded_on_itself_where_its_net_passes_the_tolerance() {
        let fill = Fill {
            patches: vec![quarter_cylinder()],
            round: Vec::new(),
            face: Vec::new(),
            reversed: Vec::new(),
            degree: 2,
        };
        let k = Kernel::default();
        let n = Vec3::new(1.0, 1.0, 0.0) * 0.5f64.sqrt();
        let plane = [Face::plane(Point3::new(0.0, 0.0, 0.0), n)];
        let net = containment(&k, &fill, &plane, true, 2.0).unwrap();
        assert!((net - 2f64.sqrt()).abs() < 1e-15, "{net}");
        let within = containment(&k, &fill, &plane, true, 1.001).unwrap();
        assert!((1.0..=1.001).contains(&within), "{within}");
        let past = containment(&k, &fill, &plane, true, 0.9).unwrap();
        assert!(past >= 1.0 && past < 2f64.sqrt(), "{past}");
        // on a concave corner's side the net is within any tolerance: its ends, -1 / sqrt 2
        let concave = containment(&k, &fill, &plane, false, 1e-6).unwrap();
        assert!((concave + 0.5f64.sqrt()).abs() < 1e-15, "{concave}");
        // the halving polls the kernel's cancel token; the net's bound needs none
        let mut k = Kernel::default();
        let token = crate::kernel::CancelToken::new();
        k.set_cancel_token(token.clone());
        token.cancel();
        assert_eq!(
            containment(&k, &fill, &plane, true, 0.9),
            Err(SolidError::cancelled(OP))
        );
        assert!(containment(&k, &fill, &plane, true, 2.0).is_ok());
    }

    #[test]
    fn the_law_restricted_to_a_span_is_the_smoothstep_there() {
        let ramps = [EaseRamp { from: 2.0, to: 6.0 }];
        let coef = ease_law_on_span(&ramps, 3.0, 5.0).unwrap();
        for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let x = 3.0 + 2.0 * s;
            let w = smoothstep((x - 2.0) / 4.0);
            assert!((bernstein(&coef, s) - w).abs() < 1e-14, "{s}");
        }
        // falling ramp: 1 at its `to` (the smaller parameter)
        let ramps = [EaseRamp { from: 6.0, to: 2.0 }];
        let coef = ease_law_on_span(&ramps, 2.0, 6.0).unwrap();
        assert!((bernstein(&coef, 0.0) - 1.0).abs() < 1e-15);
        assert!(bernstein(&coef, 1.0).abs() < 1e-15);
        // beyond `to` the law is 1, before `from` 0
        assert_eq!(ease_law_on_span(&ramps, 0.0, 2.0).unwrap(), vec![1.0; 6]);
        assert_eq!(ease_law_on_span(&ramps, 6.0, 9.0).unwrap(), vec![0.0; 6]);
    }

    #[test]
    fn two_ramps_over_one_span_are_refused() {
        let ramps = [
            EaseRamp { from: 0.0, to: 4.0 },
            EaseRamp { from: 1.0, to: 5.0 },
        ];
        assert!(ease_law_on_span(&ramps, 2.0, 3.0).is_err());
        // one easing where another is already through
        let ramps = [
            EaseRamp { from: 0.0, to: 1.0 },
            EaseRamp { from: 2.0, to: 4.0 },
        ];
        assert!(ease_law_on_span(&ramps, 2.5, 3.0).is_err());
    }

    /// Two ramps over one span are a typed `Failed`, with the `SM_ERR` status the bare
    /// status had; a refusal's error carries its reason.
    #[test]
    fn a_round_of_degree_zero_across_is_invalid_input() {
        let mut h = vec![vec![[0.0, 0.0, 0.0, 1.0]; 1]; 2];
        let refusal = standard_form_across(&mut h, 0, 1).unwrap_err();
        assert_eq!(
            refusal.error.blend_failure(),
            Some(&BlendFailure::CornerInputInvalid {
                input: CornerInput::RoundOfDegreeZeroAcross,
                entity: None,
            })
        );
        assert_eq!(refusal.error.kind(), crate::error::ErrorKind::InvalidInput);
        assert_eq!(
            crate::error::upstream_status(&refusal.error),
            Some(crate::error::SM_ERR)
        );
    }

    #[test]
    fn two_ramps_over_one_span_overlap() {
        let ramps = [
            EaseRamp { from: 0.0, to: 4.0 },
            EaseRamp { from: 1.0, to: 5.0 },
        ];
        let err = ease_law_on_span(&ramps, 2.0, 3.0).unwrap_err();
        assert!(matches!(
            err.blend_failure(),
            Some(BlendFailure::EaseNotBuilt(EaseStop::RampsOverlap))
        ));
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
        let refusal = Refusal::unbuildable(CornerStep::SetbackFillNotCertified, "why");
        assert_eq!(refusal.reason, Some("why"));
        assert_eq!(
            refusal.error.blend_failure(),
            Some(&BlendFailure::CornerUnbuildable(
                CornerStep::SetbackFillNotCertified
            ))
        );
        assert_eq!(
            crate::error::upstream_status(&refusal.error),
            Some(crate::error::SM_ERR)
        );
    }

    /// The setback corner's geometric stops are named steps of its construction, refusals
    /// of the geometry, each with the `SM_ERR` status the bare status had.
    #[test]
    fn the_setback_stops_are_named_steps_with_their_status() {
        use crate::error::ErrorKind;
        for (step, kind) in [
            (CornerStep::RoundEndCurvatureUnbounded, ErrorKind::NotFound),
            (CornerStep::SetbackBasePointsCoincide, ErrorKind::Degenerate),
            (CornerStep::SetbackBaseSidesParallel, ErrorKind::Degenerate),
            (
                CornerStep::SetbackFacePointOffFace,
                ErrorKind::NotWithinTolerance,
            ),
            (CornerStep::SetbackFacesMeetInNoPoint, ErrorKind::Degenerate),
            (CornerStep::SetbackFillNotCertified, ErrorKind::NotFound),
            (CornerStep::SetbackMarginInfeasible, ErrorKind::NotFound),
            (CornerStep::SetbackMarginUnresolved, ErrorKind::NotFound),
            (CornerStep::SetbackRailEndsCoincide, ErrorKind::Degenerate),
            (
                CornerStep::SetbackSpringEndsHalfTurnApart,
                ErrorKind::Unsupported,
            ),
            (CornerStep::SetbackSpringPointAtPole, ErrorKind::Degenerate),
            (CornerStep::SetbackSpringPointOnAxis, ErrorKind::Degenerate),
        ] {
            let err = corner_step(step);
            assert_eq!(
                err.blend_failure(),
                Some(&BlendFailure::CornerUnbuildable(step))
            );
            assert_eq!(err.kind(), kind, "{step:?}");
            assert!(!err.is_defect(), "{step:?}");
            assert_eq!(
                crate::error::upstream_status(&err),
                Some(crate::error::SM_ERR),
                "{step:?}"
            );
            // a refusal from a step keeps no reason, as the bare status's did
            assert_eq!(Refusal::from(err).reason, None);
        }
    }

    /// An index past one of the fill's tables is a `Defect` with the `SM_ERR` status the
    /// bare status had.
    #[test]
    fn an_index_past_a_table_is_a_defect() {
        let err = el(&[1.0, 2.0], 2).unwrap_err();
        assert_eq!(err, past_table());
        assert_eq!(
            err.blend_failure(),
            Some(&BlendFailure::Defect { why: WHY_TABLE })
        );
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
    }

    /// A fill whose face indices are past the faces given is not the setback split's: the
    /// caller's input, checked on entry, not an index past a table.
    #[test]
    fn a_kept_containment_with_a_face_past_the_faces_is_invalid_input() {
        let fill = Fill {
            patches: vec![quarter_cylinder(); 6],
            round: vec![0, 1, 2],
            face: vec![0, 0, 1],
            reversed: vec![false; 3],
            degree: 2,
        };
        let plane = [Face::plane(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )];
        let err = containment_kept(&Kernel::default(), &fill, &plane, 1e-6).unwrap_err();
        assert_eq!(err, fill_not_from_split());
        assert_eq!(err.kind(), crate::error::ErrorKind::InvalidInput);
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
    }

    /// A patch whose knots repeat past its degree has more control points than a one-span
    /// net of its degrees holds: the caller's fill, invalid input with `SM_ERR`, not an index
    /// past a table.
    #[test]
    fn a_patch_with_more_points_than_its_net_is_invalid_input() {
        use crate::nurbs::math::{CPoint, NOW};
        use crate::nurbs::srf_basic::Surface as NurbSurface;
        // knots 0^4 1^4 at degree 2: one span with 5 points in u, where (p+1) is 3 (the
        // NLib net takes them as given; create_canonical would clamp them away)
        let net = (0..5)
            .map(|i| {
                [0.0, 1.0]
                    .into_iter()
                    .map(|z| CPoint::new(f64::from(i), 1.0, z, NOW))
                    .collect()
            })
            .collect();
        let u = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let v = vec![0.0, 0.0, 1.0, 1.0];
        let patch = BSplineSurface::from_gw_nurb(&NurbSurface::new(net, 2, 1, u, v).unwrap());
        let canonical = patch.canonical().unwrap();
        assert_eq!(canonical.u_multiplicities, vec![4, 4]);
        assert_eq!(canonical.control_points.len(), 10);
        let fill = Fill {
            patches: vec![patch],
            round: Vec::new(),
            face: Vec::new(),
            reversed: Vec::new(),
            degree: 2,
        };
        let plane = [Face::plane(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )];
        // the hull stands 1 past the plane, past the tolerance: the bound is taken on the net
        let err = containment(&Kernel::default(), &fill, &plane, true, 0.5).unwrap_err();
        assert_eq!(err, fill_not_from_split());
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
    }

    /// Faces whose planes are parallel meet in no one point: a degenerate corner, with the
    /// `SM_ERR` status the bare status had.
    #[test]
    fn faces_meeting_in_no_point_are_degenerate() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let faces = [
            Face::plane(Point3::new(0.0, 0.0, 0.0), z),
            Face::plane(Point3::new(0.0, 0.0, 1.0), z),
            Face::plane(Point3::new(0.0, 0.0, 2.0), z),
        ];
        assert_eq!(graph::faces_common_point(&faces), None);
        let err = corner_step(CornerStep::SetbackFacesMeetInNoPoint);
        assert_eq!(err.kind(), crate::error::ErrorKind::Degenerate);
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
    }

    /// A bilinear patch over the unit square in the plane through `c` square to z; its
    /// `(0, 0.5)` is `c + (0, 0.5, 0)`.
    fn flat_patch(c: Point3) -> BSplineSurface {
        let mut pts = Vec::new();
        for x in [0.0, 1.0] {
            for y in [0.0, 1.0] {
                pts.push(Point3::new(c.x + x, c.y + y, c.z));
            }
        }
        BSplineSurface::create_canonical(&CanonicalSurfaceData {
            u_degree: 1,
            v_degree: 1,
            control_points: &pts,
            form: BSplineSurfaceForm::Unspecified,
            u_multiplicities: &[2, 2],
            v_multiplicities: &[2, 2],
            u_knots: &[0.0, 1.0],
            v_knots: &[0.0, 1.0],
            knot_type: KnotType::Unspecified,
            weights: None,
            uv_domain: None,
        })
        .unwrap()
    }

    /// A fill of three rounds whose first and third setback patches lie behind their faces
    /// (convex) and whose second lies in front (concave): a corner of mixed convexity, so
    /// [`containment_kept`] looks for the faces' common point. With the faces of a box corner
    /// it has one and the saddle test runs; with three parallel planes it has none, and the
    /// stop is the degenerate step [`CornerStep::SetbackFacesMeetInNoPoint`].
    #[test]
    fn a_mixed_convexity_fill_on_faces_with_no_common_point_is_a_degenerate_step() {
        let mixed = |c: [Point3; 3]| Fill {
            patches: (0..6).map(|m| flat_patch(c[m % 3])).collect(),
            round: vec![0, 1, 2],
            face: vec![0, 1, 2],
            reversed: vec![false; 3],
            degree: 2,
        };
        let k = Kernel::default();
        let origin = Point3::new(0.0, 0.0, 0.0);

        let corner = [
            Face::plane(origin, Vec3::new(1.0, 0.0, 0.0)),
            Face::plane(origin, Vec3::new(0.0, 1.0, 0.0)),
            Face::plane(origin, Vec3::new(0.0, 0.0, 1.0)),
        ];
        let fill = mixed([
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, -1.0),
        ]);
        // the control: a common point exists, so the stop is not taken
        assert!(containment_kept(&k, &fill, &corner, 1e-9).is_ok());

        let z = Vec3::new(0.0, 0.0, 1.0);
        let parallel = [
            Face::plane(Point3::new(0.0, 0.0, 0.0), z),
            Face::plane(Point3::new(0.0, 0.0, 1.0), z),
            Face::plane(Point3::new(0.0, 0.0, 2.0), z),
        ];
        let fill = mixed([
            Point3::new(0.0, 0.0, -1.0),
            Point3::new(0.0, 0.0, 2.0),
            Point3::new(0.0, 0.0, 1.0),
        ]);
        let err = containment_kept(&k, &fill, &parallel, 1e-9).unwrap_err();
        assert_eq!(err, corner_step(CornerStep::SetbackFacesMeetInNoPoint));
        assert_eq!(err.kind(), crate::error::ErrorKind::Degenerate);
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
    }

    /// The round of radius r along axis a of the box corner `x, y, z >= 0` over `[s, s + len]`,
    /// u along it, v across from its rail on face `(a + 1) % 3` to its rail on face
    /// `(a + 2) % 3`. Order 1: the ball's circle, the rational quadratic arc (`along` 1: linear
    /// along; 2: quadratic along, its middle row at a quarter of the way, so its speed varies;
    /// `c`: the arc's weights `1, c sqrt(1/2), c^2`, the same arc at another parameter). Order 2:
    /// the order-2 section at thumbweight 0, linear along.
    fn box_corner_round(
        a: usize,
        r: f64,
        s: f64,
        len: f64,
        order: usize,
        along: usize,
        c: f64,
    ) -> Surface {
        let (f, g) = ((a + 1) % 3, (a + 2) % 3);
        let at = |t: f64, at_f: f64, at_g: f64| {
            let mut p = [0.0; 3];
            p[a] = t;
            p[f] = at_f;
            p[g] = at_g;
            Point3::new(p[0], p[1], p[2])
        };
        let ts: Vec<f64> = if along == 1 {
            vec![s, s + len]
        } else {
            vec![s, s + 0.25 * len, s + len]
        };
        let (mut pts, mut w) = (Vec::new(), Vec::new());
        let nv = if order == 1 { 3 } else { 6 };
        for &t in &ts {
            let (r1, e, r2) = (at(t, 0.0, r), at(t, 0.0, 0.0), at(t, r, 0.0));
            if order == 1 {
                pts.extend([r1, e, r2]);
                w.extend([1.0, c * 0.5f64.sqrt(), c * c]);
            } else {
                pts.extend([r1, (r1 + e) * 0.5, e, e, (e + r2) * 0.5, r2]);
                w.extend([1.0, 0.4, 0.1, 0.1, 0.4, 1.0]);
            }
        }
        Surface::from(
            BSplineSurface::create_canonical(&CanonicalSurfaceData {
                u_degree: ts.len() - 1,
                v_degree: nv - 1,
                control_points: &pts,
                form: BSplineSurfaceForm::Unspecified,
                u_multiplicities: &[ts.len(), ts.len()],
                v_multiplicities: &[nv, nv],
                u_knots: &[s, s + len],
                v_knots: &[0.0, 1.0],
                knot_type: KnotType::Unspecified,
                weights: Some(&w),
                uv_domain: None,
            })
            .unwrap(),
        )
    }

    fn box_corner_faces() -> Vec<Face> {
        (0..3)
            .map(|f| {
                let mut n = [0.0; 3];
                n[f] = -1.0;
                Face {
                    point: Point3::new(0.0, 0.0, 0.0),
                    normal: Vec3::new(n[0], n[1], n[2]),
                    ..Face::default()
                }
            })
            .collect()
    }

    fn box_corner_edges(r: f64) -> Vec<Edge> {
        (0..3)
            .map(|a| {
                let mut d = [0.0; 3];
                d[a] = 1.0;
                Edge {
                    away: Vec3::new(d[0], d[1], d[2]),
                    radius: r,
                    faces: [(a + 1) % 3, (a + 2) % 3],
                }
            })
            .collect()
    }

    fn same_fill(a: &Fill, b: &Fill) {
        assert_eq!(a.round, b.round);
        assert_eq!(a.face, b.face);
        assert_eq!(a.reversed, b.reversed);
        assert_eq!(a.degree, b.degree);
        assert_eq!(a.patches.len(), b.patches.len());
        for (pa, pb) in a.patches.iter().zip(&b.patches) {
            let (ca, cb) = (pa.canonical().unwrap(), pb.canonical().unwrap());
            assert_eq!(ca.control_points, cb.control_points);
            assert_eq!(ca.weights, cb.weights);
        }
    }

    /// `fill_hole(k)` is `fill_hole_to` with both orders k: the G1 fill of three r 2 rounds
    /// set back by the rule at the least certifying scale, and the G2 fill of three order-2
    /// rounds.
    #[test]
    fn fill_hole_is_fill_hole_to_both_orders() {
        let k = Kernel::default();
        let faces = box_corner_faces();
        for order in [1, 2] {
            let r = 2.0;
            let mut setbacks = distances(&faces, &box_corner_edges(r)).unwrap().setbacks;
            if order == 1 {
                let scale = certified_scale(&k, &faces, &box_corner_edges(r), &setbacks, None)
                    .unwrap()
                    .scale;
                for x in &mut setbacks {
                    *x *= scale;
                }
            } else {
                // the G2 fill is certified convex only past the least scale of the
                // setbacks that certifies it (about five radii, #13775): the first on
                // this grid that does
                for scale in [4.0f64, 5.0, 5.5, 6.0, 8.0, 12.0] {
                    let grown: Vec<f64> = setbacks.iter().map(|&x| x * scale).collect();
                    let probe_rounds: Vec<Surface> = (0..3)
                        .map(|a| box_corner_round(a, r, grown[a], 10.0, order, 1, 1.0))
                        .collect();
                    let input: Vec<Round<'_>> = probe_rounds
                        .iter()
                        .zip(&grown)
                        .map(|(surface, &end)| Round {
                            surface,
                            along: SurfParamType::U,
                            end,
                            corner_above: false,
                        })
                        .collect();
                    if fill_hole(&k, &faces, &input, order, 1e-9).is_ok() {
                        setbacks = grown;
                        break;
                    }
                }
            }
            let rounds: Vec<Surface> = (0..3)
                .map(|a| box_corner_round(a, r, setbacks[a], 10.0, order, 1, 1.0))
                .collect();
            let input: Vec<Round<'_>> = rounds
                .iter()
                .zip(&setbacks)
                .map(|(surface, &end)| Round {
                    surface,
                    along: SurfParamType::U,
                    end,
                    corner_above: false,
                })
                .collect();
            let both = FillOrders {
                rounds: order,
                faces: order,
            };
            let a = fill_hole(&k, &faces, &input, order, 1e-9).unwrap();
            let b = fill_hole_to(&k, &faces, &input, both, 1e-9).unwrap();
            same_fill(&a, &b);
            if order == 1 {
                let mut stats = FillStats::default();
                let mut probe = Probe {
                    fill: true,
                    ..Probe::default()
                };
                let measured =
                    fill_hole_probe(&k, &faces, &input, 1e-9, &mut probe, &mut stats).unwrap();
                same_fill(&a, &measured);
                assert!(stats.qp_rows_built > 0);
                assert!(stats.qp_peak_rows_held <= stats.qp_rows_built);
                let first = stats;
                let repeated =
                    fill_hole_probe(&k, &faces, &input, 1e-9, &mut probe, &mut stats).unwrap();
                same_fill(&measured, &repeated);
                assert_eq!(
                    first, stats,
                    "work counters reset and repeat deterministically"
                );
            }
        }
        // a face order above the rounds' is refused
        let rounds: Vec<Surface> = (0..3)
            .map(|a| box_corner_round(a, 2.0, 3.0, 10.0, 1, 1, 1.0))
            .collect();
        let input: Vec<Round<'_>> = rounds
            .iter()
            .map(|surface| Round {
                surface,
                along: SurfParamType::U,
                end: 3.0,
                corner_above: false,
            })
            .collect();
        let up = FillOrders {
            rounds: 1,
            faces: 2,
        };
        assert!(fill_hole_to(&k, &faces, &input, up, 1e-9).is_err());
    }

    /// A circular round's geometric rows are its geometry's: two parametrizations of one round
    /// (linear along with the arc's own weights, against quadratic along at an uneven speed with
    /// the arc's weights scaled `1, 2, 4`) give the same rows to order 1 and 2, and the same
    /// jets (by the rails' mean arc length, in the section's standard form across); and a
    /// section that is no circular arc is refused.
    #[test]
    fn geometric_rows_are_the_geometry() {
        let k = Kernel::default();
        let (r, s, len) = (2.0, 3.0, 10.0);
        for order in [1, 2] {
            let mut out = Vec::new();
            let mut raw = Vec::new();
            for (along, c) in [(1, 1.0), (2, 2.0)] {
                let surface = box_corner_round(1, r, s, len, 1, along, c);
                let round = Round {
                    surface: &surface,
                    along: SurfParamType::U,
                    end: s,
                    corner_above: false,
                };
                let jets = round_jets(&k, &round, order).unwrap();
                let (rows, q) = geometric_rows(&jets.h, jets.q, order).unwrap();
                assert_eq!(rows.len(), order + 1);
                raw.push(jets.h);
                out.push((rows, q));
            }
            let ((ra, qa), (rb, qb)) = (&out[0], &out[1]);
            assert_eq!(qa, qb);
            let mut most = 0.0f64;
            for (row_a, row_b) in ra.iter().zip(rb) {
                for (ha, hb) in row_a.iter().zip(row_b) {
                    for c in 0..4 {
                        most = most.max((ha[c] - hb[c]).abs());
                    }
                }
            }
            assert!(
                most <= 1e-12 * (1.0 + r + s),
                "order {order}: rows differ by {most}"
            );
            // and so do their jets, the rows in the section's standard form across
            let mut jet_gap = 0.0f64;
            for (row_a, row_b) in raw[0].iter().zip(&raw[1]) {
                for (ha, hb) in row_a.iter().zip(row_b) {
                    for c in 0..4 {
                        jet_gap = jet_gap.max((ha[c] - hb[c]).abs());
                    }
                }
            }
            assert!(
                jet_gap <= 1e-12 * (1.0 + r + s),
                "order {order}: the jets differ by {jet_gap}"
            );
            // row 0 is the end section: its ends are the rails' ends
            let row0 = &ra[0];
            let (pa, pb) = (euclid(&row0[0]), euclid(&row0[*qa]));
            assert!(pa.distance(Point3::new(r, s, 0.0)) <= 1e-14 * (1.0 + s));
            assert!(pb.distance(Point3::new(0.0, s, r)) <= 1e-14 * (1.0 + s));
        }
        // an order-2 section is no circular arc
        let surface = box_corner_round(1, r, s, len, 2, 1, 1.0);
        let round = Round {
            surface: &surface,
            along: SurfParamType::U,
            end: s,
            corner_above: false,
        };
        let jets = round_jets(&k, &round, 1).unwrap();
        assert!(geometric_rows(&jets.h, jets.q, 1).is_err());
    }

    /// A certified fill's definition, refilled with its own certificate, rebuilds the
    /// fill's own patches (the certified degree is kept, not a lower one the certificate
    /// would have skipped past, #13775).
    #[test]
    fn a_certified_fill_s_refill_keeps_its_degree() {
        let k = Kernel::default();
        let faces = box_corner_faces();
        let r = 2.0;
        // the least setback whose fill certifies convex (bisection, the fork's harness)
        let setback = 10.347_656_25;
        let rounds: Vec<Surface> = (0..3)
            .map(|a| box_corner_round(a, r, setback, 10.0, 2, 1, 1.0))
            .collect();
        let input: Vec<Round<'_>> = rounds
            .iter()
            .zip([setback; 3])
            .map(|(surface, end)| Round {
                surface,
                along: SurfParamType::U,
                end,
                corner_above: false,
            })
            .collect();
        let fill = fill_hole(&k, &faces, &input, 2, 1e-9).unwrap();
        assert!(!fill.patches.is_empty());
        let definition = crate::surface::procedural_blend::corner::SetbackFill::create(
            &k, &faces, &input, 2, 1e-9, true, 0.0, true,
        )
        .unwrap();
        // the refill with the certificate the definition carries rebuilds the same patches
        assert!(
            definition.is_fill(&definition.refill(&k, true).unwrap(), &fill.patches),
            "the certified refill must keep the fill's own degree"
        );
    }

    #[test]
    fn binomials() {
        assert_eq!(binomial(5, 0).unwrap(), 1.0);
        assert_eq!(binomial(5, 2).unwrap(), 10.0);
        assert_eq!(binomial(8, 4).unwrap(), 70.0);
    }
}
