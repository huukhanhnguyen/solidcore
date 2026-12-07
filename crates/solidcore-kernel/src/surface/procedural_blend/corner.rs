// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! A blend corner's face by its definition (#2488): the corner kinds the blend corner
//! builds ([`crate::blend::blend_corner`]) keep, beside the face's surface (their net), what
//! the surface was built from, with the contract of [`super::ProceduralBlend`] and of
//! [`super::exact::ExactRound`]: the definition, the net's certified distance from it (its
//! bound), re-certification against it, and a plain-data record
//! ([`super::record::CornerRecord`]).
//!
//! Each kind is defined by its construction:
//! - [`BallDefinition`]: the Ball's patch (#2357), its sphere (the corner ball's centre and
//!   radius) bounded by the patch's loop (its three sections), the net a
//!   [`BallPatch`] (bound 0). Re-certified by `IsOnSphere`'s certificate
//!   ([`BallPatch::is_on_sphere`], [`BallPatch::is_curve_on_sphere`] at
//!   [`ON_SPHERE_REL_TOL`]): the net and every curve of the loop on the sphere, decided on
//!   their control nets, and the net's own sphere the definition's.
//! - [`SweptDefinition`]: a Swept turn, the end section of two rounds revolved about the
//!   side edge, an exact torus (bound 0): the common face the rounds meet, the side edge's
//!   line, the balls' centres at the side vertex and their radius. Re-certified by its label
//!   (the net is a torus, its NURBS form on it, [`lies_on`]) and the torus derived from the
//!   definition being the net's, the definition on its common face, to the construction's
//!   tolerance.
//! - [`EndDefinition`]: an End's patch, its support face's surface (or that face's
//!   extension) bounded by the patch's loop (bound 0). Re-certified by the net lying on its
//!   support ([`lies_on`] on the support's analytic surface, or the same NURBS form).
//! - [`SetbackDefinition`]: one of a Setback's 2n fill patches, by the fill's definition
//!   ([`SetbackFill`]): its boundary and cross-boundary derivatives (the rounds at their end
//!   sections, the faces' planes the setback's edges lie on) and the fill rule
//!   ([`crate::blend::blend_setback::fill_hole`] at its order and tolerance). The net is the
//!   rule's patch (bound 0); its certificate is the rule's own: G1 (or G2) to the rounds
//!   and to the other patches exactly in homogeneous coordinates, a G1 fill certified convex,
//!   and the fill within the corner's half-spaces ([`crate::blend::blend_setback::containment_kept`],
//!   certified by the convex hull). Re-certified by running the rule again from the
//!   definition: the fill and its certificates are made anew and the net must be its patch,
//!   number for number.
//! - [`MixedDefinition`]: one of a Mixed corner's two faces, by its rule: the bicubically
//!   blended Coons patch in R^4 (the chamfer's for chamfers) of its four sides and their ribbons
//!   ([`crate::blend::blend_corner::mixed::algebra::coons`]), the sides made from the two
//!   trimmed blends (the trimline and the blend's cross partial along it) and the conic
//!   inflection X-V in T. Its supports are the two blends and T. Re-certified by running
//!   the rule again on the sides (the net within the convex hull's distance of its patch,
//!   held to the construction's tolerance, its bound), the trimline ending on its blend
//!   and the conic lying in T.
//!
//! The corner face stays its own kind ([`crate::surface::surface::SurfaceKind`]: a torus, a
//! plane, a B-spline patch), so every match on that kind still sees it; its definition
//! rides on the surface and [`crate::surface::surface::Surface::procedural_blend`] is the one
//! way to it. Like an exact round's, a corner's definition is a set's: a piece, a copy or an
//! edit of the net's parametrization carries it unchanged; a motion moves it
//! ([`CornerDefinition::transform`]).
//!
//! Not upstream. Deviations: none (no upstream counterpart). No recursion: the supports are
//! kept as surfaces without definitions of their own, walked one level.

use std::sync::Arc;

use crate::blend::blend_corner::mixed::algebra::{self, Crv, Side, V4};
use crate::blend::blend_corner::tight_spec::TightCornerSpec;
use crate::blend::blend_setback::{
    containment_kept, fill_hole_counted, Face, Fill, FillStats, Round,
};
use crate::error::{Result, SolidError};
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::tol::are_same;
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::EFF_ZERO;
use crate::nurbs::b_spline_curve::BSplineCurve;
use crate::nurbs::b_spline_surface::{BSplineSurface, SurfParamType};
use crate::surface::ball_patch::{BallPatch, ON_SPHERE_REL_TOL};
use crate::surface::implicit::{lies_on, AnalyticSupport};
use crate::surface::surface::{Surface, SurfaceKind};

const OP_CREATE: &str = "surface::procedural_blend::corner::CornerDefinition::create";
const OP_RECERTIFY: &str = "surface::procedural_blend::corner::CornerDefinition::recertify";
const OP_TRANSFORM: &str = "surface::procedural_blend::corner::CornerDefinition::transform";

/// The kind of a blend corner's face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CornerKind {
    /// The Ball's patch on its sphere.
    Ball,
    /// A Swept turn's torus.
    Swept,
    /// An End's patch on its support face.
    End,
    /// A Setback's fill patch.
    Setback,
    /// A Mixed corner's face.
    Mixed,
    /// A tight-corner bridge patch (#17346 / solidcore#2546).
    TightCorner,
}

impl CornerKind {
    /// Its name, for a refusal.
    #[must_use]
    pub const fn name(self) -> &'static str { panic!("not supported in this build (Molding)") }
}

/// The Ball's definition (#2357): the corner ball's sphere (its centre and radius) and the
/// patch's boundary, its loop's curves (the three sections, the pole left out).
#[derive(Debug, Clone)]
pub struct BallDefinition {
    /// The sphere's centre.
    pub(crate) centre: Point3,
    /// The sphere's radius.
    pub(crate) radius: f64,
    /// The patch's loop's curves, as NURBS curves.
    pub(crate) boundary: Vec<BSplineCurve>,
}

/// A Swept turn's definition: the end section of its two rounds (balls of radius `radius`
/// centred at `centres` at the side vertex) revolved about the side edge's line
/// (`axis_point`, the unit `axis`), the torus about the centres' common foot on the line,
/// its major radius their distance from it, its minor radius the balls'; the rounds' common
/// face, a plane, square to the line and tangent to the tube.
#[derive(Debug, Clone)]
pub struct SweptDefinition {
    /// The face both rounds meet (a plane).
    pub(crate) common: Box<Surface>,
    /// A point of the side edge's line.
    pub(crate) axis_point: Point3,
    /// The side edge's unit direction.
    pub(crate) axis: Vec3,
    /// The two rounds' balls' centres at the side vertex.
    pub(crate) centres: [Point3; 2],
    /// The balls' radius.
    pub(crate) radius: f64,
    /// The tolerance the construction decided the turn within (the rounds').
    pub(crate) tol: f64,
}

/// An End's definition: its support face's surface (the face the round ends on, or its
/// extension) and the patch's boundary, its loop's curves.
#[derive(Debug, Clone)]
pub struct EndDefinition {
    /// The support face's surface.
    pub(crate) support: Box<Surface>,
    /// The patch's loop's curves, as NURBS curves.
    pub(crate) boundary: Vec<BSplineCurve>,
}

/// A round at a Setback, as the fill reads it ([`Round`]): its surface, its rails'
/// direction, the rail parameter of its end section and the corner's side of it.
#[derive(Debug, Clone)]
pub struct SetbackRound {
    /// Its surface (the round's net, a support of the fill).
    pub(crate) surface: Box<Surface>,
    /// Its rails' direction.
    pub(crate) along: SurfParamType,
    /// The rail parameter of its end section.
    pub(crate) end: f64,
    /// Whether the corner lies at rail parameters above `end`.
    pub(crate) corner_above: bool,
}

/// A Setback's fill by its definition: the faces (planes, or beside a curved face the
/// quadrics they are, #2343), the rounds at their end sections,
/// the fill's order, the tolerance it matched them to, the corner's convexity, and the
/// certificate it was built with (the most it stands past a face).
#[derive(Debug, Clone)]
pub struct SetbackFill {
    /// The faces, normals out of the material: planes, or the quadrics they are.
    pub(crate) faces: Vec<Face>,
    /// The rounds, in the corner's order.
    pub(crate) rounds: Vec<SetbackRound>,
    /// The fill's order (1: G1, 2: G2).
    pub(crate) order: usize,
    /// The length the faces and the rounds' ends are matched to.
    pub(crate) tol: f64,
    /// Whether the corner's edges are convex.
    pub(crate) convex: bool,
    /// The certified containment: the most the fill stands past a face (at most `tol`).
    pub(crate) containment: f64,
    /// Whether the fill was built with the convexity certificate (the growth's, #13775):
    /// the refill re-runs the rule at the same certification, so the degree it picks
    /// matches the fill's own.
    pub(crate) certified: bool,
}

/// One of a Setback's fill patches: the fill's definition (shared by its patches) and the
/// patch's index in it (setback patches `0 .. n`, interior parts `n .. 2 n`).
#[derive(Debug, Clone)]
pub struct SetbackDefinition {
    /// The fill's definition.
    pub(crate) fill: Arc<SetbackFill>,
    /// The patch's index.
    pub(crate) patch: usize,
}

/// One of a Mixed corner's faces by its rule: the Coons patch of its four sides (`c0`, `c1`,
/// `d0`, `d1`), bicubically blended (or the chamfer's, G0), turned (`u`, `v` swapped)
/// where its normal must leave the material; the two trimmed blends and T, its supports; the
/// trimline's side, the blend it lies on and its uv on it; the conic X-V's side in T.
#[derive(Debug, Clone)]
pub struct MixedDefinition {
    /// The two blends B1 (convex) and B2 (concave).
    pub(crate) blends: [Box<Surface>; 2],
    /// T, the plane the blends' rails cross on.
    pub(crate) common: Box<Surface>,
    /// The four sides and their ribbons.
    pub(crate) sides: Box<[Side; 4]>,
    /// Whether the rule is the chamfer's Coons patch ([`algebra::coons_chamfer`], G0).
    pub(crate) bilinear: bool,
    /// Whether the patch is turned.
    pub(crate) transposed: bool,
    /// The blend the trimline side lies on (0: B1, 1: B2).
    pub(crate) blend: usize,
    /// The trimline's side.
    pub(crate) trim_side: usize,
    /// The trimline's uv on its blend.
    pub(crate) trim_uv: Crv,
    /// The conic X-V's side, in T.
    pub(crate) conic_side: usize,
    /// The tolerance the construction matched its curves to.
    pub(crate) tol: f64,
}

/// A tight-corner bridge patch's definition (#17346 / solidcore#2546): a round of radius `R >= r`
/// crossing a same-convexity vertical cylinder of radius `r` (concave pocket corner or convex
/// outer corner) between two planar walls square to the base plane, derived in closed form from
/// its four actual support surfaces (`base`, `cylinder`, `walls`) and represented by the exact
/// `3 x 3` rational biquadratic Bézier patch (bound 0).
#[derive(Debug, Clone)]
pub struct TightCornerDefinition {
    /// The base plane face (floor / top plane `F`).
    pub(crate) base: Box<Surface>,
    /// The vertical corner cylinder face `Cr` of radius `r`.
    pub(crate) cylinder: Box<Surface>,
    /// The two flanking planar wall faces `[W1, W2]` in `u = 0, u = 1` order.
    pub(crate) walls: [Box<Surface>; 2],
    /// The exact geometric specification derived from the supports.
    pub(crate) spec: TightCornerSpec,
    /// The tolerance the construction checked the supports and net within.
    pub(crate) tol: f64,
}

impl TightCornerDefinition {
    /// The base plane support surface.
    #[must_use]
    pub fn base(&self) -> &Surface {
        &self.base
    }

    /// The vertical corner cylinder support surface.
    #[must_use]
    pub fn cylinder(&self) -> &Surface {
        &self.cylinder
    }

    /// The two flanking planar wall support surfaces `[W1, W2]` in `u = 0, u = 1` order.
    #[must_use]
    pub fn walls(&self) -> [&Surface; 2] {
        [&self.walls[0], &self.walls[1]]
    }

    /// The exact geometric specification.
    #[must_use]
    pub const fn spec(&self) -> TightCornerSpec {
        self.spec
    }

    /// The construction tolerance.
    #[must_use]
    pub const fn tol(&self) -> f64 {
        self.tol
    }

    /// Re-certifies `net` against the four actual support surfaces (`base`, `cylinder`, `walls`):
    /// re-derives the corner centre (intersection of `base` and both walls offset by `R`), virtual
    /// sharp corner, and exact `3 x 3` rational biquadratic patch directly from the supports,
    /// verifies agreement with the stored specification, and proves `net` matches the derived
    /// patch within `self.tol`. As an exact corner kind, returns `Ok(0.0)`.
    fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }
}

/// A blend corner's face's definition.
#[derive(Debug, Clone)]
pub enum CornerDefinition {
    /// The Ball's patch.
    Ball(BallDefinition),
    /// A Swept turn's torus.
    Swept(SweptDefinition),
    /// An End's patch.
    End(EndDefinition),
    /// A Setback's fill patch.
    Setback(SetbackDefinition),
    /// A Mixed corner's face.
    Mixed(MixedDefinition),
    /// A tight-corner bridge patch (#17346 / solidcore#2546).
    TightCorner(TightCornerDefinition),
}

/// A support kept as its surface, any definition of its own dropped (definitions never
/// nest here).
fn bare(k: &Kernel, s: &Surface) -> Result<Box<Surface>> {
    let mut c = s.copy(k)?;
    c.set_exact_round(None);
    Ok(Box::new(c))
}

fn refuse(reason: &'static str) -> SolidError {
    SolidError::invalid_input(OP_RECERTIFY, reason)
}

/// The NURBS form of `s` ([`crate::blend::fillet_section::station::as_b_spline`]).
fn form_of(k: &Kernel, s: &Surface) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

/// Whether two NURBS forms are the same numbers: degrees, knots, points and weights.
fn same_form(a: &BSplineSurface, b: &BSplineSurface) -> bool { panic!("not supported in this build (Molding)") }

/// A certified distance between two NURBS forms that are one parametrization up to the
/// symmetries of the parameter square (`u`, `v` swapped, either reversed: the edits a face's
/// net takes, `SwapUV` and the reversals, which keep the set): over the orientations of `b`
/// with `a`'s degrees and knot vectors, the least of [`control_distance`]'s bounds: with the
/// same weights (bit for bit) the largest distance between their control points, the
/// difference of the two a convex combination of the control points' differences (the
/// weights positive), so no point of one is farther from the other's at the same
/// parameters. `None` where no orientation matches but for the control points and weights
/// (another parametrization, a piece).
pub(crate) fn net_distance(a: &BSplineSurface, b: &BSplineSurface) -> Option<f64> { panic!("not supported in this build (Molding)") }

/// The largest distance between two control nets of one shape and the same weights (bit
/// for bit, positive). Where their positive weights differ (a curved Setback's fill made
/// again after a move, its weights computed afresh, #2343), within a ratio `rho < 1`
/// (`|w_a / w_b - 1| <= rho`), the largest distance between their Euclidean points plus
/// `2 rho / (1 - rho)` times the radius R of b's points about their centroid: with the
/// patches' convex weights `l = B w / sum B w`, `S_a - S_b = sum l_a (P_a - P_b) +
/// sum (l_a - l_b) (P_b - c)`, and `l_a = l_b (1 + d) / (1 + dbar)` (`|d|, |dbar| <= rho`)
/// gives `sum |l_a - l_b| <= 2 rho / (1 - rho)`. `None` otherwise.
fn control_distance(
    a: &[Vec<crate::nurbs::math::CPoint>],
    b: &[Vec<crate::nurbs::math::CPoint>],
) -> Option<f64> { panic!("not supported in this build (Molding)") }

/// `|a x b| <= sin`, `a` and `b` unit: the two directions are parallel to within `sin`.
fn parallel(a: Vec3, b: Vec3, sin: f64) -> bool {
    a.cross(b).length() <= sin
}

impl BallDefinition {
    /// The sphere's centre.
    #[must_use]
    pub const fn centre(&self) -> Point3 {
        self.centre
    }

    /// The sphere's radius.
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// The patch's loop's curves.
    #[must_use]
    pub fn boundary(&self) -> &[BSplineCurve] {
        &self.boundary
    }

    fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }
}

impl SweptDefinition {
    /// The torus the definition gives: its centre (the centres' common foot on the side
    /// edge's line), its major radius (their distance from it) and its minor radius, the
    /// two centres' feet and distances agreeing within the tolerance.
    fn torus(&self) -> Option<(Point3, f64)> { panic!("not supported in this build (Molding)") }

    fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }
}

impl EndDefinition {
    fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }
}

impl SetbackFill {
    /// A fill's definition on copies of its rounds' surfaces.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for an order other than 1 or 2, a tolerance not finite and positive,
    /// faces and rounds of different counts or fewer than three; those of copying.
    pub fn create(
        k: &Kernel,
        faces: &[Face],
        rounds: &[Round<'_>],
        order: usize,
        tol: f64,
        convex: bool,
        containment: f64,
        certified: bool,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The fill the definition gives: the rule run on it ([`fill_hole`]), and its
    /// containment certified within the tolerance ([`containment_kept`]).
    ///
    /// # Errors
    ///
    /// The rule's refusal; `InvalidInput` for a fill that stands past a face farther than
    /// the tolerance; those of the rule's evaluations.
    pub fn refill(&self, k: &Kernel, certify: bool) -> Result<Fill> { panic!("not supported in this build (Molding)") }

    /// Whether `fill` is this definition's patches, number for number.
    #[must_use]
    pub fn is_fill(&self, fill: &Fill, patches: &[BSplineSurface]) -> bool { panic!("not supported in this build (Molding)") }
}

impl SetbackDefinition {
    /// The rule run again from the definition, and the net's certified distance from its
    /// patch ([`net_distance`]: 0 where it is the patch), held to the fill's tolerance.
    fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }
}

impl MixedDefinition {
    /// The rule run on the sides: the patch.
    ///
    /// # Errors
    ///
    /// Those of the rule.
    pub fn patch(&self) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

    fn side(&self, i: usize) -> Result<&Side> {
        self.sides
            .get(i)
            .ok_or_else(|| refuse("a mixed face has four sides"))
    }

    fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// The rigid motion of every homogeneous point and derivative the sides hold:
    /// `(w x, w) -> (R (w x) + w o, w)`.
    fn transform(&mut self, rotate_n_move: &Axis2Placement) { panic!("not supported in this build (Molding)") }
}

impl CornerDefinition {
    /// A Mixed face's definition on copies of its blends and T.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a side index past four, a blend past two, or a tolerance not
    /// finite and positive; those of copying.
    #[allow(clippy::too_many_arguments)]
    pub fn mixed(
        k: &Kernel,
        blends: [&Surface; 2],
        common: &Surface,
        sides: [Side; 4],
        (bilinear, transposed): (bool, bool),
        (blend, trim_side, trim_uv): (usize, usize, Crv),
        conic_side: usize,
        tol: f64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The Ball's definition: the sphere of centre `centre` and radius `radius`, bounded by
    /// `boundary`.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a centre not finite, a radius not finite and positive, or an
    /// empty boundary.
    pub fn ball(centre: Point3, radius: f64, boundary: Vec<BSplineCurve>) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// A Swept turn's definition on a copy of its common face.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a radius or tolerance not finite and positive, or an axis that is
    /// not a direction; those of copying the face.
    pub fn swept(
        k: &Kernel,
        common: &Surface,
        axis_point: Point3,
        axis: Vec3,
        centres: [Point3; 2],
        radius: f64,
        tol: f64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// An End's definition on a copy of its support face's surface, bounded by `boundary`.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for an empty boundary; those of copying the surface.
    pub fn end(k: &Kernel, support: &Surface, boundary: Vec<BSplineCurve>) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// Patch `patch` of the Setback fill `fill`.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a patch past the fill's 2 n.
    pub fn setback(fill: Arc<SetbackFill>, patch: usize) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// A tight-corner bridge patch's definition on copies of its four support faces (`base`,
    /// `cylinder`, `walls`) (#17346 / solidcore#2546).
    ///
    /// # Errors
    ///
    /// `InvalidInput` for an invalid spec or a tolerance not finite and positive; those of copying
    /// the support surfaces.
    pub fn tight_corner(
        k: &Kernel,
        base: &Surface,
        cylinder: &Surface,
        walls: [&Surface; 2],
        spec: TightCornerSpec,
        tol: f64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> CornerKind { panic!("not supported in this build (Molding)") }

    /// Whether the net is an analytic surface that is the definition's (an exact kind); a
    /// Setback's patch is the B-spline its rule makes.
    #[must_use]
    pub const fn is_exact(&self) -> bool { panic!("not supported in this build (Molding)") }

    /// The net's certified distance from the definition: 0 for an exact kind (the net is
    /// the definition's surface); for a Setback's patch, the fill's tolerance, within which
    /// re-certification holds the net to the rule's patch made again (the net is that patch
    /// where it was built; moved or read back, it is within the rounding of making it again).
    #[must_use]
    pub fn bound(&self) -> f64 { panic!("not supported in this build (Molding)") }

    /// The order the face meets its neighbours to (1: G1, 2: G2).
    #[must_use]
    pub fn order(&self) -> u32 { panic!("not supported in this build (Molding)") }

    /// The `i`-th surface the face is built on: a Swept turn's common face, an End's
    /// support face, a `TightCorner`'s base, cylinder and two flanking walls (a Ball's patch
    /// keeps none: its sphere is its definition).
    #[must_use]
    pub fn support(&self, i: usize) -> Option<&Surface> { panic!("not supported in this build (Molding)") }

    /// A Swept turn's definition.
    #[must_use]
    pub const fn as_swept(&self) -> Option<&SweptDefinition> { panic!("not supported in this build (Molding)") }

    /// The Ball's definition.
    #[must_use]
    pub const fn as_ball(&self) -> Option<&BallDefinition> { panic!("not supported in this build (Molding)") }

    /// An End's definition.
    #[must_use]
    pub const fn as_end(&self) -> Option<&EndDefinition> { panic!("not supported in this build (Molding)") }

    /// A Setback patch's definition.
    #[must_use]
    pub const fn as_setback(&self) -> Option<&SetbackDefinition> { panic!("not supported in this build (Molding)") }

    /// A Mixed face's definition.
    #[must_use]
    pub const fn as_mixed(&self) -> Option<&MixedDefinition> { panic!("not supported in this build (Molding)") }

    /// A tight-corner bridge patch's definition.
    #[must_use]
    pub const fn as_tight_corner(&self) -> Option<&TightCornerDefinition> { panic!("not supported in this build (Molding)") }

    /// Re-certifies `net` against this definition: the distance proved (0 for an exact
    /// kind).
    ///
    /// # Errors
    ///
    /// `InvalidInput` naming what fails; those of the checks' evaluations.
    pub fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// Moves the definition with its net (`Transform`): its surfaces, curves, points and
    /// directions by the same motion; a uniform scale scales its lengths with them.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a scale that is not uniform and positive (a corner's construction
    /// is not kept under it); those of the surfaces' and curves' transforms.
    pub fn transform(
        &mut self,
        k: &Kernel,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
        depth: usize,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }
}
