// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The foot blend (#15129, jyviko's definition for weld beads): a blend set by its legs, not
//! by a rolling ball. Its leader is the joint edge `e(t)` itself, the root line. At each `t`
//! the foot on support `S_i` is the point of `S_i` in the plane square to `e'(t)` through
//! `e(t)`, at the leg's distance `z_i` from `e(t)` on that face's side: two equations per foot,
//! `(F - e(t)) . e'(t) = 0` and `|F - e(t)| = z_i`, in the foot's two surface parameters. The
//! section (the chord, or the bead's arc with its sagitta) lies between the two feet in that
//! same plane. A leg so measured is what a leg gauge measures: straight from the root to the
//! toe, at every station, on any supports.
//!
//! On a curved support the circle of radius `z_i` in the station's plane can meet the surface's
//! section there twice; the foot is the one on the branch that leaves `e(t)` along the face.
//! That direction is `b_i = sigma_i unit(n_i x e'(t))`, `n_i` the support's own normal at the
//! root and `sigma_i = +-1` the face's **side**, read once from the part where the blend is
//! made ([`FootBlend::of_edge`]) and kept in the definition, so a foot blend rebuilds from its
//! definition alone, without the part ([`FootBlendDefinition`]). Newton starts from
//! `e(t) + z_i b_i` dropped onto the support; where it ends on the other branch, finds no
//! foot or does not converge, it starts again from the previous station's foot before the
//! station is refused. Between the stations the foot is proved on that branch: a chain of
//! Krawczyk boxes over the leg, from the root to the toe (`FootBlend::prove_chain`). The
//! stations of a section face's net are not searched: each of their feet is solved from the
//! proved piece that covers it and checked to lie in that piece's box
//! (`FootBlend::piece_foot`), so a foot that is not found there is a defect, not a leg too
//! large.
//!
//! A span's end is square (a planar cap in the station's plane), tapered or rounded
//! ([`BeadEnd`]). A shaped end is a **leg law** ([`FootRamp`]): over the end's zone the legs
//! and the sagitta shrink together by one share, down to the root itself at the tip; nothing
//! is cut. Each station's feet are solved on the supports at those legs: between two planes
//! that is the full section scaled about the root, on a curved support a section of its own.
//! A taper's share falls in a straight line over a zone as long as the bead is high (the
//! bead's middle comes down at 45 degrees); a rounded end's share is `sin(theta)` over a zone
//! one bead reach long, its stations placed by the angle `theta`, so on flat plates each toe's
//! outline is a quarter ellipse, the zone's length along the joint and that toe's leg across
//! it: a round where the leg is the reach.
//!
//! A station refused is a typed failure ([`crate::error::blend::BlendFailure`]): no toe at
//! the leg on the face's side, or an arc that would cut into a face, are refusals that name
//! a size that builds where one is proved (a leg at which that side's feet are proved over
//! the weld's segments, the sagitta's least bound enclosed over its spans) and no size
//! otherwise; a Newton that does not converge is [`BlendFailure::StationDidNotConverge`]; a
//! section face that does not hold its tolerance is [`BlendFailure::SkinPastStationCap`].
//!
//! The face's definition ([`FootBlendDefinition`], kept on its net) holds the supports, their
//! sides, the leader as its B-spline form and the face's piece of it, the legs, the sagitta,
//! the weld's spans and end shapes, the fit tolerance and the motions the net took. Its
//! rebuild is the same section face made again from it; its check compares the net with
//! that rebuild. The feet are proved over each segment the bead is built in
//! ([`FootBlend::prove_feet`]: each side on its own, on pieces the segment sets, one root per
//! box for every point of each piece, Krawczyk, joined to the root on the face's branch; then
//! the corner's rise), by the one proof the build, a size's search and the record's rebuild
//! all run; where the feet's series are enclosed the net is certified
//! within the fit tolerance ([`FootBlend::chord_net`], [`FootBlend::arc_net`]), elsewhere its
//! fit is **sampled** (at the midpoints between stations), not proved.
//!
//! Not upstream (solidcore's). No recursion.

pub mod bead_end;
pub use bead_end::{bead_pair, face_holds, read_edge_use, BeadEnd};

use crate::blend::fillet_executive::supported::is_radius_supported;
use crate::blend::fillet_section::interval::Ivl;
use crate::curve::curve::Curve;
use crate::error::blend::BlendFailure;
use crate::error::{Failure, Fit, FitMeasure, Result, Site, SolidError, TargetEdge};
use crate::geom::extent1d::Extent1d;
use crate::geom::extent2d::Extent2d;
use crate::geom::vector2d::Point2;
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::det;
use crate::math::EFF_ZERO_RAD;
use crate::nurbs::b_spline_curve::BSplineCurve;
use crate::nurbs::b_spline_surface::BSplineSurface;
use crate::nurbs::b_spline_surface_n_lib::p2::EvaluateFlags;
use crate::surface::procedural_blend::bead::{overhang_bound, sagitta_bound};
use crate::surface::surface::p5::DropPointOptions;
use crate::surface::surface::Surface;
use crate::sweep::section_blend::Motion;
use crate::topology::edge;
use crate::topology::edgeuse::p1 as eu1;
use crate::topology::{Brep, EdgeId, FaceId};

const OP: &str = "blend::foot_blend";
const OP_RECERTIFY: &str = "blend::foot_blend::FootBlendDefinition::recertify";

/// A failure of the foot blend that is the kernel's fault: `why` names the step and why
/// (the docs' failure-codes §6).
fn defect(why: &'static str) -> SolidError {
    SolidError::blend(OP, BlendFailure::Defect { why })
}

/// The most Newton steps a foot takes.
const NEWTON_STEPS: usize = 40;

/// The most halvings the search for a leg that fits takes: they take a leg of 1e6 down to well
/// under the bracket's stop, `1e-7 (1 + hi)` with `hi` its upper end; past a leg of about
/// `1e-7 * 2^64` they end first.
const FIT_STEPS: usize = 64;

/// How narrow a leg fit's bracket is halved, as a share of `1 +` its upper end: the size named
/// is within this of the largest leg that holds. A ten-millionth is a hundredth of a body's
/// default tolerance (1e-5), so the size named reads the same at any tolerance a leg is
/// compared at, and [`FIT_STEPS`] halvings reach it from any leg below `1e-7 * 2^64`. Chosen
/// for that, not derived from the faces.
const LEG_FIT_BRACKET: f64 = 1e-7;

/// The most halvings the search for a leg whose feet are proved takes below the largest leg
/// that finds its toes ([`FootBlend::leg_fit`]): each is a proof of one side over the weld's
/// segments, and the leg named is a proved one, not the largest proved, so the search is kept
/// short. Chosen for that cost, not derived from the faces.
const PROVED_LEG_STEPS: usize = 16;

/// How narrow that search's bracket is halved, as a share of its upper end: a thousandth of
/// the leg. Chosen with [`PROVED_LEG_STEPS`]: ten halvings reach it.
const PROVED_LEG_BRACKET: f64 = 1e-3;

/// One support of a foot blend: its surface, the face it is on the part (where the blend was
/// made from one), and the face's side.
#[derive(Debug, Clone)]
pub struct FootSide {
    /// The face of the part, where the blend was made from one ([`FootBlend::of_edge`]).
    pub face: Option<FaceId>,
    /// The support's surface.
    pub surface: Surface,
    /// The face's side, `+1` or `-1`: the face leaves the root along `side (n x e')`, `n`
    /// the surface's own normal there and `e'` the leader's tangent.
    pub side: f64,
}

/// A foot blend's leader and supports: the joint edge's curve, as its B-spline form, over
/// its interval, and the edge's two faces. They are read through [`FootBlend::edge`],
/// [`FootBlend::leader`], [`FootBlend::interval`] and [`FootBlend::sides`] and are not
/// changed once the blend is made, so what was read from the edge with them (the wedge of a
/// straight edge between two planes) stays the joint's.
#[derive(Debug, Clone)]
pub struct FootBlend {
    /// The joint edge of the part, where the blend was made from one.
    edge: Option<EdgeId>,
    /// The leader: the edge's curve as its B-spline form, in the edge curve's parameter.
    leader: BSplineCurve,
    /// The leader as a curve, for its evaluations.
    curve: Curve,
    /// The edge's interval on its curve.
    interval: Extent1d,
    /// The two supports, support 1 first.
    sides: [FootSide; 2],
    /// Whether the joint closes on itself (its start vertex is its end vertex).
    pub closed: bool,
    /// Whether the supports' faces are of two bodies ([`FootBlend::of_faces`]): a face id
    /// alone then does not say whose face it is, so refusals name no face.
    bodies: bool,
    /// The wedge between the faces of a straight edge between two planes, as the planar
    /// bead's frame reads it (from the edge uses' binormals at the middle of the edge):
    /// there the sagitta's bound is the planar bead's own
    /// ([`FootBlend::sagitta_bound`]). `None` for any other joint.
    planar: Option<f64>,
    /// Each support's face's box, where the blend was made from a part's faces: every point
    /// of the face lies in it, which bounds how far the face reaches from a root
    /// ([`FootBlend::reach_below`]). `None` where there is no face.
    boxes: [Option<crate::geom::extent3d::Extent3d>; 2],
    /// Whether the joint's start, and its end, is a corner where its bead meets another
    /// (`weld_bead`'s corners): a span that reaches it ends square there, whatever shape the
    /// weld asks for its ends ([`FootBlend::span_shapes`]).
    square_at: [bool; 2],
}

/// One station of a foot blend: the root and the two feet, with each foot's surface
/// parameters and the root's on each support.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FootStation {
    /// The leader's parameter.
    pub t: f64,
    /// The root `e(t)`.
    pub root: Point3,
    /// The leader's unit tangent there, the station plane's normal.
    pub tangent: Vec3,
    /// The feet on support 1 and support 2: solved to rounding, except a foot taken at the
    /// edge of its support's domain (`rim_foot`), which is the support's point there, within
    /// twice `FOOT_ROOT_GAP` (a micrometre) of the foot its equations name.
    pub feet: [Point3; 2],
    /// Each foot's parameters on its support.
    pub uv: [Point2; 2],
    /// The root's parameters on each support.
    pub root_uv: [Point2; 2],
}

/// Why a foot was not found.
#[derive(Debug, Clone, Copy, PartialEq)]
enum MissKind {
    /// No point of the face at the leg on its side: the foot's solve ended on the other
    /// side, where the equations are singular, or on the rim of the support's domain; or,
    /// where it did not converge, the face's section is proved not to reach the leg
    /// ([`FootBlend::decided`], #23874).
    NoToe,
    /// Newton did not converge, from either start.
    NotConverged {
        residual: f64,
        step: f64,
        tolerance: f64,
    },
    /// A point did not drop onto the support, or its normal is not defined there: a defect.
    Stage,
    /// A foot solved from the piece it is proved over (`FootBlend::piece_foot`) is not the
    /// proved one: no piece covers the station, Newton ended on the other side or where the
    /// equations are singular, or its foot lies off the piece's box by more than
    /// `tolerance`. A defect: the foot is proved to be in that box.
    NotProved { tolerance: f64 },
}

/// A station not made: where, on which side, and why; or an arc past its bound there.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Miss {
    /// Support `side`'s foot at `t`.
    Foot { t: f64, side: usize, kind: MissKind },
    /// The arc at `t` cuts into a face: `|sagitta|` is past `bound` there.
    Cuts { t: f64, root: Point3 },
}

/// What one Newton run ended on.
enum Newton {
    Found(Point3, Point2),
    WrongSide,
    Singular,
    NotConverged {
        residual: f64,
        step: f64,
        uv: Point2,
    },
}

/// The B-spline form of an edge's curve, in the curve's own parameter: a B-spline as it is,
/// a line or a conic by its stored NURBS form.
fn leader_of(curve: &Curve) -> Result<BSplineCurve> { panic!("not supported in this build (Molding)") }

/// The support's unnormalised normal `S_u x S_v` at `uv`, or `None` where its derivatives are
/// missing.
pub fn normal_at(k: &Kernel, surface: &Surface, uv: Point2) -> Result<Option<Vec3>> { panic!("not supported in this build (Molding)") }

/// `point` dropped onto `surface` near `near`: its parameters, or `None` where the drop fails.
fn dropped(
    k: &Kernel,
    surface: &Surface,
    domain: &Extent2d,
    point: Point3,
    near: Option<Point2>,
) -> Result<Option<Point2>> { panic!("not supported in this build (Molding)") }

impl FootBlend {
    /// The joint edge of the part, where the blend was made from one.
    #[must_use]
    pub fn edge(&self) -> Option<EdgeId> {
        self.edge
    }

    /// The leader: the edge's curve as its B-spline form, in the edge curve's parameter.
    #[must_use]
    pub fn leader(&self) -> &BSplineCurve {
        &self.leader
    }

    /// The edge's interval on its curve.
    #[must_use]
    pub fn interval(&self) -> &Extent1d {
        &self.interval
    }

    /// Whether the joint is a straight edge between two planes, as the planar bead's frame
    /// reads it ([`FootBlend::of_edge`]): there the planar bead is built, exact
    /// (`solidcore_blend::blend::weld_bead::bead_body`).
    #[must_use]
    pub fn is_planar(&self) -> bool {
        self.planar.is_some()
    }

    /// The two supports, support 1 first.
    #[must_use]
    pub fn sides(&self) -> &[FootSide; 2] {
        &self.sides
    }

    /// The foot blend of `edge` of `target`: its curve as its B-spline form, and its two
    /// supports, the faces of `pair` in its order (support 1 first) or, where none is given,
    /// the edge's two faces, each read on its edge use toward the other face
    /// (`solidcore_blend::blend::weld_bead::bead_pair`: on a sheet as on a solid, the blend lies in the
    /// angle under 180 degrees between them), with its side read from that use's direction
    /// into the face at the middle of the edge. `target` is only read
    /// (`solidcore_blend::blend::weld_bead::read_edge_use`: no surface cache is built on it and no copy
    /// of it is made).
    ///
    /// # Errors
    ///
    /// Native invalid input for an edge with no curve or no B-spline form of it in its own
    /// parameter, a face with no surface, a face that does not leave the edge across it, an
    /// outside or tangent stretch at the stations read, and those of the pair; those of the
    /// evaluations.
    pub fn of_edge(
        k: &Kernel,
        target: &Brep,
        edge_id: EdgeId,
        pair: Option<[FaceId; 2]>,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The foot blend between `face1` of `body1` and `face2` of `body2`, two bodies it only
    /// reads, along `joint`: a piece of the line where the two faces meet (as the faces'
    /// intersection gives it, `intersect_faces` on read-only copies of the bodies), over its
    /// own interval. The faces' surfaces are the supports, in that order.
    ///
    /// Each foot's side is read from its own face: the side `s` of `s (n_i x e')` (`n_i` its
    /// surface's normal, `e'` the joint's tangent) along which the face holds the point
    /// a step of the bead's fit tolerance from the root, at the middle of the joint. Where the face holds both (the
    /// joint runs inside it), the side heading to the other face's outer side, `(n_i x e') .
    /// m_j > 0` (`m_j` that face's outward normal, out of its material); where it holds
    /// neither, the joint is not on the face. Read at 11 stations, its ends included: each
    /// face holds its side's step, and each foot heads to the other face's outer side past
    /// the angle zero (an inside corner). Sampled, the quick refusals: the strip from the
    /// root to each toe is proved on its face by [`FootBlend::toes_on_bodies`], and the rise
    /// between the stations by [`FootBlend::prove_feet`]. A joint whose two ends meet (to
    /// the faces' tolerance) is closed, as an edge with one vertex is ([`FootBlend::of_edge`]).
    ///
    /// (not upstream, #15130: a bead between two separate bodies; [`FootBlend::of_edge`] reads
    /// the sides from one edge's binormals, which two bodies do not share.)
    ///
    /// # Errors
    ///
    /// Native invalid input for the same face of the same body twice, a joint with no
    /// B-spline form in its own parameter, a face with no surface, no face use or no outer
    /// side (its outer face use not on the void: material on both sides), a joint that does
    /// not lie on both faces (off a surface, or neither side of it on the face), a face that
    /// does not hold its side's step all along, and faces that do not meet in an inside
    /// corner all along (an outside or a tangent stretch); [`SolidError::UnsureRegion`] for a
    /// face use on a region the kernel is unsure of (not read as void or material); those of
    /// the evaluations.
    pub fn of_faces(
        k: &Kernel,
        body1: &Brep,
        face1: FaceId,
        body2: &Brep,
        face2: FaceId,
        joint: &Curve,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The blend with its leader carried `by[0]` past its start and `by[1]` past its end along
    /// its own line, on the same supports: a bead's part past a corner's vertex, which the
    /// corner then cuts (an outside corner of three or more beads, mitred:
    /// `solidcore_blend::blend::weld_bead::beads_among`). The supports are planes, so the
    /// stations past the joint are the same plane geometry: each plane's domain (a face's may
    /// end at the face) is grown to hold every point within `reach` (the farthest a foot
    /// stands from the root) of the carried leader, its origin, axes and scales kept, so a
    /// point keeps its parameters. The faces are not read (no toe past the joint is checked
    /// here).
    ///
    /// (not upstream: bead corners, T26.)
    ///
    /// # Errors
    ///
    /// Native invalid input for a length or a reach that is negative or not finite, and for a
    /// joint that is closed or not straight between two planes
    /// ([`FootBlend::straight_between_planes`]); those of the line and of the planes' forms.
    pub fn carried_past(&self, k: &Kernel, by: [f64; 2], reach: f64) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// A foot blend from its parts, without a part: the leader, its interval, the supports'
    /// surfaces (`None` until set) and their sides. Support surfaces left `None` are planes
    /// through the origin; set them with [`FootBlend::sides`] before any station.
    ///
    /// # Errors
    ///
    /// Native invalid input for a side that is not `+1` or `-1`, or an interval not inside
    /// the leader's knots.
    fn from_parts(
        leader: BSplineCurve,
        interval: Extent1d,
        supports: [Option<Surface>; 2],
        sides: [f64; 2],
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// This blend with its bead square at the joint's start, its end, where `at` says: a
    /// corner there, where its bead meets another ([`FootBlend::span_shapes`]).
    #[must_use]
    pub const fn with_square_ends(mut self, at: [bool; 2]) -> Self {
        self.square_at = at;
        self
    }

    /// The shapes at the start and the end of span `j` of `spans` (the weld's spans as the
    /// leader's parameters) for a weld whose spans end as `ends` says: square where two spans
    /// meet across a closed joint's seam ([`FootBlend::meets_across_seam`]) and where the span
    /// reaches a joint end that is a corner ([`FootBlend::with_square_ends`]), `ends` elsewhere. The
    /// build ([`FootBlend::add_span_capped`]'s caller), the toes' check and the ends' fit all
    /// read them here, so they agree.
    #[must_use]
    pub fn span_shapes(&self, spans: &[[f64; 2]], j: usize, ends: [BeadEnd; 2]) -> [BeadEnd; 2] { panic!("not supported in this build (Molding)") }

    /// The root `e(t)` and the leader's unit tangent there.
    pub(crate) fn root_at(&self, k: &Kernel, t: f64) -> Result<(Point3, Vec3)> { panic!("not supported in this build (Molding)") }

    /// The angle (radians) between the two supports at the middle of the leader: between the
    /// directions `side (n x e')` each face leaves the root along, as a part's bead reads the angle
    /// between an edge's two faces. (not upstream, #15130: the throat of a bead between two parts,
    /// whose faces share no edge.)
    ///
    /// # Errors
    ///
    /// Native invalid input for a support the middle of the leader does not lie on, or with no
    /// normal there; those of the evaluations.
    pub fn middle_angle(&self, k: &Kernel) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// Support `i`'s foot at the root `root` (tangent `tangent`) at the leg `z`: from the
    /// root's direction into the face, and, where that misses, from `near`'s foot (the
    /// previous station's). The foot, its parameters and the root's, or why it was missed.
    #[allow(clippy::too_many_arguments)]
    fn foot(
        &self,
        k: &Kernel,
        i: usize,
        root: Point3,
        tangent: Vec3,
        z: f64,
        near: Option<&FootStation>,
    ) -> Result<std::result::Result<(Point3, Point2, Point2), MissKind>> { panic!("not supported in this build (Molding)") }

    /// The station at the leader's parameter `t` with the legs `legs` (support 1's, support
    /// 2's), each foot from the root's direction into its face, and from `near`'s feet where
    /// that misses; or the miss.
    fn try_station(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        near: Option<&FootStation>,
    ) -> Result<std::result::Result<FootStation, Miss>> { panic!("not supported in this build (Molding)") }

    /// Support `i`'s foot at the leader's parameter `t` (root `root`, tangent `tangent`) at
    /// the leg `z`, solved from the piece of `pieces` that covers `t`: the side's pieces as
    /// its proof left them ([`FootBlend::prove_work`]), on the form `form`. Newton starts at
    /// the piece's path there, where the proof holds the foot, and the foot it finds is
    /// checked against the box the proof holds the foot in (the path plus the correction's
    /// box, enclosed on the form): within the solve's rounding of it, `1e-8 (1 + the root's
    /// size + z)`. The foot, its parameters and the root's, as [`FootBlend::foot`] gives
    /// them. A miss is never "no toe": the proof has the foot in that box, so a solve that
    /// does not converge is [`MissKind::NotConverged`], and no covering piece, the other
    /// side, a singular point or a foot off the box is [`MissKind::NotProved`].
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosure.
    #[allow(clippy::too_many_arguments)]
    fn piece_foot(
        &self,
        k: &Kernel,
        i: usize,
        form: &ProofSupport,
        pieces: &[SidePiece],
        root: Point3,
        tangent: Vec3,
        t: f64,
        z: f64,
        near: Option<&FootStation>,
    ) -> Result<std::result::Result<(Point3, Point2, Point2), MissKind>> { panic!("not supported in this build (Molding)") }

    /// The station at the leader's parameter `t` with the legs `legs`, each foot solved from
    /// its side's proved pieces (`proved`: the supports' forms and each side's pieces,
    /// [`FootBlend::piece_foot`]); a side whose support has no form is not proved and its
    /// foot is searched as [`FootBlend::try_station`] searches it. The station, or the miss.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn proved_station(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        proved: ProvedFeet<'_>,
        near: Option<&FootStation>,
    ) -> Result<std::result::Result<FootStation, Miss>> { panic!("not supported in this build (Molding)") }

    /// The supports' NURBS forms, each `None` where a support has none: what the feet's
    /// proof runs on, and with a segment's proved pieces what its net's stations are solved
    /// from ([`ProvedFeet`]).
    ///
    /// # Errors
    ///
    /// Those of the forms.
    fn proof_forms(&self, k: &Kernel) -> Result<[Option<ProofSupport>; 2]> { panic!("not supported in this build (Molding)") }

    /// The station at the leader's parameter `t` with the legs `legs` (support 1's, support
    /// 2's): each foot on its support, in the plane square to the leader through the root, at
    /// its leg's distance from the root, on the branch that leaves the root along the face
    /// (from the previous station `near`'s feet where the root's direction misses).
    ///
    /// # Errors
    ///
    /// Native invalid input for a leg that is not finite and positive; the typed failures of
    /// a foot not found (no toe at the leg, with no fit: [`FootBlend::section_face`] names
    /// one; a Newton that does not converge; a defect); those of the evaluations.
    pub fn station(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        near: Option<&FootStation>,
    ) -> Result<FootStation> { panic!("not supported in this build (Molding)") }

    /// The failure of `miss`, with `fit` (the size that builds) where one was found.
    fn miss_error(&self, miss: Miss, fit: Option<f64>) -> Failure { panic!("not supported in this build (Molding)") }

    /// The root at `t`, where the leader evaluates there.
    fn root_at_or_none(&self, t: f64) -> Option<Point3> {
        self.leader.evaluate_point(t).ok()
    }

    /// The station at `t` that holds support `i`'s foot at the leg `z` (from `near`'s foot
    /// where the root's direction misses), or why that foot is missed. Its other side is a
    /// copy of this one's and is not a foot: only side `i` of it is to be read.
    ///
    /// # Errors
    ///
    /// Those of the evaluations.
    fn side_station(
        &self,
        k: &Kernel,
        i: usize,
        t: f64,
        z: f64,
        near: Option<&FootStation>,
    ) -> Result<std::result::Result<FootStation, MissKind>> { panic!("not supported in this build (Molding)") }

    /// A leg on support `i`, up to `legs`' own there, at which that side's feet are proved
    /// over every one of the segments `segments` ([`FootBlend::prove_side`], with the other
    /// leg as `legs` has it). That is the proof the build runs on the same segments
    /// ([`FootBlend::prove_feet`]), and it reads nothing but the segment, the side and the
    /// legs: a bead at the leg named is not refused for that side's feet or their proof.
    ///
    /// First the largest leg that finds its toes at the stations the size is searched at
    /// ([`FootBlend::check_stations`] of the segments, each segment's own
    /// [`FootBlend::proof_stations`], and `at`, where a foot was missed): the leg asked where
    /// it does, else halved down from it until the bracket is `1e-7 (1 + hi)` wide, `hi` its
    /// upper end (`FIT_STEPS`). That leg where the side is proved at it; else halved down from
    /// it on proved, at most [`PROVED_LEG_STEPS`] times and to a bracket of a thousandth of
    /// its upper end. Whether a side is proved need not grow with the leg, so the leg named
    /// is a proved one and not always the largest. `None` where no leg finds its toes or
    /// none tried is proved: no size is named, and none is claimed to be too small to build
    /// (that would rest on the feet missed at the stations tried, which are samples).
    ///
    /// The other side is not made or read: a size is its own side's.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn leg_fit(
        &self,
        k: &Kernel,
        i: usize,
        segments: &[[f64; 2]],
        at: Option<f64>,
        legs: [f64; 2],
    ) -> Result<Option<f64>> { panic!("not supported in this build (Molding)") }

    /// The least sagitta bound (concave or convex as `sagitta`'s sign) over the stations at
    /// `ts` with the legs `legs`, each station from the one before; stations not made are
    /// skipped. Infinite where none is made.
    ///
    /// # Errors
    ///
    /// Those of the evaluations.
    fn sagitta_fit(&self, k: &Kernel, ts: &[f64], legs: [f64; 2], sagitta: f64) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// The open bound on `|sagitta|` at the station `s`, `c` the chord and `beta_i` the angle
    /// at foot `i` between the chord and the face's direction back towards the root in the
    /// station's plane ([`FootBlend::arc_bound`] says which):
    ///
    /// - concave, `(c / 2) tan(min(beta_i) / 2)`
    ///   ([`crate::surface::procedural_blend::bead::sagitta_bound`]);
    /// - convex, the overhang bound `(c / 2) tan((pi / 2 - max(beta_i)) / 2)`
    ///   ([`crate::surface::procedural_blend::bead::overhang_bound`]; 0 where a toe is square
    ///   or obtuse): below it the arc leaves each toe on the root's side of the face's normal
    ///   there, so it does not lean back over the face past the toe;
    /// - convex on a straight edge between two planes, the planar bead's own, `(c / 2)
    ///   tan((pi - max(beta_i)) / 2)`, which lets the arc lean past its toe (the bead there
    ///   is the planar bead's, unchanged).
    ///
    /// The angle at a foot only says how the arc leaves the foot: an arc is bounded so only
    /// on supports where that is proved enough ([`FootBlend::arc_unproved`]); the planar
    /// bead's convex arc is not gated.
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::WeldGap::ConcaveNotProved`] or
    /// [`crate::error::blend::WeldGap::ConvexNotProved`], naming the edge, the face and the
    /// foot, for an arc on a support where the bound is not proved; those of the
    /// evaluations; a defect where a face's normal is not defined at its foot.
    fn station_bound(&self, k: &Kernel, s: &FootStation, sagitta: f64) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// Which bound a sagitta of this sign takes on this joint ([`ArcBound`]): a concave arc's;
    /// a convex arc's overhang bound; on a straight edge between two planes the planar bead's
    /// convex bound, which lets the arc lean past its toe.
    fn arc_bound(&self, sagitta: f64) -> ArcBound { panic!("not supported in this build (Molding)") }

    /// The first support, if any, on which an arc at the station `s` (concave, or convex
    /// below the overhang bound) is not proved clear of the support by the bound at its feet
    /// ([`FootBlend::station_bound`]). The bound is enough where, in the station's plane, the
    /// support's section lies on the material's side of its own tangent at the foot and the
    /// other foot on the bead's side of that tangent: below the bound the arc leaves the foot
    /// into the bead's side, it ends there, and a circle meets a line twice at most, so it
    /// stays there, off the section. That is the whole section, so the arc meets the support
    /// at its foot alone: between the root and the toe (a support that bulges towards the
    /// bead there stays under its tangent at the toe), and beyond the toe, where a convex arc
    /// could otherwise be met by a support that comes back over the toe's normal. A plane's
    /// section is that tangent, and the bead's side of a
    /// plane is the side the other face leaves the root on (the corner is an inside one):
    /// the other foot is checked to lie on it, strictly, as a curved other support can come
    /// back through the plane's level within its leg. On the outside of a
    /// cylinder, a cone or a sphere the section bounds the convex region the plane cuts
    /// from the solid inside, which lies on one side of each of its tangents; the other foot
    /// is checked against the tangent plane at the foot. Any other support is not proved:
    /// the inside of a cylinder, a cone or a sphere, a torus, a free-form face. There a
    /// section that curves towards the bead more tightly near the foot than the arc does
    /// comes back into the arc between the foot and the root, though the arc leaves the foot
    /// off the face; and beyond the foot it rises on the bead's side, where it can come back
    /// across the toe's normal into a convex arc (a bore's section in an oblique station
    /// plane, a trough).
    ///
    /// This is the support's own surface. A face that stands over the bead beyond the
    /// support's edge is looked for apart ([`FootBlend::toe_normals_clear`]).
    ///
    /// The bead's side of a support is the side of its tangent plane at the root on which the
    /// other foot lies; it is on the outside where neither of the surface's normal
    /// curvatures along its parameter lines at the foot turns towards that side (on a
    /// cylinder, a cone and a sphere every normal curvature has one sign).
    ///
    /// This reads one station. Between the check stations the other foot is enclosed off the
    /// tangent plane at the foot ([`toe_bound_over`], over every part of the span): it
    /// crosses no tangent plane there, so it stays on the outside it is on at the stations.
    ///
    /// # Errors
    ///
    /// Those of the evaluations.
    fn arc_unproved(&self, k: &Kernel, s: &FootStation) -> Result<Option<usize>> { panic!("not supported in this build (Molding)") }
}

impl FootBlend {
    /// The stations a weld's sizes are checked and searched at: on the leader's knots in the
    /// interval, at least 4 between each two and 32 in all. `within` the spans' leader
    /// parameters, ascending (none: the whole interval): only the stations inside them, and
    /// their ends, as the bead covers no more.
    ///
    /// # Errors
    ///
    /// Those of the knots.
    fn check_stations(&self, within: &[[f64; 2]]) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

    /// Where the span `span` of the leader is cut into the segments it is built in
    /// ([`FootBlend::add_span`]), ends included, and whether it is the whole of a closed
    /// joint: that is built in four (`CLOSED_SEGMENTS`) segments, each face less than a
    /// turn; any other span is one segment.
    fn cuts(&self, span: [f64; 2]) -> (Vec<f64>, bool) { panic!("not supported in this build (Molding)") }

    /// Whether the spans `spans` of a weld (leader parameters, in order) meet across the seam
    /// of a closed joint: the first starts at the joint's start and the last ends at its end,
    /// which is the same station. Those two are then one piece of the bead, with no end caps
    /// there ([`FootBlend::add_span_capped`]); apart, each would end in its own cap on the
    /// same section, as two spans that meet end to start inside the joint would
    /// ([`crate::surface::procedural_blend::bead::BeadSpan::along`] makes those one span).
    /// One span that is the whole joint is a ring, built in four segments, not this.
    #[must_use]
    pub fn meets_across_seam(&self, spans: &[[f64; 2]]) -> bool { panic!("not supported in this build (Molding)") }

    /// The segments a weld over `within` is built in (the weld's spans as leader parameters;
    /// none: the whole interval), in order: each span's own ([`FootBlend::cuts`]). The feet
    /// are proved segment by segment ([`FootBlend::prove_feet`]), by the build, by a size's
    /// search and by a record's rebuild alike.
    fn segments_of(&self, within: &[[f64; 2]]) -> Vec<[f64; 2]> { panic!("not supported in this build (Molding)") }

    /// `refused`, a refusal of this joint's bead with the legs `legs` and the sagitta
    /// `sagitta`, with its size searched over the whole weld: the piece that failed (one
    /// segment of a closed joint, one span of a stitch) names the size that builds over
    /// itself, and another piece may take a smaller one. For no toe at the leg, a leg on that
    /// side, up to the size named, at which that side's feet are proved over every segment of
    /// `within` (the weld's spans as leader parameters; none: the whole interval), the
    /// segments the build proves them on (`FootBlend::leg_fit`); where none is, the refusal
    /// names no size. For an arc that cuts into a face, the sagitta that fits over all the
    /// spans ([`FootBlend::sagitta_that_fits`], proved), where it is below the size named. A
    /// toe off its face is searched over [`FootBlend::check_stations`] as it is
    /// ([`FootBlend::toes_on_faces`]). A leg's size is its own side's: that side's feet are
    /// proved at it and the other side is not looked at, so the other side's refusal comes
    /// once this one's size is asked. Any other error is returned as it is.
    ///
    /// # Errors
    ///
    /// Those of the evaluations of the search.
    pub fn fit_over(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        within: &[[f64; 2]],
        refused: SolidError,
    ) -> Result<SolidError> { panic!("not supported in this build (Molding)") }

    /// The largest sagitta (a magnitude, on `sagitta`'s side) this joint's bead takes with the
    /// legs `legs` over `within` (the weld's spans as leader parameters; none: the whole
    /// interval): the least of the spans' own sizes ([`FootBlend::sagitta_bound`], each span
    /// enclosed alone), which are the sizes the build reads span by span
    /// ([`FootBlend::add_span`]), so a bead at this sagitta is not refused for its sagitta. It
    /// is named only once the feet are proved over `within` ([`FootBlend::prove_within`]),
    /// by the proof the build runs on the same segments: a size it could not build is not a
    /// fit.
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::WeldGap::ConcaveNotProved`] for a concave arc on a support where
    /// the bound is not proved (any but a plane and the outside of a cylinder, a cone or a
    /// sphere); the refusal of a station of `within` that is not made at the legs; those of
    /// [`FootBlend::prove_feet`]; [`BlendFailure::NotCertified`] where the feet are proved
    /// and the bound is still not enclosed above 0; those of the evaluations.
    pub fn sagitta_that_fits(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        within: &[[f64; 2]],
    ) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// The sagitta that fits over the span `span` (a magnitude) and the leader's parameter
    /// the least bound is near; the feet's chains are not proved here
    /// ([`FootBlend::sagitta_that_fits`] proves them before it names the size).
    ///
    /// On a straight edge between two planes the bound is the same at every parameter, the
    /// planar bead's closed form ([`BeadDefinition::bound`], at the wedge its frame reads):
    /// the size is the float below it, the planar bead's own fit, so the bead takes every
    /// sagitta the planar bead takes and no other. That closed form is evaluated in floats,
    /// not enclosed: it is within rounding of the bound, and can take a sagitta a few last
    /// places past it, as the planar bead does. The wedge is the one read from the edge
    /// ([`FootBlend::of_edge`]): the blend's edge, leader, interval and supports are not
    /// changed after it, so it is used as it is. On any other joint it is the float below
    /// the lower end [`FootBlend::bound_over`] encloses over the span (the bound is open, and
    /// every sagitta below that lower end is below the bound at every parameter); a lower end
    /// not above 0 proves no size and is not named.
    ///
    /// [`BeadDefinition::bound`]: crate::surface::procedural_blend::bead::BeadDefinition::bound
    ///
    /// # Errors
    ///
    /// As [`FootBlend::sagitta_that_fits`].
    fn sagitta_bound(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        span: [f64; 2],
    ) -> Result<(f64, f64)> { panic!("not supported in this build (Molding)") }

    /// Proves the feet at the legs `legs` over `within` (the weld's spans as leader
    /// parameters; none: the whole interval), segment by segment as the build proves them
    /// ([`FootBlend::segments_of`], [`FootBlend::prove_feet`]): the stations the proofs made.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::prove_feet`].
    pub fn prove_within(&self, k: &Kernel, legs: [f64; 2], within: &[[f64; 2]]) -> Result<usize> { panic!("not supported in this build (Molding)") }

    /// The open bound on `|sagitta|` at the leader's parameter `t` with the legs `legs`
    /// ([`FootBlend::station_bound`]); `None` where the station is not made.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::station_bound`].
    pub fn bound_at(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        sagitta: f64,
    ) -> Result<Option<f64>> { panic!("not supported in this build (Molding)") }

    /// Refuses a concave arc on a support where its bound is not proved
    /// ([`FootBlend::arc_unproved`]), at [`FootBlend::check_stations`] of `within`
    /// (stations not made are skipped: their own refusal comes with the build).
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::WeldGap::ConcaveNotProved`]; those of the evaluations.
    pub fn concave_gate(&self, k: &Kernel, legs: [f64; 2], within: &[[f64; 2]]) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Refuses a convex arc on a support where its bound is not proved
    /// ([`FootBlend::arc_unproved`]), at [`FootBlend::check_stations`] of `within` (stations
    /// not made are skipped: their own refusal comes with the build). Nothing is refused on
    /// a straight edge between two planes, where the bead is the planar bead's.
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::WeldGap::ConvexNotProved`]; those of the evaluations.
    pub fn convex_gate(&self, k: &Kernel, legs: [f64; 2], within: &[[f64; 2]]) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// A lower end of the bound on `|sagitta|` ([`FootBlend::station_bound`], on `sagitta`'s
    /// side) over every parameter of the span `span` (leader parameters), with the legs
    /// `legs`: enclosed, not sampled, and within [`BOUND_SHARE`] of the least bound over it
    /// where [`least_bound`] knows the bound at some parameter and none of its limits runs
    /// out (further below otherwise, and still a lower end). One span at a time: the build
    /// reads each span's lower end alone and the fit is the least of them
    /// ([`FootBlend::sagitta_bound`]), and a run over several spans would share
    /// [`least_bound`]'s limits between them and could end elsewhere. Each stretch between two of
    /// [`FootBlend::check_stations`] is cut into pieces as [`FootBlend::prove_side`] cuts it
    /// and each foot proved over a piece ([`FootBlend::prove_piece`]: a piece not proved is
    /// halved, [`PROOF_HALVINGS`] times at most). Over a piece, and over its parts where the
    /// least bound is near ([`least_bound`]), the leader, each foot and its support's normal
    /// are Taylor models in the leader's parameter ([`foot_on_cell`]; the fillet's feet take
    /// the same models, [`crate::blend::fillet_section::feet_tm`]), and each foot's bound, `(c
    /// / 2) tan(beta / 2)` concave or the overhang bound `(c / 2) tan((pi / 2 - beta) / 2)`
    /// convex (on a straight edge between two planes the planar bead's, `(c / 2) tan((pi -
    /// beta) / 2)`; [`FootBlend::arc_bound`]), is composed from them ([`toe_bound_over`]).
    /// The normals are those of the supports' forms, the surfaces the feet are proved on.
    /// For an arc that is gated (every one but the planar bead's convex arc) the other foot
    /// is enclosed off each support's tangent plane at the foot over every part too, so what
    /// [`FootBlend::arc_unproved`] reads at the check stations holds between them.
    ///
    /// With the lower end, the middle of the part of the leader it was found on. `Err` with
    /// the reason where no bound is proved: a station is not made, a support has no form, a
    /// piece stays unproved or a part unenclosed after the halvings.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::station_bound`] (an arc on a support where the bound at its
    /// feet is not proved enough) and of the enclosures.
    pub fn bound_over(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        span: [f64; 2],
    ) -> Result<std::result::Result<(f64, f64), &'static str>> { panic!("not supported in this build (Molding)") }

    /// Checks that each toe lies on its face of `target` at the legs `legs`, with square ends:
    /// at [`FootBlend::check_stations`] of `within` (sampled), each foot's parameters
    /// classified on its face (trims included; `weld_bead`'s `face_holds`, on a copy of the
    /// part where the classification would make a trim curve in it). Stations not made are
    /// skipped (the build refuses them). `target` is left as it came in. Shaped ends:
    /// [`Self::toes_on_faces_except`].
    ///
    /// # Errors
    ///
    /// The refusal [`crate::error::blend::NoRoomReason::LegPastFace`] at the first
    /// toe found off its face, naming the face and the edge, with the largest leg on that side
    /// whose toes stay on the face at those stations (halved down from the leg until the bracket
    /// is `1e-7 (1 + hi)` wide, `hi` its upper end, less the face's tolerance, up to which a toe
    /// past the face's edge still holds; 0 where that leg is below the smallest the
    /// body builds, [`is_radius_supported`]: eight times its tolerance, as no leg on that side
    /// builds then; the other side is not looked at once one is off: its refusal comes once
    /// this size is asked); those of the classification.
    pub fn toes_on_faces(
        &self,
        k: &Kernel,
        target: &mut Brep,
        legs: [f64; 2],
        within: &[[f64; 2]],
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// [`Self::toes_on_faces`] for a weld whose spans end as `ends` says, a toe for which
    /// `excused` holds counting as on its face: a bead's toe inside the block a neighbour's
    /// wall cuts from it afterwards at an inside corner, so just what the cut removes. The
    /// hook weakens the toe check, so it stays in the crate.
    ///
    /// In a shaped end's zone each station's toes are those of the zone's own legs there
    /// ([`FootBlend::toe_laws`]: the zones a flat bead of these legs takes, the shortest any
    /// sagitta gives, so no station's leg is below the bead's own and the check does not
    /// depend on the sagitta, which is read after the legs). A zone's station where a leg has
    /// fallen below the smallest the body builds ([`is_radius_supported`]) is passed over:
    /// its toe lies that close to the root, on the joint edge both faces share. A size named
    /// for a toe off its face is searched the same way: each leg tried on that side takes
    /// the zones of the legs it gives, so a retry at it passes this check.
    ///
    /// # Errors
    ///
    /// Those of [`Self::toes_on_faces`], the size named searched under the ends' leg laws.
    pub fn toes_on_faces_except(
        &self,
        k: &Kernel,
        target: &mut Brep,
        legs: [f64; 2],
        within: &[[f64; 2]],
        ends: [BeadEnd; 2],
        excused: &dyn Fn(Point3) -> bool,
    ) -> Result<()> {
        self.toes_held(k, Toes::One(target), legs, within, ends, excused, false)
    }

    /// [`FootBlend::toes_on_faces`] with each support's face on its own body (support `i`'s
    /// face a face of `targets[i]`, as [`FootBlend::of_faces`] makes them: two bodies, or the
    /// same one twice), and the strip
    /// from the root to each toe **proved** on its face over the weld's spans `within` (none:
    /// the whole joint; `FootBlend::strip_off_face`), not only the toes at the stations: the
    /// face's own boundary does not cross it and one point of it is on the face. Both bodies
    /// are only read: the toes are classified on a standing copy of each
    /// ([`Brep::clone_standing_for_self`]).
    ///
    /// (not upstream, #15130: a bead between two separate bodies.)
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::toes_on_faces`], and a station with no toe refused as the build
    /// refuses it rather than skipped, with the largest leg whose toes and strip hold,
    /// searched down from the leg its feet are found at;
    /// [`crate::error::blend::WeldGap::StripNotProved`] where the strip's proof does not finish
    /// (at the point where it stopped); the strip's refusal the same as a toe's (at the
    /// point of the face's boundary found in it), each leg tried for the fit checked so too,
    /// the smallest leg a body builds being that of the body the toe is off. Where the proof
    /// does not finish at a leg the search for the fit tries (the face's boundary at about
    /// that leg's reach), that leg is taken as not holding and the search goes on below it,
    /// down to the strip's margin; with no leg proved to hold, the strip is refused as not
    /// proved. Where the faces
    /// are of two bodies the refusal names no face (a face id does not say whose): its point
    /// is the toe's, or the boundary's, on the support refused. Those of the copies.
    pub fn toes_on_bodies(
        &self,
        k: &Kernel,
        targets: [&Brep; 2],
        legs: [f64; 2],
        within: &[[f64; 2]],
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// [`FootBlend::toes_on_bodies`] under the shaped ends' leg laws `ends`, with the toes
    /// `excused` holds counting as on their faces, as [`FootBlend::toes_on_faces_except`] on
    /// one body: a bead between two bodies cut at a neighbour's wall at a corner
    /// (`beads_among` in the weld feature crate). The strips between the toes are proved as
    /// [`FootBlend::toes_on_bodies`] proves them, over the whole joint at the full legs:
    /// `within`, `ends` and `excused` do not narrow that proof, so it can refuse a bead whose
    /// spans, shaped ends or cut stay clear of a face's gap (stricter than needed, never
    /// looser; the strip proof over the spans is #22284's open follow-up).
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::toes_on_bodies`], the size named searched under the ends' leg
    /// laws.
    pub fn toes_on_bodies_except(
        &self,
        k: &Kernel,
        targets: [&Brep; 2],
        legs: [f64; 2],
        within: &[[f64; 2]],
        ends: [BeadEnd; 2],
        excused: &dyn Fn(Point3) -> bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// [`FootBlend::toes_on_faces`] on `targets`, under the shaped ends' leg laws `ends` with
    /// the toes `excused` holds counting as on their faces
    /// ([`FootBlend::toes_on_faces_except`]), and with the strips proved where `prove`
    /// ([`FootBlend::toes_on_bodies`]). Where `prove`, a station with no toe is refused as
    /// the build refuses it (`NoToeAtLeg`), with the leg that fits searched on the faces as
    /// for a toe off its face, from the leg its feet are found at ([`FootBlend::refusal`], on
    /// the supports' surfaces) down: the leg named is one whose toes and strip hold.
    #[allow(clippy::too_many_arguments)]
    fn toes_held(
        &self,
        k: &Kernel,
        mut targets: Toes<'_>,
        legs: [f64; 2],
        within: &[[f64; 2]],
        ends: [BeadEnd; 2],
        excused: &dyn Fn(Point3) -> bool,
        prove: bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The shaped ends' zones a weld's toes are checked under ([`Self::toes_on_faces_except`]):
    /// the segments with a leg law of each span of `within` (none: the whole interval), as
    /// [`FootBlend::add_span_capped`] cuts them for the shapes [`FootBlend::span_shapes`]
    /// gives each span from the ends `ends` (square across a closed joint's seam and at a
    /// corner), and none on a ring. Each zone is the one a flat bead of the legs `legs` takes: a zone's length is
    /// the whole section's height or reach at the span's end, the most of the section's
    /// points, which a concave arc (between the chord and the root) leaves at the feet and a
    /// convex one raises, so the flat zone is the shortest of any sagitta, and its share at
    /// each station the largest. A span whose zones are not made (too short for them, or a
    /// station refused) is checked at its whole legs: the build refuses it.
    ///
    /// # Errors
    ///
    /// The defects of the lengths and the end sections, and a cancel or a spent budget
    /// ([`SolidError::is_cancelled`]) met while cutting them.
    fn toe_laws(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        within: &[[f64; 2]],
        ends: [BeadEnd; 2],
    ) -> Result<Vec<(f64, f64, Option<FootRamp>)>> { panic!("not supported in this build (Molding)") }

    /// Refuses a convex arc where another face of `target` stands over the bead beyond a toe
    /// (an undercut lip, a dovetail, a hem): what the supports' own surfaces do not answer
    /// ([`FootBlend::arc_unproved`]). Below the overhang bound the arc lies on the root's side
    /// of each toe's normal in the station's plane, and on the bead's side of each support's
    /// tangent there. So in that plane a face reaches the arc only across one of the two
    /// toes' normals, between the toe and the point where the two normals meet: beyond that
    /// point a toe's normal runs on the far side of the other's. It is taken no longer than
    /// the chord (the arc, less than a half turn, stays within the chord of either toe), and
    /// as long as the chord where the normals do not meet on the bead's side.
    ///
    /// At [`FootBlend::check_stations`] of `within` (sampled, as the toes on their faces are:
    /// [`FootBlend::toes_on_faces`]; stations not made are skipped, the build refuses them)
    /// each of those two segments is solved against every face of the part
    /// ([`crate::query::brep::face_hits`]). The first face it meets past the toe has to be
    /// the other support's (beyond it is the part's material, not the bead), or it meets
    /// none. Past the toe: farther than the smallest size the body builds (eight times its
    /// tolerance), and not the support the segment starts on, which a plane's or a convex
    /// support's normal does not meet again. The solve may make trim curves in the part it
    /// runs on, so it runs on an exact copy of the part, which is dropped
    /// ([`Brep::with_rollback_untouched`]): one copy per segment, so each answer is the same
    /// whatever was solved before it. `target` is left as it came in.
    ///
    /// For an arc on supports where its bound is proved ([`FootBlend::convex_gate`]).
    /// Nothing is checked on a straight edge between two planes, where the bead is the
    /// planar bead's.
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::WeldGap::FaceBeyondToe`] naming the edge, the face met and the
    /// point; a defect where a support has no normal at its foot or its normal lies along
    /// the joint; those of the stations, the copy and the solves.
    pub fn toe_normals_clear(
        &self,
        k: &Kernel,
        target: &mut Brep,
        legs: [f64; 2],
        within: &[[f64; 2]],
    ) -> Result<()> {
        self.toe_normals_clear_except(k, target, legs, within, &|_| false)
    }

    /// [`FootBlend::toe_normals_clear`], a face met where `excused` holds not counted: where
    /// the bead is cut afterwards (a neighbour's wall at an inside corner below 90 degrees,
    /// whose face stands over this bead near the corner). Only that hit is passed over: a
    /// face met farther along the same toe's normal, outside the cut, still refuses.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::toe_normals_clear`].
    pub fn toe_normals_clear_except(
        &self,
        k: &Kernel,
        target: &mut Brep,
        legs: [f64; 2],
        within: &[[f64; 2]],
        excused: &dyn Fn(Point3) -> bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }
}

/// The margin of the strip's proof (`FootBlend::strip_off_face`): the bead's fit tolerance
/// ([`WELD_FIT_TOLERANCE`]), the least the bead is made to, or an eighth of the leg where
/// that is less (so the proof's band is never empty).
fn strip_margin(z: f64) -> f64 {
    WELD_FIT_TOLERANCE.min(0.125 * z)
}

/// The most pairs of a boundary edge's piece and a piece of the joint
/// [`FootBlend::strip_off_face`] looks at for one face before it refuses the strip as not
/// proved (`WeldGap::StripNotProved`, not as off the face): far past what a face's edges
/// take, halved from their spans (a few per edge far from the joint or square to it at an
/// end, some hundreds along a curved edge on the root). An edge of a curved face lying on a
/// curved root costs more as the leg shrinks (its pieces must fit inside the margin, a share
/// of the leg): on a rod of radius 15 the proof finishes at a leg of 0.01 and refuses as not
/// proved at 1e-3 (brett19's measurement on #22031), sooner on a larger radius; the bead
/// body itself refuses those legs on the build path today.
const STRIP_PAIRS: usize = 1 << 18;

/// The most stations and pieces [`FootBlend::strip_cover`] makes and proves for one strip
/// before it gives up on enclosing it (the strip is then not enclosed and no pair is cleared
/// by it, as where a piece's chain is not proved). It bounds the cover's cost as
/// [`STRIP_PAIRS`] bounds the pairs'; the cover is made again for each leg the search for one
/// that fits tries.
const STRIP_COVER_PIECES: usize = 1 << 14;

/// The least `|v|` over an enclosure `v` (each component's least magnitude), rounded down.
fn ivl_least(v: crate::blend::fillet_section::series::V3<Ivl>) -> f64 { panic!("not supported in this build (Molding)") }

/// The parameter range `[a, b]` cut at the `knots` inside it: the B-spline form's spans,
/// where the proof starts (it halves from there as it needs, so the pieces do not grow in
/// number as the leg shrinks).
fn pieces_of(knots: &[f64], a: f64, b: f64) -> Vec<[f64; 2]> { panic!("not supported in this build (Molding)") }

/// What [`FootBlend::strip_off_face`] found for a pair of an edge's piece and a joint's.
enum StripPair {
    /// No point of the edge's piece is in the strip's band from the joint's piece.
    Clear,
    /// A point of the edge's piece is proved in the band: the face's boundary crosses it. On
    /// a curved support, in the band's distances and stations and not shown off the strip by
    /// its enclosure (none made, or a box over it): conservative, the leg searched is then
    /// one the enclosure clears, smaller than the face may allow, never larger.
    Off,
    /// Neither, yet: halve.
    Split,
}

/// The bodies whose faces a foot blend's toes are classified on
/// ([`FootBlend::toes_on_faces`]): one part both supports' faces are faces of, or each
/// support's face on its own body ([`FootBlend::toes_on_bodies`]). Mutable because the
/// classification may run on an exact copy of the part (`weld_bead`'s `face_holds`), which
/// leaves the part as it came in.
enum Toes<'a> {
    One(&'a mut Brep),
    Two([&'a mut Brep; 2]),
}

impl Toes<'_> {
    /// Support `i`'s body.
    fn get(&mut self, i: usize) -> Option<&mut Brep> { panic!("not supported in this build (Molding)") }

    /// Support `i`'s body, to read.
    fn read(&self, i: usize) -> Option<&Brep> { panic!("not supported in this build (Molding)") }
}

/// The strip of a support over the whole joint, enclosed: boxes of space, each with the piece
/// of the leader it holds the strip's points over (`[t0, t1]`), from the chains from the root
/// to the toe ([`FootBlend::prove_chain`]); together they hold every point of the strip at
/// every station, from the root (the points nearer it than the chain's first box, in a ball
/// about the joint) to the toe.
#[derive(Debug, Default)]
struct StripCover {
    boxes: Vec<([f64; 2], crate::blend::fillet_section::series::V3<Ivl>)>,
    /// How far the support's form, whose strip the boxes enclose, may be from the support:
    /// a procedural blend's net is within its certified bound of the definition the face's
    /// edges lie on ([`crate::surface::procedural_blend::ProceduralBlend::bound`]); every
    /// other form the proof takes is the surface itself (0).
    widen: f64,
}

impl StripCover {
    /// Whether points `p`, each within `pad` of an edge's curve (the edge's and the face's
    /// tolerances), lie outside every box over the stations `ts`, the points taken that far
    /// and the form's distance from the support ([`StripCover::widen`]) farther about them.
    /// Not where no box is over `ts`: a gap clears nothing. One box over `ts` is enough to
    /// ask, because the boxes cover the whole joint: the pieces they are made over run from
    /// station to station ([`FootBlend::check_stations`]), each starting where the one
    /// before it ends. Not for a pad that is not finite and non-negative.
    fn clears(&self, p: crate::blend::fillet_section::series::V3<Ivl>, ts: Ivl, pad: f64) -> bool { panic!("not supported in this build (Molding)") }
}

/// The stations of an edge's piece's points in [`FootBlend::strip_off_face`]: `ts` holds
/// each point's one root of `g = (c − e)·e′` in the joint's piece `piece`, where `g_t` lies in
/// `gt` (one sign) and `|e′|` is at most `speed`.
#[derive(Clone, Copy)]
struct StripRoots {
    ts: Ivl,
    piece: [f64; 2],
    gt: Ivl,
    speed: f64,
}

impl StripRoots {
    /// The stations in the piece of the points within `pad` of the edge's: `g` moves by at
    /// most `pad |e′|` with the point, and `|g|` grows at least `|g_t|` per unit of `t` away
    /// from the roots, so no root lies farther than `pad |e′| / |g_t|` from `ts`, rounded
    /// outward, within the piece. `None` where that bound is not finite.
    fn widened(self, pad: f64) -> Option<Ivl> { panic!("not supported in this build (Molding)") }
}

/// What [`FootBlend::strip_off_face`] proved of a support's strip.
enum Strip {
    /// On the face over the weld's spans.
    Held,
    /// Off the face: the point found (a point of the face's boundary proved in the strip, or
    /// the strip's anchor off the face).
    Off(Point3),
    /// Not proved either way within [`STRIP_PAIRS`] pairs or down to rounding: the point of
    /// the face's boundary where the proof stopped.
    Unproved(Point3),
}

impl FootBlend {
    /// Whether the strip of support `i` at the leg `z`, from the root to the toe over the
    /// weld's spans `within` (leader parameters, ascending; none: the whole joint), lies on
    /// `face` of `target`: [`Strip::Held`] where it is **proved** to,
    /// [`Strip::Off`] at a point where it is proved not to, [`Strip::Unproved`] where the proof
    /// stopped (past [`STRIP_PAIRS`] pairs, or a piece halved down to rounding).
    ///
    /// The band is the points `P` of the station planes `(P − e(t))·e′(t) = 0` with `t` over
    /// each span, less [`strip_margin`] (`η`, along the joint) from the span's ends (not at an
    /// end on a closed joint's seam where the spans meet across it, nor on a ring), and
    /// `|P − e(t)|` from `η` to `z − η`: the strip less a margin of the bead's fit tolerance
    /// at the root, at the toe and at the ends, where the face may end (the face's own edge on
    /// the root, its side at a square end) or the toe lie on its boundary. Two parts:
    ///
    /// - one point of each span's band is on the face: the foot at half the leg at the span's
    ///   middle, classified on it (trims included);
    /// - no edge of the face's boundary (a seam, used twice by the face, is not its boundary;
    ///   an edge with no curve, a pole, neither) has a point in the band: each edge's
    ///   parameter and the joint's cut at their knots, each pair cleared
    ///   in intervals ([`crate::blend::fillet_section::certificate::curve_derivs_over_about`],
    ///   rounded outward), else halved. A pair is cleared where every point of the edge's
    ///   piece is farther than the leg from the joint's piece, or in no station plane of it
    ///   (`(c − e)·e′` keeps its sign), or the joint's piece is in an end's margin; else where
    ///   the station's parameter `t*(τ)` of each point `c(τ)` of the edge's piece is the only
    ///   root in the joint's piece (interval Newton on `g = (c − e)·e′`, `g_t = (c − e)·e″ −
    ///   |e′|²` of one sign, its image inside the piece) and, by the mean value form about the
    ///   piece's middle, `w = c(τ) − e(t*(τ))` with `w′ = c′ − e′ (c′·e′)/(|e′|² − w·e″)`, the
    ///   point is nearer the root than `η`, farther than `z − η`, or (a plane support, whose
    ///   strip is the ray along the side) on the side away from the face's, `w·s (n × e′) <
    ///   0`, or (a curved support) outside every box of the strip's enclosure over the
    ///   stations `t*` reaches, the edge's points widened by the edge's and the face's
    ///   tolerances, with at least one box over those stations ([`FootBlend::strip_cover`]: the
    ///   chains' boxes, every point of the strip from the root to the toe in one of them); or
    ///   `t*` is in an end's margin. The edge's points taken `pad` about its curve have their
    ///   stations within `t*`'s widened by `pad |e′| / |g_t|` (the mean value form of `g` in
    ///   `t`): the enclosure's boxes over those are asked.
    ///
    /// Each span's band's points on the strip are one connected piece (one point at each `t` and
    /// distance, [`FootBlend::prove_chain`]), on the face's surface: with no boundary in it and
    /// one point on the face, all of it is on the face. On a curved support whose strip is not
    /// enclosed (a piece's chain not proved, the cover past its budget, or its making refused),
    /// an edge of the face in the band but off the strip is refused too (a pair not cleared):
    /// conservative.
    ///
    /// # Errors
    ///
    /// A defect for a support that is not one; those of the topology, the evaluations and the
    /// enclosures.
    fn strip_off_face(
        &self,
        k: &Kernel,
        i: usize,
        target: &mut Brep,
        face: FaceId,
        legs: [f64; 2],
        within: &[[f64; 2]],
    ) -> Result<Strip> { panic!("not supported in this build (Molding)") }

    /// Support `i`'s strip at the legs `legs` over the whole joint, enclosed ([`StripCover`]):
    /// the stations over the joint ([`FootBlend::check_stations`]), each span cut and halved
    /// as [`FootBlend::prove_feet`] cuts it, and over each piece the foot proved
    /// ([`FootBlend::prove_piece`]) and the chain from the root to it
    /// ([`FootBlend::prove_chain`]), its boxes kept. `None` where the support has no NURBS
    /// form, the leg is not positive and finite, a station is not made, a piece stays
    /// unproved, or the pieces pass [`STRIP_COVER_PIECES`]: the strip is then not enclosed (and
    /// no point is cleared by it).
    ///
    /// # Errors
    ///
    /// Those of the stations, the evaluations and the enclosures.
    fn strip_cover(&self, k: &Kernel, i: usize, legs: [f64; 2]) -> Result<Option<StripCover>> { panic!("not supported in this build (Molding)") }

    /// The refusal of support `i`'s strip as not proved at `at`
    /// ([`crate::error::blend::WeldGap::StripNotProved`]): no face named where the faces are of
    /// two bodies (a face id does not say whose).
    fn strip_not_proved(&self, i: usize, at: Point3) -> SolidError { panic!("not supported in this build (Molding)") }
}

/// Whether `uv` lies on the rim of `domain` (to a millionth of its size): where a Newton the
/// surface's evaluation holds inside its domain stops when the point it seeks is past it.
/// Held there, the parameter is the rim's to rounding (about 1e-16 of the domain's size); a
/// millionth is far above that and far below any leg's share of a support, and a foot read as
/// on the rim is refused (no toe at the leg), never built: the margin errs to the refusal.
/// Chosen, not derived.
fn on_rim(domain: &Extent2d, periods: [Option<f64>; 2], uv: Point2) -> bool { panic!("not supported in this build (Molding)") }

/// The period of `surface` in u and in v over its natural domain `domain`, where it is
/// periodic.
///
/// # Errors
///
/// Those of the periodicity test.
fn periods_of(k: &Kernel, surface: &Surface, domain: &Extent2d) -> Result<[Option<f64>; 2]> { panic!("not supported in this build (Molding)") }

/// `uv` with each periodic direction's parameter moved by whole periods into `domain`.
fn wrapped(domain: &Extent2d, periods: [Option<f64>; 2], uv: Point2) -> Point2 { panic!("not supported in this build (Molding)") }

/// The weld's legs `legs` at the leader's parameter `t` under the zones `laws`
/// ([`FootBlend::toe_laws`]): the zone's law where `t` is in one, else the legs themselves.
fn law_at(laws: &[(f64, f64, Option<FootRamp>)], legs: [f64; 2], t: f64) -> LegLaw { panic!("not supported in this build (Molding)") }

/// Legs finite and positive.
fn check_legs(legs: [f64; 2]) -> Result<()> { panic!("not supported in this build (Molding)") }

/// The foot on `surface` in the plane through `root` square to the unit `tangent`, at
/// distance `z` from `root`, on the branch along the unit direction `b` (square to `tangent`,
/// into the face): Newton on `F1 = (P - root) . tangent`, `F2 = |P - root|^2 - z^2` in the
/// surface's parameters, from `uv`.
///
/// # Errors
///
/// Those of the evaluations.
#[allow(clippy::too_many_arguments)]
fn newton(
    k: &Kernel,
    surface: &Surface,
    root: Point3,
    tangent: Vec3,
    b: Vec3,
    z: f64,
    uv: Point2,
    tol: f64,
) -> Result<Newton> { panic!("not supported in this build (Molding)") }

/// The fit tolerance a weld bead's section face is built to: 0.01 mm, far below what a weld
/// can be made or measured to. It is checked at samples (the midpoints between stations,
/// [`FootBlend::section_face`]), not proved: a sampled check, not a bound, until the face's
/// certificate follows. The feet themselves are solved to rounding at their stations
/// (Newton converges quadratically, so that costs a step or two); this tolerance sets how
/// many stations the face between them needs, which is where the time goes.
pub const WELD_FIT_TOLERANCE: f64 = 0.01;

/// How far a foot blend's root may lie off a support and still have a foot taken at the edge
/// of the support's domain ([`rim_foot`]): a micrometre, far below what a weld is made or
/// measured to and far above the rounding a part's edge keeps on its faces when the part is
/// moved. Chosen, not derived.
const FOOT_ROOT_GAP: f64 = 1e-6;

/// What [`rim_foot`] reads of a foot's solve: the support's domain, the root (and its
/// parameters on the support), the station's tangent, the direction into the face, the leg
/// and the solve's tolerance.
struct RimEdge<'a> {
    domain: &'a Extent2d,
    root: Point3,
    root_uv: Point2,
    tangent: Vec3,
    b: Vec3,
    z: f64,
    tol: f64,
}

/// The foot at `uv`, where a solve stopped on the edge of the support's domain, where the
/// foot lies past that edge by no more than the root lies off the support: a part moved or
/// made in other coordinates holds its edge on its faces to its rounding, not exactly, so the
/// root at an end of the edge can lie past the face's end by that much, and its foot with it.
///
/// The point returned is the support's point at `uv` held to the domain. It is not judged by
/// how nearly it meets the foot's equations but by how far it is from the foot they name:
/// their Newton correction from that point, as a length on the support (`|S_u su + S_v sv|`),
/// is that distance to first order, the remainder of the order of its square over the leg.
/// The point is the foot only where the root is off the support by at most
/// [`FOOT_ROOT_GAP`], that correction is at most twice the root's gap plus the solve's
/// tolerance (the gap moves the foot by as much; the factor is the margin for the two not
/// being parallel), and the point lies on the face's side. So a foot taken here is within
/// `2 FOOT_ROOT_GAP + tol` of the equations' foot, a bound a caller can rely on
/// ([`FootStation::feet`]); a foot further past the edge is no toe, as before. Inside the
/// domain the feet stay solved to rounding: this reads only the edge.
///
/// # Errors
///
/// Those of the evaluations.
fn rim_foot(
    k: &Kernel,
    surface: &Surface,
    edge: &RimEdge<'_>,
    uv: Point2,
) -> Result<Option<(Point3, Point2)>> { panic!("not supported in this build (Molding)") }

/// How far from the root [`FootBlend::of_faces`] steps along a side to read whether the face
/// holds it: the bead's fit tolerance, the least the bead is made to, and a thousand times a
/// face's zone tolerance (`1e-5`), within which a point next to the face's boundary
/// classifies as on it either side.
const SIDE_STEP: f64 = WELD_FIT_TOLERANCE;

/// Whether the face use `fu` of `body` bounds a void: the infinite region, or a region the
/// kernel classifies as void (a cavity). A region it is unsure of is refused, not guessed
/// (`crate::mass::integrator::properties::region_material`): read as void, a face whose upward
/// use is on it would take the material side as its outer side.
///
/// # Errors
///
/// [`SolidError::UnsureRegion`] for a region the kernel is unsure of;
/// [`SolidError::NotFound`] for a dangling id.
fn on_a_void(body: &Brep, fu: crate::topology::FaceuseId) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// What [`FootBlend::of_faces`] reads at a parameter of the joint: the root, and for each
/// support the root's parameters on it, `n_i x e'` and the face's outward normal.
type Reading = (Point3, [(Point2, Vec3, Vec3); 2]);

/// The most times [`FootBlend::section_face`] doubles its stations.
const REFINEMENTS: usize = 9;

impl FootBlend {
    /// The section face of the foot blend with the legs `legs` and the bead's `sagitta`
    /// (`0`: the chord, `> 0` convex, `< 0` concave): at each station the chord between the
    /// two feet, or the circular arc between them at the sagitta in the station's plane
    /// (bulging away from the root for a positive sagitta), and through those sections a
    /// rational net, `u` the leader's parameter over the edge's interval, `v` from foot 1 (0)
    /// to foot 2 (1). The arcs are interpolated in homogeneous form (cubic in `u`) at stations
    /// on each of the leader's knots (at least four), doubled between them until, at the
    /// midpoint between each two stations, the net holds the feet, the section's middle and
    /// the root within `tol`. Where its feet's series are enclosed the net is instead the
    /// cubic Hermite net through the section's rows and their rates, **certified** within
    /// `tol` of the true section ([`FootBlend::chord_net`], [`FootBlend::arc_net`]; the root
    /// still sampled); elsewhere it is exact at its stations and between them **sampled** at
    /// one point per interval, not bounded.
    ///
    /// # Errors
    ///
    /// Native invalid input for a leg that is not positive; those of the feet's proof, which
    /// runs before a station of the net is made ([`FootBlend::prove_feet`]: a foot with no
    /// toe at its leg on its face's side, with a leg at which that side's feet are proved or
    /// with no size; feet not proved); an arc that would cut into a face somewhere along the
    /// joint (the sagitta that fits, [`FootBlend::sagitta_within`]); a Newton that does not
    /// converge ([`BlendFailure::StationDidNotConverge`]); a net that does not hold within
    /// `tol` after its refinements ([`BlendFailure::SkinPastStationCap`]); those of the arcs
    /// and the interpolation.
    pub fn section_face(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        tol: f64,
    ) -> Result<Surface> {
        Ok(Surface::from(
            self.whole_segment(k, legs, sagitta, tol)?.face,
        ))
    }

    /// The segment over the whole interval ([`FootBlend::segment`]), its sagitta below the
    /// bound at every parameter first ([`FootBlend::sagitta_within`]).
    fn whole_segment(&self, k: &Kernel, legs: [f64; 2], sagitta: f64, tol: f64) -> Result<Segment> { panic!("not supported in this build (Molding)") }

    /// Refuses a sagitta above the one that fits over `span`
    /// ([`FootBlend::sagitta_bound`]: between two planes the planar bead's own size, else the
    /// float below the lower end proved over the span's own pieces), the size a fit is named
    /// from, span by span ([`FootBlend::sagitta_that_fits`]). The refusal names that size,
    /// once the feet are proved over the span ([`FootBlend::prove_within`]).
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::NoRoomReason::BeadCutsFace`] with the sagitta that
    /// fits, at the leader's point the least bound is near; as
    /// [`FootBlend::sagitta_that_fits`].
    fn sagitta_within(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        span: [f64; 2],
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The proof of the feet ([`FootBlend::prove_feet`]) over the whole interval, as
    /// [`Self::section_face`] with the same arguments runs it.
    ///
    /// # Errors
    ///
    /// Those of [`Self::section_face`].
    pub fn prove_section(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        tol: f64,
    ) -> Result<FeetProof> {
        Ok(self.whole_segment(k, legs, sagitta, tol)?.proof.counts)
    }

    /// The proved distance of [`Self::section_face`]'s net (with the same arguments) from the
    /// true section: `Some` where the net is certified ([`FootBlend::chord_net`],
    /// [`FootBlend::arc_net`]: its feet's series enclosed), `None` where it is sampled.
    ///
    /// # Errors
    ///
    /// Those of [`Self::section_face`].
    pub fn section_bound(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        tol: f64,
    ) -> Result<Option<f64>> {
        Ok(self.whole_segment(k, legs, sagitta, tol)?.bound)
    }

    /// [`Self::section_face`] over the leader's parameters `a..b` inside its interval, with
    /// its sides (the feet's curves) and the root's curve through the same stations; with
    /// `ramp`, `a..b` is its zone and each station's legs and sagitta are the weld's times its
    /// share there, the tip's section the root alone.
    ///
    /// # Errors
    ///
    /// Those of [`Self::section_face`]; native invalid input for a ramp whose zone is not
    /// `a..b`.
    #[allow(clippy::too_many_arguments)]
    fn segment(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        tol: f64,
        a: f64,
        b: f64,
        ramp: Option<FootRamp>,
    ) -> Result<Segment> { panic!("not supported in this build (Molding)") }

    /// Whether the joint runs straight between two planes, read from the blend's own parts:
    /// both supports planes and the leader's control points on one line, to rounding. The
    /// edge's reading ([`FootBlend::of_edge`], which keeps the wedge) says so only where this
    /// does; a definition's blend ([`FootBlendDefinition::blend`]) has no edge to read, so
    /// what a build and its rebuild have to decide alike is decided from here.
    ///
    /// # Errors
    ///
    /// Those of reading the leader's control points.
    pub fn straight_between_planes(&self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Refuses a shaped end's section at the station `s` whose sagitta `sagitta` (the weld's,
    /// scaled with the section) is not below the station's bound
    /// ([`FootBlend::station_bound`]). Sampled, at the end's stations and between them, as the
    /// end's net is: the bound proved over the span ([`FootBlend::sagitta_within`]) is the
    /// full section's, and a section at smaller legs has its own on a curved support.
    /// On a straight joint between two planes nothing is read: the bound is the legs' times a
    /// number of the wedge alone, so the scaled sagitta is below the scaled section's bound
    /// wherever the weld's is below the full section's, which the span's check has shown (the
    /// planar bead's own size; a station's bound in floats could miss it by a last place).
    /// That joint is known from the blend's own parts
    /// ([`FootBlend::straight_between_planes`]), so a definition's rebuild, whose blend keeps
    /// no wedge, skips the station's bound where its build did: read there, a convex sagitta
    /// between the overhang bound and the planar bead's would build and then not rebuild.
    ///
    /// # Errors
    ///
    /// [`crate::error::blend::NoRoomReason::BeadCutsFace`] at the station's root,
    /// with no size; those of [`FootBlend::station_bound`].
    fn ramp_sagitta(&self, k: &Kernel, s: &FootStation, sagitta: f64) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The station at a tip, `t`: the root, both feet on it, its parameters on each support
    /// (near `near`'s).
    ///
    /// # Errors
    ///
    /// A defect where the root does not drop onto a support; those of the evaluations.
    fn tip_station(&self, k: &Kernel, t: f64, near: Option<&FootStation>) -> Result<FootStation> { panic!("not supported in this build (Molding)") }

    /// `miss` with "no toe at the leg" decided from the face's section where the foot's
    /// solve did not converge (#23874): such a miss is "no toe" where some station of
    /// `segments` (`miss`'s own first, then each segment's [`FootBlend::proof_stations`]) has
    /// every point of that side's face in its plane nearer the root than the leg
    /// ([`FootBlend::reach_below`]): the section leaves the root at distance 0 and is
    /// continuous, so it meets the leg's circle only where it reaches it. The miss then is
    /// "no toe" at that station, refused with the leg that builds; otherwise it stays a
    /// station that did not converge. A "no toe" the solve itself ended on (the other side,
    /// where the equations are singular, the rim of the support's domain, a graze) is left as
    /// it is: the bound takes every piece of the face's section in the plane, not only the
    /// one from the root, so it does not prove those (a face cut by a hole, a rod's far side)
    /// and they stay as the solve gave them. Any other miss is as it is.
    ///
    /// Each station's leg is the leg law's there (`law`): in a tapered or rounded end's
    /// zone the leg falls to the tip, so a face that does not reach the weld's leg may still
    /// reach the leg at the station, and only the station's own leg decides. A station with
    /// no positive leg there (the tip) decides nothing.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn decided(&self, k: &Kernel, miss: Miss, segments: &[[f64; 2]], law: LegLaw) -> Result<Miss> { panic!("not supported in this build (Molding)") }

    /// Whether every point of support `i`'s face in the station plane at the leader's
    /// parameter `t` (through the root, square to the leader) lies nearer the root than `z`,
    /// proved: the support's form ([`ProofSupport`]) over its domain, cut into cells, each
    /// cell's points enclosed and clipped to the face's box (every point of the face lies in
    /// it); a cell is set aside where its points miss the plane or all lie nearer than `z`,
    /// and cut in two across its wider side (as a share of the domain) otherwise, down to
    /// `REACH_SMALLEST` of the domain and at most `REACH_CELLS` cells. `false` where a cell
    /// reaches `z` at that size, the work runs out, or there is no form, box or bounded
    /// domain: then "no toe" is not proved here, which is never a claim that a toe exists.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn reach_below(&self, k: &Kernel, i: usize, t: f64, z: f64) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// The refusal of `miss`, met in the segments `segments` with the legs `legs`: where it is
    /// a leg's (no toe at the leg), with a leg on that side at which its feet are proved over
    /// those segments ([`FootBlend::leg_fit`]), or with no size where no such leg is found.
    ///
    /// # Errors
    ///
    /// Those of the evaluations of the fit's search.
    fn refusal(
        &self,
        k: &Kernel,
        miss: Miss,
        segments: &[[f64; 2]],
        legs: [f64; 2],
    ) -> Result<SolidError> {
        self.law_refusal(k, miss, segments, LegLaw::whole(legs))
    }

    /// [`FootBlend::refusal`] of a miss met under the leg law `law`: "no toe" is decided
    /// against the law's leg at each station ([`FootBlend::decided`]); the leg that fits is
    /// the weld's (the law's legs), the size the weld names, searched as for any miss.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::refusal`].
    fn law_refusal(
        &self,
        k: &Kernel,
        miss: Miss,
        segments: &[[f64; 2]],
        law: LegLaw,
    ) -> Result<SolidError> { panic!("not supported in this build (Molding)") }

    /// The parameters the proofs over the segment `a..b` start from, set by the segment
    /// alone: its ends and the leader's knots inside it, and each stretch between two of
    /// them split evenly so that there are at least four in all (the first stations
    /// [`FootBlend::segment`] makes its net through). Neither the legs, the sagitta nor the
    /// net's tolerance moves them, so a proof over a segment is the same wherever it is run.
    ///
    /// # Errors
    ///
    /// Those of the knots.
    fn proof_stations(&self, a: f64, b: f64) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

    /// The leader's interval split at its curve's knots inside it, ends included, ascending.
    ///
    /// # Errors
    ///
    /// Those of the knots.
    fn breaks(&self) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

    /// One station's section as control rows across, and the station, its feet solved from
    /// the segment's proved pieces `proved` ([`FootBlend::proved_station`]), or searched
    /// where there are none ([`FootBlend::try_station`]: a shaped end's zone nearer its tip
    /// than its proof reaches, and the section a zone's length is read from): the chord's two
    /// feet (weights 1), or the arc's five rows of [`BeadArc::rows`] with their weights; or
    /// the miss: a foot not found. The sagitta is not read against its bound here: a span's is
    /// below the bound at every parameter before its stations are made
    /// ([`FootBlend::add_span`]).
    ///
    /// [`BeadArc::rows`]: crate::surface::procedural_blend::bead::BeadArc::rows
    fn section_rows(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        sagitta: f64,
        near: Option<&FootStation>,
        proved: Option<ProvedFeet<'_>>,
    ) -> Result<std::result::Result<(SectionRow, FootStation), Miss>> { panic!("not supported in this build (Molding)") }
}

/// One station's section across: its control points and their weights.
type SectionRow = (Vec<Point3>, Vec<f64>);

/// One segment of a foot blend over `a..b`: its section face's net, the net's two sides (the
/// feet's curves, foot 1's and foot 2's) and the root's curve, all through the same stations.
struct Segment {
    face: BSplineSurface,
    feet: [BSplineCurve; 2],
    root: BSplineCurve,
    /// The root's parameters on each support at the segment's start.
    start_uv: [Point2; 2],
    /// The feet's proof over the segment, with each side's proved pieces.
    proof: SegmentProof,
    /// The section face's proved distance from the true section ([`FootBlend::chord_net`]),
    /// where it is certified.
    bound: Option<f64>,
}

/// The cubic through `points` at the parameters `stations`.
///
/// # Errors
///
/// Those of the interpolation.
fn through_at(points: &[Point3], stations: &[f64]) -> Result<BSplineCurve> { panic!("not supported in this build (Molding)") }

/// The middle across of a section row: the chord's midpoint, or the arc's apex (its middle
/// control point).
fn section_middle(row: &[Point3], sagitta: f64) -> Point3 { panic!("not supported in this build (Molding)") }

/// Gives each tip's row (left with no weights: the root repeated) the weights of the row next
/// to it, so the net's weights stay the arc's along the zone.
///
/// # Errors
///
/// A defect where every row is a tip's.
fn weigh_tips(rows: &mut [SectionRow]) -> Result<()> { panic!("not supported in this build (Molding)") }

/// The rational net through the section rows at `stations`: each row's control points in
/// homogeneous form interpolated cubic along `u` at the stations, the weights too, then
/// divided back.
fn net_through_rows(
    stations: &[f64],
    rows: &[SectionRow],
    sagitta: f64,
) -> Result<(BSplineSurface, [BSplineCurve; 2])> { panic!("not supported in this build (Molding)") }

/// How many segments a closed joint's bead is built in: each face then runs less than a full
/// turn round it, so no face needs a seam.
const CLOSED_SEGMENTS: usize = 4;

/// The first count of points along a rung, root excluded, at even shares of each leg.
const RUNG_POINTS: usize = 4;

/// The most points of a rung past the root: their count is doubled from [`RUNG_POINTS`]
/// until the rung holds its support to the fit tolerance.
const RUNG_POINTS_CAP: usize = 64;

/// A section face [`FootBlend::add_span`] added: the face and the leader's parameters it runs
/// over.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionFace {
    /// The face, in the body it was added to.
    pub face: FaceId,
    /// The leader's parameters it runs over.
    pub interval: [f64; 2],
    /// Its leg law, where it is a shaped end's zone.
    pub ramp: Option<FootRamp>,
}

impl FootBlend {
    /// The weld bead's body (#15129) over the whole joint: the section face, a strip on each
    /// support between the root and its foot, and, where the joint edge is open, a planar end
    /// cap at each end in the station's plane, stitched into a solid of its own, each section
    /// face keeping its definition ([`FootBlendDefinition`]). A closed joint (a branch round a
    /// tube) is built in four (`CLOSED_SEGMENTS`) segments, each face less than a turn. No part is
    /// read or changed.
    ///
    /// # Errors
    ///
    /// Those of [`Self::add_span`] and of the closing ([`close_bead_body`]).
    pub fn body(&self, k: &mut Kernel, legs: [f64; 2], sagitta: f64, tol: f64) -> Result<Brep> { panic!("not supported in this build (Molding)") }

    /// The faces of one span `span` of the leader (inside its interval) added to `body`
    /// unstitched (several beads and spans go into one body before it is closed with
    /// [`close_bead_body`]): the section face and the two strips per segment, and at the
    /// span's start and end the shape `ends`: a square end's planar cap in the station's
    /// plane, or a shaped end's zone ([`FootRamp`]), its own segment, whose section shrinks to
    /// the root at the tip (no cap: the faces close on the tip's point). A span that is the
    /// whole of a closed joint has no ends (built in four (`CLOSED_SEGMENTS`) segments). The
    /// section faces added, with their pieces of the leader and their leg laws.
    ///
    /// # Errors
    ///
    /// Native invalid input for a span not inside the interval, or too short for its shaped
    /// ends (a taper's zone is the bead's height, a rounded end's its reach); those of
    /// [`Self::section_face`] and of the curves and faces.
    #[allow(clippy::too_many_arguments)]
    pub fn add_span(
        &self,
        k: &mut Kernel,
        body: &mut Brep,
        legs: [f64; 2],
        sagitta: f64,
        tol: f64,
        span: [f64; 2],
        ends: [BeadEnd; 2],
    ) -> Result<Vec<SectionFace>> {
        self.add_span_capped(k, body, legs, sagitta, tol, span, ends, [true; 2])
    }

    /// [`FootBlend::add_span`] with the square end cap at the span's start (`caps[0]`) and at
    /// its end (`caps[1]`) made only where asked. An end without its cap is left open for the
    /// faces of the span that meets it there, which the closing stitches to it: the two spans
    /// of a weld that meet across a closed joint's seam ([`FootBlend::meets_across_seam`]).
    /// The whole of a closed joint has no caps whatever `caps` says.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::add_span`].
    #[allow(clippy::too_many_arguments)]
    pub fn add_span_capped(
        &self,
        k: &mut Kernel,
        body: &mut Brep,
        legs: [f64; 2],
        sagitta: f64,
        tol: f64,
        span: [f64; 2],
        ends: [BeadEnd; 2],
        caps: [bool; 2],
    ) -> Result<Vec<SectionFace>> { panic!("not supported in this build (Molding)") }

    /// Whether every span of `within` (the weld's spans as leader parameters) is long enough
    /// for its shaped ends at the sagitta `sagitta`, with the shapes the build gives each span
    /// ([`FootBlend::span_shapes`]: none where two spans meet across a closed joint's seam or
    /// at a corner, none on the whole of a closed joint). A refusal for a sagitta too large names a fit
    /// whose retry is built at that sagitta; an end's zone depends on the sagitta (a taper's is
    /// the bead's height, a rounded end's its reach), so the fit is checked here before it is
    /// named (#23931).
    ///
    /// # Errors
    ///
    /// Native invalid input for a span shorter than its ends' zones at `sagitta`; those of
    /// the lengths and the end sections.
    pub fn ends_fit(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        within: &[[f64; 2]],
        ends: [BeadEnd; 2],
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// An open span's segments `(from, to, leg law)` in order: a shaped end's zone at each end
    /// that has one ([`FootRamp`], its length by arc length: the bead's height for a taper, its
    /// reach for a rounded end, both read at that end's whole section), and the rest between.
    ///
    /// # Errors
    ///
    /// Native invalid input for a span shorter than its ends' zones; those of the lengths and
    /// the end sections.
    fn span_segments(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        sagitta: f64,
        span: [f64; 2],
        ends: [BeadEnd; 2],
    ) -> Result<Vec<(f64, f64, Option<FootRamp>)>> { panic!("not supported in this build (Molding)") }

    /// How high the whole section at `t` stands from the root (along the direction to the
    /// chord's middle) and how far it reaches from it: the most over 65 points of the section
    /// (sampled; it sets a zone's length, not a bound).
    ///
    /// # Errors
    ///
    /// The refusals of the station; those of the section.
    fn section_size(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        sagitta: f64,
        span: [f64; 2],
    ) -> Result<(f64, f64)> { panic!("not supported in this build (Molding)") }

    /// Gives each of the section faces `made` of `body` its definition: this blend with the
    /// weld `weld`, over the face's piece of the leader.
    ///
    /// # Errors
    ///
    /// A defect for a face with no surface; those of the face lookups.
    pub fn define_faces(
        &self,
        body: &mut Brep,
        made: &[SectionFace],
        weld: &BeadWeld,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The section between the feet at the leader's parameter `t` (the chord, or the arc),
    /// its feet a search's there, not a proof's pieces': the end section an outside corner's
    /// wrap-around turns (`weld_bead`'s corners), beside a bead whose own end is cut from
    /// its proved feet ([`FootBlend::cut_curves`]).
    ///
    /// # Errors
    ///
    /// The refusals of [`Self::station`]; those of the curve. The sagitta is not read
    /// against its bound here ([`FootBlend::section_rows`]).
    pub fn end_section(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        sagitta: f64,
    ) -> Result<BSplineCurve> { panic!("not supported in this build (Molding)") }

    /// At the leader's parameter `t`: each support's rung (its section by the station's plane
    /// from the root to its foot, through points at shares of the leg, exact in that plane)
    /// and the section between the feet (the chord, or the arc as a rational quadratic with
    /// [`BeadArc::rows`]' points and weights).
    ///
    /// [`BeadArc::rows`]: crate::surface::procedural_blend::bead::BeadArc::rows
    ///
    /// # Errors
    ///
    /// The refusals of [`Self::station`]; those of the curves. The sagitta is not read
    /// against its bound here ([`FootBlend::section_rows`]).
    fn cut_curves(
        &self,
        k: &Kernel,
        t: f64,
        legs: [f64; 2],
        sagitta: f64,
        within: &[[f64; 2]],
        proved: ProvedFeet<'_>,
    ) -> Result<(BSplineCurve, BSplineCurve, BSplineCurve)> { panic!("not supported in this build (Molding)") }
}

/// A station's section as a curve from foot 1 to foot 2: the chord (`sagitta` 0), or the arc
/// as a rational quadratic with [`BeadArc::rows`]' points and weights.
///
/// [`BeadArc::rows`]: crate::surface::procedural_blend::bead::BeadArc::rows
///
/// # Errors
///
/// Those of the curve.
fn section_curve(row: &[Point3], weights: &[f64], sagitta: f64) -> Result<BSplineCurve> { panic!("not supported in this build (Molding)") }

/// The largest distance from `rung` to `surface` at `samples` points spread evenly over the
/// rung's parameters, ends excluded (they are the root and the foot, on the support).
///
/// # Errors
///
/// A defect where a sample does not drop onto the support; those of the evaluations.
fn rung_off_support(
    k: &Kernel,
    rung: &BSplineCurve,
    surface: &Surface,
    samples: usize,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// A strip's face on its support `surface` (a face of the part's, continued): the loop `lp`
/// as [`crate::blend::fillet_cliff_overflow::face_of_loop`] makes it, but over the strip's own
/// parameter domain. The loop's samples are dropped each near the one before, from `start`
/// (the root's parameters at the loop's start), with the jumps of a periodic support's
/// period taken out, so a strip whose edge lies on the support's seam (a joint's vertex on a
/// tube's seam) has its parameters on one side of it: the face's domain is the samples' box
/// in a periodic direction (the natural domain otherwise, or where the box spans a period).
///
/// # Errors
///
/// A defect where a sample does not drop onto the support; those of the samples and the face
/// construction.
fn strip_face(
    k: &mut Kernel,
    body: &mut Brep,
    surface: Surface,
    lp: Vec<crate::blend::fillet_cliff_overflow::LoopCurve>,
    start: Point2,
) -> Result<FaceId> { panic!("not supported in this build (Molding)") }

/// Closes the weld bead faces added to `body` ([`FootBlend::add_span`]): stitched within
/// `tol` (or the body's own tolerance, if larger) into closed shells, oriented as a solid, and
/// its geometry named by its own topology, a body of its own.
///
/// # Errors
///
/// A defect ([`BlendFailure::Defect`]) where the faces do not close into a manifold
/// solid; those of the stitching and the orientation.
pub fn close_bead_body(k: &mut Kernel, body: &mut Brep, tol: f64) -> Result<()> { panic!("not supported in this build (Molding)") }

/// What a weld asks of its foot blend beside the supports and leader: the legs, the sagitta,
/// the spans (pieces of the leader's parameter, ascending, apart) with the end shape at the
/// start and the end of each, and the fit tolerance.
#[derive(Debug, Clone, PartialEq)]
pub struct BeadWeld {
    /// The legs on support 1 and support 2.
    pub legs: [f64; 2],
    /// The arc's height over the chord (`> 0` convex, `< 0` concave, `0` the chord).
    pub sagitta: f64,
    /// The spans, as the leader's parameters.
    pub spans: Vec<[f64; 2]>,
    /// The end shape at each span's start and end.
    pub ends: [BeadEnd; 2],
    /// The fit tolerance ([`WELD_FIT_TOLERANCE`]).
    pub tol: f64,
}

/// A shaped end's leg law (#15129): over the leader's parameters from `full` (the whole
/// section) to `tip` (the root alone), the legs and the sagitta are the weld's times
/// [`FootRamp::share`]. `x`, the fraction of the zone's parameters from the tip, runs from 0 at
/// the tip to 1 at `full`; a taper's share is `x`, a rounded end's `sin(theta)` with
/// `x = 1 - cos(theta)`. The zone is set by arc length where the bead is made (a taper's as
/// long as the bead is high, a rounded end's one bead reach), and kept as these parameters.
/// The zone's net runs over its piece, in the leader's parameter for a taper and evenly in the
/// angle for a rounded end ([`FootRamp::station_of`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FootRamp {
    /// Where the whole section stands: the zone's other end from the tip.
    pub full: f64,
    /// Where the bead ends in a point on the root.
    pub tip: f64,
    /// The shape: [`BeadEnd::Taper`] or [`BeadEnd::Round`].
    pub shape: BeadEnd,
}

impl FootRamp {
    /// The fraction of the zone's parameters from the tip to `t`, clamped to `0..=1`.
    fn x(&self, t: f64) -> f64 { panic!("not supported in this build (Molding)") }

    /// The share of the weld's legs and sagitta at the leader's parameter `t`: 0 at the tip, 1
    /// at `full` and past it.
    #[must_use]
    pub fn share(&self, t: f64) -> f64 { panic!("not supported in this build (Molding)") }

    /// The leader's parameter where the zone's net stands at its own parameter `u` (over the
    /// zone's piece): `u` itself for a taper; for a rounded end the net runs evenly in the
    /// angle, `u` from the tip at `theta = (pi / 2) (u - tip) / (full - tip)`, so its curves
    /// follow `sin(theta)` and `1 - cos(theta)`, smooth to the tip (in the leader's parameter
    /// the toe would move as the square root of the distance from it).
    #[must_use]
    pub fn station_of(&self, u: f64) -> f64 { panic!("not supported in this build (Molding)") }

    /// The zone's `n + 1` stations `(u, t)`, ascending: the net's parameter evenly over the
    /// piece, the leader's where it stands ([`Self::station_of`]).
    fn stations(&self, n: usize) -> Vec<(f64, f64)> { panic!("not supported in this build (Molding)") }

    /// The zone's parameters, ascending.
    fn piece(&self) -> [f64; 2] {
        [self.full.min(self.tip), self.full.max(self.tip)]
    }

    /// The leader's parameter at which the share is `q` (taken between 0 and 1): the inverse
    /// of [`Self::share`].
    fn at_share(&self, q: f64) -> f64 { panic!("not supported in this build (Molding)") }
}

/// The legs along a segment of the leader: the weld's `legs` at every parameter, or in a
/// shaped end's zone (`ramp`) the weld's times the zone's share there ([`FootRamp::share`]).
/// What the feet's proof takes ([`FootBlend::prove_law`]), so a zone is proved by the same
/// proof as the rest of a span.
#[derive(Debug, Clone, Copy, PartialEq)]
struct LegLaw {
    legs: [f64; 2],
    ramp: Option<FootRamp>,
}

impl LegLaw {
    /// The same legs at every parameter.
    const fn whole(legs: [f64; 2]) -> Self {
        Self { legs, ramp: None }
    }

    /// The legs at the leader's parameter `t`.
    fn at(&self, t: f64) -> [f64; 2] { panic!("not supported in this build (Molding)") }

    /// Support `i`'s leg at `t`, or `None` where `i` is not one of the two.
    fn leg(&self, i: usize, t: f64) -> Option<f64> {
        self.at(t).get(i).copied()
    }

    /// The part of the segment `segment` the feet are proved over: all of it, or of a shaped
    /// end's zone the part from its whole section to where the legs have fallen to
    /// [`PROOF_LEG_SHARE`] of the weld's. Nearer the tip the feet close on the root and the
    /// proof's pieces, a share of the leg, on nothing: that last part of a zone is sampled,
    /// not proved.
    fn proved(&self, segment: [f64; 2]) -> [f64; 2] { panic!("not supported in this build (Molding)") }
}

/// A foot blend's section face's definition (#15129), kept on its net: the supports by value
/// and their sides, the leader (the joint edge's curve as its B-spline form) and the face's
/// piece of it, the legs, the sagitta, the weld's spans and end shapes, the face's leg law
/// where it is a shaped end's zone ([`FootRamp`]), the fit tolerance, and the motions the net
/// took since it was made, in order. The net is [`FootBlend::section_face`] of the piece made
/// from these (under its leg law), then each motion. No part is read: the sides stand in for
/// the faces' directions off the edge.
#[derive(Debug, Clone)]
pub struct FootBlendDefinition {
    supports: [Surface; 2],
    sides: [f64; 2],
    leader: BSplineCurve,
    interval: [f64; 2],
    legs: [f64; 2],
    sagitta: f64,
    spans: Vec<[f64; 2]>,
    ends: [BeadEnd; 2],
    ramp: Option<FootRamp>,
    tol: f64,
    motions: Vec<Motion>,
}

/// The parts of a [`FootBlendDefinition`], as a record holds them.
#[derive(Debug, Clone)]
pub struct FootBlendParts {
    /// The supports S1, S2.
    pub supports: [Surface; 2],
    /// Each face's side, `+1` or `-1` ([`FootSide::side`]).
    pub sides: [f64; 2],
    /// The leader.
    pub leader: BSplineCurve,
    /// The face's piece of the leader's parameter.
    pub interval: [f64; 2],
    /// The legs.
    pub legs: [f64; 2],
    /// The sagitta.
    pub sagitta: f64,
    /// The weld's spans, as the leader's parameters.
    pub spans: Vec<[f64; 2]>,
    /// The end shape at each span's start and end.
    pub ends: [BeadEnd; 2],
    /// The face's leg law, where it is a shaped end's zone (its piece is the zone).
    pub ramp: Option<FootRamp>,
    /// The fit tolerance.
    pub tol: f64,
    /// The motions, in order.
    pub motions: Vec<Motion>,
}

impl FootBlendDefinition {
    /// A definition from its parts, as a record holds them; not checked here: the rebuild
    /// ([`FootBlendDefinition::rebuild`]) refuses what the foot blend refuses, and
    /// [`FootBlendDefinition::recertify`] a net that is not the rebuilt one.
    #[must_use]
    pub fn from_parts(parts: FootBlendParts) -> Self { panic!("not supported in this build (Molding)") }

    /// The parts, as a record holds them.
    #[must_use]
    pub fn parts(&self) -> FootBlendParts { panic!("not supported in this build (Molding)") }

    /// Support `i`'s surface (0 or 1), where the bead was made: before its motions
    /// ([`Self::transform`]).
    #[must_use]
    pub fn support(&self, i: usize) -> Option<&Surface> {
        self.supports.get(i)
    }

    /// The legs.
    #[must_use]
    pub const fn legs(&self) -> [f64; 2] {
        self.legs
    }

    /// The sagitta.
    #[must_use]
    pub const fn sagitta(&self) -> f64 {
        self.sagitta
    }

    /// The weld's spans, as the leader's parameters.
    #[must_use]
    pub fn spans(&self) -> &[[f64; 2]] {
        &self.spans
    }

    /// The end shape at each span's start and end.
    #[must_use]
    pub const fn ends(&self) -> [BeadEnd; 2] {
        self.ends
    }

    /// The face's piece of the leader's parameter.
    #[must_use]
    pub const fn interval(&self) -> [f64; 2] {
        self.interval
    }

    /// The face's leg law, where it is a shaped end's zone.
    #[must_use]
    pub const fn ramp(&self) -> Option<FootRamp> {
        self.ramp
    }

    /// The net's distance from the definition it states: the fit tolerance, checked at the
    /// midpoints between the stations when the net was made (sampled, not proved: the
    /// certificate follows). In a shaped end's zone it stays a stated bound
    /// ([`Self::is_uncertified`]).
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.tol
    }

    /// Whether the net's bound is stated, not proved: a shaped end's zone (its leg law,
    /// [`Self::ramp`]), whose net runs through sampled rows nearer the tip than the feet's
    /// proof reaches and is checked against the tolerance at samples only, as a blend built
    /// with "Certify geometry" off is (docs/definitions-and-certificates.md §4.7). Proving it
    /// cost more than the speed rule allows (#26408), so such a face is marked, never
    /// certified: what lists unproved faces lists it.
    #[must_use]
    pub const fn is_uncertified(&self) -> bool {
        self.ramp.is_some()
    }

    /// The foot blend the definition runs on: its leader over the face's piece, its supports
    /// and their sides.
    ///
    /// # Errors
    ///
    /// Native invalid input for a side that is not `+1` or `-1`, or a piece not inside the
    /// leader.
    pub fn blend(&self) -> Result<FootBlend> { panic!("not supported in this build (Molding)") }

    /// The net the definition gives: the foot blend's section face over the piece, then each
    /// motion. The sagitta is not read against its bound here: the bead was built below it
    /// over its span ([`FootBlend::add_span`]), whose pieces are not this piece's.
    ///
    /// # Errors
    ///
    /// Native invalid input for numbers the foot blend refuses (a side, a piece outside the
    /// leader, a leg not positive, a tolerance not positive); its refusals; those of the
    /// transforms.
    pub fn rebuild(&self, k: &Kernel) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

    /// Checks `net` against this definition. A B-spline net: the rebuilt net
    /// ([`FootBlendDefinition::rebuild`]) is it, in some orientation of the parameter square
    /// (the swap and reversals a face's net takes), the same degrees and knots and its control
    /// points within rounding ([`FootBlendDefinition::allowance`]: the rebuild solves the feet
    /// again, to rounding, and may round differently on another machine). A plane (what a
    /// copy of a flat bead's face is, [`Surface::copy_and_add_analytics`]): the rebuilt net
    /// lies in it, proved ([`FootBlendDefinition::lies_in_plane`]'s test, within the same
    /// allowance). Returns the definition's bound ([`FootBlendDefinition::bound`]): the
    /// net's fit to the true section is the one sampled when it was made, not proved.
    ///
    /// # Errors
    ///
    /// `InvalidInput` naming what fails; those of the rebuild.
    pub fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// The rounding [`FootBlendDefinition::recertify`] allows between a net and its rebuild:
    /// `1e-8 (1 + the net's size)`, the size the larger leg plus the largest coordinate of
    /// the leader's point at the piece's start.
    fn allowance(&self) -> f64 { panic!("not supported in this build (Molding)") }

    /// Whether the net this definition gives lies in `plane`, proved, not sampled: the net
    /// rebuilt ([`FootBlendDefinition::rebuild`]) has every control point within
    /// [`FootBlendDefinition::allowance`] of the plane and positive weights, so it lies in
    /// its control points' convex hull and no point of it is farther from the plane. A flat
    /// bead on a straight joint between two planes is such a net. Not where that allowance
    /// is above the definition's own tolerance: the plane would then be taken at a distance
    /// the tolerance does not cover. The test [`FootBlendDefinition::recertify`] runs on a
    /// plane.
    ///
    /// # Errors
    ///
    /// Those of the rebuild: the definition's own refusals, not "not a plane".
    pub fn lies_in_plane(&self, k: &Kernel, plane: &crate::surface::plane::Plane) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the definition follows a motion of its net with the scale `scale`: none, or 1
    /// on every axis within [`crate::math::EFF_ZERO`]. Within, not exactly: `transform_matrix`
    /// passes a rotation's rows' lengths as the scale, and they are 1 to rounding only (it
    /// takes rows square to each other within the same `EFF_ZERO` as no shear). Such a scale
    /// is kept in the motion and replayed on the rebuilt net, so the net is still the
    /// definition's; it moves a leg by less than a millionth of a millionth of itself, far
    /// below the rounding [`FootBlendDefinition::recertify`] allows.
    #[must_use]
    pub fn follows(scale: Option<Vec3>) -> bool { panic!("not supported in this build (Molding)") }

    /// Moves the definition with its net (`Transform`): the motion is kept, to be replayed on
    /// the rebuilt net, as a section blend's is
    /// ([`crate::sweep::section_blend::SectionBlendDefinition::transform`]). The supports and
    /// the leader stay where the bead was made (the rebuild makes the net there, then moves
    /// it), so [`Self::support`] is not the moved face's support.
    ///
    /// # Errors
    ///
    /// Native invalid input for a motion that is not rigid ([`Self::follows`]: a scale other
    /// than 1, a mirror): the legs, the sagitta and the bound would no longer be the net's. A
    /// face does not ask for one
    /// ([`crate::surface::procedural_blend::KeptDefinition::follows`] leaves the definition
    /// behind).
    pub fn transform(
        &mut self,
        rotate_n_move: &crate::geom::axis2_placement::Axis2Placement,
        scale: Option<Vec3>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }
}

/// Whether every control point of `net` lies within `eps` of `plane`, the weights positive:
/// then the net, a convex combination of its control points at every parameter, is within
/// `eps` of the plane everywhere. `false` where the net has no NURBS data, a weight is not
/// positive or the plane has no normal.
fn net_in_plane(net: &BSplineSurface, plane: &crate::surface::plane::Plane, eps: f64) -> bool { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::{
        foot_on_cell, least_bound, on_rim, part_bound, toe_bound_over, wrapped, ArcBound,
        BoundPiece, BoundSide, Ft, PiecePath, StripCover,
    };
    use crate::blend::fillet_section::certificate::NurbsCurve;
    use crate::blend::fillet_section::interval::Ivl;
    use crate::blend::fillet_section::series::V3;
    use crate::blend::fillet_section::station::Nurbs;
    use crate::geom::extent2d::Extent2d;
    use crate::geom::vector2d::Point2;
    use crate::math::det;

    /// The strip's enclosure clears an edge's points only where they lie farther than the pad
    /// (the edge's and the face's tolerances) and the form's distance from the support
    /// outside every box over their stations, and never where no box is over them: one box
    /// `[0, 1]^3` over the stations `[0, 1]`, pad `1e-3`, a point past its face at `x = 1`.
    #[test]
    fn the_strip_s_enclosure_clears_a_point_only_past_the_pad() {
        let unit = Ivl::new(0.0, 1.0);
        let cover = |widen: f64| StripCover {
            boxes: vec![(
                [0.0, 1.0],
                V3 {
                    x: unit,
                    y: unit,
                    z: unit,
                },
            )],
            widen,
        };
        let at = |x: f64| V3 {
            x: Ivl::new(x, x),
            y: Ivl::new(0.5, 0.5),
            z: Ivl::new(0.5, 0.5),
        };
        let (pad, ts) = (1e-3, Ivl::new(0.25, 0.5));
        assert!(
            !cover(0.0).clears(at(1.0 + 0.5 * pad), ts, pad),
            "within the pad"
        );
        assert!(
            cover(0.0).clears(at(1.0 + 2.0 * pad), ts, pad),
            "past the pad"
        );
        assert!(
            !cover(0.0).clears(at(1.0 + 2.0 * pad), ts, 3.0 * pad),
            "a wider pad"
        );
        assert!(
            !cover(2.0 * pad).clears(at(1.0 + 2.0 * pad), ts, pad),
            "the form's distance"
        );
        assert!(
            !cover(0.0).clears(at(5.0), Ivl::new(2.0, 3.0), pad),
            "no box over the stations"
        );
        assert!(
            !cover(0.0).clears(at(5.0), ts, f64::NAN),
            "a pad not finite"
        );
        assert!(!cover(0.0).clears(at(5.0), ts, -pad), "a negative pad");
    }

    /// A Newton that stops past a periodic direction's seam has not met the face's end; past
    /// a bounded direction's end (or on it) it has. A foot past the seam is moved into the
    /// domain by whole periods; a bounded direction is left as it is.
    #[test]
    fn a_periodic_seam_is_no_rim_and_a_foot_past_it_is_wrapped() {
        let tau = core::f64::consts::TAU;
        let domain = Extent2d::from_bounds(0.0, -1.0, tau, 1.0);
        let periodic_u = [Some(tau), None];
        assert!(!on_rim(&domain, periodic_u, Point2::new(tau + 0.3, 0.0)));
        assert!(!on_rim(&domain, periodic_u, Point2::new(0.0, 0.0)));
        assert!(on_rim(&domain, periodic_u, Point2::new(1.0, 1.0)));
        assert!(on_rim(&domain, periodic_u, Point2::new(1.0, -1.5)));
        assert!(on_rim(&domain, [None, None], Point2::new(tau + 0.3, 0.0)));
        let w = wrapped(&domain, periodic_u, Point2::new(tau + 0.3, 1.5));
        assert!((w.x - 0.3).abs() <= 1e-12 && w.y == 1.5, "{w:?}");
        let w = wrapped(&domain, periodic_u, Point2::new(-0.5, 0.2));
        assert!((w.x - (tau - 0.5)).abs() <= 1e-12, "{w:?}");
    }

    /// The quarter circle's weight at its middle control point.
    const W: f64 = core::f64::consts::FRAC_1_SQRT_2;

    /// The unit circle as nine rational quadratic control points `(x, y, w)` on the knots
    /// 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4: a quarter turn a span.
    const CIRCLE: [(f64, f64, f64); 9] = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, W),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, W),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, W),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, W),
        (1.0, 0.0, 1.0),
    ];

    /// The rod's radius, its axis' `x` and `y`, and the plate's level.
    const ROD: (f64, f64, f64) = (15.0, 50.0, 10.0);

    /// The circle's angle at its parameter `u` in `0..=4`.
    fn angle(u: f64) -> f64 {
        let k = match u {
            u if u >= 3.0 => 3.0,
            u if u >= 2.0 => 2.0,
            u if u >= 1.0 => 1.0,
            _ => 0.0,
        };
        let t = u - k;
        let x = (1.0 - t) * (1.0 - t) + 2.0 * W * t * (1.0 - t);
        let y = 2.0 * W * t * (1.0 - t) + t * t;
        k * core::f64::consts::FRAC_PI_2 + det::atan2(y, x)
    }

    /// A rod standing on a plate, as the forms a joint's bound is enclosed on: the plate
    /// (bilinear, its parameters `x` and `y`), the rod's side (the circle swept up 40, `u`
    /// the circle's parameter and `v` the height above the plate), and the leader, the
    /// rod's circle on the plate.
    fn rod_on_a_plate() -> (Nurbs, Nurbs, NurbsCurve) {
        let (r, c, level) = ROD;
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let mut plate = Vec::new();
        for x in [0.0, 100.0] {
            for y in [0.0, 100.0] {
                plate.extend_from_slice(&[x, y, level, 1.0]);
            }
        }
        let (mut side, mut circle) = (Vec::new(), Vec::new());
        for (x, y, w) in CIRCLE {
            let (px, py) = (c + r * x, c + r * y);
            for z in [level, level + 40.0] {
                side.extend_from_slice(&[px * w, py * w, z * w, w]);
            }
            circle.extend_from_slice(&[px * w, py * w, level * w, w]);
        }
        (
            Nurbs {
                p: 1,
                q: 1,
                nu: 2,
                nv: 2,
                u: vec![0.0, 0.0, 100.0, 100.0],
                v: vec![0.0, 0.0, 100.0, 100.0],
                pw: plate,
            },
            Nurbs {
                p: 2,
                q: 1,
                nu: 9,
                nv: 2,
                u: knots.clone(),
                v: vec![0.0, 0.0, 40.0, 40.0],
                pw: side,
            },
            NurbsCurve {
                p: 2,
                n: 9,
                u: knots,
                pw: circle,
            },
        )
    }

    /// The plate's foot at the leader's parameter `s` with the leg `leg`: its `x` and `y`.
    fn plate_foot(s: f64, leg: f64) -> [f64; 2] {
        let (r, c, _) = ROD;
        let (sin, cos) = det::sin_cos(angle(s));
        [c + (r + leg) * cos, c + (r + leg) * sin]
    }

    /// The piece `from..to` of the joint with the legs `legs`, each foot's path as its
    /// proof would hold it: the plate's about the chord of its path, in a box half as wide
    /// again as 65 samples of it need, moved by `off` (the box moved back, so the foot is
    /// still in it); the rod's exact (`u` the leader's parameter, `v` the leg).
    fn piece(from: f64, to: f64, legs: [f64; 2], off: f64) -> BoundPiece {
        let [leg1, leg2] = legs;
        let middle = 0.5 * (from + to);
        let (a, b) = (plate_foot(from, leg1), plate_foot(to, leg1));
        let mid = [0.5 * (a[0] + b[0]) + off, 0.5 * (a[1] + b[1]) - off];
        let slope = [(b[0] - a[0]) / (to - from), (b[1] - a[1]) / (to - from)];
        let mut held = [Ivl::new(f64::INFINITY, f64::NEG_INFINITY); 2];
        for j in 0..=64 {
            let t = from + (to - from) * f64::from(j) / 64.0;
            let x = plate_foot(t, leg1);
            for (i, h) in held.iter_mut().enumerate() {
                let d = x[i] - (mid[i] + slope[i] * (t - middle));
                *h = Ivl::new(h.lo.min(d), h.hi.max(d));
            }
        }
        let held = held.map(|h| {
            let pad = 0.25 * (h.hi - h.lo) + 1e-12;
            Ivl::new(h.lo - pad, h.hi + pad)
        });
        let exact = [Ivl::new(-1e-12, 1e-12); 2];
        BoundPiece {
            from,
            to,
            paths: [
                PiecePath {
                    mid,
                    slope,
                    region: held,
                    held,
                },
                PiecePath {
                    mid: [middle, leg2],
                    slope: [1.0, 0.0],
                    region: exact,
                    held: exact,
                },
            ],
        }
    }

    /// The rod joint's two sides with the legs `legs`.
    fn sides<'a>(plate: &'a Nurbs, side: &'a Nurbs, legs: [f64; 2]) -> [BoundSide<'a>; 2] {
        let [leg1, leg2] = legs;
        [
            BoundSide {
                cn: plate,
                period: [None, None],
                leg: leg1,
            },
            BoundSide {
                cn: side,
                period: [Some(4.0), None],
                leg: leg2,
            },
        ]
    }

    /// The float below `x` and the float above it (positive `x`).
    fn beside(x: f64) -> (f64, f64) {
        (
            f64::from_bits(x.to_bits() - 1),
            f64::from_bits(x.to_bits() + 1),
        )
    }

    /// The bound on a concave sagitta round the rod with equal legs `leg`, the same at
    /// every parameter: both toes at 45 degrees, `(c / 2) tan(22.5 degrees)`. A convex arc's
    /// overhang bound there is the same: `(c / 2) tan((90 - 45) / 2 degrees)`.
    fn rod_bound(leg: f64) -> f64 {
        leg * core::f64::consts::FRAC_1_SQRT_2 * det::tan(core::f64::consts::FRAC_PI_8)
    }

    /// A part that runs across a knot of the leader is not enclosed (the leader's model is
    /// one polynomial piece's), and a piece across one is cut there and enclosed part by
    /// part: round the rod (knots a quarter turn apart) the lower end over such a piece is
    /// the closed form's to a ten-thousandth and never above it, for a concave arc's bound
    /// and for a convex arc's overhang bound (the same closed form at these toes). So with
    /// the knot a float inside either end of the piece, where the part cut off is a float
    /// wide and its middle is one of its ends.
    #[test]
    fn a_piece_across_a_knot_of_the_leader_is_enclosed_part_by_part() {
        let (plate, side, leader) = rod_on_a_plate();
        let legs = [4.0; 2];
        let both = sides(&plate, &side, legs);
        let across = piece(0.96, 1.05, legs, 0.0);
        let whole = part_bound(&across, &both, &leader, 0.96, 1.05, ArcBound::Concave).unwrap();
        assert!(whole.is_none(), "enclosed across the knot: {whole:?}");
        let truth = rod_bound(4.0);
        for (from, to) in [
            (0.96, 1.05),
            (beside(1.0).0, 1.05),
            (0.96, beside(1.0).1),
            (beside(2.0).0, 2.05),
            (2.96, beside(3.0).1),
        ] {
            let pieces = [piece(from, to, legs, 0.0)];
            for arc in [ArcBound::Concave, ArcBound::Overhang] {
                let (lower, _) = least_bound(&pieces, &both, &leader, arc, &|| Ok(()))
                    .unwrap()
                    .unwrap_or_else(|why| panic!("{arc:?} {from}..{to}: {why}"));
                assert!(
                    lower <= truth * (1.0 + 1e-12) && lower >= truth * (1.0 - 1e-4),
                    "{arc:?} {from}..{to}: {lower} against {truth}"
                );
            }
        }
    }

    /// A foot is enclosed from a box that does not hold 0: with no Newton step the path's
    /// polynomial is the line the piece was proved about, here moved half a millimetre off
    /// the foot's path with its box moved back, and the mean value's Jacobian is needed
    /// between the two (taken over the box alone, the step finds no foot on the cell). The
    /// plate's foot round the rod stays inside the model at 33 parameters of the part.
    #[test]
    fn a_foot_is_enclosed_about_a_path_its_box_is_far_from() {
        use crate::blend::fillet_section::feet_tm::curve_derivs_tm;
        let (plate, side, leader) = rod_on_a_plate();
        let legs = [4.0; 2];
        let both = sides(&plate, &side, legs);
        let (from, to) = (0.40, 0.44);
        let (at, delta) = (0.5 * (from + to), 0.5 * (to - from) * (1.0 + 1e-12));
        let derivatives = curve_derivs_tm(&leader, at, delta, 1, 2).unwrap();
        let (e, e1) = (&derivatives[0], &derivatives[1]);
        for off in [0.0, 0.5, -0.5] {
            let moved = piece(from, to, legs, off);
            let path = &moved.paths[0];
            let line = [0, 1].map(|i| {
                Ft::from_poly(
                    &[Ivl::from(path.mid[i]), Ivl::from(path.slope[i] * delta)],
                    Ivl::from(0.0),
                )
            });
            let found = foot_on_cell(&both[0], [(0.0, 1), (0.0, 1)], line, path.held, e, e1, 0)
                .unwrap()
                .expect("the foot is enclosed");
            let [(foot, _)] = found.as_slice() else {
                panic!("off by {off}: {} feet", found.len());
            };
            for j in 0..=32 {
                let t = -1.0 + f64::from(j) / 16.0;
                let [x, y] = plate_foot(at + delta * t, 4.0);
                let (bx, by) = (foot.x.at(t), foot.y.at(t));
                assert!(
                    bx.lo <= x && x <= bx.hi && by.lo <= y && y <= by.hi,
                    "off by {off} at {t}: ({x}, {y}) outside {bx:?}, {by:?}"
                );
            }
        }
    }

    /// A concave arc's bound at a foot, and a convex arc's overhang bound, is enclosed only
    /// where the other foot stays off the support's tangent plane at the foot: with the other
    /// foot crossing it over the part there is none, and with it clear of the plane there is
    /// one.
    #[test]
    fn a_concave_arc_s_other_foot_is_enclosed_off_the_tangent_plane() {
        let fixed = |x: f64| Ft::constant(Ivl::from(x));
        let point = |x: f64, y: f64, z: Ft| V3 {
            x: fixed(x),
            y: fixed(y),
            z,
        };
        let (foot, root) = (point(0.0, 0.0, fixed(0.0)), point(-1.0, 0.0, fixed(0.0)));
        let (normal, tangent) = (point(0.0, 0.0, fixed(1.0)), point(0.0, 1.0, fixed(0.0)));
        // the other foot's height over the tangent plane: from -0.5 to 0.5, and 0.4 to 0.6
        let crossing = Ft::from_poly(&[Ivl::from(0.0), Ivl::from(0.5)], Ivl::from(0.0));
        let clear = Ft::from_poly(&[Ivl::from(0.5), Ivl::from(0.1)], Ivl::from(0.0));
        let bound = |height: Ft, arc: ArcBound| {
            let other = point(-0.5, 0.0, height);
            toe_bound_over(&foot, &other, &normal, &root, &tangent, arc)
        };
        for arc in [ArcBound::Concave, ArcBound::Overhang] {
            assert!(
                bound(crossing, arc).is_none(),
                "{arc:?}: a bound with the other foot across"
            );
            let (lower, upper) = bound(clear, arc).expect("a bound with the other foot clear");
            assert!(lower > 0.0 && lower <= upper, "{arc:?}: {lower} {upper}");
        }
    }

    /// On a plane a concave arc's other foot has to lie on the side the other face leaves
    /// the root on. Between the planes `y = 0` and `x = 0` along `z`, the foot on `x = 0`
    /// at `y = 4` is there; mirrored to `y = -4`, as on a curved support that has come back
    /// through the plane's level, the first plane is not proved.
    #[test]
    fn a_concave_arc_on_a_plane_needs_the_other_foot_on_the_bead_s_side() {
        use super::{leader_of, normal_at, FootBlend, FootStation};
        use crate::curve::curve::Curve;
        use crate::geom::extent1d::Extent1d;
        use crate::geom::vector3d::{Point3, Vec3};
        use crate::kernel::{Kernel, KernelOptions};
        use crate::primitive::api_curves::create_line_segment;
        use crate::surface::plane::Plane;
        use crate::surface::surface::Surface;
        let k = Kernel::new(&KernelOptions::default());
        let line =
            create_line_segment(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 10.0)).unwrap();
        let leader = leader_of(&Curve::from(line)).unwrap();
        let (knots, _) = leader.knots(None).unwrap();
        let (lo, hi) = (*knots.first().unwrap(), *knots.last().unwrap());
        let interval = Extent1d::from_min_max(lo, hi);
        let tangent = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point2::new(0.0, 0.0);
        // each plane's normal and the direction it leaves the root in
        let planes = [
            (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
        ];
        let surfaces = planes.map(|(n, _)| Surface::from(Plane::from_normal(Point3::ZERO, n)));
        let mut sides = [1.0; 2];
        for ((surface, (_, into)), side) in surfaces.iter().zip(planes).zip(sides.iter_mut()) {
            let n = normal_at(&k, surface, origin).unwrap().unwrap();
            if n.cross(tangent).dot(into) < 0.0 {
                *side = -1.0;
            }
        }
        let [first, second] = surfaces;
        let blend =
            FootBlend::from_parts(leader, interval, [Some(first), Some(second)], sides).unwrap();
        let station = |y: f64| FootStation {
            t: 0.5 * (interval.min() + interval.max()),
            root: Point3::new(0.0, 0.0, 5.0),
            tangent,
            feet: [Point3::new(4.0, 0.0, 5.0), Point3::new(0.0, y, 5.0)],
            uv: [origin; 2],
            root_uv: [origin; 2],
        };
        assert_eq!(blend.arc_unproved(&k, &station(4.0)).unwrap(), None);
        assert_eq!(blend.arc_unproved(&k, &station(-4.0)).unwrap(), Some(0));
    }

    /// A square inside corner between two planes along the z axis from 0 to 10, as a foot
    /// blend, with the leader's interval.
    fn square_corner(k: &crate::kernel::Kernel) -> (super::FootBlend, [f64; 2]) {
        use super::{leader_of, normal_at, FootBlend};
        use crate::curve::curve::Curve;
        use crate::geom::extent1d::Extent1d;
        use crate::geom::vector3d::{Point3, Vec3};
        use crate::primitive::api_curves::create_line_segment;
        use crate::surface::plane::Plane;
        use crate::surface::surface::Surface;
        let line =
            create_line_segment(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 10.0)).unwrap();
        let leader = leader_of(&Curve::from(line)).unwrap();
        let (knots, _) = leader.knots(None).unwrap();
        let (lo, hi) = (*knots.first().unwrap(), *knots.last().unwrap());
        let interval = Extent1d::from_min_max(lo, hi);
        let tangent = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point2::new(0.0, 0.0);
        // each plane's normal and the direction it leaves the root in
        let planes = [
            (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
        ];
        let surfaces = planes.map(|(n, _)| Surface::from(Plane::from_normal(Point3::ZERO, n)));
        let mut sides = [1.0; 2];
        for ((surface, (_, into)), side) in surfaces.iter().zip(planes).zip(sides.iter_mut()) {
            let n = normal_at(k, surface, origin).unwrap().unwrap();
            if n.cross(tangent).dot(into) < 0.0 {
                *side = -1.0;
            }
        }
        let [first, second] = surfaces;
        let blend =
            FootBlend::from_parts(leader, interval, [Some(first), Some(second)], sides).unwrap();
        (blend, [lo, hi])
    }

    /// How many of the polls `run` makes of the kernel's cancel token are this operation's
    /// own: `run` is stopped at each of its polls in turn, and those that stop it as
    /// cancelled by `OP` are counted. Uncancelled, `run` has to pass.
    fn own_polls<T>(run: impl Fn(&crate::kernel::Kernel) -> crate::Result<T>) -> u64 {
        use super::OP;
        use crate::kernel::{CancelToken, Kernel, KernelOptions};
        use crate::SolidError;
        let counting = CancelToken::after_polls(u64::MAX);
        let mut k = Kernel::new(&KernelOptions::default());
        k.set_cancel_token(counting.clone());
        assert!(run(&k).is_ok(), "the proof does not pass uncancelled");
        let total = counting.polls().unwrap();
        let mut own = 0;
        for limit in 1..=total {
            let mut k = Kernel::new(&KernelOptions::default());
            k.set_cancel_token(CancelToken::after_polls(limit));
            if let Err(SolidError::Cancelled { operation }) = run(&k) {
                if operation == OP {
                    own += 1;
                }
            }
        }
        own
    }

    /// A point within the pad of a box over the station next to its own is not cleared: the
    /// stations asked of the strip's enclosure are the point's own widened by as far as the
    /// pad moves them ([`super::StripRoots::widened`]). Two boxes along x over the stations
    /// 0 to 1 and 1 to 2, a gap between them; the joint `e(t) = (t, 0, 0)` (`g = x − t`,
    /// `g_t = −1`, `|e′| = 1`); the point at x = 0.9995, its station 0.9995, the pad 0.001:
    /// within the pad of the second box only. Asked over its own station alone it would be
    /// cleared.
    #[test]
    fn a_point_within_the_pad_of_the_next_station_s_box_is_not_cleared() {
        use super::{StripCover, StripRoots};
        use crate::blend::fillet_section::interval::Ivl;
        use crate::blend::fillet_section::series::V3;
        let span = |x0: f64, x1: f64| V3 {
            x: Ivl::new(x0, x1),
            y: Ivl::new(-1.0, 1.0),
            z: Ivl::new(-1.0, 1.0),
        };
        let cover = StripCover {
            boxes: vec![([0.0, 1.0], span(0.0, 0.998)), ([1.0, 2.0], span(1.0, 2.0))],
            widen: 0.0,
        };
        let p = V3 {
            x: Ivl::from(0.9995),
            y: Ivl::from(0.0),
            z: Ivl::from(0.0),
        };
        let roots = StripRoots {
            ts: Ivl::from(0.9995),
            piece: [0.0, 2.0],
            gt: Ivl::from(-1.0),
            speed: 1.0,
        };
        let own = Ivl::from(0.9995);
        assert!(cover.clears(p, own, 0.0), "off both boxes with no pad");
        assert!(
            cover.clears(p, own, 1e-3),
            "its own station's box alone is not within the pad"
        );
        let widened = roots.widened(1e-3).unwrap();
        assert!(widened.hi >= 1.0005, "{widened:?}");
        assert!(
            !cover.clears(p, widened, 1e-3),
            "cleared within the pad of the next station's box"
        );
    }

    /// A cancelled proof stops at its next piece. The sagitta bound's work list polls what
    /// it is given before each part: stopped at any of its polls it returns the cancellation
    /// at once. The rise's and the feet's work lists poll the kernel's token before each
    /// piece: each is stopped by polls of its own. With a poll taken out, the bound's is
    /// never called, the rise has no poll of its own, and the feet's proof has no more
    /// than the rise's.
    #[test]
    fn a_cancelled_proof_stops_at_its_next_piece() {
        use super::OP;
        use crate::kernel::{Kernel, KernelOptions};
        use crate::SolidError;
        use core::cell::Cell;
        // the bound over a piece across a knot of the leader: two parts at least
        let (plate, side, leader) = rod_on_a_plate();
        let legs = [4.0; 2];
        let both = sides(&plate, &side, legs);
        let pieces = [piece(0.96, 1.05, legs, 0.0)];
        let (polls, stop_at) = (Cell::new(0_u32), Cell::new(u32::MAX));
        let poll = || {
            polls.set(polls.get() + 1);
            if polls.get() >= stop_at.get() {
                Err(SolidError::cancelled(OP))
            } else {
                Ok(())
            }
        };
        let free = least_bound(&pieces, &both, &leader, ArcBound::Concave, &poll).unwrap();
        assert!(free.is_ok(), "{free:?}");
        let total = polls.get();
        assert!(total >= 2, "the bound's work list polled {total} times");
        for stop in 1..=total {
            polls.set(0);
            stop_at.set(stop);
            let stopped = least_bound(&pieces, &both, &leader, ArcBound::Concave, &poll);
            assert!(
                matches!(stopped, Err(SolidError::Cancelled { .. })),
                "poll {stop}: {stopped:?}"
            );
            assert_eq!(polls.get(), stop, "the bound ran on after poll {stop}");
        }
        // the rise and the feet in a square corner, by the kernel's token
        let k = Kernel::new(&KernelOptions::default());
        let (blend, segment) = square_corner(&k);
        let rise = own_polls(|k| blend.prove_rise(k, segment));
        assert!(rise > 0, "the rise's work list does not poll");
        let with_feet = own_polls(|k| blend.prove_segment(k, [5.0; 2], segment));
        assert!(
            with_feet > rise,
            "the feet's work list does not poll: {with_feet} polls with the rise's {rise}"
        );
    }

    /// The rise's normals are enclosed over the root's place on a support, proved, not over
    /// the box between the root's two ends. On `S(u, v) = (u, v, v²)` the root `u = t`,
    /// `v = 4t(1 − t)` has the same `v` at both ends of a piece about `t = 1/2` and a larger
    /// one between them, `v = 1` in the middle, where the normal is `(0, −2, 1)`. The proved
    /// box holds the root at every parameter sampled and the normal over it holds the
    /// middle's; the normal over the box between the ends does not.
    #[test]
    fn a_root_that_curves_between_its_ends_is_enclosed_with_its_normal() {
        use super::{icross, FootBlend, ProofSupport};
        use crate::geom::vector3d::Point3;
        use crate::kernel::{Kernel, KernelOptions};
        use crate::nurbs::b_spline_surface::BSplineSurface;
        use crate::nurbs::math::{CPoint, NOW};
        use crate::surface::surface::Surface;
        let k = Kernel::new(&KernelOptions::default());
        // S over u in 0..1 and v in 0..2: a line in u, the parabola (v, v²) in v
        let net: Vec<Vec<CPoint>> = [0.0, 1.0]
            .iter()
            .map(|&u| {
                [(0.0, 0.0), (1.0, 0.0), (2.0, 4.0)]
                    .iter()
                    .map(|&(v, z)| CPoint::new(u, v, z, NOW))
                    .collect()
            })
            .collect();
        let (across, up) = ([0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 0.0, 2.0, 2.0, 2.0]);
        let surface =
            Surface::from(BSplineSurface::from_data(1, 2, 1, 2, 3, 5, &net, &across, &up).unwrap());
        let support = ProofSupport::of(&k, &surface).unwrap().unwrap();
        // the leader e(t) = S(t, 4t(1 − t)) = (t, 4t(1 − t), 16t²(1 − t)²), of degree 4
        let third = 1.0 / 3.0;
        let mut pw = Vec::new();
        for (x, y, z) in [
            (0.0, 0.0, 0.0),
            (0.25, 1.0, 0.0),
            (0.5, 4.0 * third, 8.0 * third),
            (0.75, 1.0, 0.0),
            (1.0, 0.0, 0.0),
        ] {
            pw.extend_from_slice(&[x, y, z, 1.0]);
        }
        let leader = NurbsCurve {
            p: 4,
            n: 5,
            u: vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
            pw,
        };
        let root = |t: f64| {
            let v = 4.0 * t * (1.0 - t);
            Point3::new(t, v, v * v)
        };
        // the widest of four pieces about the middle that is proved (the proof halves too)
        let proved = [0.25, 0.125, 0.0625, 0.03125].into_iter().find_map(|half| {
            let piece = [0.5 - half, 0.5 + half];
            FootBlend::root_box(&k, &support, &leader, piece.map(root), piece)
                .unwrap()
                .map(|held| (piece, held))
        });
        let ([lo, hi], held) = proved.expect("the root's place is proved over no piece");
        let inside = |x: f64, iv: Ivl| iv.lo - 1e-12 <= x && x <= iv.hi + 1e-12;
        for i in 0..=16_u32 {
            let t = lo + (hi - lo) * f64::from(i) / 16.0;
            let v = 4.0 * t * (1.0 - t);
            assert!(
                inside(t, held[0]) && inside(v, held[1]),
                "the root at t = {t}, ({t}, {v}), is not in {held:?}"
            );
        }
        let normal_over = |x: [Ivl; 2]| {
            let p = support.partials(x, 1).unwrap().unwrap();
            icross(p.at(1, 0), p.at(0, 1))
        };
        let n = normal_over(held);
        assert!(
            inside(0.0, n.x) && inside(-2.0, n.y) && inside(1.0, n.z),
            "the middle's normal (0, -2, 1) is not in {n:?}"
        );
        // the box between the piece's ends: the same v at both, so not the middle's normal
        let ends = normal_over([Ivl::new(lo, hi), Ivl::from(4.0 * lo * (1.0 - lo))]);
        assert!(
            !inside(-2.0, ends.y),
            "the box between the ends holds the middle's normal: {ends:?}"
        );
    }

    /// A side's proof is not empty. In a square corner between two planes the first side's
    /// feet at a leg of 5 are proved between three of its stations. With the last station's
    /// foot moved onto the other branch (across the edge, on the plane's continuation) they
    /// are not: a piece stays unproved, a miss, not a pass. And a station of the net is
    /// solved from the proved pieces: it has the feet a search finds, and with a side's
    /// pieces moved off the foot that side's foot is a defect, never "no toe".
    #[test]
    fn a_foot_on_the_other_branch_is_not_proved() {
        use super::{FootStation, LegLaw, Miss, MissKind, SideMiss};
        use crate::kernel::{Kernel, KernelOptions};
        let k = Kernel::new(&KernelOptions::default());
        let (blend, [lo, hi]) = square_corner(&k);
        let legs = [5.0, 5.0];
        let law = LegLaw::whole(legs);
        let mut stations: Vec<FootStation> = Vec::new();
        for share in [0.0, 0.25, 0.5] {
            let t = lo + share * (hi - lo);
            let made = blend.side_station(&k, 0, t, 5.0, stations.last()).unwrap();
            stations.push(made.unwrap());
        }
        let work = blend.side_work(&k, 0, law, &stations).unwrap().unwrap();
        let proved = blend.prove_work(&k, 0, law, work).unwrap();
        let pieces = proved.as_ref().map(|p| p.pieces.len());
        assert!(pieces.is_ok_and(|n| n >= 2), "{proved:?}");
        let last = stations.last_mut().unwrap();
        let [foot, _] = last.feet;
        last.feet = [last.root - (foot - last.root); 2];
        let work = blend.side_work(&k, 0, law, &stations).unwrap().unwrap();
        let moved = blend.prove_work(&k, 0, law, work).unwrap();
        assert!(matches!(moved, Err(SideMiss::Unproved { .. })), "{moved:?}");
        // a station of the net takes its feet from the proved pieces: the feet a search
        // finds, where the pieces are the proof's
        let mut proof = blend.prove_segment(&k, legs, [lo, hi]).unwrap();
        let forms = blend.proof_forms(&k).unwrap();
        let t = lo + 0.37 * (hi - lo);
        let searched = blend.try_station(&k, t, legs, None).unwrap().unwrap();
        let made = blend
            .proved_station(&k, t, legs, (&forms, &proof.sides), None)
            .unwrap()
            .unwrap();
        for (foot, want) in made.feet.iter().zip(searched.feet) {
            assert!(foot.distance(want) < 1e-9, "{foot:?} {want:?}");
        }
        // with the first side's pieces moved off the foot, its foot is not the proved one: a
        // defect of that side, not "no toe at the leg"
        for piece in &mut proof.sides[0] {
            piece.path.mid = piece.path.mid.map(|x| x + 1.0);
        }
        let off = blend
            .proved_station(&k, t, legs, (&forms, &proof.sides), None)
            .unwrap();
        match off {
            Err(Miss::Foot { side: 0, kind, .. }) => assert_ne!(kind, MissKind::NoToe, "{off:?}"),
            _ => panic!("{off:?}"),
        }
    }

    /// "No toe at the leg" is decided against the leg at the station (#23874): in a tapered
    /// end's zone the leg law's, not the weld's. The square corner's first face ends 40 from
    /// the root (its box). A solve at the middle of the joint that did not converge, with a
    /// leg of 45, is "no toe" for the whole leg; in a taper whose tip is the joint's end the
    /// leg there is 22.5, which the face reaches, so the miss stays a solve that did not
    /// converge. Near the zone's whole section the leg, 42.75, is past the face again: "no
    /// toe". The reach's work list polls the kernel's token before each cell, and a cancel
    /// met while a shaped end's zones are cut stops the toes' laws instead of skipping the span.
    #[test]
    fn no_toe_in_a_tapered_end_is_decided_at_the_station_s_leg() {
        use super::{BeadEnd, FootRamp, LegLaw, Miss, MissKind};
        use crate::geom::extent3d::Extent3d;
        use crate::geom::vector3d::Point3;
        use crate::kernel::{CancelToken, Kernel, KernelOptions};
        use crate::SolidError;
        let k = Kernel::new(&KernelOptions::default());
        let (mut blend, [lo, hi]) = square_corner(&k);
        blend.boxes = [
            Some(Extent3d::from_points(
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(40.0, 0.0, 10.0),
            )),
            None,
        ];
        let at = |share: f64| lo + share * (hi - lo);
        let missed = |t: f64| Miss::Foot {
            t,
            side: 0,
            kind: MissKind::NotConverged {
                residual: 1.0,
                step: 1.0,
                tolerance: 1e-9,
            },
        };
        let no_toe = |law: LegLaw, t: f64| {
            let decided = blend.decided(&k, missed(t), &[], law).unwrap();
            matches!(
                decided,
                Miss::Foot {
                    kind: MissKind::NoToe,
                    ..
                }
            )
        };
        let whole = LegLaw::whole([45.0; 2]);
        assert!(no_toe(whole, at(0.5)), "the whole leg is past the face");
        let taper = LegLaw {
            legs: [45.0; 2],
            ramp: Some(FootRamp {
                full: lo,
                tip: hi,
                shape: BeadEnd::Taper,
            }),
        };
        assert!(!no_toe(taper, at(0.5)), "the face reaches the leg there");
        assert!(no_toe(taper, at(0.05)), "the leg near the whole section");
        // the reach stops at its next cell when cancelled
        let polls = own_polls(|k| blend.reach_below(k, 0, at(0.5), 45.0));
        assert!(polls > 0, "the reach's work list does not poll");
        // a cancel in a tapered end's span is reported, at every poll the laws make
        let ends = [BeadEnd::Taper; 2];
        let counting = CancelToken::after_polls(u64::MAX);
        let mut k = Kernel::new(&KernelOptions::default());
        k.set_cancel_token(counting.clone());
        let laws = blend.toe_laws(&k, [4.0; 2], &[], ends).unwrap();
        assert!(!laws.is_empty(), "the tapered ends make no zones");
        let total = counting.polls().unwrap();
        assert!(total > 0, "the laws do not poll");
        for limit in 1..=total {
            let mut k = Kernel::new(&KernelOptions::default());
            k.set_cancel_token(CancelToken::after_polls(limit));
            let stopped = blend.toe_laws(&k, [4.0; 2], &[], ends);
            assert!(
                stopped.as_ref().is_err_and(SolidError::is_cancelled),
                "poll {limit}: {stopped:?}"
            );
        }
    }
}

/// The most times [`FootBlend::prove_work`] halves a piece to prove a foot over it.
const PROOF_HALVINGS: usize = 4;

/// The longest piece [`FootBlend::side_work`] cuts for a foot's proof, as a share of
/// the smaller leg (the root's travel over it).
const PIECE_OF_LEG: f64 = 0.125;

/// The least share of the weld's legs a shaped end's zone is proved at
/// ([`LegLaw::proved`]): nearer the tip the feet close on the root, and the pieces (a share
/// of the leg) on nothing.
const PROOF_LEG_SHARE: f64 = 0.25;

/// The most pieces [`FootBlend::side_work`] cuts one stretch between two stations into.
const MAX_PIECES: f64 = 1024.0;

/// The most times [`FootBlend::prove_rise`] halves a piece of the joint to prove the rise's
/// sign over it: its first pieces are the segment's own stretches, far longer than a foot's
/// (which are a share of the leg), and a halving costs two enclosures of a normal. Ten take
/// a piece to a thousandth of its length. Chosen, not derived.
const RISE_HALVINGS: usize = 10;

/// The first of [`FootBlend::prove_chain`]'s steps up the leg ends at this share of it: one
/// eighth, as a piece is of the leg along the joint ([`PIECE_OF_LEG`]).
const CHAIN_FIRST: f64 = 0.125;

/// Each of [`FootBlend::prove_chain`]'s further steps ends this many times as far from the
/// root as it starts: a step of one quarter of its distance. Over a step the distance from the
/// root (`|w|`, which `G₂` sets) changes by that share, and the box's centred form spreads its
/// rate in `ρ` by it; steps of an equal share of the leg would spread it by a half next to
/// the first, where Krawczyk's test fails (by the quarter, 10 steps up the leg).
const CHAIN_GROWTH: f64 = 1.25;

/// How far from the root [`FootBlend::prove_chain`] starts, in bounds on the gap between the
/// support's point on the root's path and the root: there the gap moves the branch's direction
/// by at most one part in this many (the root itself is known no closer than that gap).
const ROOT_GAP: f64 = 64.0;

/// The most Krawczyk steps one of [`FootBlend::prove_chain`]'s boxes gets: twice
/// `geom::krawczyk`'s, as it widens one unknown at a time.
const CHAIN_KRAWCZYK_STEPS: usize = 16;

/// The most cells [`FootBlend::reach_below`] encloses before it gives up proving that a
/// face's section stays within a leg (chosen: a refusal's cost, not a bound of the method).
const REACH_CELLS: usize = 1 << 16;

/// The smallest cell [`FootBlend::reach_below`] cuts to, as a share of the support's domain
/// in each direction (chosen).
const REACH_SMALLEST: f64 = 1e-6;

/// A support's NURBS form, for the feet's proof: its data, the surface over it (to place a
/// foot on the form, whose parameters differ from an analytic support's own), its natural
/// domain, and its period in u and v where it is periodic.
struct ProofSupport {
    cn: crate::blend::fillet_section::station::Nurbs,
    form: Surface,
    domain: Extent2d,
    period: [Option<f64>; 2],
}

impl ProofSupport {
    /// The form of `surface`, or `None` where it has none (the proof is then not made).
    fn of(k: &Kernel, surface: &Surface) -> Result<Option<Self>> { panic!("not supported in this build (Molding)") }

    /// The parameters of `point` (on the support) on the form, near `near`.
    fn place(&self, k: &Kernel, point: Point3, near: Option<Point2>) -> Result<Option<Point2>> {
        dropped(k, &self.form, &self.domain, point, near)
    }

    /// `uv` moved by whole periods to the side of a seam that `near` is on.
    fn unwrapped(&self, uv: Point2, near: Point2) -> Point2 { panic!("not supported in this build (Molding)") }

    /// The form's partials to order `lk` over the box `x`, enclosed: the box cut at the knot
    /// lines inside the knots' range, each part on its own polynomial piece
    /// (`nurbs_partials_over_piece`), and the hull. Past the range, in a periodic direction
    /// the box is moved by whole periods into it and, where it runs across the seam, cut
    /// there (the surface is the same on both sides); in another direction the part past the
    /// range is on the end piece continued (`station::Nurbs`: a plane goes on as the plane),
    /// where the station's Newton found its foot too. The form is continuous across its inner
    /// knot lines, which order 1 needs for the mean-value form (`geom::krawczyk`). `None`
    /// where the box spans a period or a piece's enclosure fails.
    fn partials(
        &self,
        x: [Ivl; 2],
        lk: usize,
    ) -> Result<Option<crate::blend::fillet_section::station::Partials<Ivl>>> { panic!("not supported in this build (Molding)") }
}

/// `w`, its rate `w′` along the path, `S_u` and `S_v`, and `w` at the piece's middle, as
/// [`FootBlend::prove_piece`] encloses them over a piece.
type Centred = (
    crate::blend::fillet_section::series::V3<Ivl>,
    crate::blend::fillet_section::series::V3<Ivl>,
    crate::blend::fillet_section::series::V3<Ivl>,
    crate::blend::fillet_section::series::V3<Ivl>,
    crate::blend::fillet_section::series::V3<Ivl>,
);

/// `a . b` in intervals.
fn idot(
    a: crate::blend::fillet_section::series::V3<Ivl>,
    b: crate::blend::fillet_section::series::V3<Ivl>,
) -> Ivl {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// `a - b` in intervals.
fn isub(
    a: crate::blend::fillet_section::series::V3<Ivl>,
    b: crate::blend::fillet_section::series::V3<Ivl>,
) -> crate::blend::fillet_section::series::V3<Ivl> { panic!("not supported in this build (Molding)") }

/// `a × b` in intervals.
fn icross(
    a: crate::blend::fillet_section::series::V3<Ivl>,
    b: crate::blend::fillet_section::series::V3<Ivl>,
) -> crate::blend::fillet_section::series::V3<Ivl> { panic!("not supported in this build (Molding)") }

/// A Taylor model in the leader's parameter over a part of a piece
/// ([`crate::blend::fillet_section::taylor_model`]), as the fillet's feet take them.
type Ft = crate::blend::fillet_section::feet_tm::Ft;

/// A vector of [`Ft`]s.
type Ft3 = crate::blend::fillet_section::series::V3<Ft>;

/// `a - b` of vectors of models.
fn ft_sub(a: &Ft3, b: &Ft3) -> Ft3 { panic!("not supported in this build (Molding)") }

/// `a . b` of vectors of models.
fn ft_dot(a: &Ft3, b: &Ft3) -> Ft {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// `a × b` of vectors of models.
fn ft_cross(a: &Ft3, b: &Ft3) -> Ft3 { panic!("not supported in this build (Molding)") }

/// The polynomial pieces of a form's direction that the interval `x` of its parameter
/// reaches, each with the whole periods that move `x` onto it: the spans of `knots` (degree
/// `p`, `n` control points) that meet `x`, widened by a thousand-millionth of the knots'
/// range for the rounding of the comparisons. In a periodic direction `x` is moved into the
/// range and cut at the seam; in another the end spans go on past the range (the form is
/// its end piece continued there). `None` where `x` is not finite or spans a period.
fn cells(
    x: Ivl,
    knots: &[f64],
    p: usize,
    n: usize,
    period: Option<f64>,
) -> Option<Vec<(f64, usize)>> { panic!("not supported in this build (Molding)") }

/// One support's side of [`least_bound`]: its form's data, its periods in u and v, and its
/// leg.
struct BoundSide<'a> {
    cn: &'a crate::blend::fillet_section::station::Nurbs,
    period: [Option<f64>; 2],
    leg: f64,
}

/// A piece of the joint for [`least_bound`]: the leader's parameters `from..to` and each
/// foot's path, proved over it ([`FootBlend::prove_piece`]).
struct BoundPiece {
    from: f64,
    to: f64,
    paths: [PiecePath; 2],
}

/// The steps of Newton's method [`foot_on_cell`] takes for the path's polynomial.
const TUBE_POLISH: usize = 3;

/// The steps of Krawczyk's operator [`foot_on_cell`] narrows the path's tube by.
const TUBE_STEPS: usize = 3;

/// One support's foot over a part of a proved piece, on one polynomial piece `cell` of its
/// form (in u and in v: the whole periods to it and its span, [`cells`]): the foot and the
/// form's normal `S_u × S_v` at it as Taylor models in the leader's parameter over the
/// part, valid for every parameter of the part at which the foot lies on that piece
/// (continued, the piece is not the form elsewhere). Empty where the foot lies on it at no
/// parameter of the part; `None` where nothing is enclosed.
///
/// The piece's proof holds the foot within `held` of the straight path `line` at every
/// parameter. On the cell the foot is a root of the cell's own equations, `w·e' = 0` and
/// `|w|² = z²` with `w = S - e`, smooth there. A polynomial `P` near that root's path is
/// taken by `polish` of Newton's steps from the line (on the models' middles: any polynomial
/// would do, and with no step it is the line; [`TUBE_POLISH`] in use).
/// Then, with `Y` the Jacobian's inverse at the part's middle and `R` a box with the foot in
/// `P + R`: by the mean value `x - P = -Y G(P) + (I - Y J)(x - P)` for a root `x`, `J` the
/// Jacobian somewhere between `P` and `x`, so the foot is in `P + (D + C R)`, `D` the range
/// of `-Y G(P)` over the part and `C` that of `I - Y J` over the part and the box `R` with 0
/// (`P` itself need not be in `P + R`, and the mean value's point lies between the two),
/// both from models along `P` (the form's partials by
/// [`crate::blend::fillet_section::feet_tm::nurbs_partials_tm`], which keeps what moves
/// together along the joint together). `R` starts as the proved box about the line and is
/// narrowed so [`TUBE_STEPS`] times; a step that leaves nothing shows the cell has no root
/// there. No existence is claimed here: the piece's proof gives it.
fn foot_on_cell(
    side: &BoundSide<'_>,
    cell: [(f64, usize); 2],
    line: [Ft; 2],
    held: [Ivl; 2],
    e: &Ft3,
    e1: &Ft3,
    polish: usize,
) -> Result<Option<Vec<(Ft3, Ft3)>>> { panic!("not supported in this build (Molding)") }

/// The bound on the sagitta an enclosure is asked for ([`toe_bound_over`]), `c` the chord
/// and `beta` the angle at a foot between the chord and the face's direction towards the root.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ArcBound {
    /// A concave arc's: `(c / 2) tan(beta / 2)`.
    Concave,
    /// The planar bead's convex bound, `(c / 2) tan((pi - beta) / 2)`: the arc may lean back
    /// over the face past its toe. On a straight edge between two planes only.
    Lean,
    /// A convex arc's overhang bound, `(c / 2) tan((pi / 2 - beta) / 2)`: the arc leaves the
    /// toe on the root's side of the face's normal there. Not above 0 where the toe is square
    /// or obtuse.
    Overhang,
}

/// A lower end, over a part, of the bound `arc` on `|sagitta|` at the foot `foot`
/// ([`ArcBound`]), and an upper end of it at the part's middle (`other` the other foot,
/// `normal` its support's normal at the foot, `root` and `tangent` the leader's point and
/// derivative, all models over the part), with `cos(beta)` the chord's cosine to the face's
/// direction towards the root in the station's plane, `tan²(beta / 2) = (1 - cos) / (1 +
/// cos)` and `tan((pi / 2 - beta) / 2) = (1 - tan(beta / 2)) / (1 + tan(beta / 2))`. `None`
/// where that direction's side or the result is not enclosed. An overhang bound's lower end
/// is not above 0 where the toe is square or obtuse somewhere on the part.
///
/// A concave arc, and a convex one at its overhang bound, is bounded so only where the other
/// foot lies off the support's tangent plane at the foot, on the bead's side of it
/// ([`FootBlend::arc_unproved`], which reads that at the check stations, on a plane too):
/// here the chord's product with `normal` is enclosed away from 0 over the part, or the part
/// is not enclosed. The parts of a span cover it and each holds its ends, so the other foot
/// crosses no tangent plane between two check stations and lies on the side it lies on at
/// them, the bead's.
fn toe_bound_over(
    foot: &Ft3,
    other: &Ft3,
    normal: &Ft3,
    root: &Ft3,
    tangent: &Ft3,
    arc: ArcBound,
) -> Option<(f64, f64)> { panic!("not supported in this build (Molding)") }

/// [`least_bound`] over the part `from..to` of `piece`: a lower end of the bound over the
/// part, and an upper end of the bound at some parameter of it (infinite where none is
/// known). `None` where it is not enclosed.
///
/// The leader and each foot are Taylor models over the part, which lies on one polynomial
/// piece of the leader (a part across one of its knots is not enclosed). Where a foot's box
/// reaches more than one polynomial piece of its form (a knot line), it is enclosed on each
/// ([`foot_on_cell`]), each enclosure valid where the foot lies on that piece, and the
/// lower end is the least over them: nothing is assumed of the form across the line.
fn part_bound(
    piece: &BoundPiece,
    sides: &[BoundSide<'_>; 2],
    leader: &crate::blend::fillet_section::certificate::NurbsCurve,
    from: f64,
    to: f64,
    arc: ArcBound,
) -> Result<Option<(f64, f64)>> { panic!("not supported in this build (Molding)") }

/// A lower end of the bound on `|sagitta|` over the pieces `pieces` of a joint, and the middle
/// of the part it was found on. Each piece is cut at the leader's knots inside it and its
/// bound enclosed over each part ([`part_bound`]). A part's upper end is the bound at its
/// middle, so no less than the least bound; it is known only where each foot lies on one
/// polynomial piece of its form there. A part whose lower end is further than [`BOUND_SHARE`]
/// below the least upper end found is halved and enclosed again: only the parts near the
/// least bound are cut fine, and where an upper end is known and no limit runs out the lower
/// end is within that share of the least bound. Where none is known (a foot along a knot
/// line of its form) nothing is halved for closeness, and the lower end is as far below as
/// the parts' enclosures are wide. A part is halved [`BOUND_HALVINGS`] times at most, and no
/// more once [`BOUND_PARTS`] parts a piece are enclosed; the lower end is then further below,
/// and still one. A half that is not enclosed keeps the lower end of the part it was cut
/// from, which holds over it. A part never enclosed is halved too; `Err` with the reason
/// where one still is not after the halvings, or there is no piece.
fn least_bound(
    pieces: &[BoundPiece],
    sides: &[BoundSide<'_>; 2],
    leader: &crate::blend::fillet_section::certificate::NurbsCurve,
    arc: ArcBound,
    poll: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<(f64, f64), &'static str>> { panic!("not supported in this build (Molding)") }

/// How close below the least bound over a joint [`least_bound`] comes, as a share of it,
/// where it knows the bound at some parameter and no limit runs out.
const BOUND_SHARE: f64 = 1e-4;

/// The most times [`least_bound`] halves a part of a piece.
const BOUND_HALVINGS: usize = 12;

/// The most parts [`least_bound`] encloses before it stops halving those that are enclosed,
/// for each piece of the joint (a joint takes a few a piece).
const BOUND_PARTS: usize = 16;

/// The path a foot's piece is proved about ([`FootBlend::prove_piece`]): `x(t) = mid + slope
/// (t − t̃) + δ` on the support's form, `t̃` the piece's middle, and the box of `δ` Krawczyk's
/// test ran on, in which the foot is the only point for every `t` of the piece.
#[derive(Debug, Clone, Copy)]
struct PiecePath {
    mid: [f64; 2],
    slope: [f64; 2],
    region: [Ivl; 2],
    /// The box of `δ` the test proved the foot in for every `t` of the piece (inside
    /// `region`, and far narrower).
    held: [Ivl; 2],
}

/// Krawczyk's test about `mid` (`geom::krawczyk`'s operator), its preconditioner the
/// Jacobian's middle there inverted: the box proved to hold a root, and the box it is the
/// only one in. The first box is `geom::krawczyk`'s (twice Newton's step about `mid`); a box
/// not proved is widened only in the unknowns whose operator leaves it, so an unknown that is
/// already held is not widened with the others: near the root the chain's two unknowns are
/// known to very different widths (along the joint to the gap's share, across it to its
/// square), and the uniform widening of `geom::krawczyk` grows the first without end.
///
/// # Errors
///
/// Those of `value` and `jacobian`.
fn krawczyk_about(
    mid: [f64; 2],
    value: &dyn Fn([Ivl; 2]) -> Result<Option<[Ivl; 2]>>,
    jacobian: &dyn Fn([Ivl; 2]) -> Result<Option<[[Ivl; 2]; 2]>>,
) -> Result<Option<([Ivl; 2], [Ivl; 2])>> { panic!("not supported in this build (Molding)") }

/// A proved piece of a foot ([`FootBlend::prove_piece`]): the box of its parameters on the
/// support's form over the whole piece, `w = S − e` there in its centred form, and the path
/// it was proved about.
type ProvedPiece = (
    [Ivl; 2],
    crate::blend::fillet_section::series::V3<Ivl>,
    PiecePath,
);

/// What [`FootBlend::prove_feet`] proved over a segment, each side's own counted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct FeetProof {
    /// The pieces the feet were proved over: each side's own pieces, added (a side whose
    /// support has no NURBS form is not proved and has none).
    pub pieces: usize,
    /// The halvings they took.
    pub halvings: usize,
    /// The chains from the root to the toe proved (`FootBlend::prove_chain`): one per piece.
    pub chains: usize,
    /// The stations the two sides' proofs started from, and the middles of the pieces they
    /// halved.
    pub stations: usize,
}

/// A piece of the leader one side's foot is proved over ([`FootBlend::prove_work`]), `from`
/// to `to`, and the path it is proved about: the foot's place on the support's form for
/// every parameter of the piece.
#[derive(Debug, Clone, Copy)]
struct SidePiece {
    from: f64,
    to: f64,
    path: PiecePath,
}

/// What [`FootBlend::prove_side`] proved of one side over a segment: its pieces in order
/// along the leader, the halvings they took, and the stations it started from with the
/// middles of the pieces halved.
#[derive(Debug, Clone, Default)]
struct SideProof {
    pieces: Vec<SidePiece>,
    halvings: usize,
    stations: usize,
}

/// What `FootBlend::prove_segment` proved over a segment: the counts
/// ([`FootBlend::prove_feet`] gives them), and each side's proved pieces in order along the
/// leader (none for a side whose support has no form).
#[derive(Debug, Clone, Default)]
struct SegmentProof {
    counts: FeetProof,
    sides: [Vec<SidePiece>; 2],
}

/// What a station of a segment's net solves its feet from: the supports' forms
/// ([`FootBlend::proof_forms`]) and each side's proved pieces ([`SegmentProof`]).
type ProvedFeet<'a> = (&'a [Option<ProofSupport>; 2], &'a [Vec<SidePiece>; 2]);

/// Why one side's feet are not proved over a segment ([`FootBlend::prove_side`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum SideMiss {
    /// One of the side's own stations is not made: where and why.
    Foot { t: f64, kind: MissKind },
    /// A piece stays unproved after its halvings. `graze` is the end of that piece at which
    /// the foot's equations are near singular, where one is (the leg's circle grazes the
    /// face's section there: the two toes on it meet).
    Unproved {
        halvings: usize,
        stations: usize,
        graze: Option<f64>,
    },
}

/// One side's pieces still to prove over a segment ([`FootBlend::side_work`]): each with its
/// two ends' stations and the times it was halved, the last of the list the first along the
/// leader; and the stations the side started from.
type SideWork = (Vec<(FootStation, FootStation, usize)>, usize);

impl FootBlend {
    /// Proves the feet at the legs `legs` over the segment `segment` of the leader (a piece
    /// the bead is built in, [`FootBlend::segments_of`]): each side on its own
    /// ([`FootBlend::prove_side`]), then the corner's rise ([`FootBlend::prove_rise`]). The
    /// proof is the definition's, not the net's: it reads the blend, the legs and the
    /// segment and nothing else (not the net's stations, its tolerance or the sagitta), so
    /// the build, a size's search ([`FootBlend::leg_fit`], [`FootBlend::sagitta_that_fits`])
    /// and a record's rebuild ([`FootBlendDefinition::rebuild`]) run the same proof on the
    /// same segment and agree on it.
    ///
    /// # Errors
    ///
    /// Native invalid input for a leg that is not finite and positive, and where the rise is
    /// proved of two signs (an outside or a tangent stretch of the edge). For a side not
    /// proved: the refusal of a station of its own that is not made (no toe at the leg, with
    /// a leg proved on that side or with no size; a Newton that does not converge; a
    /// defect); where a piece stays unproved after its halvings, no toe at the leg in the
    /// same way where the foot's equations are near singular at an end of the piece, else
    /// [`BlendFailure::NotCertified`]. [`BlendFailure::NotCertified`] too where the rise's
    /// sign is not decided over a piece of the joint. Those of the evaluations.
    pub fn prove_feet(&self, k: &Kernel, legs: [f64; 2], segment: [f64; 2]) -> Result<FeetProof> {
        Ok(self.prove_segment(k, legs, segment)?.counts)
    }

    /// [`FootBlend::prove_feet`], with each side's proved pieces: a segment's net solves its
    /// stations' feet from them ([`FootBlend::piece_foot`]).
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::prove_feet`].
    fn prove_segment(&self, k: &Kernel, legs: [f64; 2], segment: [f64; 2]) -> Result<SegmentProof> {
        self.prove_law(k, LegLaw::whole(legs), segment)
    }

    /// [`FootBlend::prove_segment`] under the leg law `law`: the weld's legs, or in a shaped
    /// end's zone the legs falling to the tip. A zone's feet are proved over the part of it
    /// [`LegLaw::proved`] gives, each piece's leg enclosed between its ends' (the law is
    /// monotone along a zone, so the test holds for every leg between), and without the
    /// chains from the root (the leg changes over a piece: the feet alone are proved); the
    /// rise is proved over all of the zone. With the weld's legs it is
    /// [`FootBlend::prove_segment`] itself.
    ///
    /// # Errors
    ///
    /// Those of [`FootBlend::prove_feet`].
    fn prove_law(&self, k: &Kernel, law: LegLaw, segment: [f64; 2]) -> Result<SegmentProof> { panic!("not supported in this build (Molding)") }

    /// The refusal of support `i`'s feet not proved over `segment` for `miss`.
    fn side_refusal(
        &self,
        k: &Kernel,
        i: usize,
        miss: SideMiss,
        segment: [f64; 2],
        law: LegLaw,
    ) -> Result<SolidError> { panic!("not supported in this build (Molding)") }

    /// Proves support `i`'s feet at the legs `legs` over the segment `segment`, on its own:
    /// its stations and pieces ([`FootBlend::side_pieces`]), then the proof of each piece
    /// ([`FootBlend::prove_work`]). Nothing of the other side is made or read but its leg, as
    /// a length (the pieces are a share of the smaller leg), so this side's verdict does not
    /// turn on the other's; and it builds no refusal, so a leg's search can ask it at every
    /// trial ([`FootBlend::leg_fit`]). What it reads is the segment, the side and the legs
    /// alone: run again with the same three it gives the same answer, which is how the
    /// build ([`FootBlend::prove_feet`]) and a size's search agree.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn prove_side(
        &self,
        k: &Kernel,
        i: usize,
        legs: [f64; 2],
        segment: [f64; 2],
    ) -> Result<std::result::Result<SideProof, SideMiss>> { panic!("not supported in this build (Molding)") }

    /// Support `i`'s stations at its leg of `legs` at the segment's
    /// [`FootBlend::proof_stations`] (each from the one before, [`FootBlend::side_station`]),
    /// and its pieces between them ([`FootBlend::side_work`]); or the station of its own
    /// that is not made.
    ///
    /// # Errors
    ///
    /// Those of the evaluations.
    fn side_pieces(
        &self,
        k: &Kernel,
        i: usize,
        law: LegLaw,
        segment: [f64; 2],
    ) -> Result<std::result::Result<SideWork, SideMiss>> { panic!("not supported in this build (Molding)") }

    /// Support `i`'s pieces between its stations `solved` (consecutive, in order along the
    /// leader, side `i`'s of each solved at its leg of `legs`): each stretch between two
    /// stations cut into pieces no longer than a share of the smaller leg ([`PIECE_OF_LEG`]:
    /// over a piece the toe moves along the joint as the root does, and the box encloses the
    /// two apart, so the Jacobian's spread grows with the piece's length over the leg). The
    /// pieces' ends are side `i`'s own stations; one that is not made is the miss.
    ///
    /// # Errors
    ///
    /// Native invalid input for a leg that is not finite and positive; those of the
    /// evaluations.
    fn side_work(
        &self,
        k: &Kernel,
        i: usize,
        law: LegLaw,
        solved: &[FootStation],
    ) -> Result<std::result::Result<SideWork, SideMiss>> { panic!("not supported in this build (Molding)") }

    /// Proves support `i`'s feet over its pieces `work` ([`FootBlend::side_work`]) at its leg
    /// of `legs`: over each piece `T` of the leader, Krawczyk's test (`geom::krawczyk`) on the
    /// foot's equations `G₁ = (S − e(t))·e′(t)`, `G₂ = |S − e(t)|² − z²` with `t` ranging over
    /// all of `T`, in a box about the piece's two ends' feet on the support's NURBS form
    /// ([`FootBlend::prove_piece`]). A pass proves, for every `t` in `T`, one foot in the box
    /// and no other: the continuation of the ends' feet. Then the chain from the root to
    /// that foot ([`FootBlend::prove_chain`]): the foot is on the branch of the support's
    /// section that leaves the root along the face. A piece not proved is halved, at most
    /// [`PROOF_HALVINGS`] times, its middle a station of side `i`'s own. A support with no
    /// NURBS form is not proved on (no pieces).
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn prove_work(
        &self,
        k: &Kernel,
        i: usize,
        law: LegLaw,
        work: SideWork,
    ) -> Result<std::result::Result<SideProof, SideMiss>> { panic!("not supported in this build (Molding)") }

    /// The leader's parameter of the end of the piece from `a` to `b` (side `i`'s stations)
    /// at which that side's foot equations are near singular, where one is: the leg's circle
    /// grazes the face's section there, and the two toes on it meet.
    ///
    /// # Errors
    ///
    /// Those of the evaluations.
    fn graze(&self, k: &Kernel, i: usize, a: &FootStation, b: &FootStation) -> Result<Option<f64>> { panic!("not supported in this build (Molding)") }

    /// Proves that the corner's rise keeps one sign over the segment `segment`: `(n₁ ×
    /// n₂)·e′` not 0 and of the same sign on every piece, `nᵢ` the supports' normals over the
    /// root's path ([`FootBlend::root_normal_over`]) and `e′` the leader's rate over the
    /// piece. So the corner stays an inside corner between the stations
    /// [`FootBlend::of_edge`] reads it at. It is the pair's, not a side's, and the joint's
    /// alone: its pieces are the stretches between the segment's
    /// [`FootBlend::proof_stations`], each halved where the sign is not decided (at most
    /// [`RISE_HALVINGS`] times), and no leg enters it. It is not part of a side's proof
    /// ([`FootBlend::prove_side`]), so it cannot move a leg's fit. Where a support has no
    /// NURBS form the rise is not proved.
    ///
    /// # Errors
    ///
    /// Native invalid input where the rise is proved of two signs (an outside or a tangent
    /// stretch of the edge); [`BlendFailure::NotCertified`], with no size, where its sign is
    /// not decided over a piece after the halvings; those of the evaluations.
    fn prove_rise(&self, k: &Kernel, segment: [f64; 2]) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The normal `S_u × S_v` of `support`'s form (in the form's own sense), enclosed over
    /// the root's place on the form for every parameter of the leader's piece `lo..hi`: over
    /// the box [`FootBlend::root_box`] proves the root in. `None` where that box is not
    /// proved or the form's partials are not enclosed over it.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn root_normal_over(
        &self,
        k: &Kernel,
        support: &ProofSupport,
        leader: &crate::blend::fillet_section::certificate::NurbsCurve,
        lo: f64,
        hi: f64,
    ) -> Result<Option<crate::blend::fillet_section::series::V3<Ivl>>> { panic!("not supported in this build (Molding)") }

    /// The box of `support`'s form that holds the root's place on it for every parameter of
    /// the leader's piece `piece`, proved: Krawczyk's test as [`FootBlend::prove_piece`] runs
    /// it for a foot, about the straight path between the two ends' roots (`ends`) placed on
    /// the form, `x(t) = x̃ + s (t − t̃) + δ`, on the equations `w·a = 0`, `w·b = 0` with
    /// `w = S(x(t)) − e(t)` in its centred form and `a`, `b` the form's two partials at the
    /// path's middle, held fixed. A pass proves, for every `t` of the piece, one point of the
    /// form in the box, and no other, at which `S − e(t)` is square to `a` and `b`: the root
    /// itself where the leader lies on the form, and its foot on the form where it lies off
    /// it by the edge's tolerance. The box is that path's plus the correction's: the line
    /// between the ends' roots alone does not hold a root that curves between them on the
    /// form. `None` where a root does not drop onto the form or the test does not pass.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    fn root_box(
        k: &Kernel,
        support: &ProofSupport,
        leader: &crate::blend::fillet_section::certificate::NurbsCurve,
        ends: [Point3; 2],
        piece: [f64; 2],
    ) -> Result<Option<[Ivl; 2]>> { panic!("not supported in this build (Molding)") }

    /// Krawczyk's test for one support's foot over a piece `[ta, tb]` of the leader, `fa` and
    /// `fb` the feet at its ends and `z` the leg (an interval where a leg law changes it over
    /// the piece: the test then holds for every leg in it). The foot is taken as the straight path
    /// between the ends' feet on the support's form plus a correction `δ`, `x(t) = x̃ + s (t −
    /// t̃) + δ` about the middle `t̃`, and `w(t) = S(x(t)) − e(t)` is enclosed in its centred
    /// form `w(t̃) + w′(X, T) (t − t̃)`, `w′ = S_u s_u + S_v s_v − e′`: the root and the toe move
    /// together, and the centred form keeps them together (enclosed apart, the toe's travel
    /// along the joint would enter the Jacobian at its full size). The unknowns are `δ`, about
    /// 0; the equations `G₁ = w·e′`, `G₂ = |w|² − z²` hold for every `t` in the piece.
    /// Proved, the box of the foot's parameters on the form over the whole piece (the path
    /// plus the correction's box) and `w` over it in its centred form (narrow: the root's
    /// and the toe's travel along the joint cancel in it); `None` where it is not proved.
    #[allow(clippy::too_many_arguments)]
    fn prove_piece(
        k: &Kernel,
        support: &ProofSupport,
        leader: &crate::blend::fillet_section::certificate::NurbsCurve,
        ta: f64,
        tb: f64,
        z: Ivl,
        fa: Point3,
        fb: Point3,
        guess: &mut Option<Point2>,
    ) -> Result<Option<ProvedPiece>> { panic!("not supported in this build (Molding)") }

    /// The chain from the root to support `i`'s foot over the piece from `a` to `b`, the foot
    /// proved about `foot` ([`FootBlend::prove_piece`]) at the leg `z`: for every `t` of the
    /// piece, the points of the support's section in the station's plane at each distance
    /// `ρ` from the root, `ρ` from near the root to `z`, are one branch, one point at each
    /// `ρ`, that leaves the root along the face (on the side `sides[i]` names) and ends in the
    /// foot. So the foot is the first point of that branch at the leg: the toe a leg gauge
    /// finds, not a point of the section that curves back, or of another sheet of it.
    ///
    /// The leg is climbed in steps from [`CHAIN_FIRST`] of it, each [`CHAIN_GROWTH`] times as
    /// far from the root as the one before, each a box ([`FootBlend::prove_box`]:
    /// Krawczyk's test with `t` over the piece and `ρ` over the step), the last about the
    /// foot's own path. Below the first step, where the equations' two rows meet at the root
    /// (`|S − e|² = ρ²` loses its rank), the points are taken as `x = r(t) + ρ y` about the
    /// root's path `r(t)` on the form (the stations' roots on it, joined), and the test runs on
    /// `y` with the equations divided by `ρ` and `ρ²` (`W = (S(x) − e)/ρ`: `W·e′ = 0`,
    /// `|W|² = 1`), from `ρ` = [`ROOT_GAP`] times the bound on the gap `S(r(t)) − e(t)` (the
    /// root itself is known no closer). There `W` leaves along the face: `W·b > 0`, `b` the
    /// face's side times `n × e′`. Where two boxes meet, the branch's point at the piece's
    /// middle `t̃` is proved to rounding (a box of no extent in `t` and `ρ`) and lies strictly
    /// inside the regions of both, each of which holds one root only; the toe's lies so in the
    /// last box's and in the foot's own. Each box's root is continuous in `t` and `ρ` (its
    /// Jacobian is regular over its region), so the boxes' roots are one branch over all of
    /// the piece.
    ///
    /// `Some(n)` where it is proved, `n` the form's normal `S_u × S_v` over the root's path
    /// in its own sense (the first step reads it; the corner's rise encloses its own,
    /// [`FootBlend::prove_rise`]); `None` where any of it is not proved. With `cover`, each
    /// box's points of the branch are enclosed and added to it (the form over the box's
    /// region of the parameters, at the box's `t` and `ρ`), with how near the root the first
    /// reaches ([`StripCover`]).
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    #[allow(clippy::too_many_arguments)]
    fn prove_chain(
        &self,
        k: &Kernel,
        support: &ProofSupport,
        leader: &crate::blend::fillet_section::certificate::NurbsCurve,
        i: usize,
        a: &FootStation,
        b: &FootStation,
        z: f64,
        foot: PiecePath,
        mut cover: Option<&mut StripCover>,
    ) -> Result<Option<crate::blend::fillet_section::series::V3<Ivl>>> { panic!("not supported in this build (Molding)") }

    /// Krawczyk's test for a support's points at the distances `r` from the root over the
    /// piece `t` of the leader: the point of the support in the plane square to the leader
    /// through `e(t)` at the distance `ρ` from it, for every `t` in `t` and `ρ` in `r`, about
    /// the path `x(t, ρ) = mid + along (t − tm) + out (ρ − rm) + δ` on the form
    /// ([`FootBlend::prove_piece`]'s test with the distance a range too, its equations
    /// centred in both: `G₁ = w·e′`, `G₂ = |w|² − ρ²`, their rates in `ρ` `w_ρ·e′` and
    /// `2 w·w_ρ − 2ρ`, `w_ρ = S_u out_u + S_v out_v`). Proved, Krawczyk's box of `δ` (one point
    /// in it for every `t` and `ρ`) and the box the test ran on (that point the only one in
    /// it); `None` where it is not proved.
    ///
    /// # Errors
    ///
    /// Those of the evaluations and the enclosures.
    #[allow(clippy::too_many_arguments)]
    fn prove_box(
        support: &ProofSupport,
        leader: &crate::blend::fillet_section::certificate::NurbsCurve,
        t: [f64; 2],
        tm: f64,
        r: [f64; 2],
        rm: f64,
        mid: [f64; 2],
        along: [f64; 2],
        out: [f64; 2],
    ) -> Result<Option<([Ivl; 2], [Ivl; 2])>> { panic!("not supported in this build (Molding)") }
}

/// The highest power of the leader's parameter [`FootBlend::feet_series`] encloses: the cubic
/// Hermite remainder of a section's rows over a piece takes their fourth derivative.
pub const FEET_SERIES_ORDER: usize = 4;

/// A foot's Taylor coefficients in the leader's parameter, `a_k = a⁽ᵏ⁾ / k!` for
/// `k <= FEET_SERIES_ORDER`, each enclosed over a piece.
pub type FootSeries = [crate::blend::fillet_section::series::V3<Ivl>; FEET_SERIES_ORDER + 1];

impl FootBlend {
    /// Each foot's Taylor coefficients in the leader's parameter `t` ([`FootSeries`]) for
    /// every `t` in `[ta, tb]`, with the legs `legs`: the span cut into pieces as
    /// [`FootBlend::prove_side`] cuts it (no longer than a share of the smaller leg, a piece
    /// not proved halved), each piece's feet proved, then the coefficients of the foot's
    /// parameters solved order by order from the foot's equations as series (`G₁ = w·e′`,
    /// `G₂ = |w|² − z²`, `w = S(x(t)) − e(t)`), each in intervals over the piece's box, the
    /// foot's point composed from them, and the pieces' enclosures hulled. `None` where a
    /// piece stays unproved, the span runs across a knot of the leader, a foot's box across
    /// a knot line of a support that is not analytic (its form is only as smooth as its knots
    /// allow there), or the equations' linear part is not proved invertible over a box. Feet
    /// on a support with no NURBS form are not enclosed (`None` too).
    ///
    /// # Errors
    ///
    /// Native invalid input for a leg that is not finite and positive; those of the
    /// evaluations and the enclosures.
    pub fn feet_series(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        ta: f64,
        tb: f64,
    ) -> Result<Option<[FootSeries; 2]>> { panic!("not supported in this build (Molding)") }
}

/// The share of a span [`FootBlend::chord_net`] reads each end's rate over (one-sided: a
/// station on a knot of the leader ends two spans whose rates differ).
const RATE_PIECE: f64 = 1e-6;

/// The rounding [`FootBlend::chord_net`] adds to its bound, relative to `1 +` the net's
/// largest coordinate: the control points' few operations and the net's evaluation, far
/// below it (definitions-and-certificates.md §4.4's floors are about `1e-10` at part scale).
const NET_ROUNDING: f64 = 1e-10;

/// `|v|` over an enclosure: the root of the sum of its components' largest squares.
fn ivl_norm(v: crate::blend::fillet_section::series::V3<Ivl>) -> f64 { panic!("not supported in this build (Molding)") }

/// The middle of an enclosure, and its largest distance from it.
fn ivl_mid(v: crate::blend::fillet_section::series::V3<Ivl>) -> (Vec3, f64) { panic!("not supported in this build (Molding)") }

/// The distance of `p` from an enclosure: 0 inside it.
fn ivl_gap(v: crate::blend::fillet_section::series::V3<Ivl>, p: Point3) -> f64 { panic!("not supported in this build (Molding)") }

/// The largest distance of a point from `p` in an enclosure.
fn ivl_off(v: crate::blend::fillet_section::series::V3<Ivl>, p: Point3) -> f64 { panic!("not supported in this build (Molding)") }

/// What [`FootBlend::chord_net`] made: the net, its sides and its bound; or the bound of the
/// first span past the tolerance (the net is not made); or nothing, a span's series not
/// enclosed.
#[allow(clippy::large_enum_variant)] // one made per round of stations, never stored
enum Chord {
    Net(BSplineSurface, [BSplineCurve; 2], f64),
    Over(f64),
    NotEnclosed,
}

impl FootBlend {
    /// The chord's section face certified over the stations `solved` (in order along the
    /// leader, legs `legs`): on each span `[t_i, t_(i+1)]`, length `h`, each side of the net is
    /// the cubic Hermite through the stations' feet with each end's rate, the middle of its
    /// foot's first coefficient over a sliver of the span at that end
    /// ([`FootBlend::feet_series`] over [`RATE_PIECE`] of it); the net is linear across between
    /// its sides, as the chord is between its feet, so it is within the larger side's bound of
    /// the true section. A side's bound on the span is the Hermite remainder `h⁴/384 · max
    /// |a⁗| = h⁴/16 · max |a_4|` (the foot's series over the span) plus the net's distance from
    /// the Hermite of the true feet and rates (at each end the foot's distance from its series'
    /// enclosure plus `h/3` times the rate's distance from its own: the control points move by
    /// those, and the Bernstein basis sums to 1) plus [`NET_ROUNDING`]. The stations sit at
    /// the leader's knots, so no span runs across one. The net (u the leader's parameter,
    /// cubic, each station a knot of multiplicity 3: C1 within a span of the leader, C0 at
    /// its knots; v from foot 1 to foot 2, linear), its two sides, and the bound: the largest
    /// of the spans' ([`Chord::Net`]); the first span's bound past `tol` ([`Chord::Over`]: the
    /// rest are not enclosed); [`Chord::NotEnclosed`] where a span's series are not.
    ///
    /// # Errors
    ///
    /// Those of the series and of the net's construction.
    fn chord_net(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        solved: &[FootStation],
        tol: f64,
    ) -> Result<Chord> { panic!("not supported in this build (Molding)") }
}

/// One row of a section, as series in the leader's parameter about a point `c₀`: its point
/// less `c₀`, times its weight, and its weight.
type RowSeries = (
    crate::blend::fillet_section::series::VSer<Ivl>,
    crate::blend::fillet_section::series::Ser<Ivl>,
);

/// The arc's five rows (`BeadArc::rows`: foot, corner, apex, corner, foot, weights `[1, w, 1,
/// w, 1]`) as series over a piece, from the feet's series `feet` and the leader's
/// derivatives `d` over it (at least to order `FEET_SERIES_ORDER + 1`), about `about`, for
/// the sagitta `sagitta` on the side `side` (`±1`: the sign of `(e′ × c)·(m − e)` there). In
/// their algebraic form, which is `BeadArc`'s: with `c = b − a` and `L = |c|`, the apex is
/// `m + side · h (e′ × c) / |e′ × c|` (`m` the chord's middle), the corners are the apex
/// `∓ c (1/4 + h²/L²)` (where the arc's tangents at its ends meet the one at its apex, at
/// `R tan(φ)` from it, `tan φ = 2|h|/L`), and `w = cos φ = 1/√(1 + 4h²/L²)`. `None` where `L`
/// or `|e′ × c|` is not proved positive.
///
/// # Errors
///
/// Those of the series.
fn arc_rows_series(
    feet: &[FootSeries; 2],
    d: &[crate::blend::fillet_section::series::V3<Ivl>],
    side: f64,
    sagitta: f64,
    about: Point3,
) -> Result<Option<[RowSeries; 5]>> { panic!("not supported in this build (Molding)") }

/// The arc's five rows at one station, as [`arc_rows_series`] makes them (its constant
/// terms), from the feet `fa`, `fb`, the leader's direction `along` and the root `root`; and
/// the side `±1` (`None` where the chord or `along × c` vanishes).
fn arc_rows_at(
    fa: Point3,
    fb: Point3,
    along: Vec3,
    root: Point3,
    sagitta: f64,
) -> Option<([Point3; 5], [f64; 5], f64)> { panic!("not supported in this build (Molding)") }

impl FootBlend {
    /// The arc's section face certified over the stations `solved` (legs `legs`, the sagitta
    /// `sagitta`), as [`FootBlend::chord_net`] certifies the chord's, on its five rows in
    /// homogeneous form about each span's first root `c₀` ([`arc_rows_series`]): each row's
    /// point and weight the cubic Hermite through the stations' rows and their one-sided
    /// rates; on a span, with `E_p` and `E_w` the largest of the rows' point and weight bounds
    /// (each the Hermite remainder `h⁴/16 · max |r_4|`, plus the stations' rows' and rates'
    /// distance from their enclosures), the net is within `(E_p + |S − c₀| E_w) / W` of the
    /// true section, `W` the least weight (the rows' least less `E_w`), `|S − c₀|` the largest
    /// row's reach (the arc lies in its rows' hull), plus [`NET_ROUNDING`]. The net: u cubic
    /// (as the chord's), v the arc's two rational quadratic pieces. [`Chord::Over`] at the
    /// first span past `tol`, or with an infinite bound where a span is too long for its
    /// rows' enclosure (a weight or a length not proved positive): more stations narrow it;
    /// [`Chord::NotEnclosed`] where a span's feet's series are not enclosed or its side is not
    /// decided.
    ///
    /// # Errors
    ///
    /// Those of the series, the leader's derivatives and the net's construction.
    fn arc_net(
        &self,
        k: &Kernel,
        legs: [f64; 2],
        solved: &[FootStation],
        sagitta: f64,
        tol: f64,
    ) -> Result<Chord> { panic!("not supported in this build (Molding)") }
}

/// A foot's [`FootSeries`] over the leader's parameters `t`, `x` a proved box of the foot's
/// parameters on `support`'s form for every `t` there and `w0` an enclosure of `w = S − e`
/// there (the centred one of the piece's proof: `w` over the box would count the toe's and
/// the root's travel twice, and with it the linear part would not be proved invertible): the
/// parameters'
/// coefficients `x_k` (`k >= 1`) solved from `J x_k = −r_k`, `r_k` the equations' `k`th
/// coefficient with `x_k` left 0 and `J` their linear part, enclosed by `x_k ∈ −C r_k +
/// (I − C J) x_k` with `C` the inverse of `J`'s middle and `‖x_k‖ <= ‖C r_k‖ / (1 − q)`,
/// `q = ‖I − C J‖ < 1`; then the foot's point `S(x(t))` composed (`Σ P_ab Δu^a Δv^b / a! b!`
/// over the partials `P` enclosed on the box). Each coefficient holds the true one at every
/// `t` in `t`, the foot there being in the box. `None` where the partials are not enclosed
/// or `q` is not proved below 1.
///
/// # Errors
///
/// Those of the enclosures and the series.
fn foot_series_over(
    support: &ProofSupport,
    leader: &crate::blend::fillet_section::certificate::NurbsCurve,
    t: Ivl,
    x: [Ivl; 2],
    w0: crate::blend::fillet_section::series::V3<Ivl>,
) -> Result<Option<FootSeries>> { panic!("not supported in this build (Molding)") }
