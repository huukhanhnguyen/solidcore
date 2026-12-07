// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The exact class of a round from its supports: the quadric of each face, the spine of the
//! ball's centre, and the implicit surface of the round. The surface layer names it.

use crate::error::blend::BlendFailure;
use crate::error::{Result, SolidError};
use crate::geom::vector2d::Point2;
use crate::kernel::Kernel;
use crate::math::{det, Point3, Vec3, BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQRT};
use crate::nurbs::b_spline_surface::BSplineSurface;
use crate::nurbs::knots::Side;
use crate::surface::cone::Cone;
use crate::surface::sphere::Sphere;
use crate::surface::surface::p2::PLANE_TYPE;
use crate::surface::surface::{Surface, SurfaceKind};
use crate::surface::torus::Torus;

/// The operation this module's failures name.
pub const OP: &str = "blend::fillet_exact";

/// `SmBlendQuadric::Kind`: the natural quadric a surface lies on, or an offset of a
/// cylinder or sphere by its radius collapsed onto its axis (a line) or centre (a point).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum QuadricKind {
    /// `SM_BQ_NONE`: no natural quadric.
    #[default]
    None,
    /// `SM_BQ_PLANE`.
    Plane,
    /// `SM_BQ_SPHERE`.
    Sphere,
    /// `SM_BQ_CYLINDER` (circular).
    Cylinder,
    /// `SM_BQ_CONE` (circular).
    Cone,
    /// `SM_BQ_LINE`: a cylinder moved in by its radius.
    Line,
    /// `SM_BQ_POINT`: a sphere moved in by its radius.
    Point,
    /// Not in the fork (solidcore #2403): a torus, its tube of
    /// radius [`BlendQuadric::tube`] about the circle of radius [`BlendQuadric::radius`] about
    /// the axis. No class of its own: it is read so that its offset by its tube radius is
    /// known as [`QuadricKind::Circle`].
    Torus,
    /// Not in the fork (solidcore #2403): a torus moved in by its tube radius, the circle its
    /// tube is centred on.
    Circle,
}

/// `SmBlendQuadric`: a surface as the natural quadric it lies on, with the surface's own
/// normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlendQuadric {
    /// `m_eKind`.
    pub kind: QuadricKind,
    /// `m_sPoint`: plane, a point on it; sphere, point: the centre; cylinder, line: a point
    /// of the axis; cone: the apex; torus, circle: the centre.
    pub point: Point3,
    /// `m_sDir`: plane: the surface's unit normal; cylinder, line: the unit axis; cone: the
    /// unit axis from the apex into the nappe the surface is on; torus, circle: the unit axis.
    pub dir: Vec3,
    /// `m_dRadius`: sphere, cylinder: the radius; torus, circle: the radius of the circle the
    /// tube is centred on.
    pub radius: f64,
    /// `m_dAngle`: cone: the half-angle in radians, in `(0, pi/2)`.
    pub angle: f64,
    /// `m_dSide`: sphere, cylinder, cone: `+1` when the surface's normal points away from the
    /// centre or axis, `-1` when toward it; torus: from the circle its tube is centred on.
    pub side: f64,
    /// Not in the fork (solidcore #2403): torus, the tube's radius.
    pub tube: f64,
}

impl Default for BlendQuadric {
    fn default() -> Self { panic!("not supported in this build (Molding)") }
}

/// `sm_Across`: the component of `v` square to the unit `dir`.
pub fn across(v: Vec3, dir: Vec3) -> Vec3 {
    v - dir * v.dot(dir)
}

/// `SM_CAST_PTR(SmBSplineSurface, pSurface)`: the B-spline part of the kinds derived from
/// `SmBSplineSurface`, `None` for the others.
fn bspline_part<'a>(k: &Kernel, surface: &'a Surface) -> Result<Option<&'a BSplineSurface>> { panic!("not supported in this build (Molding)") }

/// `pSurface->EvaluatePoint(crUV)` and `EvaluateNormal(crUV, TRUE, TRUE)`.
pub fn point_and_normal(k: &Kernel, surface: &Surface, uv: Point2) -> Result<(Point3, Vec3)> { panic!("not supported in this build (Molding)") }

/// The cone's data (`GetZAxis`, `GetRadius(0)`, `GetRadius(1)`, `IsCylinder`,
/// `GetOrigin`).
struct ConeData {
    z: Vec3,
    r0: f64,
    r1: f64,
    cylinder: bool,
    origin: Point3,
}

impl ConeData {
    fn of(c: &Cone) -> Self { panic!("not supported in this build (Molding)") }
}

/// A torus's data (its placement's origin and Z axis, its major and minor radii).
struct TorusData {
    origin: Point3,
    axis: Vec3,
    major: f64,
    minor: f64,
}

impl TorusData {
    fn of(t: &Torus) -> Self { panic!("not supported in this build (Molding)") }
}

/// `sm_QuadricOfSurface`: the natural quadric of an analytic surface (not an offset
/// surface), oriented by its normal at `uv`, or [`QuadricKind::None`]; a torus as well
/// (solidcore #2403).
fn quadric_of_surface(k: &Kernel, surface: &Surface, uv: Point2, tol: f64) -> Result<BlendQuadric> { panic!("not supported in this build (Molding)") }

impl BlendQuadric {
    /// `SmBlendQuadric::FromSurface`: the natural quadric `surface` lies on
    /// ([`QuadricKind::None`] if none), oriented by its normal at `uv`; an offset surface is
    /// its base's quadric moved by its offset there.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a surface of a quadric's kind that lies farther than `tol` from the
    /// quadric read off it at `uv`; those of the evaluations and recognisers.
    pub fn from_surface(k: &Kernel, surface: &Surface, uv: Point2, tol: f64) -> Result<Self> {
        Self::from_surface_at_depth(k, surface, uv, tol, 0)
    }

    fn from_surface_at_depth(
        k: &Kernel,
        surface: &Surface,
        uv: Point2,
        tol: f64,
        depth: usize,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// `SmBlendQuadric::Offset`: this quadric moved `dist` along its normal (a cylinder or
    /// sphere moved in by its radius, within `tol`, is its axis or its centre).
    #[must_use]
    pub fn offset(&self, dist: f64, tol: f64) -> Self { panic!("not supported in this build (Molding)") }

    /// Not the fork's: the radius of this sphere or cylinder (a torus's tube radius) where a
    /// ball whose centre is `off` along its normal is wider than it: moved by `off` it passes
    /// its centre, its axis or its tube's circle by more than `tol`, where
    /// [`BlendQuadric::offset`] gives it back the other way round. `None` for the other kinds,
    /// for a ball on its outer side and for one no wider than it (one as wide collapses its
    /// offset: [`QuadricKind::Point`], [`QuadricKind::Line`], [`QuadricKind::Circle`]).
    #[must_use]
    pub fn narrower_than_a_ball(&self, off: f64, tol: f64) -> Option<f64> { panic!("not supported in this build (Molding)") }

    /// Not the fork (#2405, #19182): the foot of `m` on a plane, cylinder, sphere, cone or
    /// torus, the point
    /// of it nearest `m` (on a cylinder, along `m`'s radial line from the axis; on a sphere,
    /// along the line from its centre; on a torus, from its nearest tube centre; on a cone,
    /// on the line of the nappe in the half-plane through the axis and `m`, #17263); `None` for other kinds and for `m` on a cylinder's
    /// or cone's axis, at a sphere's centre, or on a torus's axis or tube-centre circle.
    #[must_use]
    pub fn foot(&self, m: Point3) -> Option<Point3> { panic!("not supported in this build (Molding)") }

    /// Torus, circle (solidcore #2403): the distance of `point` from the circle the tube is
    /// centred on.
    fn circle_distance(&self, point: Point3) -> f64 { panic!("not supported in this build (Molding)") }

    /// Torus, circle (solidcore #2403): the point of the circle the tube is centred on nearest
    /// `point` (the centre for a point on the axis).
    fn circle_point(&self, point: Point3) -> Point3 { panic!("not supported in this build (Molding)") }

    /// `SmBlendQuadric::Normal`: the unit normal at `point` (on the quadric), as the
    /// surface's.
    #[must_use]
    pub fn normal(&self, point: Point3) -> Vec3 { panic!("not supported in this build (Molding)") }

    /// `SmBlendQuadric::Distance`: the distance of `point` from the quadric (from the cone's
    /// nappe, measured in the plane through the axis); `SM_BIG_DOUBLE` for no quadric.
    #[must_use]
    pub fn distance(&self, point: Point3) -> f64 { panic!("not supported in this build (Molding)") }

    /// `SmBlendQuadric::Implicit`: the implicit form `x.A.x + 2 b.x + c = 0` as `(A, b, c)`
    /// (sphere, cylinder, cone: the double cone; plane: `A = 0`, `b` the half normal; no
    /// quadric, a torus or its circle: all zero).
    ///
    /// A cone uses `cos²(a) |d × (x - p)|² - sin²(a) (d · (x - p))²`.
    /// Expanding `cos²(a) I - d dᵀ` instead loses the small axial coefficient
    /// to cancellation on shallow cones; forming its constant as `pᵀ A p`
    /// also cancels terms of the distant apex's squared coordinates.
    #[must_use]
    pub fn implicit(&self) -> ([[f64; 3]; 3], [f64; 3], f64) { panic!("not supported in this build (Molding)") }

    /// `SmBlendQuadric::IsRevolved`: a sphere, cylinder, cone or line.
    #[must_use]
    pub fn is_revolved(&self) -> bool { panic!("not supported in this build (Molding)") }
}

/// `SmBlendSpine`: the curve a constant round's rolling ball's centre runs on, by the
/// faces' kinds and placement. All but [`BlendSpine::Traced`] are rational.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BlendSpine {
    /// `SM_BS_TRACED`: none of the others; the round is traced and fitted.
    #[default]
    Traced,
    /// `SM_BS_LINE`: a line (two planes; a plane, or a cylinder, parallel to a cylinder's
    /// axis): the round is a cylinder.
    Line,
    /// `SM_BS_CIRCLE`: a circle about a common axis (coaxial quadrics; a plane square to
    /// the axis; a sphere with its centre on it): the ball's section turned about the axis.
    Circle,
    /// `SM_BS_POINT`: one point (two cylinders as wide as the ball, their axes meeting): a
    /// piece of the ball. Also an offset collapsed onto a line
    /// or a circle (a cylinder or torus as wide as the ball) that the other offset crosses
    /// ([`classify_ball_on_collapsed_offset`], solidcore #2403): the ball's triangle.
    Point,
    /// `SM_BS_CONIC`: a plane section of the other quadric (a plane and a cylinder or cone
    /// at any other angle).
    Conic,
    /// `SM_BS_CONIC_PAIR`: one of two plane conics (two cylinders or cones whose offsets
    /// touch a common ball the same way round).
    ConicPair,
    /// `SM_BS_NODAL_QUARTIC`: a quartic with a node where the offsets touch.
    NodalQuartic,
}

/// `SmExactBlend`: a blend's exact class: its faces' quadrics, their offsets (the ball's
/// centre lies on both), and the spine's data.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExactBlend {
    /// `m_eSpine`.
    pub spine: BlendSpine,
    /// `m_aFaces`.
    pub faces: [BlendQuadric; 2],
    /// `m_aOffsets`.
    pub offsets: [BlendQuadric; 2],
    /// `m_adContact[i]`: the ball touches face `i` at its centre plus the radius times this
    /// times the face's normal there (`+1` or `-1`).
    pub contact: [f64; 2],
    /// `m_dRadius`.
    pub radius: f64,
    /// `m_sPoint`: circle, a point of the common axis; point, the ball's centre; conic
    /// (pair), a point of the conic's plane; nodal quartic, the node; line (not the fork,
    /// #2405), the point of the line nearest the classified centre.
    pub point: Point3,
    /// `m_sDir`: circle, the axis's unit direction; conic (pair), the plane's unit normal;
    /// line (not the fork, #2405), its unit direction.
    pub dir: Vec3,
    /// Not the fork (#2485): what [`classify_exact_blend`] read the class from, so that
    /// [`classify_supports`] reads it again from the round's supports alone; `None` for a
    /// blend not classified from a solver.
    pub inputs: Option<ClassInputs>,
}

impl Default for ExactBlend {
    fn default() -> Self { panic!("not supported in this build (Molding)") }
}

/// Not the fork (#2485): the numbers a classification reads off a round's two faces (its
/// supports) beside the faces themselves: where each face's quadric is read, how far the
/// ball's centre is off each along its normal, the centre, the tolerance placements are
/// decided within and the classification's own switches. With the supports they decide
/// the class ([`classify_supports`]), as [`classify_exact_blend`] decided it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClassInputs {
    /// The `(u, v)` each face's quadric is read at.
    pub uv: [Point2; 2],
    /// The signed offset of the ball's centre from each face, along the face's normal.
    pub offsets: [f64; 2],
    /// The ball's centre the spine is classified at.
    pub centre: Point3,
    /// The tolerance placements are decided within (the body's).
    pub tol: f64,
    /// Whether a face's offset collapsed onto its spine and crossed by the other is the
    /// ball's piece ([`classify_ball_on_collapsed_offset`], with a constant ball).
    pub ball_on_collapsed: bool,
    /// Whether the solver's radii can change along the edge (only the line, circle and
    /// point classes are kept then).
    pub radii_can_change: bool,
}

/// Not the fork (#2405): the line two offsets of a line spine meet in, `O1 ∩ O2`, as its
/// point nearest `centre` and its unit direction. Two planes meet along `n1 x n2`; a plane
/// parallel to a cylinder's axis meets the cylinder along the axis, `w = sqrt(R^2 - h^2)`
/// either side of the axis's foot on the plane (`h` the axis's height over it); two
/// cylinders with parallel axes along the axes through their sections' crossing,
/// `x = (d^2 + Ra^2 - Rb^2) / 2d` along their centres' line and `sqrt(Ra^2 - x^2)` across
/// it. A crossing within rounding of touching is the touching point. `None` for other
/// kinds or offsets that do not meet in a line (parallel planes, coaxial cylinders).
fn line_spine(a: &BlendQuadric, b: &BlendQuadric, centre: Point3) -> Option<(Point3, Vec3)> { panic!("not supported in this build (Molding)") }

/// `sm_LinesMeet`: the point where two lines meet within `tol` (their nearest points'
/// midpoint), `None` when they are parallel or miss each other.
pub fn lines_meet(p0: Point3, d0: Vec3, p1: Point3, d1: Vec3, tol: f64) -> Option<Point3> { panic!("not supported in this build (Molding)") }

/// `sm_Coaxial`: whether two quadrics of revolution (or a plane, or a sphere's centre)
/// share their axis within `tol` at a distance `reach` from it; the axis.
pub fn coaxial(a: &BlendQuadric, b: &BlendQuadric, tol: f64, reach: f64) -> Option<(Point3, Vec3)> { panic!("not supported in this build (Molding)") }

/// `sm_InscribedRadius`: the radius of the ball about `c`, a point of the axis, that the
/// cylinder or cone touches along a circle (negative: `c` beyond the apex).
pub fn inscribed_radius(q: &BlendQuadric, c: Point3) -> f64 { panic!("not supported in this build (Molding)") }

/// `sm_PairPlane`: two cylinders or cones (offsets) touching a common ball about `c` of
/// radius `rho` the same way round: the plane of the conic of their intersection through
/// `centre`, as a point and unit normal (`None` when neither is within `tol` of it).
fn pair_plane(
    q: &[BlendQuadric; 2],
    c: Point3,
    rho: f64,
    centre: Point3,
    tol: f64,
) -> Option<(Point3, Vec3)> { panic!("not supported in this build (Molding)") }

/// One of the pair's two planes, by `sign`: (x - c).n = k, as `n`, `k` and the length of
/// `n`; `None` for a plane not defined (the quadrics' axes along each other). `n` depends
/// on the quadrics' axes alone, so a sign names the same plane's normal for every offset.
pub fn pair_plane_form(q: &[BlendQuadric; 2], rho: f64, sign: f64) -> Option<(Vec3, f64, f64)> { panic!("not supported in this build (Molding)") }

/// `sm_PointsWithContact`: the points of `q` where the ball touching it has contact
/// direction `e`: a line of a cylinder or cone (`(point, dir, true)`), a point of a sphere
/// (`(point, _, false)`); `None` where there are none.
fn points_with_contact(q: &BlendQuadric, contact: f64, e: Vec3) -> Option<(Point3, Vec3, bool)> { panic!("not supported in this build (Molding)") }

/// `sm_DirectionsWithDots`: the unit directions `e` with `e.d0 = s0` and `e.d1 = s1`
/// (none, or two).
fn directions_with_dots(d0: Vec3, s0: f64, d1: Vec3, s1: f64) -> Vec<Vec3> { panic!("not supported in this build (Molding)") }

/// `sm_TouchingPoint`: a point where two offsets (cylinders, cones, or one and a sphere)
/// touch with the ball's contact directions agreeing, within `tol`: the node of their
/// quartic intersection.
fn touching_point(q: &[BlendQuadric; 2], contact: [f64; 2], tol: f64) -> Option<Point3> { panic!("not supported in this build (Molding)") }

/// `blend.spine = SM_BS_LINE`, with (not the fork, #2405) the line its offsets meet in
/// ([`line_spine`]); offsets that meet in no line are no line spine.
fn set_line_spine(blend: &mut ExactBlend, centre: Point3) { panic!("not supported in this build (Molding)") }

/// `sm_ClassifyBlendSpine`: the one classification of the spine of a constant round of
/// radius `blend.radius` between faces on `blend.faces`, given their offsets
/// `blend.offsets` and `centre`, a point of the spine, from the faces' kinds and
/// placement (decided within `tol`). Sets `blend.spine` (and `point`, `dir`).
pub fn classify_blend_spine(centre: Point3, tol: f64, blend: &mut ExactBlend) { panic!("not supported in this build (Molding)") }

/// The curve `c` (a [`QuadricKind::Line`] or [`QuadricKind::Circle`]) crossing the quadric
/// surface `q` (a plane, sphere, cylinder or cone) nearest `near`: Newton's method on the
/// curve's parameter on `q`'s implicit form (about `near`, at most 50 steps), from the
/// curve's point nearest `near`. `None` where it does not converge, or where the curve runs
/// along `q` there (its unit tangent's part along `q`'s unit normal within `ang_tol`): the
/// crossing is then not one point.
pub fn curve_crosses_quadric(
    c: &BlendQuadric,
    q: &BlendQuadric,
    near: Point3,
    ang_tol: f64,
) -> Option<Point3> { panic!("not supported in this build (Molding)") }

/// Not in the fork (solidcore #2403): a constant round one of
/// whose faces is itself a round of the ball's radius on the ball's side (a cylinder or a
/// torus as wide as the ball), whose offset `blend.offsets` is therefore collapsed onto that
/// round's spine, a line or a circle, which the other offset (a plane, sphere, cylinder or
/// cone) crosses at `centre` (within `tol`): every ball touching both faces is the one
/// about that crossing, so the spine is that point ([`BlendSpine::Point`], `blend.point`)
/// and the round is a piece of that ball: its triangle between the end sections and its
/// contact circle with the collapsed face. This is the round along an earlier round's end
/// curve, run on by a tangent chain of the same radius: the corner ball of the faces the
/// two rounds roll on. A curve that runs along the other offset (a line parallel to a
/// plane, a circle in it) is not one point and stays traced.
pub fn classify_ball_on_collapsed_offset(centre: Point3, tol: f64, blend: &mut ExactBlend) { panic!("not supported in this build (Molding)") }

/// The class of a round on faces whose quadrics are `faces`, read with `inputs`
/// ([`classify_exact_blend`]'s, past the faces): each face moved by its offset, the spine
/// classified at the centre ([`classify_blend_spine`]; then, as solidcore #2403 does, a
/// collapsed offset the other crosses), and with radii that can change only the line,
/// circle and point classes kept.
///
/// Not the fork (solidcore #2652): with `inputs.ball_on_collapsed`, a round one of whose
/// faces has no natural quadric ([`QuadricKind::None`], a B-spline) and the other a surface
/// quadric is the ball's piece about the centre ([`BlendSpine::Point`]) where that face is
/// as wide as the ball: whether it is is decided from the geometry where the round is built
/// ([`calc_exact_fillet_geom`]: the ball's centre is the same at every point and the ball
/// lies on that face along its contact arc), else it is traced. Its offset is read as the
/// line through the centre ([`QuadricKind::Line`]), its direction that contact arc's axis,
/// set where it is built.
pub fn classify_faces(faces: [BlendQuadric; 2], inputs: &ClassInputs) -> ExactBlend { panic!("not supported in this build (Molding)") }

/// Not the fork (#2485): the class of a round read again from its two supports alone (the
/// faces [`classify_exact_blend`] read, as the round keeps them) with the numbers it read
/// beside them, `inputs`. On the same supports it is that classification, bit for bit; on
/// supports rebuilt from a record, whose analytic parameters are derived from their NURBS
/// forms to rounding, it is the same class to rounding.
///
/// # Errors
///
/// Those of [`BlendQuadric::from_surface`].
pub fn classify_supports(
    k: &Kernel,
    supports: [&Surface; 2],
    inputs: &ClassInputs,
) -> Result<ExactBlend> { panic!("not supported in this build (Molding)") }

/// Not the fork (#2485): a quadric of revolution about the axis through `a` along the
/// unit `d`, as its meridian in the half-plane `(rho, z)`, `rho` the distance from the
/// axis and `z` the height along it from `a`: a line `p + t e` or a circle about `c` of
/// radius `r`. `None` for a quadric that is not coaxial with it.
#[derive(Debug, Clone, Copy)]
pub enum Meridian {
    /// The line `p + t e`.
    Line {
        /// A point of the line.
        p: Point2,
        /// Its direction.
        e: Point2,
    },
    /// The circle about `c` of radius `r`.
    Circle {
        /// Its centre.
        c: Point2,
        /// Its radius.
        r: f64,
    },
}

/// The [`Meridian`] of `q` about the axis through `a` along the unit `d`; `None` for a quadric that is not coaxial with it.
pub fn meridian(q: &BlendQuadric, a: Point3, d: Vec3) -> Option<Meridian> { panic!("not supported in this build (Molding)") }

/// The crossings of two meridians (at most two).
pub fn meridians_cross(a: Meridian, b: Meridian) -> Vec<Point2> { panic!("not supported in this build (Molding)") }

/// Not the fork (#2486): the plane a chamfer between two planes lies on, from its offsets
/// alone: the plane through the feet, on the two faces, of the line the offsets meet in
/// (its unit normal `d x (F_2 - F_1)`). `None` for a blend that is not a line spine
/// between planes, or feet that coincide.
#[must_use]
pub fn chord_implicit(blend: &ExactBlend) -> Option<crate::surface::implicit::Implicit> { panic!("not supported in this build (Molding)") }

/// Not the fork (#17875): a chamfer of the circle class (its section a line turned about
/// the faces' common axis, WR-421) in the half-plane `(rho, z)` about the class's axis
/// (`blend.point`, `blend.dir`): the spine's circle, where the offsets' meridians cross
/// nearest the classified centre, and its feet on the two faces' meridians, the centre's
/// nearest points on them. `None` for another class, a blend classified without its inputs,
/// faces of no meridian about the axis, a centre on a face's circular meridian's centre and
/// feet that coincide. A foot at `rho = 0` is the cone's apex (a cylinder chamfered by its
/// radius).
#[must_use]
pub fn circle_chord_feet(blend: &ExactBlend) -> Option<(Point2, [Point2; 2])> { panic!("not supported in this build (Molding)") }

/// Not the fork (#17875): the surface a chamfer of the circle class lies on, from its
/// offsets alone: the line between its feet ([`circle_chord_feet`]) turned about the
/// class's axis, the cone `rho = rho_1 + (z - z_1) (rho_2 - rho_1) / (z_2 - z_1)` (a
/// cylinder for feet at one radius), or for feet at one height the plane square to the
/// axis there (an annulus). `None` where the feet have none.
#[must_use]
pub fn circle_chord_implicit(blend: &ExactBlend) -> Option<crate::surface::implicit::Implicit> { panic!("not supported in this build (Molding)") }

/// Not the fork (#15129): the surface an order-0 section with sagitta `sagitta` lies on
/// between two planes, from its offsets alone: the circular cylinder along the line the
/// offsets meet in whose circle passes through the feet ([`chord_implicit`]'s) with its
/// middle `sagitta` off the chord, away from the edge (to the offsets' line's side) for a
/// positive sagitta and towards it for a negative one: radius `R = (c^2 / 4 + h^2) / (2 |h|)`.
/// The chord's plane for a sagitta of 0. `None` where [`chord_implicit`] has none or the
/// offsets' line lies on the chord. The offsets' line lies on the edge's side of the chord
/// only where both offsets are positive (no obtuse toe: `ChamferDefinition::offsets`), which
/// every exact chord's definition requires (`ExactRound::chord`).
#[must_use]
pub fn arc_section_implicit(
    blend: &ExactBlend,
    sagitta: f64,
) -> Option<crate::surface::implicit::Implicit> { panic!("not supported in this build (Molding)") }

/// Not the fork (#2485): the surface a classified round lies on, from its offsets alone:
/// for the line, circle and point classes the analytic surface by its implicit equation
/// (the cylinder of the ball's radius about the line the offsets meet in, the ball about
/// the point, and the torus about the common axis whose centre circle is where the
/// offsets' meridians cross, the crossing nearest the classified centre); for the conic,
/// conic-pair and nodal-quartic classes the canal surface of the ball's radius about
/// `leader`, the round's rational centre line (its parameter the net's through `map`),
/// which must lie on both offsets. `None` for
/// a traced round, a blend classified without its inputs, offsets whose meridians do not
/// cross and a rational class without its leader.
pub fn class_surface(
    blend: &ExactBlend,
    leader: Option<&crate::nurbs::b_spline_curve::BSplineCurve>,
    map: &crate::surface::implicit::LeaderMap,
) -> Option<crate::surface::implicit::ClassSurface> { panic!("not supported in this build (Molding)") }

/// Where two meridian lines meet (`None` when parallel).
pub fn meet(a: ([f64; 2], [f64; 2]), b: ([f64; 2], [f64; 2])) -> Option<[f64; 2]> { panic!("not supported in this build (Molding)") }
