// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! A procedural blend as plain data (#2388): everything its definition S needs, and its
//! certified net B, as serde records. Data only: nothing here evaluates, measures or
//! compares geometry, and nothing depends on the kernel's types, so the module moves into
//! `solidcore-record` unchanged (`docs/layers.md`). The kernel's side, the exact rebuild and
//! the net's re-certification, is [`super::convert`] and
//! [`crate::surface::procedural_blend::ProceduralBlend::recertify`].
//!
//! Not upstream. Its numbers are the kernel's stored values, bit for bit: a NURBS keeps
//! its control points as stored (weighted when rational) and its full knot vectors, so a
//! record written, read back and rebuilt evaluates as the blend it was written from.
//!
//! Deviations: none (no upstream counterpart). Recursion: [`ProceduralBlendRecord::validate`]
//! walks nested supports at most [`RECORD_MAX_DEPTH`] deep and refuses deeper records
//! before descending.

use serde::{Deserialize, Serialize};

/// The most definitions a record nests, the kernel's `SM_BLEND_MAX_DEPTH` (a round on a
/// round on a round).
pub const RECORD_MAX_DEPTH: u32 = 3;

/// A NURBS curve of a definition (the leader, a seed, a radius law), as stored.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NurbsCurveRecord {
    /// The curve's image dimension (`m_lDim`): 2 or 3.
    pub dim: u32,
    /// Whether the control points carry a z (the NURB's own dimension).
    pub points_3d: bool,
    /// The degree p.
    pub degree: u32,
    /// The full knot vector, `points.len() + degree + 1` knots.
    pub knots: Vec<f64>,
    /// The control points as stored: `(w x, w y, w z)` when rational, else `(x, y, z)`;
    /// z is 0 when `points_3d` is false.
    pub points: Vec<[f64; 3]>,
    /// The weights, one per control point, when the curve is rational.
    pub weights: Option<Vec<f64>>,
}

/// A NURBS surface (a support, or the net B), as stored.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NurbsSurfaceRecord {
    /// The degree in u.
    pub u_degree: u32,
    /// The degree in v.
    pub v_degree: u32,
    /// The number of control points along u.
    pub u_count: u32,
    /// The number of control points along v.
    pub v_count: u32,
    /// The full u knot vector, `u_count + u_degree + 1` knots.
    pub u_knots: Vec<f64>,
    /// The full v knot vector, `v_count + v_degree + 1` knots.
    pub v_knots: Vec<f64>,
    /// The control points u-major (`points[i * v_count + j]`), as stored: weighted when
    /// rational.
    pub points: Vec<[f64; 3]>,
    /// The weights, one per control point, when the surface is rational.
    pub weights: Option<Vec<f64>>,
}

/// A cone or cylinder the NURBS form was built from: the placement's origin and axes,
/// the radius at the origin, and the semi-angle in degrees (0 for a cylinder). The axis
/// is `x_axis × y_axis`. A reader uses it only where the form lies on that cone.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RevolutionRecord {
    /// A point of the axis, where [`Self::radius`] is measured.
    pub origin: [f64; 3],
    /// The placement's unit X axis, the sweep's 0° direction.
    pub x_axis: [f64; 3],
    /// The placement's unit Y axis, square to [`Self::x_axis`].
    pub y_axis: [f64; 3],
    /// The radius at [`Self::origin`].
    pub radius: f64,
    /// The semi-angle, degrees. 0 is a cylinder.
    pub semi_angle_deg: f64,
}

/// A plane the NURBS form was built from: its placement's origin and orthonormal axes,
/// and the parameter scales along those axes. A reader uses it only where the form lies
/// on that plane and reproduces its parametrisation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PlaneSupportRecord {
    /// The placement's origin, the point at `(u, v) = (0, 0)`.
    pub origin: [f64; 3],
    /// The placement's unit X axis.
    pub x_axis: [f64; 3],
    /// The placement's unit Y axis, square to [`Self::x_axis`].
    pub y_axis: [f64; 3],
    /// The parameter scales `[su, sv]` along `x_axis` and `y_axis`.
    pub uv_scale: [f64; 2],
}

/// The analytic kind of a support, a label beside its NURBS form, which is the support's
/// one geometric truth: the kernel derives the analytic surface from the form.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum SupportKindRecord {
    /// No analytic kind: a B-spline surface (or a kind the record keeps as its form only).
    #[default]
    Free,
    /// A plane.
    Plane,
    /// A cylinder.
    Cylinder,
    /// A cone.
    Cone,
    /// A sphere.
    Sphere,
    /// A torus.
    Torus,
}

impl SupportKindRecord {
    /// Whether it is [`Self::Free`], the kind a foot blend's record without a net kind has.
    #[must_use]
    pub fn is_free(&self) -> bool {
        *self == Self::Free
    }
}

/// A surface the ball rolls on: a NURBS form (what the stations are solved on) with its
/// analytic kind, or itself a blend by its definition.
#[allow(clippy::large_enum_variant)] // boxing the NURBS form would allocate every support
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum SupportRecord {
    /// A surface by its NURBS form, and its analytic kind.
    Nurbs {
        /// The analytic kind ([`SupportKindRecord::Free`]: none).
        kind: SupportKindRecord,
        /// The NURBS form.
        form: NurbsSurfaceRecord,
        /// The cone or cylinder the form was built from. None for any other surface.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        revolution: Option<RevolutionRecord>,
        /// The plane the form was built from. None for any other surface.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        plane: Option<PlaneSupportRecord>,
    },
    /// A procedural blend (nested, at most [`RECORD_MAX_DEPTH`] deep in all).
    Blend(Box<ProceduralBlendRecord>),
}

/// The ball's radius.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum RadiusRecord {
    /// A ball of constant offsets from the two supports.
    Constant {
        /// The offsets from S1 and S2. A chamfer signs them towards the inside of its reference wedge.
        offsets: [f64; 2],
    },
    /// A ball whose radius is the x of a curve over the leader's parameter.
    Law(NurbsCurveRecord),
    /// No ball: a chamfer whose setbacks hold at every station
    /// ([`ChamferKindRecord::Setbacks`]). The leader is the edge itself, extended past its
    /// ends and stored as written; the seeds are the feet's (u, v) on each support.
    Edge,
    /// The rolling radius is set by the chamfer's equal setbacks at each pair of feet.
    EqualSetback,
}

/// How a chamfer's size was asked for (#2486).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum ChamferSizeRecord {
    /// The setbacks from the edge along supports 1 and 2.
    Distances([f64; 2]),
    /// The setback along support 1 and the chamfer's angle (radians) to it.
    DistanceAngle {
        /// The setback along support 1.
        distance: f64,
        /// The chamfer's angle to support 1.
        angle: f64,
    },
    /// The chord between the rails.
    Chord(f64),
}

/// How a chamfer's sizes hold along its edge.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChamferKindRecord {
    /// Converted to the constant offsets of a ball's centre at the wedge angle `wedge`: the
    /// sizes hold where that wedge was measured (every record written before the kind).
    #[default]
    Offsets,
    /// Setbacks held at every station: each foot a straight line of its size from the edge, in
    /// the plane square to the edge (`blend::fillet_section::setback_station`). Its radius is
    /// [`RadiusRecord::Edge`] and its `wedge` is 0, which no chamfer of offsets has: a reader
    /// that does not know the kind refuses the wedge rather than read offsets. Its sizes are
    /// two distances or a chord; a distance and an angle under it is reserved, not defined
    /// yet (the angle's reference is undecided), and refused. Nothing builds one yet: the
    /// kernel refuses it when read.
    Setbacks,
}

impl ChamferKindRecord {
    /// Whether it is [`Self::Offsets`], the kind a record without one has.
    #[must_use]
    pub fn is_offsets(&self) -> bool {
        *self == Self::Offsets
    }
}

/// A chamfer's sizes and the wedge angle they were converted to offsets at (#2486), or
/// setbacks held at every station.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ChamferRecord {
    /// The sizes as asked.
    pub size: ChamferSizeRecord,
    /// The angle between the supports the sizes were converted at; 0 for
    /// [`ChamferKindRecord::Setbacks`].
    pub wedge: f64,
    /// How the sizes hold; absent (and not written) for [`ChamferKindRecord::Offsets`], so a
    /// record of offsets reads and writes as it did before the kind.
    #[serde(default, skip_serializing_if = "ChamferKindRecord::is_offsets")]
    pub kind: ChamferKindRecord,
}

impl ChamferRecord {
    /// The structural check of a chamfer's numbers: finite; a chamfer of setbacks of two
    /// distances or a chord, positive, its wedge 0.
    ///
    /// # Errors
    ///
    /// The [`RecordError`] for `field`.
    pub fn validate(&self, field: &'static str) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }

    /// Whether its sizes are setbacks held at every station.
    #[must_use]
    pub fn is_setbacks(&self) -> bool {
        self.kind == ChamferKindRecord::Setbacks
    }
}

/// The affine map from the net's (u, v) to the definition's (s, t):
/// `(s, t) = (a[0] + b[0] p, a[1] + b[1] q)`, `(p, q)` = `(u, v)`, or `(v, u)` when swapped.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ParameterMapRecord {
    /// The offsets a.
    pub a: [f64; 2],
    /// The scales b.
    pub b: [f64; 2],
    /// Whether `(p, q)` is `(v, u)`.
    pub swapped: bool,
}

/// The definition S of a rolling-ball blend.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BlendDefinitionRecord {
    /// The supports S1, S2, by value.
    pub supports: [SupportRecord; 2],
    /// The ball's side of each support, +1 or -1 along its normal.
    pub sides: [f64; 2],
    /// The radius: constant offsets, or a law.
    pub radius: RadiusRecord,
    /// The section's order n: 0 the chord (a chamfer), 1 the ball's circle, 2 to 4 a G^n
    /// section.
    pub order: u32,
    /// The thumbweight w for n >= 2 (the equal area rule's marker, or a value below 1);
    /// 0 for n = 1.
    pub thumbweight: f64,
    /// The leader (centre line) the stations are solved in; it fixes s.
    pub leader: NurbsCurveRecord,
    /// The seeds: each foot's (u, v) on its support over s, the stations' Newton starts.
    pub seeds: [NurbsCurveRecord; 2],
    /// The certified bound ε: the net is within ε of S.
    pub bound: f64,
    /// The map from the net's parameters to the definition's.
    pub map: ParameterMapRecord,
    /// A chamfer's sizes (order 0): what its offsets were asked as.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chamfer: Option<ChamferRecord>,
}

/// A procedural blend: its definition S and its certified net B.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProceduralBlendRecord {
    /// The definition S.
    pub definition: BlendDefinitionRecord,
    /// The net B, within the definition's bound of S.
    pub net: NurbsSurfaceRecord,
}

/// What a record's structural check refused: the field and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordError {
    /// The field, as a path (`definition.leader.knots`).
    pub field: &'static str,
    /// What is wrong with it.
    pub reason: &'static str,
}

impl core::fmt::Display for RecordError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{}: {}", self.field, self.reason)
    }
}

impl std::error::Error for RecordError {}

const fn refuse(field: &'static str, reason: &'static str) -> RecordError {
    RecordError { field, reason }
}

fn all_finite(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite())
}

fn points_finite(points: &[[f64; 3]]) -> bool {
    points.iter().all(|p| all_finite(p))
}

fn revolution_finite(r: &RevolutionRecord) -> bool { panic!("not supported in this build (Molding)") }

fn plane_finite(p: &PlaneSupportRecord) -> bool { panic!("not supported in this build (Molding)") }

fn validate_support_form(
    form: &NurbsSurfaceRecord,
    revolution: Option<&RevolutionRecord>,
    plane: Option<&PlaneSupportRecord>,
    field: &'static str,
) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }

/// `count + degree + 1`, or `None` past `usize`.
fn knot_count(count: usize, degree: u32) -> Option<usize> {
    let degree = usize::try_from(degree).ok()?;
    count.checked_add(degree)?.checked_add(1)
}

impl NurbsCurveRecord {
    /// The structural check: a degree of at least 1, `points + degree + 1` knots, a weight
    /// per point when rational, a dimension of 2 or 3 (a 3D curve has 3D points), and
    /// every number finite.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met, naming `field`.
    pub fn validate(&self, field: &'static str) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

impl NurbsSurfaceRecord {
    /// The structural check: degrees of at least 1, `u_count * v_count` points, each
    /// direction's `count + degree + 1` knots, a weight per point when rational, and every
    /// number finite.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met, naming `field`.
    pub fn validate(&self, field: &'static str) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

impl ProceduralBlendRecord {
    /// The structural check of the whole record, nested supports included: every curve
    /// and surface as their own checks, the definition's numbers finite, and supports
    /// nested at most [`RECORD_MAX_DEPTH`] deep. The kernel's rebuild checks what the
    /// numbers mean (orders, sides, radii, the net against S).
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> {
        self.validate_at(1)
    }

    /// [`Self::validate`] of a record `depth` definitions deep (1 at the top).
    fn validate_at(&self, depth: u32) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }

    /// How deep definitions nest in this record: 1, or one more than its deepest blend
    /// support (bounded by [`RECORD_MAX_DEPTH`] + 1: it stops descending past that).
    #[must_use]
    pub fn depth(&self) -> u32 {
        self.depth_at(1)
    }

    fn depth_at(&self, depth: u32) -> u32 { panic!("not supported in this build (Molding)") }
}

/// The exact class of a round whose net is its definition (#2485).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ExactClassRecord {
    /// A straight spine: the cylinder about it.
    Line,
    /// A circle about a common axis: the section turned about it.
    Circle,
    /// One point: a piece of the ball.
    Point,
    /// A chamfer between planes (#2486): the plane through the feet of its line spine.
    Chord,
    /// A conic spine.
    Conic,
    /// One of a pair of conics.
    ConicPair,
    /// A nodal quartic spine.
    NodalQuartic,
}

/// The analytic kind of an exact net, a label beside its NURBS form as a support's is
/// ([`SupportKindRecord`]): the kernel derives the analytic surface from the form.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ExactNetKindRecord {
    /// A plane.
    Plane,
    /// A cylinder.
    Cylinder,
    /// A cone.
    Cone,
    /// A sphere.
    Sphere,
    /// A torus.
    Torus,
    /// A surface of revolution: its first section turned about the axis of its circles.
    Revolution,
    /// A ball patch: a rational patch on its sphere.
    BallPatch,
    /// A B-spline surface, the form itself (the rational classes' exact surfaces).
    BSpline,
}

/// An exact net: its analytic kind and its NURBS form, as stored.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExactNetRecord {
    /// The analytic kind.
    pub kind: ExactNetKindRecord,
    /// The NURBS form.
    pub form: NurbsSurfaceRecord,
}

/// What an exact round's class is read with beside its supports.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ClassInputsRecord {
    /// The `(u, v)` each support's quadric is read at.
    pub uv: [[f64; 2]; 2],
    /// The signed offset of the ball's centre from each support along its normal.
    pub offsets: [f64; 2],
    /// The ball's centre the spine is classified at.
    pub centre: [f64; 3],
    /// The tolerance placements are decided within.
    pub tol: f64,
    /// Whether a collapsed offset crossed by the other is the ball's piece.
    pub ball_on_collapsed: bool,
    /// Whether the radii can change along the edge.
    pub radii_can_change: bool,
}

/// A round of an exact class (#2485): its definition (supports, ball, section, leader and
/// what its class is read with) and its net, the exact surface, at a bound of 0.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExactRoundRecord {
    /// The class.
    pub class: ExactClassRecord,
    /// The supports S1, S2, by value.
    pub supports: [SupportRecord; 2],
    /// The ball's radius (0 for the chord).
    pub radius: f64,
    /// The section's order: 1, the ball's circle; 0, the chord.
    pub order: u32,
    /// The leader (the centre line), where the class's construction makes one.
    pub leader: Option<NurbsCurveRecord>,
    /// What the class is read with beside the supports.
    pub inputs: ClassInputsRecord,
    /// A chamfer's sizes (the chord, #2486).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chamfer: Option<ChamferRecord>,
    /// How the net's parameter runs along the leader: `a + b w`, `w` its u (or v).
    pub leader_map: LeaderMapRecord,
    /// The net, the exact surface.
    pub net: ExactNetRecord,
}

/// How an exact round's net runs along its leader: the leader's parameter is `a + b w`,
/// `w` the net's u, or its v when `along_v`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LeaderMapRecord {
    /// The offset a.
    pub a: f64,
    /// The scale b.
    pub b: f64,
    /// Whether the leader runs along the net's v.
    pub along_v: bool,
}

impl ExactRoundRecord {
    /// The structural check: every curve and surface as their own checks, the supports
    /// NURBS forms (an exact round's faces are never blends), its numbers finite, an
    /// order of 1 and a positive radius.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// A face's blend definition without its net, which is the face's surface: what a body's
/// record keeps of a procedural blend's face or of a round of an exact class's
/// (`solidcore-record`'s `brep::blend::BlendDefinition` holds the same fields, and
/// `solidcore-convert` copies them). [`super::convert::face_definition`] reads one off a face,
/// [`super::convert::adopt_definitions`] gives it back, rebuilt and re-certified.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum FaceDefinition {
    /// A procedural blend's definition S.
    Procedural(Box<BlendDefinitionRecord>),
    /// A round of an exact class's definition.
    ExactRound(Box<ExactRoundDefinition>),
    /// A certified offset sheet's definition `S + d n` (record version 5).
    Offset(Box<OffsetDefinitionRecord>),
    /// An offset of a procedural blend by its definition (record version 5).
    BlendOffset(Box<BlendOffsetRecord>),
}

/// The definition a certified offset sheet keeps: its base `S`, the signed distance `d` along
/// the base's normal, the bound its net is certified within of `S + d n`, and the map from the
/// net's parameters to the base's. Its record is `solidcore-record`'s
/// `brep::blend::OffsetDefinitionRecord`, field for field.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OffsetDefinitionRecord {
    /// The base S, as stored.
    pub base: NurbsSurfaceRecord,
    /// The signed distance d along the base's normal.
    pub distance: f64,
    /// The certified bound of the net from `S + d n` at the same parameters.
    pub bound: f64,
    /// The map from the net's (u, v) to the base's.
    pub map: ParameterMapRecord,
}

impl OffsetDefinitionRecord {
    /// The structural check: the base as its own check, and the distance, bound and map finite.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// An offset of a procedural blend by its definition: the blend kept whole, the signed distance
/// along its definition's normal, and the bound its net is certified within. Its record is
/// `solidcore-record`'s `brep::blend::BlendOffsetRecord`, field for field.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BlendOffsetRecord {
    /// The blend whose definition is offset: its definition S and its net B.
    pub blend: ProceduralBlendRecord,
    /// The signed distance d along S's normal.
    pub distance: f64,
    /// The bound G is certified within of `B + d n_B`, proved again on read.
    pub net_bound: f64,
}

impl BlendOffsetRecord {
    /// The structural check: the blend, the distance finite and not zero, the bound finite and
    /// not negative.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// An [`ExactRoundRecord`] without its net's form, which is the face's surface: the definition
/// and the net's analytic kind.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExactRoundDefinition {
    /// The class.
    pub class: ExactClassRecord,
    /// The supports S1, S2, by value.
    pub supports: [SupportRecord; 2],
    /// The ball's radius (0 for the chord).
    pub radius: f64,
    /// The section's order: 1, the ball's circle; 0, the chord.
    pub order: u32,
    /// The leader (the centre line), where the class's construction makes one.
    pub leader: Option<NurbsCurveRecord>,
    /// What the class is read with beside the supports.
    pub inputs: ClassInputsRecord,
    /// A chamfer's sizes (the chord, #2486).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chamfer: Option<ChamferRecord>,
    /// How the net's parameter runs along the leader.
    pub leader_map: LeaderMapRecord,
    /// The net's analytic kind.
    pub net_kind: ExactNetKindRecord,
}

/// A face of a blend corner's (#2488): its corner kind's definition and its net.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum CornerRecord {
    /// A Swept turn's torus.
    Swept(SweptCornerRecord),
    /// An End's patch on its support face.
    End(EndCornerRecord),
    /// A Setback's fill patch.
    Setback(SetbackCornerRecord),
    /// A Mixed corner's face.
    Mixed(Box<MixedCornerRecord>),
    /// A tight-corner bridge patch (#17346 / solidcore#2546).
    TightCorner(Box<TightCornerRecord>),
}

/// A tight-corner bridge patch (#17346 / solidcore#2546): a round of radius `round_radius` (`R >= r`)
/// crossing a same-convexity vertical cylinder of radius `corner_radius` (`r`) between two
/// planar walls square to the base plane, its net the exact `3 x 3` rational biquadratic patch
/// derived from the four actual support faces (`base`, `cylinder`, `walls`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TightCornerRecord {
    /// The base plane face (floor / top plane `F`).
    pub base: SupportRecord,
    /// The vertical corner cylinder face `Cr` of radius `r`.
    pub cylinder: SupportRecord,
    /// The two flanking planar wall faces `[W1, W2]` in `u = 0, u = 1` order.
    pub walls: [SupportRecord; 2],
    /// Point `O_r` on the cylinder's axis, lying in the base plane.
    pub axis_origin: [f64; 3],
    /// Unit ball-side normal of the base plane.
    pub base_normal: [f64; 3],
    /// Unit ball-side normals `[n_1, n_2]` of the two flanking walls.
    pub wall_normals: [[f64; 3]; 2],
    /// Radius `r > 0` of the vertical corner cylinder.
    pub corner_radius: f64,
    /// Radius `R >= r` of the crossing round.
    pub round_radius: f64,
    /// The construction tolerance.
    pub tol: f64,
    /// The net, the exact `3 x 3` rational biquadratic patch.
    pub net: NurbsSurfaceRecord,
}

/// A Swept turn (#2488): the end section of its two rounds revolved about the side edge,
/// its net the exact torus.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SweptCornerRecord {
    /// The face both rounds meet, a plane.
    pub common: SupportRecord,
    /// A point of the side edge's line.
    pub axis_point: [f64; 3],
    /// The side edge's unit direction.
    pub axis: [f64; 3],
    /// The two rounds' balls' centres at the side vertex.
    pub centres: [[f64; 3]; 2],
    /// The balls' radius.
    pub radius: f64,
    /// The tolerance the construction decided the turn within.
    pub tol: f64,
    /// The net, the torus: its label and NURBS form.
    pub net: SupportRecord,
}

/// An End's patch (#2488): its support face's surface and the patch's boundary, its net
/// the support's surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EndCornerRecord {
    /// The support face's surface.
    pub support: SupportRecord,
    /// The patch's loop's curves.
    pub boundary: Vec<NurbsCurveRecord>,
    /// The net: its label and NURBS form.
    pub net: SupportRecord,
}

/// A face at a Setback: its plane, its normal out of the material; or, beside a curved face
/// (#2343), the natural quadric it is (`quadric`), `point` then its axis point (a cone's
/// apex) or centre and `normal` its unit normal out of the material at the corner.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PlaneRecord {
    /// A point of the plane; a quadric's axis point or centre.
    pub point: [f64; 3],
    /// Its unit normal (a quadric's at the corner).
    pub normal: [f64; 3],
    /// The quadric, where the face is no plane.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quadric: Option<QuadricRecord>,
}

/// What a curved face at a Setback is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum QuadricKindRecord {
    /// A circular cylinder.
    Cylinder,
    /// A circular cone.
    Cone,
    /// A sphere.
    Sphere,
}

/// A curved face at a Setback as its fill reads it (#2343): a cylinder or cone about the axis
/// through its record's point, of `radius` there and `radius + slope h` at `h` along the
/// axis, or a sphere about the point of `radius`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct QuadricRecord {
    /// What it is.
    pub kind: QuadricKindRecord,
    /// A cylinder's or cone's unit axis.
    pub axis: [f64; 3],
    /// Its radius at the point (a cone's at its apex, 0).
    pub radius: f64,
    /// A cone's change of radius along its axis (a cylinder's and sphere's 0).
    pub slope: f64,
    /// `+1` where the material is inside it, `-1` outside.
    pub side: f64,
}

/// A round at a Setback as its fill reads it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SetbackRoundRecord {
    /// Its surface: a NURBS form with its label, or a procedural blend.
    pub surface: SupportRecord,
    /// Whether its rails run along u (else along v).
    pub along_u: bool,
    /// The rail parameter of its end section.
    pub end: f64,
    /// Whether the corner lies at rail parameters above `end`.
    pub corner_above: bool,
}

/// A Setback's fill patch (#2488): the fill's definition (the faces' planes, the rounds at
/// their end sections, the rule's order and tolerance, the corner's convexity and its
/// certified containment), the patch's index in the fill, and its net.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SetbackCornerRecord {
    /// The faces' planes.
    pub faces: Vec<PlaneRecord>,
    /// The rounds, one per face.
    pub rounds: Vec<SetbackRoundRecord>,
    /// The fill's order: 1 (G1) or 2 (G2).
    pub order: u32,
    /// The length the faces and the rounds' ends are matched to.
    pub tol: f64,
    /// Whether the corner's edges are convex.
    pub convex: bool,
    /// The most the fill stands past a face, certified (at most `tol`).
    pub containment: f64,
    /// Whether the fill was built with the convexity certificate (#13775). Defaults in
    /// records saved before the field: their fills were not certified.
    #[serde(default)]
    pub certified: bool,
    /// The patch's index: setback patches first, then the interior parts.
    pub patch: u32,
    /// The net, the patch.
    pub net: NurbsSurfaceRecord,
}

/// A piecewise Bezier curve in R^4 (homogeneous), segment s on `[brk[s], brk[s + 1]]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BezierCurveRecord {
    /// The breaks.
    pub brk: Vec<f64>,
    /// The segments' control points, all of one degree.
    pub seg: Vec<Vec<[f64; 4]>>,
}

/// A side of a Mixed face and its ribbon, as the Coons rule reads it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MixedSideRecord {
    /// The side.
    pub c: BezierCurveRecord,
    /// Its transversal direction field.
    pub dir: BezierCurveRecord,
    /// Whether the field is the one shared along X-V.
    pub shared: bool,
    /// alpha, beta, gamma at its ends.
    pub val: [[f64; 3]; 2],
    /// Their derivatives.
    pub der: [[f64; 3]; 2],
    /// The field at its ends.
    pub dir_val: [[f64; 4]; 2],
    /// The field's derivative at its ends.
    pub dir_der: [[f64; 4]; 2],
    /// The derivative's part per unit of the inflection's rate at its ends.
    pub dir_k: [[f64; 4]; 2],
    /// The cross field in the side's tangent's place.
    pub t: BezierCurveRecord,
    /// Whether it has one.
    pub has_t: bool,
}

/// A Mixed corner's face (#2488): its rule (the Coons patch of its four sides, the chamfer's
/// for chamfers, turned or not), its supports (the two trimmed blends and T), its trimline's
/// blend, side and uv, its conic's side, the construction's tolerance and its net.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MixedCornerRecord {
    /// The two blends B1, B2.
    pub blends: [SupportRecord; 2],
    /// T.
    pub common: SupportRecord,
    /// The four sides c0, c1, d0, d1.
    pub sides: Vec<MixedSideRecord>,
    /// Whether the rule is the chamfer's Coons patch (bilinear unless two sides lie in a
    /// plane wall).
    pub bilinear: bool,
    /// Whether the patch is turned.
    pub transposed: bool,
    /// The trimline's blend (0 or 1).
    pub blend: u32,
    /// The trimline's side.
    pub trim_side: u32,
    /// The trimline's uv on its blend.
    pub trim_uv: BezierCurveRecord,
    /// The conic's side.
    pub conic_side: u32,
    /// The construction's tolerance.
    pub tol: f64,
    /// The net.
    pub net: NurbsSurfaceRecord,
}

impl BezierCurveRecord {
    fn validate(&self, field: &'static str) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }

    /// [`BezierCurveRecord::validate`], and a curve the rule reads: one segment or more
    /// (an empty curve is refused where the rule reads the field), its breaks strictly
    /// increasing from 0 to 1, no two closer than the rounding the algebra's union of breaks
    /// merges (`algebra::breaks_merge`). The kernel makes every Mixed side and trim curve on
    /// `[0, 1]` (the rule reads the sides' ends at 0 and 1), and its algebra refines two curves
    /// to the union of their breaks, so a curve over another range, or with breaks out of
    /// order, would leave the two with different segment counts.
    fn validate_read(&self, field: &'static str) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// Whether two of the sorted `breaks` lie within the rounding the Mixed algebra's union
/// merges (`algebra::breaks_merge`) but are not one break to its refinement
/// (`algebra::breaks_coincide`).
///
/// The check is conservative: it may refuse a record the algebra would combine soundly, in
/// two cases. It pools the trim curve's breaks, though the rule only evaluates that curve and
/// never combines it with another; and it tests every pair within merging distance, though
/// `union` compares a break only with the last break it kept (with `x`, `y` coinciding,
/// `y`, `z` merging and `x`, `z` not merging, `union` drops `y`, keeps `z`, and never
/// compares `y` with `z`). Both need two breaks that merge but do not coincide: on `[0, 1]`
/// their gap `y - x` exceeds `1e-14·(1 + |y|) >= 1e-14` and is at most
/// `1e-13·(1 + |y|) <= 2e-13`. So only a record holding two breaks `1e-14` to `2e-13` apart
/// can be over-refused; the records the kernel writes for its own Mixed faces pass (the
/// round-trip tests rebuild each of them).
fn mixed_breaks_split(breaks: &[f64]) -> bool { panic!("not supported in this build (Molding)") }

/// A support or net of a corner's: a NURBS form (corners' faces are not blends here).
fn corner_surface(s: &SupportRecord, field: &'static str) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }

impl CornerRecord {
    /// The structural check: every curve and surface as their own checks, its numbers
    /// finite, a positive radius and tolerance, a torus label on a Swept turn's net, a
    /// bounded End.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// A drafted face's surface (`offset::draft`): the face's surface before the draft, the
/// sense of its outer faceuse and the draft, its net the drafted plane or cone.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DraftRecord {
    /// The face's surface before the draft: its label and NURBS form.
    pub source: SupportRecord,
    /// Whether the face's outer faceuse runs with the surface's normal.
    pub outward: bool,
    /// The neutral plane's origin.
    pub neutral_origin: [f64; 3],
    /// The neutral plane's unit normal.
    pub neutral_normal: [f64; 3],
    /// The unit pull.
    pub pull: [f64; 3],
    /// The draft angle, radians.
    pub angle: f64,
    /// The net, the drafted plane or cone: its label and NURBS form.
    pub net: SupportRecord,
}

impl DraftRecord {
    /// The structural check: the two surfaces NURBS forms with a plane, cylinder or cone
    /// label (the net a plane or a cone), every number finite.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// One station of a multi-section blend's cross-section (`sweep::section_blend`): its point
/// and how the blend leaves it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SectionFrameRecord {
    /// The point.
    pub p: [f64; 3],
    /// The direction the blend leaves in.
    pub leave: [f64; 3],
    /// The curvature vector along `leave`.
    pub bend: [f64; 3],
    /// The arc-length derivative of `bend` along `leave`.
    pub bend_change: [f64; 3],
}

/// The continuity a multi-section blend holds at an end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EndOrderRecord {
    /// Position.
    G0,
    /// And tangent direction.
    G1,
    /// And curvature.
    G2,
    /// And change of curvature.
    G3,
}

/// A motion a net took (`Transform`'s arguments): the placement's origin and axes as
/// stored, and the scale applied first.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MotionRecord {
    /// The placement's origin.
    pub origin: [f64; 3],
    /// The placement's x axis.
    pub x_axis: [f64; 3],
    /// The placement's y axis.
    pub y_axis: [f64; 3],
    /// The scale, when given.
    pub scale: Option<[f64; 3]>,
}

/// A multi-section blend's surface (`sweep::section_blend`, #3140): its cross-sections, end
/// orders and crowns, the motions its net took since it was made, and the net.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SectionBlendRecord {
    /// The cross-sections in order, each its stations.
    pub sections: Vec<Vec<SectionFrameRecord>>,
    /// The continuity at the first and the last section.
    pub orders: [EndOrderRecord; 2],
    /// The crowns at the first and the last section.
    pub crown: [f64; 2],
    /// The motions, in order.
    pub motions: Vec<MotionRecord>,
    /// The net.
    pub net: NurbsSurfaceRecord,
}

impl SectionBlendRecord {
    /// The structural check: the net a NURBS form, every number finite. What the blend
    /// itself refuses (counts, crowns, coincident sections) its rebuild refuses.
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}

/// How a weld bead's span ends (`blend::weld_bead::BeadEnd`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BeadEndRecord {
    /// Cut off square to the joint, in the station's plane.
    Square,
    /// A 45-degree ramp down to the end's point on the joint.
    Taper,
    /// Rounded within one bead reach.
    Round,
}

/// A shaped end's leg law (`blend::foot_blend::FootRamp`): the face's piece is the end's zone,
/// from `full` (the whole section) to `tip` (the root alone), the legs and the sagitta the
/// weld's times the shape's share between.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FootRampRecord {
    /// Where the whole section stands, the leader's parameter.
    pub full: f64,
    /// Where the bead ends in a point on the root, the leader's parameter.
    pub tip: f64,
    /// The shape: `Taper` or `Round`.
    pub end: BeadEndRecord,
}

/// A foot blend's section face (`blend::foot_blend`, a weld bead's, #15129): its definition
/// (the supports and the face's side on each, the leader and the face's piece of it, the legs,
/// the sagitta, the weld's spans and end shapes, the face's leg law at a shaped end, the fit
/// tolerance and the motions its net took) and its net. A kind of its own, not fields added to an older record, so no reader
/// that predates it can read a bead as another kind.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FootBlendRecord {
    /// The supports S1, S2, by value (faces: NURBS forms with their kinds).
    pub supports: [SupportRecord; 2],
    /// Each face's side, `+1` or `-1`: the face leaves the root along `side (n x e')`, `n` the
    /// support's own normal there and `e'` the leader's tangent.
    pub sides: [f64; 2],
    /// The leader: the joint edge's curve as its B-spline form.
    pub leader: NurbsCurveRecord,
    /// The face's piece of the leader's parameter, `a < b`.
    pub interval: [f64; 2],
    /// The legs on S1 and S2, straight from the root to the toe.
    pub legs: [f64; 2],
    /// The arc's height over the chord: `> 0` convex, `< 0` concave, 0 the chord.
    pub sagitta: f64,
    /// The weld's spans along the leader, as its parameters, ascending and not overlapping
    /// ([`crate::surface::procedural_blend::bead::BeadSpan::along`] joins two that touch); the face's
    /// piece lies in one of them.
    pub spans: Vec<[f64; 2]>,
    /// The end shape at each span's start and end.
    pub ends: [BeadEndRecord; 2],
    /// The face's leg law, where its piece is a shaped end's zone; absent elsewhere.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ramp: Option<FootRampRecord>,
    /// The fit tolerance the net was made to (checked at samples, not proved).
    pub tol: f64,
    /// The motions, in order.
    pub motions: Vec<MotionRecord>,
    /// The net: a B-spline surface, or the NURBS form of the plane that carries the face
    /// (`net_kind`).
    pub net: NurbsSurfaceRecord,
    /// The net's kind, a label beside its form: [`SupportKindRecord::Free`], a B-spline
    /// surface, or [`SupportKindRecord::Plane`], the plane a copy of a flat bead's face is
    /// (the definition's net is proved to lie in it). Absent (and not written) for a
    /// B-spline net, so such a record reads and writes as it did before the kind.
    #[serde(default, skip_serializing_if = "SupportKindRecord::is_free")]
    pub net_kind: SupportKindRecord,
}

impl FootBlendRecord {
    /// The structural check: the supports NURBS forms (a foot blend runs on faces), the leader
    /// and the net as their own checks, the net's kind free or a plane, the sides `+1` or `-1`, the legs and the tolerance
    /// finite and positive, the sagitta finite, the piece and the spans finite, each `a < b`,
    /// the spans ascending and not overlapping (they may touch) and the piece inside one of
    /// them, a leg law's ends the piece's (its tip one of them) and its shape tapered or
    /// rounded, and the motions' numbers finite. The rebuild checks what the numbers mean (the piece on the leader, the feet, the
    /// net against its rebuild).
    ///
    /// # Errors
    ///
    /// The first [`RecordError`] met.
    pub fn validate(&self) -> Result<(), RecordError> { panic!("not supported in this build (Molding)") }
}
