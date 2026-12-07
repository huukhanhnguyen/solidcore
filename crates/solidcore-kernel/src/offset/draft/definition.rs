// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The draft's definition: the pull, the drafted surface it certifies and how it is rebuilt
//! (`offset::draft`'s module docs). The surface layer names it, so the kernel keeps it; the
//! draft operation is the offset layer's.

use crate::blend::fillet_section::interval::Ivl;
use crate::blend::fillet_section::station::as_b_spline;
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::certified::{above, distance, unit, unit_error};
use crate::geom::tol::are_same;
use crate::kernel::Kernel;
use crate::math::{det, Point3, Vec3, EFF_ZERO};
use crate::nurbs::b_spline_curve::ControlPointForm;
use crate::nurbs::b_spline_surface::p1::SurfParamType;
use crate::nurbs::b_spline_surface::BSplineSurface;
use crate::nurbs::math::{gamma, CPoint, NOW};
use crate::nurbs::srf_basic::Surface as Nurb;
use crate::offset::construction::sheets::offset_bound;
use crate::surface::cone::Cone;
use crate::surface::implicit::{lies_on, AnalyticSupport, Implicit};
use crate::surface::surface::{Surface, SurfaceKind};
use crate::{Result, SolidError};

/// The operation a draft's failures name.
pub const OP: &str = "offset::draft";

const OP_RECERTIFY: &str = "offset::draft::DraftDefinition::recertify";

/// The largest departure of |axis · pull| from 1 at which a cone's axis counts as along the
/// pull (the capi's).
const AXIS_ALONG_PULL: f64 = 1e-9;

/// The largest |n · pull| at which a plane counts as parallel to the pull (the capi's input
/// threshold, compared as computed).
const PLANE_ACROSS_PULL: f64 = 1e-6;

/// The smallest |pull · neutral normal| (or |axis · neutral normal|) at which the neutral
/// plane crosses the pull (the capi's input threshold, compared as computed).
const PULL_ACROSS_PLANE: f64 = 1e-12;

/// How well `1 - (n . N)^2`, the divisor that places a plane's hinge, must be known: its
/// enclosure's width at most this fraction of its lower end. Below it the hinge's point and
/// direction are not known to the rounding the re-certification checks, and the face is
/// refused ([`DraftRefusal::PlaneParallelToNeutral`]): an angle below about 3e-5 radians
/// between the face and the neutral plane.
const HINGE_CONDITION: f64 = 1.0 / 1_048_576.0;

/// A vector of rounded intervals ([`Ivl`]): each component holds the exact value of the
/// expression it was computed by, on the given doubles it started from.
type Ivl3 = [Ivl; 3];

/// A given vector as point intervals.
fn ivl3(v: Vec3) -> Ivl3 {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

fn ivl3_sub(a: Ivl3, b: Ivl3) -> Ivl3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 - b0, a1 - b1, a2 - b2]
}

fn ivl3_scaled(a: Ivl3, s: Ivl) -> Ivl3 {
    let [a0, a1, a2] = a;
    [a0 * s, a1 * s, a2 * s]
}

fn ivl3_dot(a: Ivl3, b: Ivl3) -> Ivl {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0 * b0 + a1 * b1 + a2 * b2
}

fn ivl3_cross(a: Ivl3, b: Ivl3) -> Ivl3 { panic!("not supported in this build (Molding)") }

/// The sign of the exact value an interval holds: `Some(1.0)` or `Some(-1.0)` when the
/// interval proves it, `None` when it holds 0 (or is not a number).
pub fn proved_sign(x: Ivl) -> Option<f64> { panic!("not supported in this build (Molding)") }

/// A draft: the neutral plane through `neutral_origin` with the unit normal `neutral_normal`,
/// the unit `pull`, and the draft angle in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Draft {
    neutral_origin: Point3,
    neutral_normal: Vec3,
    pull: Vec3,
    /// The draft angle, in radians.
    pub angle: f64,
}

/// Why a face cannot be drafted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DraftRefusal {
    /// The face's surface is neither a plane nor a cone or cylinder, nor straight in one
    /// direction (a sweep, whose drafted wall is [`DraftRefusal::NotExtrusionAlongPull`]'s).
    NotPlaneOrCone,
    /// The face is a plane not parallel to the pull.
    PlaneAcrossPull,
    /// The face is a plane and the pull lies in the neutral plane.
    PullInNeutralPlane,
    /// The face is a plane parallel to the neutral plane, or so near it that its hinge is
    /// not proved to [`HINGE_CONDITION`]: it has no hinge to turn about.
    PlaneParallelToNeutral,
    /// The face is a plane whose hinge makes too small an angle α with the pull for the
    /// draft: no turn about it leaves the face at the draft angle θ to the pull
    /// (|sin θ| > sin α).
    AngleBeyondHinge,
    /// The face is a plane whose hinge runs along the pull: no sense leans it in.
    HingeAlongPull,
    /// The face is a cone or cylinder whose axis does not run along the pull.
    AxisNotAlongPull,
    /// The face is a cone or cylinder whose axis lies in the neutral plane.
    AxisInNeutralPlane,
    /// The face is a cone or cylinder whose sense (towards or away from its axis) is not
    /// proved: its normal is square to the direction away from the axis within rounding, or
    /// its net is not clamped in both directions (the sense is read at the net's corners;
    /// a periodic or unclamped net is refused, not guessed).
    SenseNotProved,
    /// The face is a cone whose radius where its axis crosses the neutral plane is not
    /// positive: the neutral plane is at or past its apex, so there is no hinge circle.
    NeutralPlanePastApex,
    /// The drafted cone would close within the face's span (its radius at a control point
    /// not positive, its slope infinite), or its net could not be edited.
    ConeCloses,
    /// The face's surface is straight in one direction but not swept along the pull from a
    /// section across it: only such a side is drafted as a ruled wall so far (#22809).
    NotExtrusionAlongPull,
    /// The face is swept along the pull and the neutral plane does not run across the pull.
    NeutralNotAcrossPull,
    /// The face is swept along the pull and its drafted wall folds: the draft moves a section
    /// past a centre of its curvature within the wall's span.
    WallFolds,
    /// The face is swept along the pull and its drafted wall is not certified within its
    /// bound (its offset sections not proved regular, or not reached).
    WallNotCertified,
}

impl Draft {
    /// A draft about the plane through `neutral_origin` with normal `neutral_normal`,
    /// pulled along `pull`, by `angle` radians; the directions are made unit.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] for a direction not finite or not longer than 1e-12, or
    /// an origin or angle not finite.
    pub fn new(
        neutral_origin: Point3,
        neutral_normal: Vec3,
        pull: Vec3,
        angle: f64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The neutral plane's origin.
    #[must_use]
    pub const fn neutral_origin(&self) -> Point3 {
        self.neutral_origin
    }

    /// The neutral plane's unit normal.
    #[must_use]
    pub const fn neutral_normal(&self) -> Vec3 {
        self.neutral_normal
    }

    /// The unit pull.
    #[must_use]
    pub const fn pull(&self) -> Vec3 {
        self.pull
    }

    /// The angle, radians.
    #[must_use]
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// A draft from its stored numbers, bit for bit (a record's): the directions must be
    /// unit to the rounding of making them so. [`unit`] leaves each component within
    /// [`unit_error`] of the exact unit vector's, so the vector within `2 unit_error`
    /// (`sqrt 3 < 2`) of length 1; its computed length is within [`distance`]'s bound of
    /// that; `len - 1` is exact (Sterbenz) and the check's own two roundings are covered by
    /// `1 + gamma_2`.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] for a number not finite or a direction not unit.
    pub(crate) fn from_parts(
        neutral_origin: Point3,
        neutral_normal: Vec3,
        pull: Vec3,
        angle: f64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// This draft moved by `rotate_n_move` after the uniform scale `factor`, its directions
    /// made unit as [`Draft::new`] makes them.
    fn moved(&self, rotate_n_move: &Axis2Placement, factor: f64) -> Result<Self> { panic!("not supported in this build (Molding)") }
}

/// A plane's drafted plane: the hinge's point and unit direction, the turn about it that
/// leaves the face at the draft angle to the pull, and the drafted unit normal.
#[derive(Debug, Clone, Copy)]
pub struct PlaneDraft {
    /// A point of the hinge.
    pub hinge: Point3,
    /// The hinge's unit direction.
    pub axis: Vec3,
    /// The turn about the hinge, in radians.
    pub turn: f64,
    normal: Vec3,
}

/// The plane through `origin` with outward unit normal `n` drafted by `draft`.
pub fn plane_draft(
    origin: Point3,
    n: Vec3,
    draft: &Draft,
) -> std::result::Result<PlaneDraft, DraftRefusal> { panic!("not supported in this build (Molding)") }

/// A cone's drafted cone: the hinge circle's centre and its height on the cone, the radius
/// there, the slope along the pull before and after the draft, `sense`, the pull along the
/// cone's axis (1) or against it (−1), and `lean`, the face looking away from the axis (1)
/// or towards it (−1).
#[derive(Debug, Clone, Copy)]
pub struct ConeDraft {
    /// The cone's own unit axis, the way the pull runs (the pull is along it within the
    /// capi's 1e-9; the drafted cone is about the cone's axis, so it stays a cone).
    pub along: Vec3,
    /// The centre of the cone's circle on the neutral plane.
    pub centre: Point3,
    v0: f64,
    /// The radius on the neutral plane.
    pub r0: f64,
    /// The slope of the radius along the pull.
    pub slope: f64,
    turned: f64,
    sense: f64,
    /// Which way the drafted face leans: away from the axis (+1) or towards it (-1).
    pub lean: f64,
}

/// The sign of `r . (S_u x S_v)` on the net `net` of a surface about the axis through
/// `on_axis` along `x_axis x y_axis`, `r` the direction away from the axis: 1 where the
/// surface's normal looks away from its axis, -1 where it looks towards it; `None` where no
/// corner of the net proves it, or two corners disagree.
///
/// The sign is proved, not estimated. At a corner of a net clamped in both directions
/// (end knots of multiplicity degree + 1, the first and last spans not empty) the surface
/// is the corner control point `P_c`, and each first derivative is a positive multiple of
/// `±(P_n - P_c)`, `P_n` the corner's neighbour in that direction (+ at the start of the
/// knots, − at the end), the multiple `p / span · w_n / w_c` (Piegl and Tiller, *The NURBS
/// Book*, 2nd ed., eq. 4.9 and §4.4). With the stored homogeneous points `Pw` and positive
/// weights, `w_c w_n (P_n - P_c) = w_c Pw_n - w_n Pw_c` and `w_c (P_c - O) = Pw_c - w_c O`,
/// and with `z = x_axis x y_axis` unnormalised, `|z|^2 r = |z|^2 d - (d . z) z`: so the
/// sign is that of `|z|^2 (d . N) - (d . z)(z . N)`, `d = Pw_c - w_c O` and
/// `N = a_u x a_v` the two scaled derivatives, a polynomial in the stored numbers. It is
/// evaluated in rounded interval arithmetic ([`Ivl`]), which encloses the exact value, and
/// read only where the enclosure excludes 0. The four corners are tried (a cone's corner at
/// its apex has a zero derivative); the sign of a cone's normal against its radial
/// direction is the same everywhere off the apex, so proved corners agree on a valid net.
///
/// # Errors
///
/// Those of reading the net's knots and control points.
pub fn net_sense(
    net: &BSplineSurface,
    on_axis: Point3,
    x_axis: Vec3,
    y_axis: Vec3,
) -> Result<Option<f64>> { panic!("not supported in this build (Molding)") }

/// The cone `cone` drafted by `draft`, `outward` whether the face's outer faceuse runs with
/// the surface's normal.
pub fn cone_draft(
    cone: &Cone,
    outward: bool,
    draft: &Draft,
) -> Result<std::result::Result<ConeDraft, DraftRefusal>> { panic!("not supported in this build (Molding)") }

/// Maps a net edit that fails with an operation failure (`SolidError::is_operation_failure`)
/// to the refusal [`DraftRefusal::ConeCloses`]; any other error is passed on.
fn cone_edit<T>(r: Result<T>) -> Result<std::result::Result<T, DraftRefusal>> { panic!("not supported in this build (Molding)") }

impl Cone {
    /// Not upstream (SolidCraft's `drafted_cone`, tangency-labs/smlib#27, #53): the cone a
    /// face on this cone or cylinder about the pull becomes drafted by `draft`, about its
    /// circle on the neutral plane, so that it leans in going along the pull; `outward`,
    /// whether the face's outer faceuse runs with the surface's normal, says whether the face
    /// looks away from the axis (a pin, its radius shrinking along the pull) or towards it (a
    /// hole, growing). The NURB keeps its parameters, each control point moved radially by
    /// the new radius over the old at its height, so the face's UV trims stay valid: for a
    /// cylinder [`Cone::lean_cylinder`], for a cone the same edit on [`Cone::base_mut`], then
    /// the analytic data rebuilt. The result carries no definition; [`draft_surface`] gives
    /// it one.
    ///
    /// # Errors
    ///
    /// The errors of the evaluations, the edits and the rebuild that are no operation failure
    /// (`SolidError::is_operation_failure`). A pull not along the axis, an axis in the neutral
    /// plane, a sense not proved, or a cone that would close within the face's span is an
    /// `Ok(Err(refusal))`, as is an operation failure of the edits.
    pub fn drafted_about_plane(
        &self,
        k: &Kernel,
        outward: bool,
        draft: &Draft,
    ) -> Result<std::result::Result<Cone, DraftRefusal>> { panic!("not supported in this build (Molding)") }

    /// A radial edit keeps its source axis. End-circle recognition supplies the
    /// parameter conventions, but its fitted centres must not redefine that axis.
    /// Use the positive neutral circle as origin and certify both the implicit
    /// support and its UV parametrisation on the edited form.
    fn drafted_on_source_axis(
        &self,
        k: &Kernel,
        form: BSplineSurface,
        d: ConeDraft,
    ) -> Result<Cone> { panic!("not supported in this build (Molding)") }
}

/// How far past the face's own span along the pull a drafted extrusion's wall is built, as a
/// fraction of that span, at each end: its two rows of rulings stand off the face, so the
/// faces beside it meet the wall inside its net rather than on its edge.
const WALL_MARGIN: f64 = 0.125;

/// The bound a drafted extrusion's wall is built and certified to: a tenth of the kernel's
/// zone tolerance, as a blend's spans are (`target = 0.1 * tol`).
pub fn wall_target(k: &Kernel) -> f64 {
    0.1 * k.tolerances.zone_tol_3d
}

/// The source of a drafted extrusion's wall ([`wall_of`]): the face's surface, a surface
/// swept straight along the pull, as its net with the straight direction as v (two columns),
/// continued straight to the wall's two rows.
pub struct Wall {
    /// The source's net continued to `[v_a, v_b]`, its straight direction v.
    pub net: Nurb,
    /// Whether the source's straight direction is its u (the net above is its transpose).
    pub swapped: bool,
    /// The signed distances along the net's normal (`S_u x S_v`) of the two rows'
    /// sections: `-h tan(angle)` outward, `h` a row's height along the pull above the
    /// neutral plane.
    pub d: [f64; 2],
    /// The rounding of continuing the source's rows to the wall's.
    rounding: f64,
}

/// The Euclidean point of a control point (its weight divided out).
fn euclid(c: CPoint) -> Point3 { panic!("not supported in this build (Molding)") }

/// The wall a face on `source` drafted by `draft` stands on, when `source` is swept straight
/// along the pull from a section across it (the side of an extruded outline) and the neutral
/// plane runs across the pull. The section is the net's rows' first points: each row's two
/// points one vector along the pull apart, all to the zone tolerance, every row's first
/// point at one height along the pull. `span`, the wall's `[v_a, v_b]` in the source's straight parameter,
/// is the net's when re-certifying one; `None` builds a new one, past the source's span by
/// [`WALL_MARGIN`] of it at each end, and a further margin at an end whose row would stand
/// on the neutral plane (a row is the section moved by its height, which must not be 0).
///
/// # Errors
///
/// Those of the source's NURB form and of making the net. A source that is not such a
/// sweep, or a neutral plane not across the pull, is an `Ok(Err(refusal))`.
pub fn wall_of(
    k: &Kernel,
    source: &Surface,
    outward: bool,
    draft: &Draft,
    span: Option<[f64; 2]>,
) -> Result<std::result::Result<Wall, DraftRefusal>> { panic!("not supported in this build (Molding)") }

/// The certified distance of `net` (the wall's straight direction as v, two columns, on
/// the wall's own v knots) from the drafted surface of `wall`: the ruled surface between the
/// wall's two rows' sections each offset by its distance along the net's normal. That
/// surface is linear across, so the distance is the larger of the two rows', each a row of
/// `net` against its offset section ([`offset_bound`] of the row swept along the wall's
/// straight direction, against the wall's net offset by the row's distance), plus the
/// rounding of continuing the source to the wall. Infinite where a row is not certified.
///
/// # Errors
///
/// `InvalidInput` for a net not of that shape; those of [`offset_bound`].
pub fn wall_distance(k: &Kernel, wall: &Wall, net: &Nurb) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// A drafted surface's definition: the face's surface before the draft, whether the face's
/// outer faceuse runs with its normal, and the draft. Its net is the drafted plane or cone,
/// which is the definition's surface (bound 0), or for a face swept along the pull the
/// certified ruled wall of [`drafted_extrusion`] (bound [`wall_target`]).
#[derive(Debug, Clone)]
pub struct DraftDefinition {
    /// The face's surface before the draft (a plane, cone or cylinder), without a
    /// definition of its own.
    pub(crate) source: Box<Surface>,
    /// Whether the face's outer faceuse runs with the surface's normal.
    pub(crate) outward: bool,
    /// The draft.
    pub(crate) draft: Draft,
    /// The net's bound from the definition: 0 for a plane or cone, [`wall_target`] for a
    /// face swept along the pull.
    pub(crate) bound: f64,
}

impl DraftDefinition {
    /// A definition on a copy of `source`.
    ///
    /// # Errors
    ///
    /// Those of copying the surface.
    pub fn create(k: &Kernel, source: &Surface, outward: bool, draft: Draft) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The face's surface before the draft.
    #[must_use]
    pub fn source(&self) -> &Surface {
        &self.source
    }

    /// Whether the face's outer faceuse runs with the surface's normal.
    #[must_use]
    pub const fn outward(&self) -> bool {
        self.outward
    }

    /// The draft.
    #[must_use]
    pub const fn draft(&self) -> &Draft {
        &self.draft
    }

    /// The net's certified distance from the definition: 0 for a plane or cone, the net is
    /// its surface; for a face swept along the pull, the bound its wall is certified to.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// The analytic surface the definition derives, as its implicit equation.
    fn derived(&self, k: &Kernel) -> Result<Implicit> { panic!("not supported in this build (Molding)") }

    /// Re-certifies `net` against this definition: the net's analytic kind is the drafted
    /// one's (a plane for a plane, a cone for a cone or cylinder), and its NURBS form lies on
    /// both its own analytic surface and the one the definition derives ([`lies_on`]).
    /// Returns the distance proved, 0.
    ///
    /// # Errors
    ///
    /// `InvalidInput` naming what fails; those of the derivation and of making the forms.
    pub fn recertify(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// [`DraftDefinition::recertify`] of a face swept along the pull: the net is a B-spline
    /// ruled between two rows in the source's parameters, and its certified distance from
    /// the ruled wall the definition derives over the net's own span ([`wall_distance`]) is
    /// within the definition's bound. Returns that distance.
    fn recertify_wall(&self, k: &Kernel, net: &Surface) -> Result<f64> { panic!("not supported in this build (Molding)") }

    /// Moves the definition with its net (`Transform`): the source surface, the neutral
    /// plane and the pull by the same motion, the angle kept.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a scale that is not uniform and positive (a draft is not kept
    /// under it); those of the source's transform.
    pub fn transform(
        &mut self,
        k: &Kernel,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
        depth: usize,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }
}
