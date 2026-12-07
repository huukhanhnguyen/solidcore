// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The unbend volume `SmUnbendVolume`: a map that flattens the cylindrical shells
//! about the unbend axis onto planes, like unbending sheet metal (the inverse of the
//! bend volume).
//!
//! Upstream: `source/SMLib/src/SmUnbendVolume.cpp`, `source/SMLib/inc/SmUnbendVolume.h`.
//!
//! The simple map takes the parameter point `(u, v, w)` to `(r, d theta, w)` with
//! `r = sqrt(u^2 + v^2)`, `theta = atan2(v, u)` and `d` the neutral distance. It is
//! singular on the `w` axis and discontinuous across the half plane `v = 0, u < 0`.
//! The orient map places the unbend frame (origin, mid direction, binormal, axis) in
//! in-space.
//!
//! | Rust                                              | Upstream                                       |
//! |---------------------------------------------------|------------------------------------------------|
//! | [`UnbendVolume`]                                  | `SmUnbendVolume` (members `m_dUnbendNeutralDist`, `m_dSingularityTol`) |
//! | [`UnbendVolume::new`], `Default`                  | `SmUnbendVolume(const SmContext*)`             |
//! | [`UnbendVolume::create`]                          | `SmUnbendVolume(crContext, Center, Axis, MidDir, NeutralDist, SingularityTol)` |
//! | [`Volume::copy`] (unbend arm)                     | `SmUnbendVolume(const SmUnbendVolume&, SmBoolean)`, `Copy` |
//! | `Drop` (implicit)                                 | `~SmUnbendVolume`                              |
//! | [`Volume::approx_eq`] (unbend arm), [`UnbendVolume::members_eq`] | `operator==`                    |
//! | [`UnbendVolume::natural_param_domain`]            | `GetNaturalParamDomain`                        |
//! | [`UnbendVolume::legal_min_u`]                     | `GetLegalMinU`                                 |
//! | [`Volume::unbend_origin`], [`Volume::unbend_axis`], [`Volume::unbend_mid_dir`], [`Volume::unbend_binormal`] | `GetUnbendOrigin`, `GetUnbendAxis`, `GetUnbendMidDir`, `GetUnbendBinormal` |
//! | [`UnbendVolume::unbend_neutral_dist`], [`UnbendVolume::singularity_tol`] | `GetUnbendNeutralDist`, `m_dSingularityTol` (`GetSingularityTol`) |
//! | [`UnbendVolume::evaluate`]                        | `Evaluate`                                     |
//! | [`UnbendVolume::evaluate_simple`]                 | `EvaluateSimple`                               |
//! | [`UnbendVolume::evaluate_bounding_box_simple`]    | `EvaluateBoundingBoxSimple`                    |
//! | [`UnbendVolume::trim_param_bounding_box_simple`]  | `TrimParamBoundingBoxSimple`                   |
//! | [`UnbendVolume::inv_evaluate_guess_point_simple`] | `InvEvaluateGuessPointSimple`                  |
//! | [`UnbendVolume::global_point_solve_simple`]       | `GlobalPointSolveSimple`                       |
//! | [`UnbendVolume::local_point_solve_simple`]        | `LocalPointSolveSimple`                        |
//! | [`UnbendVolume::is_bounded_simple`]               | `IsBoundedSimple`                              |
//! | [`UnbendVolume::is_on_boundary_simple`]           | `IsOnBoundarySimple`                           |
//! | [`UnbendVolume::is_point_in_param_domain_simple`] | `IsPointInParamDomainSimple`                   |
//! | [`UnbendVolume::is_line_in_param_domain_simple`]  | `IsLineInParamDomainSimple`                    |
//! | [`UnbendVolume::is_curve_in_param_domain_simple`] | `IsCurveInParamDomainSimple`                   |
//! | [`UnbendVolume::read_from_db`]                    | `ReadFromDB`                                   |
//! | [`UnbendVolume::write_to_db`]                     | `WriteToDB` (the members, before the base data) |
//! | [`UnbendVolume::make_exact_b_spline_1st_out_surface`] | `MakeExactBSpline1stOutSurface` (in no unit in units.json; called by `SrfInVolume::make_exact_b_spline_if_possible_with`) |
//! | [`UnbendVolume::make_exact_b_spline_1st_out_curve`] | `MakeExactBSpline1stOutCurve` (in no unit in units.json; called by `CrvInVolume::make_exact_b_spline_if_possible_with`) |
//! | [`UNBEND_VOLUME_TYPE`], [`is_kind_of`], [`Volume::type_code`] and friends | `GetType`, `GetTypeString`, `GetClassString` (`SM_COMMON`), `IsKindOf` |
//!
//! Deviations:
//! - **Volume base.** The unbend is the [`VolumeKind::Unbend`] variant of a
//!   [`Volume`], which holds the orient and next maps; the virtual overrides are
//!   dispatched from [`Volume`] (`surface::volume::p1`). The methods that read the
//!   frame or map through the whole volume take that volume.
//! - **Constructor.** The component constructor is not in the unit's function list
//!   (nothing else owns it) but is ported as [`UnbendVolume::create`] because it is
//!   the only way upstream builds a usable unbend. Its zero-vector repair compares
//!   `Unitize`'s `SM_ERR_INVALID_INPUT` with `SM_ERR`, so the first two repair
//!   branches never run; ported as it behaves (as for the twist volume). A neutral
//!   distance below the clamped singularity tolerance becomes `1.0`. Contexts and the
//!   `SE_MSG` reports are dropped.
//! - **Default construction.** A default-constructed unbend has neutral distance `0`
//!   and singularity tolerance `SM_UNDEF_DOUBLE` (the member initializer)
//!   ([`UnbendVolume::new`]).
//! - **`operator==`** assigns the neutral-distance comparison and then overwrites it
//!   with the singularity-tolerance comparison; only the latter decides (kept,
//!   [`UnbendVolume::members_eq`]).
//! - **Bounding boxes.** `EvaluateBoundingBoxSimple` maps the twelve edges of the
//!   parameter box through the whole volume (upstream's lines that would make it a
//!   simple map for the duration are commented out), so the boxes are out-space
//!   boxes; kept. An edge of zero length makes `SmLine::CreateLineSegment` fail and
//!   leaves upstream reading a null or already deleted line:
//!   [`SolidError::InvalidInput`]. A failed `CalculateBoundingBox` (status ignored
//!   upstream) leaves the previous edge's boxes in place. The parameter pseudo box is
//!   unused upstream and dropped; the aliasing copies of the inputs are not needed.
//! - **Solvers.** `GlobalPointSolveSimple` checks the *projection* point with
//!   [`Volume::is_point_in_param_domain`] (`SmVolume::IsPointInParamDomain`, unit
//!   `surface.volume_p2`), as upstream. The solvers return upstream's
//!   `rbFoundAnswer` (`true` whenever they succeed); the volume itself
//!   (`m_apObjects[0] = this`) is the caller's object handle. The unused parameter
//!   guess of the local solve is dropped.
//! - **`IsCurveInParamDomainSimple`** builds the half-plane `SmPlane` and asks
//!   `SmCurve::HasPlaneCrossings`, which needs `SmSurface::GlobalCurveIntersect`
//!   (the plane intersector).
//! - **`IsPointInParamDomainSimple`** passes one boolean for all three out-flags of
//!   `IsOnBoundarySimple`, whose last write `rbOnW = FALSE` then makes it return
//!   `FALSE`: every point is in the domain (ported as that constant; it also decides
//!   degenerate segments of `IsLineInParamDomainSimple` and the domain check of
//!   `GlobalPointSolveSimple`).
//! - **`IsLineInParamDomainSimple`** compares the end points' `y` with the
//!   singularity tolerance (not zero) in its discontinuity test; ported as written.
//! - **`ReadFromDB`** reads the two members, then the base data
//!   ([`Volume::read_base_from_db`], status ignored as upstream). Filling a given object (`rpNewVolume != NULL`) is not
//!   modelled; a new volume is always made.
//! - **Unused arguments** upstream ignores (the from-left flags, zero-tangent and
//!   zero-sampling options of the evaluations, the parameter domain of
//!   `IsOnBoundarySimple`) are dropped where the call is local to this module.
//! - **`MakeExactBSpline1stOutCurve`** takes the input space as a flag, as the surface
//!   variant, and returns the new curve (`None` for upstream's `NULL`). The statuses
//!   upstream ignores (the sample `EvaluatePoint`s, the end-point `MapPoint` /
//!   `EvaluatePoint`, `CCWAngleBetween`) leave the previous value
//!   ([`Vec3::UNDEF`] for points, `0` for angles; upstream's angles are then
//!   uninitialised). The unused plane-distance sums and the debug drawing are dropped.
//! - **`MakeExactBSpline1stOutSurface`** takes the input space as a flag
//!   (`in_space`: `SM_VS_IN_SPACE`; otherwise `SM_VS_PARAM_SPACE`, so the invalid-space
//!   `SM_ERR` has no counterpart) and returns the new surface (`None` for upstream's
//!   `NULL`). The statuses upstream ignores (the sample and corner evaluations,
//!   `EvaluateNormal`, `CCWAngleBetween`, `SetMinMax`) leave
//!   the previous value, as upstream's out-params do (the defaults are
//!   [`Vec3::UNDEF`]; the angle starts at `0`); [`SolidError::Unported`] still
//!   propagates. The debug drawing is dropped.
//! - **Recursion:** none here; the next-map compounding recurses through
//!   [`Volume::map`] as in `surface::volume::p1`.

use crate::curve::crv_in_volume::CrvInVolume;
use crate::curve::curve::p2::Curve;
use crate::curve::curve::p4::has_plane_crossings;
use crate::curve::curve::p6::calculate_bounding_box_base;
use crate::curve::line::Line;
use crate::error::surface::SurfaceFailure;
use crate::error::{ignored, Result, SolidError};
use crate::geom::extent1d::Extent1d;
use crate::geom::extent2d::Extent2d;
use crate::geom::extent3d::Extent3d;
use crate::geom::geom_utility::p1::line_line_closest_point;
use crate::geom::pseudo_box::PseudoBox;
use crate::geom::solution_array::{Solution, SolutionArray, SolutionObject, SolutionType};
use crate::geom::tol::{
    approx_tol_3d, are_same, is_zero, is_zero_to_tol, SmallTopoType, ZONE_TOL_3D,
};
use crate::geom::transform::Transform;
use crate::geom::vector2d::{Point2, Vec2};
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::det;
use crate::math::{
    max2, BIG_DOUBLE, EFF_ZERO, EFF_ZERO_DEG, EFF_ZERO_RAD, EFF_ZERO_SQ, INFINITE_PARAMETER,
    UNDEF_DOUBLE,
};
use crate::nurbs::b_spline_curve::p2::BoundingBoxRequest;
use crate::nurbs::knots::Side;
use crate::surface::plane::p1::Plane;
use crate::surface::surface::p2::Surface;
use crate::surface::volume::p1::{
    concat_evals, is_kind_of as volume_is_kind_of, EvalOptions, Volume, VolumeKind,
};
use crate::surface::volume::p2::ignore_read;
use crate::topology::database_io::{DatabaseReader, DatabaseWriter, FileType};

/// `lSmpSize` of `MakeExactBSpline1stOutSurface`: the sample grid is
/// `(SMP_SIZE + 1) x (SMP_SIZE + 1)`.
const SMP_SIZE: u32 = 5;

/// `lSmpSize` of `MakeExactBSpline1stOutCurve`: the curve is sampled at
/// `CRV_SMP_SIZE + 1` points.
const CRV_SMP_SIZE: u32 = 11;

pub use crate::surface::volume::p1::UNBEND_VOLUME_TYPE;

const OP_EVAL: &str = "surface::unbend_volume::UnbendVolume::evaluate";
const OP_EVAL_SIMPLE: &str = "surface::unbend_volume::UnbendVolume::evaluate_simple";
const OP_BOX: &str = "surface::unbend_volume::UnbendVolume::evaluate_bounding_box_simple";
const OP_GLOBAL: &str = "surface::unbend_volume::UnbendVolume::global_point_solve_simple";

/// The highest derivative the unbend evaluations accept (`GW_MAX_DERIV`); the
/// derivatives above the third are zero.
pub const MAX_DERIV: usize = 5;

/// `SmUnbendVolume::IsKindOf`: `SmUnbendVolume_TYPE` or a base class's type.
#[must_use]
pub const fn is_kind_of(t: i64) -> bool {
    t == UNBEND_VOLUME_TYPE || volume_is_kind_of(t)
}

/// `(n+1)^3` for `n <= MAX_DERIV`.
const fn eval_size(n: usize) -> usize {
    (n + 1) * (n + 1) * (n + 1)
}

/// Unitizes in place as `SmVector3d::Unitize`: the unit vector (or `(0, 0, 1)` for a
/// zero vector) and whether it succeeded.
fn unitize(v: Vec3) -> (Vec3, bool) {
    match v.unitize() {
        Ok(u) => (u, true),
        Err(_) => (Vec3::Z, false),
    }
}

/// The members of `SmUnbendVolume`; its orient map (the unbend frame) and any next
/// maps live in the [`Volume`] holding it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnbendVolume {
    /// `m_dUnbendNeutralDist`: the distance along the mid direction from the unbend
    /// axis to the neutral plane.
    unbend_neutral_dist: f64,
    /// `m_dSingularityTol`: the smallest distance of a non-singular point from the
    /// singularity at `u = 0`.
    singularity_tol: f64,
}

impl Default for UnbendVolume {
    fn default() -> Self {
        Self::new()
    }
}

impl UnbendVolume {
    /// The default-constructed unbend (`SmUnbendVolume(const SmContext*)`): neutral
    /// distance `0` and singularity tolerance `SM_UNDEF_DOUBLE` (its member
    /// initializer).
    #[must_use]
    pub const fn new() -> Self {
        Self {
            unbend_neutral_dist: 0.0,
            singularity_tol: UNDEF_DOUBLE,
        }
    }

    /// An unbend with the given members as stored, unchecked (the state
    /// `ReadFromDB` builds).
    #[must_use]
    pub const fn from_members(unbend_neutral_dist: f64, singularity_tol: f64) -> Self {
        Self {
            unbend_neutral_dist,
            singularity_tol,
        }
    }

    /// The unbend volume about the in-space line through `center` along `axis`, the
    /// parameter `u` axis along `mid_dir`, neutral plane at `unbend_neutral_dist`
    /// (the component constructor; upstream's default `singularity_tol` is `0.01`).
    /// Bad input is repaired, never rejected: the tolerance is raised to
    /// `SM_ZONE_TOL_3D`, a neutral distance below it becomes `1.0`, zero vectors are
    /// replaced by a frame about the axis and a mid direction not perpendicular to
    /// the axis is projected (or, when parallel, replaced).
    #[must_use]
    pub fn create(
        center: Point3,
        axis: Vec3,
        mid_dir: Vec3,
        unbend_neutral_dist: f64,
        singularity_tol: f64,
    ) -> Volume { panic!("not supported in this build (Molding)") }

    /// `m_dUnbendNeutralDist` (`GetUnbendNeutralDist`).
    #[must_use]
    pub const fn unbend_neutral_dist(&self) -> f64 {
        self.unbend_neutral_dist
    }

    /// `m_dSingularityTol` (`GetSingularityTol`).
    #[must_use]
    pub const fn singularity_tol(&self) -> f64 {
        self.singularity_tol
    }

    /// The smallest legal `u` distance from the singular plane `u = 0`:
    /// `singularity_tol - SM_EFF_ZERO` (`GetLegalMinU`).
    #[must_use]
    pub fn legal_min_u(&self) -> f64 {
        self.singularity_tol - EFF_ZERO
    }

    /// The member part of `operator==`: upstream overwrites the neutral-distance
    /// comparison with the tolerance comparison, so only `SM_IS_ZERO` of the
    /// singularity tolerances decides.
    #[must_use]
    pub fn members_eq(&self, other: &Self) -> bool { panic!("not supported in this build (Molding)") }

    /// The parameter domain, unbounded in every direction (`GetNaturalParamDomain`).
    #[must_use]
    pub const fn natural_param_domain(&self) -> Extent3d { panic!("not supported in this build (Molding)") }

    /// Out-space position and partial derivatives `0..=n` (`n <= 5`) of the parameter
    /// point, `D[u][v][w]` (`Evaluate`): the unbend evaluated directly in the in-space
    /// frame of `volume`'s orient map, then compounded through its next maps when
    /// `opts.with_compounding`. `volume` is the volume holding this unbend. On the
    /// `w` axis the derivatives divide by zero (NaN / infinite values, as upstream).
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] (`SM_ERR_INVALID_INPUT`) for `n > 5`; the next
    /// maps' failures.
    pub fn evaluate(
        &self,
        volume: &Volume,
        param_point: Point3,
        n: usize,
        opts: &EvalOptions,
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// Projection-space position and partial derivatives `0..=n` (`n <= 5`) of the
    /// parameter point, `D[u][v][w]`, without orientation or compounding
    /// (`EvaluateSimple`).
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] (`SM_ERR_INVALID_INPUT`) for `n > 5`.
    pub fn evaluate_simple(&self, param_point: Point3, n: usize) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// The boxes containing the image of `param_box` (`EvaluateBoundingBoxSimple`),
    /// written into the requested outputs. An unbounded `param_box` gives an
    /// unbounded box and an unbounded pseudo box on the unbend frame. Otherwise each
    /// of the box's twelve edges is mapped through `volume` (the volume holding this
    /// unbend, with its orientation and next maps) as a curve, and the edges'
    /// boxes (`SmCurve::CalculateBoundingBox`, not expanded) are united.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] for an edge of zero length (upstream then reads a
    /// null or deleted line); [`SolidError::Unported`] from the edge boxes.
    pub fn evaluate_bounding_box_simple(
        &self,
        k: &Kernel,
        volume: &Volume,
        param_box: &Extent3d,
        proj_box: Option<&mut Extent3d>,
        proj_pseudo_box: Option<&mut PseudoBox>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The parameter box trimmed to the natural domain: unbounded, so a copy
    /// (`TrimParamBoundingBoxSimple`; upstream keeps boxes that touch the
    /// discontinuities).
    #[must_use]
    pub const fn trim_param_bounding_box_simple(&self, param_box: &Extent3d) -> Extent3d {
        *param_box
    }

    /// The parameter point mapping to `proj_point` (exact: the inverse map
    /// `(x cos(y / d), x sin(y / d), z)`), as the single guess of the Newton solvers
    /// (`InvEvaluateGuessPointSimple`).
    #[must_use]
    pub fn inv_evaluate_guess_point_simple(&self, proj_point: Point3) -> Vec<Point3> {
        vec![self.inverse(proj_point)]
    }

    /// The exact inverse of `proj_point`.
    fn inverse(&self, proj_point: Point3) -> Point3 { panic!("not supported in this build (Molding)") }

    /// Solves for the parameter point mapping to `proj_point`
    /// (`GlobalPointSolveSimple`). `solutions` is resized to one fresh solution;
    /// then, when `proj_point` (as a parameter point) is in `volume`'s compound
    /// parameter domain and in `param_domain` (within `SM_EFF_ZERO`), that solution
    /// is set to the exact inverse with value `0` and object `this` (the volume's
    /// handle). `volume` is the volume holding this unbend. Returns upstream's
    /// `rbFoundAnswer` (`true`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when either domain check fails; [`SolidError::Unported`] from the
    /// domain check.
    pub fn global_point_solve_simple<O: SolutionObject>(
        &self,
        volume: &Volume,
        proj_point: Point3,
        solutions: &mut SolutionArray<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Solves for the parameter point mapping to `proj_point`; no guess is needed
    /// (`LocalPointSolveSimple`): [`UnbendVolume::global_point_solve_simple`], whose
    /// solution replaces `solution`. Returns upstream's `rbFoundAnswer`.
    ///
    /// # Errors
    ///
    /// Those of [`UnbendVolume::global_point_solve_simple`] (`solution` unchanged).
    pub fn local_point_solve_simple<O: SolutionObject>(
        &self,
        volume: &Volume,
        proj_point: Point3,
        solution: &mut Solution<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Sets `solution` to the single-value solution at the parameter point `p` of
    /// object `this`.
    fn fill_solution<O: SolutionObject>(solution: &mut Solution<O>, p: Point3, this: O) { panic!("not supported in this build (Molding)") }

    /// The unbend's parameter space is unbounded (`IsBoundedSimple`).
    #[must_use]
    pub const fn is_bounded_simple(&self) -> bool {
        false
    }

    /// Whether the parameter point is on the singular `w` axis or on the
    /// discontinuity half plane `v = 0, u < 0`, within `tolerance` (at least the
    /// singularity tolerance; that tolerance when `None`) (`IsOnBoundarySimple`).
    /// Returns the answer and the flags `[on_u, on_v, on_w]` (`on_w` is always
    /// `false`).
    #[must_use]
    pub fn is_on_boundary_simple(
        &self,
        param_point: Point3,
        tolerance: Option<f64>,
    ) -> (bool, [bool; 3]) { panic!("not supported in this build (Molding)") }

    /// Whether the parameter point is in the domain (`IsPointInParamDomainSimple`):
    /// always. Upstream returns `!IsOnBoundarySimple(P, bB, bB, bB)` with one
    /// boolean for all three out-flags, so the final `rbOnW = FALSE` clears it and
    /// `IsOnBoundarySimple` returns `FALSE` whatever the point.
    #[must_use]
    pub const fn is_point_in_param_domain_simple(&self) -> bool {
        // !(rbOnU || rbOnV) read after the aliased rbOnW = FALSE
        true
    }

    /// Whether the parameter segment `start`-`end` stays off the discontinuity half
    /// plane and keeps more than the singularity tolerance from the `w` axis
    /// (`IsLineInParamDomainSimple`). A degenerate segment is tested as its start
    /// point.
    #[must_use]
    pub fn is_line_in_param_domain_simple(&self, start: Point3, end: Point3) -> bool { panic!("not supported in this build (Molding)") }

    /// Whether the parameter curve crosses no discontinuity
    /// (`IsCurveInParamDomainSimple`): the curve must not cross the half plane
    /// `v = 0, u < tolerance` (approximated with `SM_BIG_DOUBLE` limits).
    ///
    /// # Errors
    ///
    /// Those of `SmCurve::HasPlaneCrossings` (the plane intersector); unported callees
    /// of it return [`SolidError::Unported`].
    pub fn is_curve_in_param_domain_simple(&self, k: &Kernel, param_curve: &Curve) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// `MakeExactBSpline1stOutSurface`: the exact first out-space image of `input`
    /// (from in-space when `in_space`, else from parameter space) through the unbend
    /// `volume` (whose kind is `self`), or `None` when it is not one of the analytic
    /// cases. A cylinder about the unbend axis maps to a plane normal to the mid
    /// direction, a plane through the axis to a plane normal to the binormal, and a
    /// plane normal to the axis to a plane normal to the axis. The test samples a
    /// 6 x 6 grid of the natural domain; any sample outside the unbend's domain gives
    /// `None`.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from the surface or volume services.
    pub fn make_exact_b_spline_1st_out_surface(
        &self,
        k: &Kernel,
        volume: &Volume,
        in_space: bool,
        input: &Surface,
    ) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

    /// `MakeExactBSpline1stOutCurve`: the exact first out-space image of `input` (from
    /// in-space when `in_space`, else from parameter space) through the unbend `volume`
    /// (whose kind is `self`), or `None` when it is not one of the analytic cases. A
    /// line parallel to the unbend axis, a circle centred on the axis (in a plane
    /// normal to it) and a line radiating from the axis each map to the line through
    /// the images of its ends. The test samples 12 points of the natural interval; any
    /// sample outside the unbend's domain gives `None`.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from the curve or volume services.
    pub fn make_exact_b_spline_1st_out_curve(
        &self,
        k: &Kernel,
        volume: &Volume,
        in_space: bool,
        input: &Curve,
    ) -> Result<Option<Curve>> { panic!("not supported in this build (Molding)") }

    /// Reads an unbend volume from a database stream: the neutral distance and the
    /// singularity tolerance, then the volume base data
    /// ([`Volume::read_base_from_db`], status ignored as upstream).
    ///
    /// # Errors
    ///
    /// A failed binary read; the base read's undefined cases
    /// ([`SolidError::Unsupported`]) and [`SolidError::Unported`].
    pub fn read_from_db(db: &mut DatabaseReader, version: u64) -> Result<Volume> { panic!("not supported in this build (Molding)") }

    /// The part of `WriteToDB` before the volume base data, the members
    /// [`UnbendVolume::read_from_db`] reads: `unbend_neutral_dist` and `singularity_tol` (ASCII: each value
    /// followed directly by its label, as upstream).
    pub fn write_to_db(&self, db: &mut DatabaseWriter) { panic!("not supported in this build (Molding)") }
}

impl Volume {
    /// The in-space point on the unbend axis at `w = 0`: the orient origin
    /// (`GetUnbendOrigin`).
    #[must_use]
    pub fn unbend_origin(&self) -> Vec3 {
        self.orient_origin()
    }

    /// The in-space unbend axis, the parameter `w` direction: the orient z axis
    /// (`GetUnbendAxis`).
    #[must_use]
    pub fn unbend_axis(&self) -> Vec3 {
        self.orient_z_axis()
    }

    /// The in-space mid direction, the parameter `u` direction: the orient x axis
    /// (`GetUnbendMidDir`).
    #[must_use]
    pub fn unbend_mid_dir(&self) -> Vec3 {
        self.orient_x_axis()
    }

    /// The in-space binormal `axis × mid_dir`, the parameter `v` direction: the
    /// orient y axis (`GetUnbendBinormal`).
    #[must_use]
    pub fn unbend_binormal(&self) -> Vec3 {
        self.orient_y_axis()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::solution_array::ObjectKind;
    use crate::math::PI;

    #[derive(Debug, Clone, Copy, PartialEq)]
    struct Vol;

    impl SolutionObject for Vol {
        fn kind(&self) -> ObjectKind {
            ObjectKind::Volume
        }
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn close(a: Vec3, b: Vec3) -> bool {
        (a - b).length() < 1e-12
    }

    fn unbend(d: f64) -> UnbendVolume {
        UnbendVolume::from_members(d, 0.01)
    }

    #[test]
    fn simple_map_unrolls_arcs() {
        let u = unbend(2.0);
        // a quarter turn at radius 3
        let d = u.evaluate_simple(v(0.0, 3.0, 1.0), 0).unwrap();
        assert!(close(d[0], v(3.0, PI, 1.0)));
        let inv = u.inv_evaluate_guess_point_simple(d[0]);
        assert!(close(inv[0], v(0.0, 3.0, 1.0)));
        assert_eq!(u.evaluate_simple(v(1.0, 0.0, 0.0), 5).unwrap().len(), 216);
        assert!(u.evaluate_simple(v(1.0, 0.0, 0.0), 6).is_err());
    }

    #[test]
    fn simple_derivatives_match_differences() {
        let u = unbend(1.5);
        let p = v(0.7, -0.4, 0.9);
        let d = u.evaluate_simple(p, 3).unwrap();
        let h = 1e-6;
        let pos = |q: Vec3| u.evaluate_simple(q, 0).unwrap()[0];
        let du = (pos(p + v(h, 0.0, 0.0)) - pos(p - v(h, 0.0, 0.0))) / (2.0 * h);
        assert!((d[16] - du).length() < 1e-6);
        let dv = (pos(p + v(0.0, h, 0.0)) - pos(p - v(0.0, h, 0.0))) / (2.0 * h);
        assert!((d[4] - dv).length() < 1e-6);
        // Dv at n = 1 is index 2; its u derivative is Duv
        let first = |q: Vec3| u.evaluate_simple(q, 1).unwrap()[2];
        let duv = (first(p + v(h, 0.0, 0.0)) - first(p - v(h, 0.0, 0.0))) / (2.0 * h);
        assert!((d[20] - duv).length() < 1e-5);
    }

    #[test]
    fn create_repairs_input_and_evaluates_in_frame() {
        let vol = UnbendVolume::create(
            v(1.0, 2.0, 3.0),
            v(0.0, 0.0, 2.0),
            v(3.0, 0.0, 0.0),
            2.0,
            0.0,
        );
        let VolumeKind::Unbend(u) = vol.kind() else {
            panic!("not an unbend")
        };
        assert_eq!(u.singularity_tol(), ZONE_TOL_3D);
        assert_eq!(u.unbend_neutral_dist(), 2.0);
        assert!(close(vol.unbend_axis(), v(0.0, 0.0, 1.0)));
        assert!(close(vol.unbend_mid_dir(), v(1.0, 0.0, 0.0)));
        assert!(close(vol.unbend_binormal(), v(0.0, 1.0, 0.0)));
        assert!(close(vol.unbend_origin(), v(1.0, 2.0, 3.0)));
        let d = u
            .evaluate(&vol, v(0.0, 1.0, 2.0), 3, &EvalOptions::default())
            .unwrap();
        assert!(close(d[0], v(2.0, 2.0 + PI, 5.0)));
        assert_eq!(d.len(), 64);
        // the frame form agrees with the simple map through the orient map
        let s = vol
            .evaluate_simple(v(0.0, 1.0, 2.0), 0, &EvalOptions::default())
            .unwrap();
        assert!(close(s[0] + v(1.0, 2.0, 3.0), d[0]));

        // a tiny neutral distance becomes 1, a parallel mid direction is replaced
        let vol = UnbendVolume::create(
            v(0.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
            v(0.0, 0.0, 5.0),
            0.0,
            0.5,
        );
        let VolumeKind::Unbend(u) = vol.kind() else {
            panic!("not an unbend")
        };
        assert_eq!(u.unbend_neutral_dist(), 1.0);
        assert_eq!(u.singularity_tol(), 0.5);
        assert!(vol.unbend_axis().dot(vol.unbend_mid_dir()).abs() < 1e-12);
    }

    #[test]
    fn boundaries_and_lines() {
        let u = unbend(1.0);
        assert!(u.is_on_boundary_simple(v(0.0, 0.0, 5.0), None).0);
        assert_eq!(
            u.is_on_boundary_simple(v(-2.0, 0.0, 0.0), None),
            (true, [false, true, false])
        );
        assert!(!u.is_on_boundary_simple(v(2.0, 0.0, 0.0), None).0);
        assert!(u.is_on_boundary_simple(v(0.05, 0.0, 0.0), Some(0.1)).0);
        // the aliased out-flags make every point "in"
        assert!(u.is_point_in_param_domain_simple());
        // crossing the discontinuity half plane
        assert!(!u.is_line_in_param_domain_simple(v(-1.0, -1.0, 0.0), v(-1.0, 1.0, 0.0)));
        // crossing y = 0 at positive x
        assert!(u.is_line_in_param_domain_simple(v(1.0, -1.0, 0.0), v(1.0, 1.0, 0.0)));
        // through the axis
        assert!(!u.is_line_in_param_domain_simple(v(0.0, -1.0, 0.0), v(0.0, 1.0, 3.0)));
        // parallel to the axis, near it
        assert!(!u.is_line_in_param_domain_simple(v(0.001, 0.001, 0.0), v(0.001, 0.001, 2.0)));
        assert!(u.is_line_in_param_domain_simple(v(1.0, 1.0, 0.0), v(1.0, 1.0, 2.0)));
        // degenerate (even on the axis: the point test is always true)
        assert!(u.is_line_in_param_domain_simple(v(1.0, 1.0, 0.0), v(1.0, 1.0, 0.0)));
        assert!(u.is_line_in_param_domain_simple(Vec3::ZERO, Vec3::ZERO));
        // the plane intersector runs (its unported callees defer)
        let r = u.is_curve_in_param_domain_simple(
            &Kernel::default(),
            &Curve::from(Line::from_points(v(1.0, 1.0, 0.0), v(2.0, 1.0, 0.0), 3)),
        );
        assert!(r.is_ok() || matches!(r, Err(SolidError::Unported { .. })));
    }

    #[test]
    fn solvers() {
        let vol = UnbendVolume::create(Vec3::ZERO, Vec3::Z, Vec3::X, 2.0, 0.01);
        let VolumeKind::Unbend(u) = vol.kind() else {
            panic!("not an unbend")
        };
        let mut sols = SolutionArray::new();
        assert!(u
            .global_point_solve_simple(&vol, v(3.0, PI, 0.5), &mut sols, None, Vol)
            .unwrap());
        let s = sols.get(0).unwrap();
        assert_eq!(s.solution_type, SolutionType::SingleValue);
        assert!((s.start.parameters[1] - 3.0).abs() < 1e-12);
        // the projection point on the discontinuity passes the (always true) check
        assert!(u
            .global_point_solve_simple(&vol, v(-1.0, 0.0, 0.0), &mut sols, None, Vol)
            .unwrap());
        assert_eq!(sols.len(), 1);
        let dom = Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        assert!(u
            .global_point_solve_simple(&vol, v(3.0, 0.5, 0.5), &mut sols, Some(&dom), Vol)
            .is_err());
        let mut sol = Solution::new();
        assert!(u
            .local_point_solve_simple(&vol, v(0.5, 0.5, 0.5), &mut sol, Some(&dom), Vol)
            .unwrap());
        assert_eq!(sol.objects[0], Some(Vol));
    }

    #[test]
    fn bounding_boxes() {
        let k = &Kernel::default();
        let vol = UnbendVolume::create(Vec3::ZERO, Vec3::Z, Vec3::X, 1.0, 0.01);
        let VolumeKind::Unbend(u) = vol.kind() else {
            panic!("not an unbend")
        };
        // a box in the first quadrant maps to x in [r_min, r_max]
        let pb = Extent3d::from_bounds(1.0, 1.0, 0.0, 2.0, 2.0, 1.0);
        let mut b = Extent3d::new();
        let mut pseudo = PseudoBox::new();
        u.evaluate_bounding_box_simple(k, &vol, &pb, Some(&mut b), Some(&mut pseudo))
            .unwrap();
        assert!(b.u_min() <= 2f64.sqrt() + 1e-9 && b.u_max() >= 8f64.sqrt() - 1e-9);
        assert!(b.w_min() <= 1e-12 && b.w_max() >= 1.0 - 1e-12);
        // unbounded
        let mut un = Extent3d::new();
        un.set_unbounded();
        u.evaluate_bounding_box_simple(k, &vol, &un, Some(&mut b), Some(&mut pseudo))
            .unwrap();
        assert_eq!(b.u_max(), INFINITE_PARAMETER);
        // a flat box has zero-length edges
        let flat = Extent3d::from_bounds(1.0, 1.0, 0.0, 2.0, 2.0, 0.0);
        assert!(u
            .evaluate_bounding_box_simple(k, &vol, &flat, Some(&mut b), None)
            .is_err());
        assert!(u
            .evaluate_bounding_box_simple(k, &vol, &flat, None, None)
            .is_ok());
        assert_eq!(u.trim_param_bounding_box_simple(&pb), pb);
    }

    #[test]
    fn equality_compares_only_the_tolerance() {
        let a = UnbendVolume::from_members(1.0, 0.5);
        let b = UnbendVolume::from_members(2.0, 0.5);
        assert!(a.members_eq(&b));
        assert!(!a.members_eq(&UnbendVolume::from_members(1.0, 0.6)));
    }

    #[test]
    fn helpers() {
        assert!(is_kind_of(UNBEND_VOLUME_TYPE));
        let u = UnbendVolume::new();
        assert!(!u.is_bounded_simple());
        assert_eq!(u.natural_param_domain().u_max(), INFINITE_PARAMETER);
        assert_eq!(u.unbend_neutral_dist(), 0.0);
        assert_eq!(unbend(1.0).legal_min_u(), 0.01 - EFF_ZERO);
    }
}
