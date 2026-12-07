// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The bend volume `SmBendVolume`: a map that wraps planes parallel to the neutral
//! plane onto cylindrical shells about the bend axis, like bending sheet metal (the
//! inverse of the unbend volume).
//!
//! Upstream: `source/SMLib/src/SmBendVolume.cpp`, `source/SMLib/inc/SmBendVolume.h`.
//!
//! The simple map takes the parameter point `(u, v, w)` to
//! `(u cos(v / d), u sin(v / d), w)` with `d` the neutral distance: `u` is the radius
//! and `v` the arc length on the neutral shell. Its natural domain is the half space
//! `u >= singularity_tol` over one period `|v| <= pi d`; it is singular on the `w`
//! axis. The orient map places the bend frame (origin, mid direction, binormal, axis)
//! in in-space.
//!
//! | Rust                                              | Upstream                                       |
//! |---------------------------------------------------|------------------------------------------------|
//! | [`BendVolume`]                                    | `SmBendVolume` (members `m_dBendNeutralDist`, `m_dSingularityTol`) |
//! | [`BendVolume::new`], `Default`                    | `SmBendVolume(const SmContext*)`               |
//! | [`BendVolume::create`]                            | `SmBendVolume(crContext, Center, Axis, MidDir, NeutralDist, SingularityTol)` |
//! | [`Volume::copy`] (bend arm)                       | `SmBendVolume(const SmBendVolume&, SmBoolean)`, `Copy` |
//! | `Drop` (implicit)                                 | `~SmBendVolume`                                |
//! | [`Volume::approx_eq`] (bend arm), [`BendVolume::members_eq`] | `operator==`                        |
//! | [`BendVolume::natural_param_domain`]              | `GetNaturalParamDomain`                        |
//! | [`BendVolume::legal_min_u`]                       | `GetLegalMinU`                                 |
//! | [`Volume::bend_origin`], [`Volume::bend_axis`], [`Volume::bend_mid_dir`], [`Volume::bend_binormal`] | `GetBendOrigin`, `GetBendAxis`, `GetBendMidDir`, `GetBendBinormal` |
//! | [`BendVolume::bend_neutral_dist`], [`BendVolume::singularity_tol`] | `GetBendNeutralDist`, `GetSingularityTol` |
//! | [`BendVolume::evaluate`]                          | `Evaluate`                                     |
//! | [`BendVolume::evaluate_simple`]                   | `EvaluateSimple`                               |
//! | [`BendVolume::evaluate_bounding_box_simple`] | `EvaluateBoundingBoxSimple` |
//! | [`BendVolume::trim_param_bounding_box_simple`] | `TrimParamBoundingBoxSimple` |
//! | [`BendVolume::inv_evaluate_guess_point_simple`]   | `InvEvaluateGuessPointSimple`                  |
//! | [`BendVolume::global_point_solve_simple`]         | `GlobalPointSolveSimple`                       |
//! | [`BendVolume::local_point_solve_simple`]          | `LocalPointSolveSimple`                        |
//! | [`BendVolume::is_bounded_simple`]                 | `IsBoundedSimple`                              |
//! | [`BendVolume::is_point_in_param_domain_simple`]   | `IsPointInParamDomainSimple`                   |
//! | [`BendVolume::is_line_in_param_domain_simple`]    | `IsLineInParamDomainSimple`                    |
//! | [`BendVolume::is_curve_in_param_domain_simple`]   | `IsCurveInParamDomainSimple`                   |
//! | [`BendVolume::read_from_db`]                      | `ReadFromDB`                                   |
//! | [`BendVolume::write_to_db`]                       | `WriteToDB` (the members, before the base data) |
//! | [`BendVolume::make_exact_b_spline_1st_out_surface`] | `MakeExactBSpline1stOutSurface` (in no unit in units.json; called by `SrfInVolume::make_exact_b_spline_if_possible_with`) |
//! | [`BendVolume::make_exact_b_spline_1st_out_curve`] | `MakeExactBSpline1stOutCurve` (in no unit in units.json; called by `CrvInVolume::make_exact_b_spline_if_possible_with`) |
//! | [`BEND_VOLUME_TYPE`], [`is_kind_of`], [`Volume::type_code`] and friends | `GetType`, `GetTypeString`, `GetClassString` (`SM_COMMON`), `IsKindOf` |
//!
//! Deviations:
//! - **Volume base.** The bend is the [`VolumeKind::Bend`] variant of a [`Volume`],
//!   which holds the orient and next maps; the virtual overrides are dispatched from
//!   [`Volume`] (`surface::volume::p1`). [`BendVolume::evaluate`] reads the frame
//!   and next maps from the volume it is given.
//! - **Constructor.** The component constructor is not in the unit's function list
//!   (nothing else owns it) but is ported as [`BendVolume::create`] because it is
//!   the only way upstream builds a usable bend. Its zero-vector repair compares
//!   `Unitize`'s `SM_ERR_INVALID_INPUT` with `SM_ERR`, so the first two repair
//!   branches never run; ported as it behaves (as for the twist and unbend
//!   volumes). A neutral distance below the clamped singularity tolerance becomes
//!   `1.0`. Contexts and the `SE_MSG` reports (also those of the evaluations for
//!   points with `u < GetLegalMinU()`) are dropped.
//! - **Default construction.** A default-constructed bend has neutral distance `0`
//!   (the empty constructor's initializer) and singularity tolerance
//!   `SM_UNDEF_DOUBLE` (the member initializer) ([`BendVolume::new`]).
//! - **Bounding boxes.** `EvaluateBoundingBoxSimple` is analytic, in projection
//!   space. [`BendVolume::evaluate_bounding_box_simple`] computes tight containing
//!   mid-angle pseudo-box intervals (propagating `±SM_INFINITE_PARAMETER` along
//!   unbounded `u` rays) and uses sines for the unbounded-`u` `y` maximum (`WR-59`;
//!   `WR-59`),
//!   where upstream's pseudo box uses `sin(theta_end)` and compares the half-angle
//!   against `SM_PI` instead of `SM_PI / 2`, and its unbounded-`u` branch takes the `y`
//!   maximum from cosines. As upstream, the unbounded-`u` branch tests
//!   `dThetaMin < 0 || dThetaMax <= 0` for the `y` minimum, the containment tests
//!   compare angles that are not reduced to one period, and `SetMinMax` fails (output
//!   box left as it was) when a minimum exceeds its maximum. The unused parameter
//!   pseudo box is dropped.
//! - **Trim.** [`BendVolume::trim_param_bounding_box_simple`] shifts non-seam-crossing
//!   periodic intervals into `[-pi * |d|, pi * |d|]` and expands seam-crossing or
//!   full-period/unbounded intervals to `[-pi * |d|, pi * |d|]` (a bend of neutral
//!   distance 0 trims `v` to 0, a non-finite period leaves `v` as it is) (`WR-60`;
//!   `WR-60`),
//!   where upstream's `TrimParamBoundingBoxSimple` clamps each end with
//!   `SM_CLAMP_TO_PERIOD`, ignores the status of its final `SetMinMax`, and so leaves
//!   `trim_box` unchanged when the clamped box is inverted (across `v = ±pi * d`).
//! - **Inverse guess.** `InvEvaluateGuessPointSimple` writes its guesses and returns
//!   `SM_ERR` near the axis: [`BendVolume::inv_evaluate_guess_point_simple`]
//!   returns both; the [`Volume`] dispatch turns the failure into `SM_ERR` (its
//!   callers propagate it).
//! - **Solvers.** `GlobalPointSolveSimple` and `LocalPointSolveSimple` cannot fail
//!   and ignore the parameter domain (dropped); they return upstream's
//!   `rbFoundAnswer` (always `true`). The volume itself (`m_apObjects[0] = this`) is
//!   the caller's object handle.
//! - **`IsCurveInParamDomainSimple`** asks [`Curve::is_on_positive_side_of_planes`]
//!   (`SmCurve::IsOnPositiveSideOfPlanes`) and takes the [`Kernel`] it needs.
//! - **`ReadFromDB`** reads the two members, then the base data
//!   ([`Volume::read_base_from_db`], status ignored as upstream). Filling a given object (`rpNewVolume != NULL`) is not
//!   modelled; a new volume is always made.
//! - **Unused arguments** upstream ignores (the from-left flags, zero-tangent and
//!   zero-sampling options of the evaluations) are dropped where the call is local
//!   to this module.
//! - **`MakeExactBSpline1stOutCurve`** takes the input space as a flag, as the surface
//!   variant, and returns the new curve (`None` for upstream's `NULL`). The statuses
//!   upstream ignores (the sample `EvaluatePoint`s, the end-point `MapPoint` /
//!   `EvaluatePoint`, `Evaluate`, `CCWAngleBetween`) leave the previous value
//!   ([`Vec3::UNDEF`] for points, `0` for angles; upstream's angles are then
//!   uninitialised). The unused plane-distance sums and the debug drawing are dropped.
//!   When all three frame planes are constant (a degenerate curve) the line is built
//!   and then replaced by the circle, as upstream (which leaks the line).
//! - **`MakeExactBSpline1stOutSurface`** takes the input space as a flag
//!   (`in_space`: `SM_VS_IN_SPACE`; otherwise `SM_VS_PARAM_SPACE`, so the invalid-space
//!   `SM_ERR` has no counterpart) and returns the new surface (`None` for upstream's
//!   `NULL`). The statuses upstream ignores (the sample `EvaluatePoint`s, the corner
//!   `MapPoint` / `EvaluatePoint`, `EvaluateNormal`, the `SetUMin`-style setters)
//!   leave the previous value, as upstream's out-params do (the defaults are
//!   [`Vec3::UNDEF`]); [`SolidError::Unported`] still propagates. When more than one
//!   frame plane is constant (a degenerate input), each matching branch builds its
//!   surface and the last one wins (upstream leaks the earlier ones). The unused
//!   `sCylinderOrigin` and the debug drawing are dropped.
//! - **Recursion:** none here; the next-map compounding recurses through
//!   [`Volume::map`] as in `surface::volume::p1`.

use crate::curve::curve::p2::Curve;
use crate::curve::ellipse::{Ellipse, EllipseOptions};
use crate::curve::line::Line;
use crate::error::surface::SurfaceFailure;
use crate::error::{ignored, Result, SolidError};
use crate::geom::extent1d::Extent1d;
use crate::geom::extent2d::Extent2d;
use crate::geom::extent3d::Extent3d;
use crate::geom::pseudo_box::PseudoBox;
use crate::geom::solution_array::{Solution, SolutionArray, SolutionObject, SolutionType};
use crate::geom::tol::{approx_tol_3d, is_zero, scaled_zero2, SmallTopoType, ZONE_TOL_3D};
use crate::geom::transform::Transform;
use crate::geom::vector2d::{Point2, Vec2};
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::det;
use crate::math::{
    is_infinite_param, max2, max4, min2, min4, rad_to_deg, EFF_ZERO, EFF_ZERO_DEG,
    INFINITE_PARAMETER, PI, UNDEF_DOUBLE,
};
use crate::nurbs::knots::Side;
use crate::surface::cone::Cone;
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

pub use crate::surface::volume::p1::BEND_VOLUME_TYPE;

const OP_EVAL: &str = "surface::bend_volume::BendVolume::evaluate";
const OP_EVAL_SIMPLE: &str = "surface::bend_volume::BendVolume::evaluate_simple";
const OP_TRIM: &str = "surface::bend_volume::BendVolume::trim_param_bounding_box_simple";

/// The highest derivative the bend evaluations accept.
pub const MAX_DERIV: usize = 3;

/// `SmBendVolume::IsKindOf`: `SmBendVolume_TYPE` or a base class's type.
#[must_use]
pub const fn is_kind_of(t: i64) -> bool {
    t == BEND_VOLUME_TYPE || volume_is_kind_of(t)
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

/// `SM_IS_CONTAINED(c, a, b)`: `c` inside the closed interval between `a` and `b`
/// (either order), widened by `SmTol::GetScaledZero(a, b)`.
fn is_contained(c: f64, a: f64, b: f64) -> bool {
    let z = scaled_zero2(&a, &b);
    (a <= (c + z) && (c - z) <= b) || (b <= (c + z) && (c - z) <= a)
}

/// `SM_CLAMP_TO_ZERO_PERIOD(v, p)`: `v` reduced to `[0, p]` with `fmod`.
fn clamp_to_zero_period(v: f64, p: f64) -> f64 {
    if v < 0.0 {
        ((v % p) + p) % p
    } else if v > p {
        v % p
    } else {
        v
    }
}

/// `SM_CLAMP_TO_PERIOD(v, p1, p2)`: `v` reduced to the period `[p1, p2]`.
fn clamp_to_period(v: f64, p1: f64, p2: f64) -> f64 {
    clamp_to_zero_period(v - p1, p2 - p1) + p1
}

/// The members of `SmBendVolume`; its orient map (the bend frame) and any next maps
/// live in the [`Volume`] holding it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BendVolume {
    /// `m_dBendNeutralDist`: the distance along the mid direction from the bend axis
    /// to the neutral plane.
    bend_neutral_dist: f64,
    /// `m_dSingularityTol`: the smallest distance of a non-singular point from the
    /// singularity at `u = 0`.
    singularity_tol: f64,
}

impl Default for BendVolume {
    fn default() -> Self {
        Self::new()
    }
}

impl BendVolume {
    /// The default-constructed bend (`SmBendVolume(const SmContext*)`): neutral
    /// distance `0` and singularity tolerance `SM_UNDEF_DOUBLE` (its member
    /// initializer).
    #[must_use]
    pub const fn new() -> Self {
        Self {
            bend_neutral_dist: 0.0,
            singularity_tol: UNDEF_DOUBLE,
        }
    }

    /// A bend with the given members as stored, unchecked (the state `ReadFromDB`
    /// builds).
    #[must_use]
    pub const fn from_members(bend_neutral_dist: f64, singularity_tol: f64) -> Self {
        Self {
            bend_neutral_dist,
            singularity_tol,
        }
    }

    /// The bend volume about the in-space line through `center` along `axis`, the
    /// parameter `u` axis along `mid_dir`, neutral plane at `bend_neutral_dist` (the
    /// component constructor; upstream's default `singularity_tol` is
    /// `SM_ZONE_TOL_3D`). Bad input is repaired, never rejected: the tolerance is
    /// raised to `SM_ZONE_TOL_3D`, a neutral distance below it becomes `1.0`, zero
    /// vectors are replaced by a frame about the axis and a mid direction not
    /// perpendicular to the axis is projected (or, when parallel, replaced).
    #[must_use]
    pub fn create(
        center: Point3,
        axis: Vec3,
        mid_dir: Vec3,
        bend_neutral_dist: f64,
        singularity_tol: f64,
    ) -> Volume { panic!("not supported in this build (Molding)") }

    /// `m_dBendNeutralDist` (`GetBendNeutralDist`).
    #[must_use]
    pub const fn bend_neutral_dist(&self) -> f64 {
        self.bend_neutral_dist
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

    /// The member part of `operator==`: `SM_IS_ZERO` of the differences of the
    /// neutral distances and of the singularity tolerances.
    #[must_use]
    pub fn members_eq(&self, other: &Self) -> bool { panic!("not supported in this build (Molding)") }

    /// The parameter domain: the half space `u >= singularity_tol` over the primary
    /// period `|v| <= pi d`, unbounded in `w` (`GetNaturalParamDomain`).
    #[must_use]
    pub fn natural_param_domain(&self) -> Extent3d { panic!("not supported in this build (Molding)") }

    /// Out-space position and partial derivatives `0..=n` (`n <= 3`) of the parameter
    /// point, `D[u][v][w]` (`Evaluate`): the bend evaluated directly in the in-space
    /// frame of `volume`'s orient map, then compounded through its next maps when
    /// `opts.with_compounding`. `volume` is the volume holding this bend.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] (`SM_ERR_INVALID_INPUT`) for `n > 3`; the next
    /// maps' failures.
    pub fn evaluate(
        &self,
        volume: &Volume,
        param_point: Point3,
        n: usize,
        opts: &EvalOptions,
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// Projection-space position and partial derivatives `0..=n` (`n <= 3`) of the
    /// parameter point, `D[u][v][w]`, without orientation or compounding
    /// (`EvaluateSimple`).
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] (`SM_ERR_INVALID_INPUT`) for `n > 3`.
    pub fn evaluate_simple(&self, param_point: Point3, n: usize) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// The projection-space boxes containing the image of `param_box`
    /// (`EvaluateBoundingBoxSimple`), written into the requested outputs: the
    /// axis-aligned box from the mapped corners and the extreme angles (with
    /// unbounded sides when `param_box` reaches `u = SM_INFINITE_PARAMETER`), and a
    /// pseudo box oriented on the mapped mid-angle direction. `proj_box` is left
    /// unchanged when its computed minimum exceeds its maximum on an axis.
    ///
    /// The pseudo box is built from the exact radial/angular cosine and sine extrema
    /// over `[u_min, u_max] × [-half_angle, half_angle]` (propagating
    /// `±SM_INFINITE_PARAMETER` along unbounded `u` rays), and `proj_box`'s `y_max` is
    /// `max(sin(theta_min), sin(theta_max)) * u_min` when `u_max ==
    /// SM_INFINITE_PARAMETER`, `theta_min < 0` and `theta_max <= 0` (`WR-59`). That
    /// bound holds for angles in `[-pi, 0]`; for `theta_min < -pi`, a box outside the
    /// bend's domain, the axis box can miss part of the image. The pseudo box
    /// is left unchanged when `param_box` is inside-out or the neutral distance is 0
    /// or not finite.
    pub fn evaluate_bounding_box_simple(
        &self,
        param_box: &Extent3d,
        proj_box: Option<&mut Extent3d>,
        proj_pseudo_box: Option<&mut PseudoBox>,
    ) { panic!("not supported in this build (Molding)") }

    /// Trims `param_box` to the natural domain into `trim_box`
    /// (`TrimParamBoundingBoxSimple`): `u` to `u >= singularity_tol` and `v` to the
    /// primary period `[-pi * |d|, pi * |d|]` (`WR-60`). A `v` interval shorter than a
    /// period that does not straddle the seam `±pi * |d|` (within `SM_EFF_ZERO`) is
    /// shifted into the primary period; one that crosses the seam, or is a whole period
    /// or unbounded, becomes the whole primary period. A bend of neutral distance 0
    /// trims `v` to 0; one whose period is not finite leaves `v` as it is. On `Ok(())`
    /// `trim_box` is never inverted.
    ///
    /// # Errors
    ///
    /// `SM_ERR`, with `trim_box` initialised to the empty box, when `param_box` is
    /// inside-out, holds a NaN, has `v_min == v_max` at an infinite value or lies
    /// entirely below `u = singularity_tol`; when the bend's neutral distance or
    /// singularity tolerance is NaN; or, for a bend of neutral distance 0, when
    /// `param_box` lies off `v = 0`.
    pub fn trim_param_bounding_box_simple(
        &self,
        param_box: &Extent3d,
        trim_box: &mut Extent3d,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The exact inverse `(r, d atan2(y, x), z)` of `proj_point` (`theta = 0` within
    /// `GetLegalMinU()` of the axis) as the guesses of the Newton solvers, two
    /// (`v = +-d pi`) on the seam (`InvEvaluateGuessPointSimple`). The flag is
    /// `false` (upstream `SM_ERR`, guesses still written) within `GetLegalMinU()` of
    /// the axis.
    #[must_use]
    pub fn inv_evaluate_guess_point_simple(&self, proj_point: Point3) -> (Vec<Point3>, bool) { panic!("not supported in this build (Molding)") }

    /// The exact inverse of `proj_point`: one parameter point, two on the seam
    /// (`theta = +-pi`, the second with `-v`), and the radius.
    fn inverse(&self, proj_point: Point3) -> (Vec<Point3>, f64) { panic!("not supported in this build (Molding)") }

    /// Solves for the parameter point mapping to `proj_point`
    /// (`GlobalPointSolveSimple`): `solutions` becomes the exact inverse (two
    /// solutions on the seam, the second with `-v`) with value `0` and object `this`
    /// (the volume's handle). Returns upstream's `rbFoundAnswer` (`true`).
    pub fn global_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        solutions: &mut SolutionArray<O>,
        this: O,
    ) -> bool { panic!("not supported in this build (Molding)") }

    /// Solves for the parameter point mapping to `proj_point`
    /// (`LocalPointSolveSimple`): [`BendVolume::global_point_solve_simple`]; on the
    /// seam the solution closer to `guess` (the second on a tie). Returns upstream's
    /// `rbFoundAnswer`.
    pub fn local_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        guess: Point3,
        solution: &mut Solution<O>,
        this: O,
    ) -> bool { panic!("not supported in this build (Molding)") }

    /// Sets `solution` to the single-value solution at the parameter point `p` of
    /// object `this`.
    fn fill_solution<O: SolutionObject>(solution: &mut Solution<O>, p: Point3, this: O) { panic!("not supported in this build (Molding)") }

    /// The bend's parameter space is bounded (the half space `u > 0` and one period)
    /// (`IsBoundedSimple`).
    #[must_use]
    pub const fn is_bounded_simple(&self) -> bool {
        true
    }

    /// Whether the parameter point is in the natural domain: `v / d` in
    /// `[-pi, pi]` (within the scaled zero) and `u > GetLegalMinU()`
    /// (`IsPointInParamDomainSimple`).
    #[must_use]
    pub fn is_point_in_param_domain_simple(&self, param_point: Point3) -> bool { panic!("not supported in this build (Molding)") }

    /// Whether the parameter segment is in the domain: both end points are (the
    /// domain is convex) (`IsLineInParamDomainSimple`).
    #[must_use]
    pub fn is_line_in_param_domain_simple(&self, start: Point3, end: Point3) -> bool { panic!("not supported in this build (Molding)") }

    /// Whether the parameter curve is on the domain side of the three bounding
    /// planes `u = singularity_tol`, `v = +-pi d` (`IsCurveInParamDomainSimple`).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from the curve's plane classification
    /// ([`Curve::is_on_positive_side_of_planes`]).
    pub fn is_curve_in_param_domain_simple(&self, k: &Kernel, param_curve: &Curve) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// `MakeExactBSpline1stOutSurface`: the exact first out-space image of `input`
    /// (from in-space when `in_space`, else from parameter space) through the bend
    /// `volume` (whose kind is `self`), or `None` when it is not one of the analytic
    /// cases. A surface parallel to the plane normal to the bend axis maps to a plane
    /// normal to the axis, one parallel to the neutral plane (normal to the mid
    /// direction) to a cylinder about the bend axis, and one normal to the binormal to
    /// a plane through the bend axis. The test samples a 6 x 6 grid of the natural
    /// domain; any sample outside the bend's domain gives `None`.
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
    /// in-space when `in_space`, else from parameter space) through the bend `volume`
    /// (whose kind is `self`), or `None` when it is not one of the analytic cases. A
    /// line parallel to the bend axis or to the mid direction maps to a line, one
    /// parallel to the binormal to a circular arc about the bend axis. The test samples
    /// 12 points of the natural interval; any sample outside the bend's domain gives
    /// `None`.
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

    /// Reads a bend volume from a database stream: the neutral distance and the
    /// singularity tolerance, then the volume base data
    /// ([`Volume::read_base_from_db`], status ignored as upstream) (`ReadFromDB`).
    ///
    /// # Errors
    ///
    /// A failed binary read; the base read's undefined cases
    /// ([`SolidError::Unsupported`]), its nesting bound and [`SolidError::Unported`].
    pub fn read_from_db(db: &mut DatabaseReader, version: u64) -> Result<Volume> { panic!("not supported in this build (Molding)") }

    /// The part of `WriteToDB` before the volume base data, the members
    /// [`BendVolume::read_from_db`] reads: `bend_neutral_dist` and `singularity_tol` (ASCII: each value
    /// followed directly by its label, as upstream).
    pub fn write_to_db(&self, db: &mut DatabaseWriter) { panic!("not supported in this build (Molding)") }
}

impl Volume {
    /// The in-space point on the bend axis at `w = 0`: the orient origin
    /// (`GetBendOrigin`).
    #[must_use]
    pub fn bend_origin(&self) -> Vec3 {
        self.orient_origin()
    }

    /// The in-space bend axis, the parameter `w` direction: the orient z axis
    /// (`GetBendAxis`).
    #[must_use]
    pub fn bend_axis(&self) -> Vec3 {
        self.orient_z_axis()
    }

    /// The in-space mid direction, the parameter `u` direction: the orient x axis
    /// (`GetBendMidDir`).
    #[must_use]
    pub fn bend_mid_dir(&self) -> Vec3 {
        self.orient_x_axis()
    }

    /// The in-space binormal `axis × mid_dir`, the parameter `v` direction: the
    /// orient y axis (`GetBendBinormal`).
    #[must_use]
    pub fn bend_binormal(&self) -> Vec3 {
        self.orient_y_axis()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::solution_array::ObjectKind;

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

    fn bend(d: f64) -> BendVolume {
        BendVolume::from_members(d, 0.01)
    }

    #[test]
    fn simple_map_rolls_planes() {
        let b = bend(2.0);
        // a quarter of the neutral circle at radius 3
        let d = b.evaluate_simple(v(3.0, PI, 1.0), 0).unwrap();
        assert!(close(d[0], v(0.0, 3.0, 1.0)));
        let (g, ok) = b.inv_evaluate_guess_point_simple(d[0]);
        assert!(ok);
        assert!(close(g[0], v(3.0, PI, 1.0)));
        assert_eq!(b.evaluate_simple(v(1.0, 0.0, 0.0), 3).unwrap().len(), 64);
        assert!(b.evaluate_simple(v(1.0, 0.0, 0.0), 4).is_err());
    }

    #[test]
    fn simple_derivatives_match_differences() {
        let b = bend(1.5);
        let p = v(0.7, -0.4, 0.9);
        let d = b.evaluate_simple(p, 3).unwrap();
        let h = 1e-6;
        let pos = |q: Vec3| b.evaluate_simple(q, 0).unwrap()[0];
        let du = (pos(p + v(h, 0.0, 0.0)) - pos(p - v(h, 0.0, 0.0))) / (2.0 * h);
        assert!((d[16] - du).length() < 1e-6);
        let dv = (pos(p + v(0.0, h, 0.0)) - pos(p - v(0.0, h, 0.0))) / (2.0 * h);
        assert!((d[4] - dv).length() < 1e-6);
        // Dv at n = 1 is index 2; its v derivative is Dvv, its u derivative Duv
        let first = |q: Vec3| b.evaluate_simple(q, 1).unwrap()[2];
        let dvv = (first(p + v(0.0, h, 0.0)) - first(p - v(0.0, h, 0.0))) / (2.0 * h);
        assert!((d[8] - dvv).length() < 1e-5);
        let duv = (first(p + v(h, 0.0, 0.0)) - first(p - v(h, 0.0, 0.0))) / (2.0 * h);
        assert!((d[20] - duv).length() < 1e-5);
    }

    #[test]
    fn create_repairs_input_and_evaluates_in_frame() {
        let vol = BendVolume::create(
            v(1.0, 2.0, 3.0),
            v(0.0, 0.0, 2.0),
            v(3.0, 0.0, 0.0),
            2.0,
            0.0,
        );
        let VolumeKind::Bend(b) = vol.kind() else {
            panic!("not a bend")
        };
        assert_eq!(b.singularity_tol(), ZONE_TOL_3D);
        assert_eq!(b.bend_neutral_dist(), 2.0);
        assert!(close(vol.bend_axis(), v(0.0, 0.0, 1.0)));
        assert!(close(vol.bend_mid_dir(), v(1.0, 0.0, 0.0)));
        assert!(close(vol.bend_binormal(), v(0.0, 1.0, 0.0)));
        assert!(close(vol.bend_origin(), v(1.0, 2.0, 3.0)));
        let d = b
            .evaluate(&vol, v(2.0, PI, 2.0), 3, &EvalOptions::default())
            .unwrap();
        assert!(close(d[0], v(1.0, 4.0, 5.0)));
        assert_eq!(d.len(), 64);
        assert!(b
            .evaluate(&vol, v(2.0, PI, 2.0), 4, &EvalOptions::default())
            .is_err());
        // the frame form agrees with the simple map through the orient map
        let s = vol
            .evaluate_simple(v(2.0, PI, 2.0), 0, &EvalOptions::default())
            .unwrap();
        assert!(close(s[0] + v(1.0, 2.0, 3.0), d[0]));

        // a tiny neutral distance becomes 1, a parallel mid direction is replaced
        let vol = BendVolume::create(Vec3::ZERO, Vec3::Z, v(0.0, 0.0, 5.0), 0.0, 0.5);
        let VolumeKind::Bend(b) = vol.kind() else {
            panic!("not a bend")
        };
        assert_eq!(b.bend_neutral_dist(), 1.0);
        assert_eq!(b.singularity_tol(), 0.5);
        assert!(vol.bend_axis().dot(vol.bend_mid_dir()).abs() < 1e-12);
    }

    #[test]
    fn domain_predicates() {
        let b = bend(1.0);
        assert!(b.is_bounded_simple());
        let dom = b.natural_param_domain();
        assert_eq!(dom.u_min(), 0.01);
        assert_eq!(dom.v_max(), PI);
        assert!(b.is_point_in_param_domain_simple(v(1.0, 3.0, -7.0)));
        assert!(b.is_point_in_param_domain_simple(v(1.0, PI, 0.0)));
        assert!(!b.is_point_in_param_domain_simple(v(1.0, 3.2, 0.0)));
        assert!(!b.is_point_in_param_domain_simple(v(0.005, 0.0, 0.0)));
        assert!(b.is_line_in_param_domain_simple(v(1.0, -3.0, 0.0), v(2.0, 3.0, 1.0)));
        assert!(!b.is_line_in_param_domain_simple(v(1.0, -3.0, 0.0), v(-2.0, 3.0, 1.0)));
        let k = Kernel::default();
        let seg = |a, c| Curve::from(Line::from_points(a, c, 3));
        assert!(b
            .is_curve_in_param_domain_simple(&k, &seg(v(1.0, 1.0, 0.0), v(2.0, 1.0, 0.0)))
            .unwrap());
        assert!(!b
            .is_curve_in_param_domain_simple(&k, &seg(v(1.0, 1.0, 0.0), v(-2.0, 1.0, 0.0)))
            .unwrap());
    }

    #[test]
    fn trim() {
        let b = bend(1.0);
        let mut t = Extent3d::new();
        let pb = Extent3d::from_bounds(-1.0, -1.0, 0.0, 2.0, 1.0, 1.0);
        b.trim_param_bounding_box_simple(&pb, &mut t).unwrap();
        assert_eq!(t, Extent3d::from_bounds(0.01, -1.0, 0.0, 2.0, 1.0, 1.0));
        // entirely below the tolerance
        let below = Extent3d::from_bounds(-1.0, -1.0, 0.0, 0.0, 1.0, 1.0);
        assert!(b.trim_param_bounding_box_simple(&below, &mut t).is_err());
        assert_eq!(t, Extent3d::new());
        // a box crossing the period's seam takes the whole period (WR-60)
        let across = Extent3d::from_bounds(1.0, 0.0, 0.0, 2.0, 4.0, 1.0);
        let mut t = pb;
        b.trim_param_bounding_box_simple(&across, &mut t).unwrap();
        assert_eq!(t, Extent3d::from_bounds(1.0, -PI, 0.0, 2.0, PI, 1.0));
        // a box beyond the period shifts into it by one period
        let beyond = Extent3d::from_bounds(1.0, 4.0, 0.0, 2.0, 5.0, 1.0);
        b.trim_param_bounding_box_simple(&beyond, &mut t).unwrap();
        assert!((t.v_min() - (4.0 - 2.0 * PI)).abs() < 1e-12);
        assert!((t.v_max() - (5.0 - 2.0 * PI)).abs() < 1e-12);
        // a NaN is refused with the empty box
        let nan = Extent3d::from_bounds(1.0, f64::NAN, 0.0, 2.0, 1.0, 1.0);
        let mut t = pb;
        assert!(b.trim_param_bounding_box_simple(&nan, &mut t).is_err());
        assert_eq!(t, Extent3d::new());
        // a bend of neutral distance 0 trims v to 0, and refuses a box off v = 0
        let flat = bend(0.0);
        let mut t = pb;
        flat.trim_param_bounding_box_simple(&pb, &mut t).unwrap();
        assert_eq!(t, Extent3d::from_bounds(0.01, 0.0, 0.0, 2.0, 0.0, 1.0));
        let off = Extent3d::from_bounds(1.0, 0.5, 0.0, 2.0, 1.0, 1.0);
        assert!(flat.trim_param_bounding_box_simple(&off, &mut t).is_err());
        assert_eq!(t, Extent3d::new());
    }

    #[test]
    fn bounding_boxes() {
        let b = bend(1.0);
        // a quarter shell in the first quadrant
        let pb = Extent3d::from_bounds(1.0, 0.0, 0.0, 2.0, PI / 2.0, 1.0);
        let mut bx = Extent3d::new();
        let mut pseudo = PseudoBox::new();
        b.evaluate_bounding_box_simple(&pb, Some(&mut bx), Some(&mut pseudo));
        assert!((bx.u_max() - 2.0).abs() < 1e-12 && bx.u_min().abs() < 1e-12);
        assert!((bx.v_max() - 2.0).abs() < 1e-12 && bx.v_min().abs() < 1e-12);
        assert_eq!((bx.w_min(), bx.w_max()), (0.0, 1.0));
        assert!(close(
            pseudo.basis()[0],
            v(0.5f64.sqrt(), 0.5f64.sqrt(), 0.0)
        ));
        // u reaching SM_INFINITE_PARAMETER
        let inf = Extent3d::from_bounds(1.0, 0.1, 0.0, INFINITE_PARAMETER, 0.2, 1.0);
        b.evaluate_bounding_box_simple(&inf, Some(&mut bx), None);
        assert_eq!(bx.u_max(), INFINITE_PARAMETER);
        assert_eq!(bx.v_max(), INFINITE_PARAMETER);
        // no output requested
        b.evaluate_bounding_box_simple(&pb, None, None);
    }

    #[test]
    fn solvers() {
        let b = bend(2.0);
        let mut sols = SolutionArray::new();
        assert!(b.global_point_solve_simple(v(0.0, 3.0, 0.5), &mut sols, Vol));
        assert_eq!(sols.len(), 1);
        let s = sols.get(0).unwrap();
        assert_eq!(s.solution_type, SolutionType::SingleValue);
        assert!((s.start.parameters[1] - PI).abs() < 1e-12);
        // on the seam: two solutions, the local solve picks the closer one
        assert!(b.global_point_solve_simple(v(-3.0, 0.0, 0.5), &mut sols, Vol));
        assert_eq!(sols.len(), 2);
        let mut sol = Solution::new();
        assert!(b.local_point_solve_simple(v(-3.0, 0.0, 0.5), v(3.0, -6.0, 0.5), &mut sol, Vol));
        assert!((sol.start.parameters[1] + 2.0 * PI).abs() < 1e-12);
        assert_eq!(sol.objects[0], Some(Vol));
        // near the axis the guess fails but is still written
        let (g, ok) = b.inv_evaluate_guess_point_simple(v(0.001, 0.0, 1.0));
        assert!(!ok);
        assert_eq!(g, vec![v(0.001, 0.0, 1.0)]);
    }

    #[test]
    fn equality_and_helpers() {
        let a = BendVolume::from_members(1.0, 0.5);
        assert!(a.members_eq(&BendVolume::from_members(1.0, 0.5)));
        assert!(!a.members_eq(&BendVolume::from_members(2.0, 0.5)));
        assert!(!a.members_eq(&BendVolume::from_members(1.0, 0.6)));
        assert!(is_kind_of(BEND_VOLUME_TYPE));
        assert_eq!(BendVolume::new().bend_neutral_dist(), 0.0);
        assert_eq!(bend(1.0).legal_min_u(), 0.01 - EFF_ZERO);
        assert_eq!(clamp_to_period(4.0, -PI, PI), 4.0 - 2.0 * PI);
    }

    #[test]
    fn read_from_db_reads_the_base_data() {
        let text = "2.5\n0.01\n1\nObject Type 22008\n1 0 0 0\n0 1 0 0\n0 0 1 0\n1 2 3 1\n0\n0\n0\n";
        let mut db = DatabaseReader::new();
        db.open_for_read(text.as_bytes().to_vec(), FileType::Ascii);
        let vol = BendVolume::read_from_db(&mut db, 30).unwrap();
        let VolumeKind::Bend(b) = vol.kind() else {
            panic!("not a bend")
        };
        assert_eq!(b.bend_neutral_dist(), 2.5);
        assert_eq!(b.singularity_tol(), 0.01);
        assert!(vol.orient_map().is_none());
        let next = vol.next_map().unwrap();
        assert!(matches!(next.kind(), VolumeKind::Transform(_)));
        assert!(next.next_map().is_none());
    }

    #[test]
    fn wr59_wide_angle_pseudo_box_contains_image() {
        fn assert_grid_contained(b: &BendVolume, pb: &Extent3d, pseudo: &PseudoBox) {
            for iu in 0..=8 {
                let tu = f64::from(iu) / 8.0;
                let u = pb.u_min() + (pb.u_max() - pb.u_min()) * tu;
                for iv in 0..=24 {
                    let tv = f64::from(iv) / 24.0;
                    let vv = pb.v_min() + (pb.v_max() - pb.v_min()) * tv;
                    for iw in 0..=2 {
                        let tw = f64::from(iw) / 2.0;
                        let w = pb.w_min() + (pb.w_max() - pb.w_min()) * tw;
                        let p = b.evaluate_simple(v(u, vv, w), 0).unwrap()[0];
                        assert!(pseudo.contains_point(p, EFF_ZERO));
                    }
                }
            }
        }

        let b = bend(1.0);
        // WR-59 trigger (`b_box_unit_both_poles`): d = 1, u in [0.5, 1.5], v in [-2, 2].
        // Upstream's pseudo box takes `sin(theta_end)` and misses the corner and the pole.
        let pb = Extent3d::from_bounds(0.5, -2.0, -1.0, 1.5, 2.0, 1.0);
        let corner = b.evaluate_simple(v(1.5, 2.0, 0.0), 0).unwrap()[0];
        let pole = b.evaluate_simple(v(1.5, PI / 2.0, 0.0), 0).unwrap()[0];
        let mut bx_fix = Extent3d::new();
        let mut pseudo_fix = PseudoBox::new();
        b.evaluate_bounding_box_simple(&pb, Some(&mut bx_fix), Some(&mut pseudo_fix));
        assert!(bx_fix.contains_point(corner, EFF_ZERO));
        assert!(bx_fix.contains_point(pole, EFF_ZERO));
        assert!((pseudo_fix.intervals()[0].min() - 1.5 * det::cos(2.0_f64)).abs() < 1e-12);
        assert_eq!(pseudo_fix.intervals()[0].max(), 1.5);
        assert_eq!(pseudo_fix.intervals()[1].min(), -1.5);
        assert_eq!(pseudo_fix.intervals()[1].max(), 1.5);
        assert_eq!(pseudo_fix.intervals()[2].min(), -1.0);
        assert_eq!(pseudo_fix.intervals()[2].max(), 1.0);
        assert!(pseudo_fix.contains_point(corner, EFF_ZERO));
        assert!(pseudo_fix.contains_point(pole, EFF_ZERO));
        assert_grid_contained(&b, &pb, &pseudo_fix);

        // Narrow angle (half_angle = 0.4 <= pi / 2) with off-center theta_mid = 0.6.
        let b_narrow = bend(2.5);
        let pb_narrow = Extent3d::from_bounds(0.8, 0.5, -0.5, 2.2, 2.5, 0.5);
        let mut pseudo_narrow = PseudoBox::new();
        b_narrow.evaluate_bounding_box_simple(&pb_narrow, None, Some(&mut pseudo_narrow));
        assert!((pseudo_narrow.intervals()[0].min() - 0.8 * det::cos(0.4_f64)).abs() < 1e-12);
        assert!((pseudo_narrow.intervals()[0].max() - 2.2).abs() < 1e-12);
        assert!((pseudo_narrow.intervals()[1].max() - 2.2 * det::sin(0.4_f64)).abs() < 1e-12);
        assert_grid_contained(&b_narrow, &pb_narrow, &pseudo_narrow);

        // Off-center wide angle (half_angle = 1.8 in (pi / 2, pi)).
        let b_wide = bend(1.5);
        let pb_wide = Extent3d::from_bounds(0.6, -0.9, 0.0, 1.8, 4.5, 2.0);
        let mut pseudo_wide_fix = PseudoBox::new();
        b_wide.evaluate_bounding_box_simple(&pb_wide, None, Some(&mut pseudo_wide_fix));
        let wide_corner = b_wide.evaluate_simple(v(1.8, 4.5, 1.0), 0).unwrap()[0];
        assert!(pseudo_wide_fix.contains_point(wide_corner, EFF_ZERO));
        assert_grid_contained(&b_wide, &pb_wide, &pseudo_wide_fix);

        // Full primary period (half_angle == pi) and super-period (half_angle > pi).
        for half_span in [PI, 4.0] {
            let pb_full = Extent3d::from_bounds(0.5, -half_span, 0.0, 1.5, half_span, 1.0);
            let mut pseudo_full_fix = PseudoBox::new();
            b.evaluate_bounding_box_simple(&pb_full, None, Some(&mut pseudo_full_fix));
            let seam_pt = b.evaluate_simple(v(1.5, PI, 0.5), 0).unwrap()[0];
            assert!(pseudo_full_fix.contains_point(seam_pt, EFF_ZERO));
            assert_eq!(pseudo_full_fix.intervals()[0].min(), -1.5);
            assert_eq!(pseudo_full_fix.intervals()[0].max(), 1.5);
            assert_eq!(pseudo_full_fix.intervals()[1].min(), -1.5);
            assert_eq!(pseudo_full_fix.intervals()[1].max(), 1.5);
            assert_grid_contained(&b, &pb_full, &pseudo_full_fix);
        }

        // Inside-out parameter box leaves pseudo box untouched.
        let empty = Extent3d::new();
        let mut untouched = PseudoBox::new();
        b.evaluate_bounding_box_simple(&empty, None, Some(&mut untouched));
        assert!(untouched.has_negative_volume());

        // So does a bend of neutral distance 0, whose angles are not defined.
        let mut untouched_flat = PseudoBox::new();
        bend(0.0).evaluate_bounding_box_simple(&pb, None, Some(&mut untouched_flat));
        assert!(untouched_flat.has_negative_volume());
    }

    #[test]
    fn wr59_unbounded_u_downward_angles() {
        let b = bend(1.0);
        // WR-59 unbounded-u trigger (`b_box_unit_inf_u_down`): u in [1, inf), v in [-1, -0.2].
        // Upstream takes the y maximum from cosines (0.98, above the image).
        let inf_down = Extent3d::from_bounds(1.0, -1.0, 0.0, INFINITE_PARAMETER, -0.2, 1.0);
        let mut bx_fix = Extent3d::new();
        let mut pseudo_fix = PseudoBox::new();
        b.evaluate_bounding_box_simple(&inf_down, Some(&mut bx_fix), Some(&mut pseudo_fix));
        assert!((bx_fix.v_max() - det::sin(-0.2_f64)).abs() < 1e-12);
        assert!(bx_fix.v_max() < 0.0);
        assert_eq!(bx_fix.v_min(), -INFINITE_PARAMETER);
        assert!((pseudo_fix.intervals()[0].min() - det::cos(0.4_f64)).abs() < 1e-12);
        assert_eq!(pseudo_fix.intervals()[0].max(), INFINITE_PARAMETER);
        assert_eq!(pseudo_fix.intervals()[1].min(), -INFINITE_PARAMETER);
        assert_eq!(pseudo_fix.intervals()[1].max(), INFINITE_PARAMETER);

        for u in [1.0, 2.5, 100.0, 1.0e5] {
            for iv in 0..=16 {
                let vv = -1.0 + 0.8 * (f64::from(iv) / 16.0);
                let p = b.evaluate_simple(v(u, vv, 0.5), 0).unwrap()[0];
                assert!(bx_fix.contains_point(p, EFF_ZERO));
                assert!(pseudo_fix.contains_point(p, EFF_ZERO));
            }
        }

        // Third-quadrant downward angles: sin(-3) > sin(-2), while cos(-2) > cos(-3).
        let inf_q3 = Extent3d::from_bounds(2.0, -3.0, 0.0, INFINITE_PARAMETER, -2.0, 1.0);
        let mut bx_q3_fix = Extent3d::new();
        b.evaluate_bounding_box_simple(&inf_q3, Some(&mut bx_q3_fix), None);
        assert!((bx_q3_fix.v_max() - 2.0 * det::sin(-3.0_f64)).abs() < 1e-12);

        // Wide-angle unbounded u propagates +-INFINITE_PARAMETER on both pseudo-box axes.
        let inf_wide = Extent3d::from_bounds(0.5, -2.0, 0.0, INFINITE_PARAMETER, 2.0, 1.0);
        let mut pseudo_inf_wide = PseudoBox::new();
        b.evaluate_bounding_box_simple(&inf_wide, None, Some(&mut pseudo_inf_wide));
        assert_eq!(pseudo_inf_wide.intervals()[0].min(), -INFINITE_PARAMETER);
        assert_eq!(pseudo_inf_wide.intervals()[0].max(), INFINITE_PARAMETER);
        assert_eq!(pseudo_inf_wide.intervals()[1].min(), -INFINITE_PARAMETER);
        assert_eq!(pseudo_inf_wide.intervals()[1].max(), INFINITE_PARAMETER);
    }

    #[test]
    fn wr60_across_period_and_shifted_period_trim() {
        let b = bend(1.0);
        let stale = Extent3d::from_bounds(9.0, 8.0, 7.0, 19.0, 18.0, 17.0);

        // WR-60 trigger (`trim_unit_across_period`): d = 1, v in [2.0, 4.5] crosses pi.
        // Upstream clamps the two ends apart, gets an inverted box and leaves `stale`.
        let across = Extent3d::from_bounds(1.0, 2.0, 0.0, 2.0, 4.5, 1.0);
        let mut t_fix = stale;
        b.trim_param_bounding_box_simple(&across, &mut t_fix)
            .unwrap();
        assert!(!t_fix.has_negative_volume());
        assert_eq!(t_fix, Extent3d::from_bounds(1.0, -PI, 0.0, 2.0, PI, 1.0));
        for iv in 0..=20 {
            let vv = 2.0 + 2.5 * (f64::from(iv) / 20.0);
            let wrapped = clamp_to_period(vv, -PI, PI);
            assert!(t_fix.contains_point(v(1.5, wrapped, 0.5), EFF_ZERO));
        }

        // Shifted periodic intervals that do not cross +-pi shift cleanly into [-pi, pi].
        let shifted_pos =
            Extent3d::from_bounds(-0.5, 2.0 * PI - 0.5, -1.0, 2.0, 2.0 * PI + 0.5, 3.0);
        let mut t_shift_fix = stale;
        b.trim_param_bounding_box_simple(&shifted_pos, &mut t_shift_fix)
            .unwrap();
        assert!((t_shift_fix.u_min() - 0.01).abs() < 1e-12);
        assert!((t_shift_fix.u_max() - 2.0).abs() < 1e-12);
        assert!((t_shift_fix.v_min() - (-0.5)).abs() < 1e-12);
        assert!((t_shift_fix.v_max() - 0.5).abs() < 1e-12);
        assert_eq!((t_shift_fix.w_min(), t_shift_fix.w_max()), (-1.0, 3.0));

        let shifted_neg =
            Extent3d::from_bounds(0.5, -2.0 * PI - 0.4, 0.0, 1.5, -2.0 * PI + 0.6, 1.0);
        let mut t_neg_fix = stale;
        b.trim_param_bounding_box_simple(&shifted_neg, &mut t_neg_fix)
            .unwrap();
        assert!((t_neg_fix.v_min() - (-0.4)).abs() < 1e-12);
        assert!((t_neg_fix.v_max() - 0.6).abs() < 1e-12);

        // Boundary graze within EFF_ZERO snaps to pi instead of expanding to [-pi, pi].
        let graze = Extent3d::from_bounds(0.5, PI - 0.2, 0.0, 1.5, PI + 0.5 * EFF_ZERO, 1.0);
        let mut t_graze = stale;
        b.trim_param_bounding_box_simple(&graze, &mut t_graze)
            .unwrap();
        assert!((t_graze.v_min() - (PI - 0.2)).abs() < 1e-12);
        assert!((t_graze.v_max() - PI).abs() <= EFF_ZERO);

        // Full-period / wide (`trim_unit_wide_period`) and unbounded v expand to [-pi, pi].
        for wide in [
            Extent3d::from_bounds(1.0, -8.0, 0.0, 2.0, 8.0, 1.0),
            Extent3d::from_bounds(1.0, -INFINITE_PARAMETER, 0.0, 2.0, INFINITE_PARAMETER, 1.0),
        ] {
            let mut t_wide = stale;
            b.trim_param_bounding_box_simple(&wide, &mut t_wide)
                .unwrap();
            assert_eq!(t_wide, Extent3d::from_bounds(1.0, -PI, 0.0, 2.0, PI, 1.0));
        }

        // Boxes wholly below singularity_tol or inside-out fail and reset trim_box.
        let below = Extent3d::from_bounds(-2.0, -1.0, 0.0, 0.005, 1.0, 1.0);
        let mut t_err = stale;
        assert!(b
            .trim_param_bounding_box_simple(&below, &mut t_err)
            .is_err());
        assert!(t_err.has_negative_volume());

        let mut t_empty = stale;
        assert!(b
            .trim_param_bounding_box_simple(&Extent3d::new(), &mut t_empty)
            .is_err());
        assert!(t_empty.has_negative_volume());
    }
}
