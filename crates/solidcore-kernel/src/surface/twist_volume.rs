// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The twist volume `SmTwistVolume`: a map that rotates the planes normal to the
//! twist axis at a constant rate along it, like a twisted bar.
//!
//! Upstream: `source/SMLib/src/SmTwistVolume.cpp`, `source/SMLib/inc/SmTwistVolume.h`.
//!
//! The simple map takes the parameter point `(u, v, w)` to
//! `(cos(a) u - sin(a) v, sin(a) u + cos(a) v, w)` with `a = 2 PI w / d`, `d` the
//! twist period distance (negative for a left hand twist). The orient map places the
//! twist frame (origin, mid direction, binormal, axis) in in-space.
//!
//! | Rust                                              | Upstream                                       |
//! |---------------------------------------------------|------------------------------------------------|
//! | [`TwistVolume`]                                   | `SmTwistVolume` (members `m_dTwistPeriodDist`, `m_dPeriodMinDist`) |
//! | [`TwistVolume::new`], `Default`                   | `SmTwistVolume(const SmContext*)`              |
//! | [`TwistVolume::create`]                           | `SmTwistVolume(crContext, Origin, Axis, MidDir, PeriodDist, PeriodMinDist)` |
//! | [`Volume::copy`] (twist arm)                      | `SmTwistVolume(const SmTwistVolume&, SmBoolean)`, `Copy` |
//! | `Drop` (implicit)                                 | `~SmTwistVolume`                               |
//! | [`Volume::approx_eq`] (twist arm), [`TwistVolume::members_eq`] | `operator==`                      |
//! | [`TwistVolume::natural_param_domain`]             | `GetNaturalParamDomain`                        |
//! | [`Volume::twist_origin`], [`Volume::twist_axis`], [`Volume::twist_mid_dir`], [`Volume::twist_binormal`] | `GetTwistOrigin`, `GetTwistAxis`, `GetTwistMidDir`, `GetTwistBinormal` |
//! | [`TwistVolume::twist_period_dist`], [`TwistVolume::period_min_dist`] | `m_dTwistPeriodDist`, `m_dPeriodMinDist` (`GetTwistPeriodDist`, `GetPeriodMinDist`) |
//! | [`TwistVolume::evaluate`]                         | `Evaluate`                                     |
//! | [`TwistVolume::evaluate_simple`]                  | `EvaluateSimple`                               |
//! | [`TwistVolume::evaluate_bounding_box_simple`]     | `EvaluateBoundingBoxSimple`                    |
//! | [`TwistVolume::inv_evaluate_guess_point_simple`]  | `InvEvaluateGuessPointSimple`                  |
//! | [`TwistVolume::global_point_solve_simple`]        | `GlobalPointSolveSimple`                       |
//! | [`TwistVolume::local_point_solve_simple`]         | `LocalPointSolveSimple`                        |
//! | [`TwistVolume::is_bounded_simple`]                | `IsBoundedSimple`                              |
//! | [`TwistVolume::is_point_in_param_domain_simple`]  | `IsPointInParamDomainSimple`                   |
//! | [`TwistVolume::is_line_in_param_domain_simple`]   | `IsLineInParamDomainSimple`                    |
//! | [`TwistVolume::is_curve_in_param_domain_simple`]  | `IsCurveInParamDomainSimple`                   |
//! | [`TwistVolume::read_from_db`]                     | `ReadFromDB`                                   |
//! | [`TwistVolume::write_to_db`]                      | `WriteToDB` (the members, before the base data) |
//! | [`TwistVolume::make_exact_b_spline_1st_out_surface`] | `MakeExactBSpline1stOutSurface` (in no unit in units.json; called by `SrfInVolume::make_exact_b_spline_if_possible_with`) |
//! | [`TwistVolume::make_exact_b_spline_1st_out_curve`] | `MakeExactBSpline1stOutCurve` (in no unit in units.json; called by `CrvInVolume::make_exact_b_spline_if_possible_with`) |
//! | [`TWIST_VOLUME_TYPE`], [`is_kind_of`], [`Volume::type_code`] and friends | `GetType`, `GetTypeString`, `GetClassString` (`SM_COMMON`), `IsKindOf` |
//!
//! Deviations:
//! - **Volume base.** The twist is the [`VolumeKind::Twist`] variant of a
//!   [`Volume`], which holds the orient and next maps; the virtual overrides are
//!   dispatched from [`Volume`] (`surface::volume::p1`). [`TwistVolume::evaluate`]
//!   takes that volume for its orient frame and next map.
//! - **Constructor.** The component constructor is not in the unit's function list
//!   (nothing else owns it) but is ported as [`TwistVolume::create`] because it is
//!   the only way upstream builds a usable twist. Its zero-vector repair compares
//!   `Unitize`'s `SM_ERR_INVALID_INPUT` with `SM_ERR`, so the first two repair
//!   branches never run; ported as it behaves. It also resets
//!   a too-small period to `|dPeriodMinDist|` as given (not the clamped minimum).
//!   Contexts and the `SE_MSG` reports are dropped.
//! - **Default construction.** A default-constructed twist has period `0` and
//!   minimum `SM_UNDEF_DOUBLE` (the member initializer) ([`TwistVolume::new`]); its
//!   maps divide by zero (NaN / infinite values, as upstream).
//! - **`operator==`** assigns the period comparison and then overwrites it with the
//!   minimum-distance comparison; only the latter decides (kept,
//!   [`TwistVolume::members_eq`]).
//! - **`EvaluateSimple`'s `Duw`** is `(-per sin a, -per cos a, 0)` upstream, where the
//!   header documents `(-per sin a, per cos a, 0)` and `Evaluate` uses the documented
//!   form. The port uses the documented form, the `w` derivative of `Du` (WR-46).
//! - **Bounding boxes.** `EvaluateBoundingBoxSimple` keeps upstream's optional
//!   outputs as `Option<&mut _>`; the unbounded branch writes the axis-aligned box
//!   unconditionally, so a request for the pseudo box alone is
//!   [`SolidError::InvalidInput`] there (upstream dereferences the null pointer).
//!   The period count `(long)(theta / 2 PI)` of an out-of-range or NaN quotient is
//!   x86-64's `LONG_MIN` (upstream undefined behaviour), emulated by `trunc_long`.
//!   The parameter pseudo box is unused upstream and dropped.
//! - **Solvers.** `GlobalPointSolveSimple` / `LocalPointSolveSimple` return
//!   upstream's `rbFoundAnswer` (their status is always `SM_SUCCESS`) and update the
//!   caller's solutions in place exactly as upstream; the volume itself
//!   (`m_apObjects[0] = this`) is the caller's object handle. The unused parameter
//!   guess of the local solve is dropped.
//! - **`ReadFromDB`** reads the two members, then the base data
//!   ([`Volume::read_base_from_db`], status ignored as upstream). Filling a given
//!   object (`rpNewVolume != NULL`) is not modelled; a new volume is always made.
//! - **Unused arguments** upstream ignores (the from-left flags, zero-tangent and
//!   zero-sampling options of the evaluations, the curve of
//!   `IsCurveInParamDomainSimple`, the line ends of `IsLineInParamDomainSimple`, the
//!   point of `IsPointInParamDomainSimple`) are dropped where the call is local to
//!   this module.
//! - **`MakeExactBSpline1stOutCurve`** takes the input space as a flag, as the surface
//!   variant, and returns the new curve. A failed sample `EvaluatePoint` (status
//!   ignored) leaves the previous point ([`Vec3::UNDEF`] at first); the copy's
//!   `Transform` status is ignored; a failed `Copy` (upstream then dereferences `NULL`)
//!   is returned; the copy is the input's own kind (upstream casts it to
//!   `SmBSplineCurve*`). The unused plane-distance sum and the debug drawing are
//!   dropped.
//! - **`MakeExactBSpline1stOutSurface`** takes the input space as a flag
//!   (`in_space`: `SM_VS_IN_SPACE`; otherwise `SM_VS_PARAM_SPACE`, so the invalid-space
//!   `SM_ERR` has no counterpart) and returns the new surface (`None` for upstream's
//!   `NULL`). A failed sample `EvaluatePoint` (status ignored) leaves the previous
//!   point ([`Vec3::UNDEF`] at first), as upstream's out-param; the copy's
//!   `Transform` status is ignored; a failed `Copy` (upstream then dereferences
//!   `NULL`) is returned; [`SolidError::Unported`] propagates. The copy is the input's
//!   own kind (upstream casts it to `SmBSplineSurface*` whatever it is).

use crate::curve::curve::p2::Curve;
use crate::error::{ignored, Result, SolidError};
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::extent1d::Extent1d;
use crate::geom::extent3d::Extent3d;
use crate::geom::pseudo_box::PseudoBox;
use crate::geom::solution_array::{Solution, SolutionArray, SolutionObject, SolutionType};
use crate::geom::tol::{approx_tol_3d, SmallTopoType};
use crate::geom::tol::{is_zero, ZONE_TOL_3D};
use crate::geom::transform::Transform;
use crate::geom::vector2d::Point2;
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::det;
use crate::math::{max4, EFF_ZERO_DEG, INFINITE_PARAMETER, PI, UNDEF_DOUBLE};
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

pub use crate::surface::volume::p1::TWIST_VOLUME_TYPE;

const OP_EVAL: &str = "surface::twist_volume::TwistVolume::evaluate";
const OP_EVAL_SIMPLE: &str = "surface::twist_volume::TwistVolume::evaluate_simple";
const OP_BOX: &str = "surface::twist_volume::TwistVolume::evaluate_bounding_box_simple";

/// The highest derivative the twist evaluations support.
pub const MAX_DERIV: usize = 3;

/// `SmTwistVolume::IsKindOf`: `SmTwistVolume_TYPE` or a base class's type.
#[must_use]
pub const fn is_kind_of(t: i64) -> bool {
    t == TWIST_VOLUME_TYPE || volume_is_kind_of(t)
}

/// `SM_IS_CONTAINED_TO_TOL(c, a, b, tol)`: `c` in `[a, b]` (either order) grown by
/// `tol`.
fn is_contained_to_tol(c: f64, a: f64, b: f64, tol: f64) -> bool {
    ((a <= c + tol) && (c - tol <= b)) || ((b <= c + tol) && (c - tol <= a))
}

/// `(double)(long)x` on x86-64: truncation toward zero, `LONG_MIN` for NaN and
/// out-of-range values (undefined behaviour upstream).
fn trunc_long(x: f64) -> f64 { panic!("not supported in this build (Molding)") }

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

/// The members of `SmTwistVolume`; its orient map (the twist frame) and any next
/// maps live in the [`Volume`] holding it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TwistVolume {
    /// `m_dTwistPeriodDist`: the distance along the axis for one full turn
    /// (negative for a left hand twist).
    twist_period_dist: f64,
    /// `m_dPeriodMinDist`: the smallest allowed `|twist_period_dist|`.
    period_min_dist: f64,
}

impl Default for TwistVolume {
    fn default() -> Self {
        Self::new()
    }
}

impl TwistVolume {
    /// The default-constructed twist (`SmTwistVolume(const SmContext*)`): period
    /// `0` and minimum `SM_UNDEF_DOUBLE` (its member initializer).
    #[must_use]
    pub const fn new() -> Self {
        Self {
            twist_period_dist: 0.0,
            period_min_dist: UNDEF_DOUBLE,
        }
    }

    /// A twist with the given members as stored, unchecked (the state
    /// `ReadFromDB` builds).
    #[must_use]
    pub const fn from_members(twist_period_dist: f64, period_min_dist: f64) -> Self {
        Self {
            twist_period_dist,
            period_min_dist,
        }
    }

    /// The twist volume about the in-space line through `origin` along `axis`, the
    /// parameter `u` axis along `mid_dir`, one turn every `twist_period_dist`
    /// (the component constructor). Bad input is repaired, never rejected: the
    /// minimum is raised to `SM_ZONE_TOL_3D`, a period shorter than it becomes
    /// `|period_min_dist|`, zero vectors are replaced by a frame about the axis and
    /// a mid direction not perpendicular to the axis is projected (or, when
    /// parallel, replaced).
    #[must_use]
    pub fn create(
        origin: Point3,
        axis: Vec3,
        mid_dir: Vec3,
        twist_period_dist: f64,
        period_min_dist: f64,
    ) -> Volume { panic!("not supported in this build (Molding)") }

    /// `m_dTwistPeriodDist` (`GetTwistPeriodDist`).
    #[must_use]
    pub const fn twist_period_dist(&self) -> f64 {
        self.twist_period_dist
    }

    /// `m_dPeriodMinDist` (`GetPeriodMinDist`).
    #[must_use]
    pub const fn period_min_dist(&self) -> f64 {
        self.period_min_dist
    }

    /// The member part of `operator==`: upstream overwrites the period comparison
    /// with the minimum-distance comparison, so only `SM_IS_ZERO` of the minima
    /// decides.
    #[must_use]
    pub fn members_eq(&self, other: &Self) -> bool { panic!("not supported in this build (Molding)") }

    /// The parameter domain, unbounded in every direction (`GetNaturalParamDomain`).
    #[must_use]
    pub const fn natural_param_domain(&self) -> Extent3d { panic!("not supported in this build (Molding)") }

    /// `2 PI / d`, the turn rate (negative for left hand twists).
    fn per(&self) -> f64 {
        2.0 * PI / self.twist_period_dist
    }

    /// Out-space position and partial derivatives `0..=n` (`n <= 3`) of the parameter
    /// point, `D[u][v][w]` (`Evaluate`): the twist evaluated directly in the in-space
    /// frame of `volume`'s orient map, then compounded through its next maps when
    /// `opts.with_compounding`. `volume` is the volume holding this twist.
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
    /// (`EvaluateBoundingBoxSimple`), written into the requested outputs. An
    /// unbounded `param_box` gives unbounded boxes (the pseudo box with the
    /// standard basis). Otherwise the box holds `w` in `[w_min, w_max]` and the
    /// four helical sweeps of the `uv` corners: a circle of the largest corner
    /// radius when the sweep spans a full turn, else the arc ends and the arcs'
    /// axis extrema. The pseudo box is the axis-aligned box.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] for an unbounded `param_box` with only the
    /// pseudo box requested (upstream dereferences the null box pointer).
    pub fn evaluate_bounding_box_simple(
        &self,
        param_box: &Extent3d,
        proj_box: Option<&mut Extent3d>,
        proj_pseudo_box: Option<&mut PseudoBox>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The parameter point mapping to `proj_point` (exact: the inverse rotation), as
    /// the single guess of the Newton solvers (`InvEvaluateGuessPointSimple`).
    #[must_use]
    pub fn inv_evaluate_guess_point_simple(&self, proj_point: Point3) -> Vec<Point3> { panic!("not supported in this build (Molding)") }

    /// The exact inverse of `proj_point` (the single guess point).
    fn inverse(&self, proj_point: Point3) -> Point3 { panic!("not supported in this build (Molding)") }

    /// Sets `solution` to the single-value solution at the parameter point `p` of
    /// object `this`.
    fn fill_solution<O: SolutionObject>(solution: &mut Solution<O>, p: Point3, this: O) { panic!("not supported in this build (Molding)") }

    /// Solves for the parameter point mapping to `proj_point`
    /// (`GlobalPointSolveSimple`). `solutions` is emptied; when the exact inverse
    /// lies in `param_domain` (or there is none) it gets one single-value solution
    /// with the three parameters, value `0` and object `this` (the volume's
    /// handle). Returns upstream's `rbFoundAnswer`.
    pub fn global_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        solutions: &mut SolutionArray<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> bool { panic!("not supported in this build (Molding)") }

    /// Solves for the parameter point mapping to `proj_point`; no guess is needed
    /// (`LocalPointSolveSimple`). `solution` is reset (its ends keep their values,
    /// as upstream) and, when the exact inverse lies in `param_domain` (or there is
    /// none), set as in [`TwistVolume::global_point_solve_simple`]. Returns
    /// upstream's `rbFoundAnswer`.
    pub fn local_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        solution: &mut Solution<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> bool { panic!("not supported in this build (Molding)") }

    /// The twist's parameter space is unbounded (`IsBoundedSimple`).
    #[must_use]
    pub const fn is_bounded_simple(&self) -> bool {
        false
    }

    /// Every parameter point is in the domain (`IsPointInParamDomainSimple`).
    #[must_use]
    pub const fn is_point_in_param_domain_simple(&self) -> bool {
        true
    }

    /// Every parameter line is in the domain (`IsLineInParamDomainSimple`).
    #[must_use]
    pub const fn is_line_in_param_domain_simple(&self) -> bool {
        true
    }

    /// Every parameter curve is in the domain (`IsCurveInParamDomainSimple`).
    #[must_use]
    pub const fn is_curve_in_param_domain_simple(&self) -> bool {
        true
    }

    /// `MakeExactBSpline1stOutSurface`: the exact first out-space image of `input`
    /// (from in-space when `in_space`, else from parameter space) through the twist
    /// `volume` (whose kind is `self`), or `None` when it is not one of the analytic
    /// cases: a surface in a plane normal to the twist axis maps to a copy rotated
    /// about the axis by the twist angle of its height. The test samples a 6 x 6 grid
    /// of the natural domain; any sample outside the twist's domain gives `None`.
    ///
    /// # Errors
    ///
    /// Those of the surface copy; [`SolidError::Unported`] from the surface or volume
    /// services.
    pub fn make_exact_b_spline_1st_out_surface(
        &self,
        k: &Kernel,
        volume: &Volume,
        in_space: bool,
        input: &Surface,
    ) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

    /// `MakeExactBSpline1stOutCurve`: the exact first out-space image of `input` (from
    /// in-space when `in_space`, else from parameter space) through the twist `volume`
    /// (whose kind is `self`), or `None` when it is not one of the analytic cases: a
    /// curve in a plane normal to the twist axis maps to a copy rotated about the axis
    /// by the twist angle of its height. The test samples 12 points of the natural
    /// interval; any sample outside the twist's domain gives `None`.
    ///
    /// # Errors
    ///
    /// Those of the curve copy (upstream dereferences the `NULL` a failed `Copy`
    /// leaves); [`SolidError::Unported`] from the curve or volume services.
    pub fn make_exact_b_spline_1st_out_curve(
        &self,
        k: &Kernel,
        volume: &Volume,
        in_space: bool,
        input: &Curve,
    ) -> Result<Option<Curve>> { panic!("not supported in this build (Molding)") }

    /// Reads a twist volume from a database stream: the period and the minimum
    /// distance, then the volume base data (`ReadFromDB`), whose status upstream
    /// ignores.
    ///
    /// # Errors
    ///
    /// A failed binary read; the base read's undefined cases
    /// ([`SolidError::Unsupported`]) and [`SolidError::Unported`].
    pub fn read_from_db(db: &mut DatabaseReader, version: u64) -> Result<Volume> { panic!("not supported in this build (Molding)") }

    /// The part of `WriteToDB` before the volume base data, the members
    /// [`TwistVolume::read_from_db`] reads: `twist_period_dist` and `period_min_dist` (ASCII: each value
    /// followed directly by its label, as upstream).
    pub fn write_to_db(&self, db: &mut DatabaseWriter) { panic!("not supported in this build (Molding)") }
}

impl Volume {
    /// The in-space point on the twist center line at `w = 0`: the orient origin
    /// (`GetTwistOrigin`).
    #[must_use]
    pub fn twist_origin(&self) -> Vec3 {
        self.orient_origin()
    }

    /// The in-space twist axis, the parameter `w` direction: the orient z axis
    /// (`GetTwistAxis`).
    #[must_use]
    pub fn twist_axis(&self) -> Vec3 {
        self.orient_z_axis()
    }

    /// The in-space mid direction, the parameter `u` direction: the orient x axis
    /// (`GetTwistMidDir`).
    #[must_use]
    pub fn twist_mid_dir(&self) -> Vec3 {
        self.orient_x_axis()
    }

    /// The in-space binormal `axis × mid_dir`, the parameter `v` direction: the
    /// orient y axis (`GetTwistBinormal`).
    #[must_use]
    pub fn twist_binormal(&self) -> Vec3 {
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

    fn twist(period: f64) -> TwistVolume {
        TwistVolume::from_members(period, ZONE_TOL_3D)
    }

    #[test]
    fn simple_map_rotates_with_w() {
        let t = twist(4.0);
        // a quarter turn at w = 1
        let d = t.evaluate_simple(v(1.0, 0.0, 1.0), 0).unwrap();
        assert!(close(d[0], v(0.0, 1.0, 1.0)));
        let inv = t.inv_evaluate_guess_point_simple(d[0]);
        assert!(close(inv[0], v(1.0, 0.0, 1.0)));
        assert!(t.evaluate_simple(v(0.0, 0.0, 0.0), 4).is_err());
    }

    #[test]
    fn simple_derivatives_match_differences() {
        let t = twist(3.0);
        let p = v(0.7, -0.4, 0.9);
        let d = t.evaluate_simple(p, 1).unwrap();
        let h = 1e-6;
        let pos = |q: Vec3| t.evaluate_simple(q, 0).unwrap()[0];
        let dw = (pos(p + v(0.0, 0.0, h)) - pos(p - v(0.0, 0.0, h))) / (2.0 * h);
        assert!((d[1] - dw).length() < 1e-6);
        let du = (pos(p + v(h, 0.0, 0.0)) - pos(p - v(h, 0.0, 0.0))) / (2.0 * h);
        assert!((d[4] - du).length() < 1e-6);
    }

    #[test]
    fn create_repairs_input_and_evaluates_in_frame() {
        let vol = TwistVolume::create(
            v(1.0, 2.0, 3.0),
            v(0.0, 0.0, 2.0),
            v(3.0, 0.0, 0.0),
            8.0,
            0.0,
        );
        let VolumeKind::Twist(t) = vol.kind() else {
            panic!("not a twist")
        };
        assert_eq!(t.period_min_dist(), ZONE_TOL_3D);
        assert_eq!(t.twist_period_dist(), 8.0);
        assert!(close(vol.twist_axis(), v(0.0, 0.0, 1.0)));
        assert!(close(vol.twist_mid_dir(), v(1.0, 0.0, 0.0)));
        assert!(close(vol.twist_binormal(), v(0.0, 1.0, 0.0)));
        assert!(close(vol.twist_origin(), v(1.0, 2.0, 3.0)));
        let d = t
            .evaluate(&vol, v(1.0, 0.0, 2.0), 3, &EvalOptions::default())
            .unwrap();
        assert!(close(d[0], v(1.0, 3.0, 5.0)));
        assert_eq!(d.len(), 64);

        // a tiny period becomes |min|, a parallel mid direction is replaced
        let vol = TwistVolume::create(
            v(0.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
            v(0.0, 0.0, 5.0),
            0.0,
            -1.0,
        );
        let VolumeKind::Twist(t) = vol.kind() else {
            panic!("not a twist")
        };
        assert_eq!(t.twist_period_dist(), 1.0);
        assert!(vol.twist_axis().dot(vol.twist_mid_dir()).abs() < 1e-12);
    }

    #[test]
    fn bounding_boxes() {
        let t = twist(4.0);
        let mut b = Extent3d::new();
        // full turn: a circle of the largest corner radius
        let pb = Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 5.0);
        t.evaluate_bounding_box_simple(&pb, Some(&mut b), None)
            .unwrap();
        let r = 2f64.sqrt();
        assert!((b.u_max() - r).abs() < 1e-15 && (b.v_min() + r).abs() < 1e-15);
        // no rotation: the parameter box
        let pb = Extent3d::from_bounds(1.0, 1.0, 0.0, 2.0, 2.0, 0.0);
        let mut pseudo = PseudoBox::new();
        t.evaluate_bounding_box_simple(&pb, Some(&mut b), Some(&mut pseudo))
            .unwrap();
        assert!((b.u_min() - 1.0).abs() < 1e-12 && (b.v_max() - 2.0).abs() < 1e-12);
        // unbounded
        let mut un = Extent3d::new();
        un.set_unbounded();
        t.evaluate_bounding_box_simple(&un, Some(&mut b), None)
            .unwrap();
        assert_eq!(b.u_max(), INFINITE_PARAMETER);
        assert!(t
            .evaluate_bounding_box_simple(&un, None, Some(&mut pseudo))
            .is_err());
        assert!(t.evaluate_bounding_box_simple(&un, None, None).is_ok());
    }

    #[test]
    fn solvers() {
        let t = twist(2.0);
        let mut sols = SolutionArray::new();
        assert!(t.global_point_solve_simple(v(1.0, 0.0, 0.5), &mut sols, None, Vol));
        let s = sols.get(0).unwrap();
        assert_eq!(s.solution_type, SolutionType::SingleValue);
        assert!((s.start.parameters[1] + 1.0).abs() < 1e-12);
        let dom = Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        assert!(!t.global_point_solve_simple(v(1.0, 0.0, 0.5), &mut sols, Some(&dom), Vol));
        assert!(sols.is_empty());
        let mut sol = Solution::new();
        assert!(t.local_point_solve_simple(v(1.0, 0.0, 0.0), &mut sol, Some(&dom), Vol));
        assert_eq!(sol.objects[0], Some(Vol));
        assert!(!t.local_point_solve_simple(v(-1.0, 0.0, 0.0), &mut sol, Some(&dom), Vol));
        assert_eq!(sol.solution_type, SolutionType::Unknown);
    }

    #[test]
    fn equality_compares_only_the_minimum() {
        let a = TwistVolume::from_members(1.0, 0.5);
        let b = TwistVolume::from_members(2.0, 0.5);
        assert!(a.members_eq(&b));
        assert!(!a.members_eq(&TwistVolume::from_members(1.0, 0.6)));
    }

    #[test]
    fn helpers() {
        assert!(is_contained_to_tol(1.0, 2.0, 0.5, 0.0));
        assert!(!is_contained_to_tol(3.0, 2.0, 0.5, 0.1));
        assert_eq!(trunc_long(-2.7), -2.0);
        assert_eq!(trunc_long(f64::NAN), -9_223_372_036_854_775_808.0);
        assert!(is_kind_of(TWIST_VOLUME_TYPE));
        let t = TwistVolume::new();
        assert!(!t.is_bounded_simple());
        assert!(t.is_point_in_param_domain_simple());
        assert!(t.is_line_in_param_domain_simple());
        assert!(t.is_curve_in_param_domain_simple());
        assert_eq!(t.natural_param_domain().u_max(), INFINITE_PARAMETER);
    }
}
