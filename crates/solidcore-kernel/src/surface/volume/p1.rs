// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The volume base class `SmVolume`: a [`Volume`] (a concrete volume kind plus the
//! compounding next map and the orient map), the compound evaluations built from the
//! kinds' simple maps, and the chain-rule lifts of curve, surface and volume
//! derivatives through a volume.
//!
//! Upstream: `source/SMLib/src/SmVolume.cpp`, `source/SMLib/inc/SmVolume.h`.
//!
//! | Rust                                                   | Upstream                                         |
//! |--------------------------------------------------------|--------------------------------------------------|
//! | [`Volume`], [`VolumeKind`]                             | `SmVolume` and its derived classes               |
//! | [`Volume::new`]                                        | `SmVolume(const SmContext*)`                     |
//! | [`Volume::copy_from`], `Clone`                         | `SmVolume(const SmVolume&, SmBoolean)`           |
//! | [`Volume::copy`]                                       | `Copy` (virtual)                                 |
//! | `Drop` (implicit)                                      | `~SmVolume`                                      |
//! | [`Volume::approx_eq`]                                  | `operator==`                                     |
//! | [`Volume::last_map`], [`Volume::next_map`]             | `GetLastMap`, `m_pNextMap`                       |
//! | [`Volume::orient_map`], [`Volume::inv_orient_map`]     | `GetOrientMap`, `GetInvOrientMap`                |
//! | [`Volume::owner`], [`Volume::set_owner`]               | `m_pOwner`, `SetOwner`                           |
//! | [`Volume::orient_origin`], [`Volume::orient_x_axis`], [`Volume::orient_y_axis`], [`Volume::orient_z_axis`] | `GetOrientOrigin`, `GetOrientXAxis`, `GetOrientYAxis`, `GetOrientZAxis` |
//! | [`Volume::add_next_map`]                               | `AddNextMap`                                     |
//! | [`Volume::refresh_inv_orient_map`]                     | `RefreshInvOrientMap`                            |
//! | [`Volume::make_map_simple`]                            | `MakeMapSimple`                                  |
//! | [`Volume::natural_param_domain`]                       | `GetNaturalParamDomain` (virtual)                |
//! | [`Volume::is_point_in_in_space_domain`]                | `IsPointInInSpaceDomain`                         |
//! | [`Volume::is_line_in_param_domain`]                    | `IsLineInParamDomain`                            |
//! | [`Volume::is_curve_in_param_domain`]                   | `IsCurveInParamDomain`                           |
//! | [`Volume::is_curve_in_in_space_domain`]                | `IsCurveInInSpaceDomain`                         |
//! | [`Volume::evaluate`]                                   | `Evaluate` (virtual)                             |
//! | [`Volume::map`], [`Volume::map_point`]                 | `Map`, `MapPoint`                                |
//! | [`Volume::orient`], [`Volume::orient_point`]           | `Orient`, `OrientPoint`                          |
//! | [`Volume::orient_vector`]                              | `OrientVector`                                   |
//! | [`Volume::orient_directional_derivs`]                  | `OrientDirectionalDerivs`                        |
//! | [`Volume::transform`]                                  | `Transform`                                      |
//! | [`Volume::is_bounded`]                                 | `IsBounded`                                      |
//! | [`notify`]                                             | `Notify`                                         |
//! | [`Volume::evaluate_simple`]                            | `EvaluateSimple` (virtual)                       |
//! | [`Volume::evaluate_point_simple`]                      | `EvaluatePointSimple`                            |
//! | [`Volume::evaluate_1st_derivatives_simple`]            | `Evaluate1stDerivativesSimple`                   |
//! | [`Volume::inv_evaluate_guess_point_simple`]            | `InvEvaluateGuessPointSimple` (virtual)          |
//! | [`Volume::is_bounded_simple`]                          | `IsBoundedSimple` (virtual)                      |
//! | [`Volume::is_point_in_param_domain_simple`]            | `IsPointInParamDomainSimple` (virtual)           |
//! | [`Volume::is_line_in_param_domain_simple`]             | `IsLineInParamDomainSimple` (virtual)            |
//! | [`Volume::is_curve_in_param_domain_simple`]            | `IsCurveInParamDomainSimple` (virtual)           |
//! | [`Volume::trim_param_bounding_box_simple`]             | `TrimParamBoundingBoxSimple` (virtual)           |
//! | [`Volume::transform_simple`]                           | `TransformSimple` (virtual)                      |
//! | [`Volume::mirror`]                                     | `Mirror`                                         |
//! | [`Volume::mirror_simple`]                              | `MirrorSimple` (virtual)                         |
//! | [`Volume::has_discontinuities_simple`]                 | `HasDiscontinuitiesSimple` (virtual)             |
//! | [`Volume::calculate_continuities_simple`]              | `CalculateContinuitiesSimple` (virtual)          |
//! | [`Volume::type_code`], [`Volume::type_string`], [`Volume::class_string`], [`VOLUME_TYPE`] | `GetType`, `GetTypeString`, `GetClassString` (`SM_COMMON`) |
//! | [`Volume::is_kind_of`], [`is_kind_of`]                 | `IsKindOf`                                       |
//! | [`Discontinuities3d`]                                  | `SmDiscontinuities3d` (constructor, `Init`, `SetUnaligned`, destructor) |
//! | [`FindPvIntersect`]                                    | `SmFindPVIntersectENFO` (constructor, `Evaluate`) |
//! | [`lift_first_derivative`], [`lift_second_derivative`], [`lift_third_derivative`] | `smvol_Lift*Derivative` (curve forms)  |
//! | [`lift_first_derivative_srf`], [`lift_second_derivative_srf`], [`lift_third_derivative_srf`] | `smvol_Lift*Derivative` (surface forms) |
//! | [`lift_first_derivative_vol`], [`lift_second_derivative_vol`], [`lift_third_derivative_vol`] | `smvol_Lift*Derivative` (volume forms) |
//! | [`concat_evals`]                                       | `smvol_ConcatEvals`                              |
//!
//! Deviations:
//! - **WR-3.** The bounded rectilinear line-domain check requires both endpoints
//!   inside the box, so the whole segment is inside (upstream's `ContainsLineSeg3d`
//!   accepts either end).
//! - **Nesting.** `with_maps` and `add_next_map` return `InvalidInput` when the next-map chain would nest
//!   deeper than [`MAX_GEOMETRY_NESTING`]
//!   (32; upstream fixtures nest at most 3), which bounds the recursive dispatch,
//!   cloning and dropping of nested geometry (no limit upstream).
//! - **Kinds.** The class hierarchy is the [`VolumeKind`] enum: [`VolumeKind::Base`]
//!   is a plain `SmVolume` (upstream's slicing copy in `IsLineInParamDomain` makes
//!   one; the port copies the simple map with its kind instead, so the compounded
//!   check evaluates through it),
//!   [`VolumeKind::Transform`] holds the [`Transform`] matrix of an `SmTransform`,
//!   [`VolumeKind::BSpline`] the [`BSplineVolume`] of an `SmBSplineVolume` (unit
//!   `surface.b_spline_volume`; its `HasDiscontinuitiesSimple`,
//!   `CalculateContinuitiesSimple` and `IsCurveInParamDomainSimple` come from unit
//!   `surface.b_spline_volume_n_lib`).
//!   [`VolumeKind::Twist`] holds the [`TwistVolume`] members (unit
//!   `surface.twist_volume`), [`VolumeKind::Unbend`] the [`UnbendVolume`] members
//!   (unit `surface.unbend_volume`) and [`VolumeKind::Bend`] the [`BendVolume`]
//!   members (unit `surface.bend_volume`); the virtuals here dispatch to their
//!   overrides.
//! - **Ownership.** The next map is held by value (`Box`), the orient maps as
//!   [`Transform`] matrices (upstream keeps them simple: `RefreshInvOrientMap` makes
//!   both simple maps). The owner flags `m_lNextOwnerFlag` / `m_lOrientOwnerFlag`
//!   only choose between sharing and copying, which gives the same geometry, and are
//!   dropped; [`Volume::add_next_map`] keeps the "copy" request (flag 1) because the
//!   virtual `Copy` it runs can fail. Contexts are not modelled: upstream silently
//!   drops a next map it cannot copy for want of a context; here there always is one.
//! - **Out-params** become return values. Evaluation arrays are `(n+1)^3` vectors
//!   laid out `D[u][v][w]`; slots upstream leaves unwritten (the cross derivatives
//!   above order `n` after a chain-rule concatenation) are [`Vec3::UNDEF`], the value
//!   of a fresh `SmVector3d` array. Optional boolean arguments become
//!   [`EvalOptions`].
//! - **Undefined behaviour.** `RefreshInvOrientMap` without an orient map calls
//!   `MakeMapSimple` through a null pointer, `IsCurveInParamDomain` dereferences the
//!   null copy when `Copy` fails, and `Evaluate` / `Map` dereference a missing inverse
//!   orient map: these return [`SolidError::InvalidInput`].
//! - **Statuses.** Where upstream ignores a status (`Orient` with an orient map,
//!   the orient points in `IsLineInParamDomain`, the inverse orient point in
//!   `IsPointInInSpaceDomain`, `InvertSimple` in `RefreshInvOrientMap`, the
//!   recursive `AddNextMap`) the port does too, except that
//!   [`SolidError::Unported`] always propagates.
//! - **Notifications.** [`notify`] only forwards to `SmAObject::Notify`; the
//!   constructors' and destructor's notifications are not sent (volumes keep no
//!   attributes here). `SetContext` and the `SmContext` arguments are dropped.
//! - **`smvol_ConcatEvals`** returns a fresh array; upstream's aliasing of the output
//!   with an input (through a temporary) is not needed.
//! - **WR-45.** The surface and volume `smvol_LiftThirdDerivative` reuse `Dxxz` where
//!   the `Dxzz` term belongs (`rDuuv`, `rDuvv`, `rDuuw`, `rDuww`, `rDvvw`, `rDvww`),
//!   and `rDuww` / `rDvww` use `Fuv`/`Fv` and `Fvv`/`Fv` instead of `Fuw`/`Fw` and
//!   `Fvw`/`Fw`. [`lift_third_derivative_srf`], [`lift_third_derivative_vol`] and
//!   [`concat_evals`] use the exact multivariable chain-rule terms.

use crate::curve::crv_in_volume::CrvInVolume;
use crate::curve::curve::p2::Curve;
use crate::curve::line::Line;
use crate::error::surface::SurfaceFailure;
use crate::error::{ignore_status, ignored, Result, SolidError};
use crate::geom::a_object;
use crate::geom::attribute::AttributeStore;
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::context::Context;
use crate::geom::extent3d::Extent3d;
use crate::geom::geom_utility::p1::vol_directional_derivs;
use crate::geom::geom_utility::p2::ContinuityType;
use crate::geom::local_solve_nd::EvalNFunctions;
use crate::geom::matrix::Matrix;
use crate::geom::object::{NotifyOperation, ObjectRef};
use crate::geom::transform::{Transform, MAX_DERIV as GW_MAX_DERIV};
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::{max2, EFF_ZERO, EFF_ZERO_SQ};
use crate::surface::b_spline_volume::{BSplineVolume, VolumeParam};
use crate::surface::bend_volume::BendVolume;
use crate::surface::surface::p2::{check_geometry_nesting, NestedGeometry, MAX_GEOMETRY_NESTING};
use crate::surface::twist_volume::TwistVolume;
use crate::surface::unbend_volume::UnbendVolume;

const OP: &str = "surface::volume::p1::Volume";
const OP_EVAL: &str = "surface::volume::p1::Volume::evaluate";
const OP_MAP: &str = "surface::volume::p1::Volume::map";
const OP_ORIENT: &str = "surface::volume::p1::Volume::orient";
const OP_CONCAT: &str = "surface::volume::p1::concat_evals";
const OP_WITH_MAPS: &str = "surface::volume::p1::Volume::with_maps";
const OP_ADD_NEXT_MAP: &str = "surface::volume::p1::Volume::add_next_map";
const OP_PV: &str = "surface::volume::p1::FindPvIntersect::evaluate";

pub use crate::geom::assert_array::labels::{
    BEND_VOLUME_TYPE, B_SPLINE_VOLUME_TYPE, TRANSFORM_TYPE, TWIST_VOLUME_TYPE, UNBEND_VOLUME_TYPE,
    VOLUME_TYPE,
};

/// The highest derivative `Evaluate`, `Map` and `OrientDirectionalDerivs` support.
pub const MAX_DERIV: usize = 3;

/// Largest evaluation array an ignored orient-map failure hands back (`Orient`).
const MAX_UNDEF_ARRAY: usize = 1 << 20;

/// `(n+1)^3`, the size of an evaluation array of highest derivative `n`.
fn eval_size(n: usize, operation: &'static str) -> Result<usize> { panic!("not supported in this build (Molding)") }

/// Element `i` of an evaluation array.
fn at(a: &[Vec3], i: usize, operation: &'static str) -> Result<Vec3> { panic!("not supported in this build (Molding)") }

/// The position of a simple map's evaluation (`EvaluatePointSimple` of a
/// transform).
fn transform_point(t: &Transform, p: Point3) -> Result<Point3> {
    at(&t.evaluate_simple(p, 0)?, 0, OP)
}

// ---- kinds --------------------------------------------------------------------------

/// The concrete class of a volume (upstream's derived classes of `SmVolume`).
#[derive(Debug, Clone, PartialEq)]
pub enum VolumeKind {
    /// A plain `SmVolume` (its simple map is undefined: `EvaluateSimple` fails).
    Base,
    /// `SmTransform`: a 4x4 matrix map.
    Transform(Transform),
    /// `SmBSplineVolume`: a trivariate NURBS map.
    BSpline(BSplineVolume),
    /// `SmBendVolume`: the bend members (the bend frame is the orient map).
    Bend(BendVolume),
    /// `SmUnbendVolume`: the unbend members (the unbend frame is the orient map).
    Unbend(UnbendVolume),
    /// `SmTwistVolume`: the twist members (the twist frame is the orient map).
    Twist(TwistVolume),
}

/// Options of the compound evaluations (`Evaluate`, `Map`, `EvaluateSimple`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EvalOptions {
    /// `bUFromLeft`, `bVFromLeft`, `bWFromLeft`: evaluate a point on an interval
    /// boundary in the upper (`true`) or lower interval, per direction.
    pub from_left: [bool; 3],
    /// `bNonZeroTangents`: replace zero tangents by tolerance-sized ones.
    pub non_zero_tangents: bool,
    /// `bDoZeroSampling` (internal; always `true` upstream).
    pub do_zero_sampling: bool,
    /// `bWithCompounding`: evaluate through the next maps too.
    pub with_compounding: bool,
}

impl Default for EvalOptions {
    /// Upstream arguments `true`.
    fn default() -> Self { panic!("not supported in this build (Molding)") }
}

// ---- discontinuities ----------------------------------------------------------------

/// The discontinuities of a simple map along one parameter direction (the
/// `U`, `V` or `W` members of `SmDiscontinuities3d`).
#[derive(Debug, Clone, PartialEq)]
pub struct DirectionDiscontinuities {
    /// `m_bUnalignedU`: some discontinuity is not on a constant-parameter plane.
    pub unaligned: bool,
    /// `m_eMinContU`: the lowest continuity over the interior knots.
    pub min_cont: ContinuityType,
    /// `m_sParamsU`: the discontinuity parameters.
    pub params: Vec<f64>,
    /// `m_sContsU`: the continuity at each parameter.
    pub conts: Vec<ContinuityType>,
}

impl DirectionDiscontinuities {
    /// No discontinuities in this direction.
    const fn none() -> Self { panic!("not supported in this build (Molding)") }

    /// Sets `unaligned` and `min_cont` and empties the lists (`ReSet`).
    fn reset(&mut self, unaligned: bool, min_cont: ContinuityType) { panic!("not supported in this build (Molding)") }
}

/// The parameter-space discontinuities of a simple map (`SmDiscontinuities3d`).
#[derive(Debug, Clone, PartialEq)]
pub struct Discontinuities3d {
    /// `m_bHasDiscontinuities`.
    pub has_discontinuities: bool,
    /// `m_eMinContinuity`: the lowest continuity anywhere in the map.
    pub min_continuity: ContinuityType,
    /// The `U` direction (`m_bUnalignedU`, `m_eMinContU`, `m_sParamsU`, `m_sContsU`).
    pub u: DirectionDiscontinuities,
    /// The `V` direction.
    pub v: DirectionDiscontinuities,
    /// The `W` direction.
    pub w: DirectionDiscontinuities,
}

impl Default for Discontinuities3d {
    fn default() -> Self {
        Self::new()
    }
}

impl Discontinuities3d {
    /// No discontinuities (the constructor, which runs `Init`).
    #[must_use]
    pub const fn new() -> Self { panic!("not supported in this build (Molding)") }

    /// Resets to "no discontinuities" (`Init`; also the destructor's work).
    pub fn init(&mut self) { panic!("not supported in this build (Molding)") }

    /// Marks C0 discontinuities not aligned with any parameter plane
    /// (`SetUnaligned`).
    pub fn set_unaligned(&mut self) { panic!("not supported in this build (Molding)") }
}

// ---- the volume ---------------------------------------------------------------------

/// A volume (`SmVolume`): a concrete simple map from parameter space to projection
/// space, an optional orient map placing parameter space in in-space (and its
/// inverse), and an optional next map compounding the result into further
/// out-spaces.
#[derive(Debug, Clone)]
pub struct Volume {
    /// The concrete class and its data.
    pub(super) kind: VolumeKind,
    /// `m_pOwner` (not used upstream beyond `SetOwner`).
    owner: Option<ObjectRef>,
    /// `m_pNextMap`: `Evaluate(x) = NextMap(ThisMap(x))`.
    pub(super) next_map: Option<Box<Volume>>,
    /// `m_lNextOwnerFlag`: `0` the next map is shared (a copy of this volume keeps
    /// it as is), `1` / `2` it is owned (a copy copies it with its virtual `Copy`).
    pub(super) next_owner_flag: u64,
    /// `m_pOrientMap`: parameter space to in-space (`None` = identity).
    pub(super) orient_map: Option<Transform>,
    /// `m_pInvOrientMap`: in-space back to parameter space.
    pub(super) inv_orient_map: Option<Transform>,
}

impl Volume {
    /// A simple, unoriented volume of `kind` (`SmVolume(const SmContext*)`, the base
    /// part of every derived constructor).
    #[must_use]
    pub const fn new(kind: VolumeKind) -> Self { panic!("not supported in this build (Molding)") }

    /// `kind` oriented by `orient` (the orient map set as `SetOrientMap` does, with
    /// [`Volume::refresh_inv_orient_map`]), without next maps.
    #[must_use]
    pub fn oriented(kind: VolumeKind, orient: Option<Transform>) -> Self { panic!("not supported in this build (Molding)") }

    /// [`Volume::oriented`] compounded with `next` (which becomes the whole
    /// next-map chain, owned: owner flag 2).
    ///
    /// # Errors
    ///
    /// `InvalidInput` when the volume would hold more than
    /// [`MAX_GEOMETRY_NESTING`] next maps.
    pub fn with_maps(
        kind: VolumeKind,
        orient: Option<Transform>,
        next: Option<Self>,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The copy constructor `SmVolume(const SmVolume&, SmBoolean)` with the derived
    /// part copied as well. With `simple_map_only` the next maps are omitted;
    /// otherwise an owned next map is copied with its virtual `Copy` (when that
    /// fails, as for a plain `SmVolume`, the copy has no next map: upstream ignores
    /// the status) and a shared one is kept.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from copying an unported kind.
    pub fn copy_from(source: &Self, simple_map_only: bool) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The virtual `Copy`: the derived class's copy constructor.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a plain `SmVolume` (the base `Copy`);
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn copy(&self, simple_map_only: bool) -> Result<Self> { panic!("not supported in this build (Molding)") }

    // ---- simple access --------------------------------------------------------------

    /// The concrete class and its data.
    #[must_use]
    pub const fn kind(&self) -> &VolumeKind {
        &self.kind
    }

    /// The next map of the compound map (`GetNextMap`).
    #[must_use]
    pub fn next_map(&self) -> Option<&Self> {
        self.next_map.as_deref()
    }

    /// The last map of the next-map chain, `None` without a next map
    /// (`GetLastMap`).
    #[must_use]
    pub fn last_map(&self) -> Option<&Self> { panic!("not supported in this build (Molding)") }

    /// Mutable [`Volume::last_map`] (a loop over the chain, no recursion).
    fn last_map_mut(&mut self) -> Option<&mut Self> { panic!("not supported in this build (Molding)") }

    /// The orient map (`GetOrientMap`).
    #[must_use]
    pub const fn orient_map(&self) -> Option<&Transform> {
        self.orient_map.as_ref()
    }

    /// The inverse orient map (`GetInvOrientMap`).
    #[must_use]
    pub const fn inv_orient_map(&self) -> Option<&Transform> {
        self.inv_orient_map.as_ref()
    }

    /// The owner (`m_pOwner`).
    #[must_use]
    pub const fn owner(&self) -> Option<ObjectRef> {
        self.owner
    }

    /// Sets the owner and returns the previous one (`SetOwner`).
    pub const fn set_owner(&mut self, owner: Option<ObjectRef>) -> Option<ObjectRef> {
        let previous = self.owner;
        self.owner = owner;
        previous
    }

    /// The in-space orient origin (`GetOrientOrigin`): the orient map's
    /// displacement, else the origin.
    #[must_use]
    pub fn orient_origin(&self) -> Vec3 { panic!("not supported in this build (Molding)") }

    /// The in-space orient x axis (`GetOrientXAxis`), else `(1, 0, 0)`.
    #[must_use]
    pub fn orient_x_axis(&self) -> Vec3 { panic!("not supported in this build (Molding)") }

    /// The in-space orient y axis (`GetOrientYAxis`), else `(0, 1, 0)`.
    #[must_use]
    pub fn orient_y_axis(&self) -> Vec3 { panic!("not supported in this build (Molding)") }

    /// The in-space orient z axis (`GetOrientZAxis`), else `(0, 0, 1)`.
    #[must_use]
    pub fn orient_z_axis(&self) -> Vec3 { panic!("not supported in this build (Molding)") }

    // ---- type -----------------------------------------------------------------------

    /// The class type code (`GetType`).
    #[must_use]
    pub const fn type_code(&self) -> i64 { panic!("not supported in this build (Molding)") }

    /// The type code's name (`GetTypeString`).
    #[must_use]
    pub const fn type_string(&self) -> &'static str { panic!("not supported in this build (Molding)") }

    /// The class name (`GetClassString`).
    #[must_use]
    pub const fn class_string(&self) -> &'static str { panic!("not supported in this build (Molding)") }

    /// True when this volume is a `t` (`IsKindOf`): its own class or a base class.
    #[must_use]
    pub const fn is_kind_of(&self, t: i64) -> bool {
        t == self.type_code() || is_kind_of(t)
    }

    // ---- equality -------------------------------------------------------------------

    /// `operator==` (virtual): the base comparison (same class, equal next maps,
    /// equal orient maps) and, for a transform, the matrices within `SM_IS_ZERO`.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds' comparisons.
    pub fn approx_eq(&self, other: &Self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// `SmVolume::operator==`: same class, same next maps and same orient maps.
    fn base_eq(&self, other: &Self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- compounding ----------------------------------------------------------------

    /// Appends `next` at the end of the next-map chain with owner flag
    /// `owner_flag` (`AddNextMap`): `0` shared, `1` a copy of `next` is stored, `2`
    /// owned. When the copy fails the chain is left without the map. Upstream
    /// ignores the status of the recursion into an existing next map.
    ///
    /// # Errors
    ///
    /// The failed `Copy` of `next` when it is added here; `InvalidInput` (nothing
    /// is added) when the chain would hold more than
    /// [`MAX_GEOMETRY_NESTING`] next maps.
    pub fn add_next_map(&mut self, next: Self, owner_flag: u64) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Rebuilds the inverse orient map from the orient map (`RefreshInvOrientMap`);
    /// a singular orient map's inverse is a plain copy (`InvertSimple` fails and is
    /// ignored).
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] without an orient map (upstream then calls
    /// `MakeMapSimple` through a null pointer).
    pub fn refresh_inv_orient_map(&mut self) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Drops the next map and the orient maps (`MakeMapSimple`).
    pub fn make_map_simple(&mut self) {
        self.next_map = None;
        self.orient_map = None;
        self.inv_orient_map = None;
    }

    /// True when this map or any compounded map is bounded (`IsBounded`).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind.
    pub fn is_bounded(&self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- domains --------------------------------------------------------------------

    /// The parameter domain of the simple map (`GetNaturalParamDomain`, virtual).
    /// The base class reports an error and returns the zero box.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn natural_param_domain(&self) -> Result<Extent3d> { panic!("not supported in this build (Molding)") }

    /// Whether the in-space point `in_point` maps through the inverse orient map
    /// into the parameter domain (`IsPointInInSpaceDomain`), and that parameter
    /// point. `with_compounding` is unused upstream.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind.
    pub fn is_point_in_in_space_domain(
        &self,
        in_point: Point3,
        with_compounding: bool,
    ) -> Result<(bool, Point3)> { panic!("not supported in this build (Molding)") }

    /// Whether the parameter line segment `start`-`end` lies in the parameter domain
    /// and, with `with_compounding`, its image in every next map's domain
    /// (`IsLineInParamDomain`).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind.
    pub fn is_line_in_param_domain(
        &self,
        k: &Kernel,
        start: Point3,
        end: Point3,
        with_compounding: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the parameter-space curve lies in the parameter domain and, with
    /// `with_compounding`, its image in every next map's domain
    /// (`IsCurveInParamDomain`).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind; [`SolidError::InvalidInput`]
    /// when the simple-map copy fails (upstream dereferences the null copy).
    pub fn is_curve_in_param_domain(
        &self,
        k: &Kernel,
        curve: &Curve,
        with_compounding: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the in-space curve maps through the inverse orient map into the
    /// parameter domain, as [`Volume::is_curve_in_param_domain`]
    /// (`IsCurveInInSpaceDomain`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::is_curve_in_param_domain`].
    pub fn is_curve_in_in_space_domain(
        &self,
        k: &Kernel,
        curve: &Curve,
        with_compounding: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- compound evaluation --------------------------------------------------------

    /// Out-space position and partial derivatives `0..=n` (`n <= 3`) of the
    /// parameter point, `D[u][v][w]` (`Evaluate`, virtual):
    /// `NextMap(Orient(EvaluateSimple(p)))`, chained with the chain rule.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for `n > 3`; the simple maps' failures; [`SolidError::Unported`]
    /// from an unported kind.
    pub fn evaluate(&self, param_point: Point3, n: usize, opts: &EvalOptions) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// Out-space position and partial derivatives `0..=n` (`n <= 3`) of the
    /// in-space point (`Map`):
    /// `NextMap(Orient(EvaluateSimple(InvOrient(p))))`, chained with the chain rule.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for `n > 3`; the simple maps' failures; [`SolidError::InvalidInput`]
    /// for an orient map without its inverse; [`SolidError::Unported`] from an
    /// unported kind.
    pub fn map(&self, in_point: Point3, n: usize, opts: &EvalOptions) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// The out-space image of the in-space point (`MapPoint`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::map`].
    pub fn map_point(&self, in_point: Point3, with_compounding: bool) -> Result<Point3> { panic!("not supported in this build (Molding)") }

    /// In-space position and partial derivatives `0..=n` of the parameter point
    /// (`Orient`): the orient map's simple evaluation, else the identity
    /// (`n <= GW_MAX_DERIV`). Upstream ignores a failure of the orient map, which
    /// leaves the caller's array: [`Vec3::UNDEF`] here.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] for `n > GW_MAX_DERIV` without an orient map (and
    /// for an array too large to hand back).
    pub fn orient(
        &self,
        param_point: Point3,
        n: usize,
        from_left: [bool; 3],
        non_zero_tangents: bool,
        do_zero_sampling: bool,
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// The in-space image of the parameter point (`OrientPoint`).
    ///
    /// # Errors
    ///
    /// The orient map's evaluation failure.
    pub fn orient_point(&self, param_point: Point3) -> Result<Point3> { panic!("not supported in this build (Molding)") }

    /// The in-space first directional derivative along `param_dir` (unitized)
    /// (`OrientVector`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::orient_directional_derivs`].
    pub fn orient_vector(
        &self,
        param_point: Point3,
        param_dir: Vec3,
        from_left: [bool; 3],
    ) -> Result<Vec3> { panic!("not supported in this build (Molding)") }

    /// In-space position and directional derivatives `1..=n` (`n <= 3`) along
    /// `param_dir` (unitized; a zero direction becomes `(0, 0, 1)`)
    /// (`OrientDirectionalDerivs`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` for `n > 3`; those of [`Volume::orient`].
    pub fn orient_directional_derivs(
        &self,
        param_point: Point3,
        param_dir: Vec3,
        n: usize,
        from_left: [bool; 3],
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// Applies the out-space rigid motion `rotate_n_move` and then the optional
    /// `scale` to the volume's final out-space image (`Transform`): built into the
    /// last map of the chain (or this map) by its `TransformSimple`. An identity
    /// motion with no (or unit) scale does nothing.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::transform_simple`]. Appending a map is refused when it
    /// would nest deeper than
    /// [`MAX_GEOMETRY_NESTING`]
    /// (including the enclosing curve/surface).
    pub fn transform(&mut self, rotate_n_move: &Axis2Placement, scale: Option<Vec3>) -> Result<()> {
        self.transform_at_depth(rotate_n_move, scale, 0)
    }

    /// Transform with this volume's depth in the enclosing geometry graph.
    pub(crate) fn transform_at_depth(
        &mut self,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
        mut depth: usize,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Mirrors the volume's final out-space image about the XY plane of
    /// `out_mirror_plane` (`Mirror`): built into the last map of the chain (or this
    /// map) by its `MirrorSimple`.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::mirror_simple`].
    pub fn mirror(&mut self, out_mirror_plane: &Axis2Placement) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Builds the out-space mirror about the plane through `plane_pt` with normal
    /// `plane_normal` into the simple map (`MirrorSimple`, virtual): a transform
    /// concatenates it; a B-spline volume transforms its control points
    /// ([`BSplineVolume::mirror_simple`]); the base class appends a copy of an
    /// `SmTransform` holding it to the next maps.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a B-spline volume; the error of [`Vec3::unitize`] for a zero
    /// normal.
    pub fn mirror_simple(&mut self, plane_pt: Point3, plane_normal: Vec3) -> Result<()> { panic!("not supported in this build (Molding)") }

    // ---- simple maps ----------------------------------------------------------------

    /// Projection-space position and partial derivatives `0..=n` of the parameter
    /// point, without orientation or compounding (`EvaluateSimple`, virtual).
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a plain `SmVolume`; the transform's failure for `n` above
    /// `GW_MAX_DERIV`; [`SolidError::Unported`] for the unported kinds.
    pub fn evaluate_simple(
        &self,
        param_point: Point3,
        n: usize,
        opts: &EvalOptions,
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// The projection-space position of the parameter point
    /// (`EvaluatePointSimple`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::evaluate_simple`].
    pub fn evaluate_point_simple(&self, param_point: Point3) -> Result<Point3> {
        let d = self.evaluate_simple(param_point, 0, &EvalOptions::default())?;
        at(&d, 0, OP)
    }

    /// Projection-space position and first partials `[P, Du, Dv, Dw]` of the
    /// parameter point (`Evaluate1stDerivativesSimple`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::evaluate_simple`].
    pub fn evaluate_1st_derivatives_simple(
        &self,
        param_point: Point3,
        from_left: [bool; 3],
        non_zero_tangents: bool,
    ) -> Result<[Vec3; 4]> { panic!("not supported in this build (Molding)") }

    /// Parameter-space start points for inverting the projection-space point
    /// (`InvEvaluateGuessPointSimple`, virtual).
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a plain `SmVolume` and a singular transform;
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn inv_evaluate_guess_point_simple(&self, proj_point: Point3) -> Result<Vec<Point3>> { panic!("not supported in this build (Molding)") }

    /// Whether the simple map's parameter space is bounded (`IsBoundedSimple`,
    /// virtual; `false` for the base class and transforms).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn is_bounded_simple(&self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the parameter point is in the natural domain (always, unbounded)
    /// (`IsPointInParamDomainSimple`, virtual).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn is_point_in_param_domain_simple(&self, param_point: Point3) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the parameter segment is in the natural domain
    /// (`IsLineInParamDomainSimple`, virtual): always for an unbounded domain; a
    /// bounded rectilinear domain needs both endpoints inside, which for a box (a
    /// convex set) is exactly the whole segment inside (WR-3: upstream's
    /// `ContainsLineSeg3d` accepts either end).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn is_line_in_param_domain_simple(&self, start: Point3, end: Point3) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the parameter curve is in the natural domain
    /// (`IsCurveInParamDomainSimple`, virtual): an error report and `false` for the
    /// base class, `true` for a transform (which ignores the curve), the box and
    /// plane tests of [`BSplineVolume::is_curve_in_param_domain_simple`] for a
    /// B-spline volume (which needs `k` for the curve's boxes).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds and from the B-spline
    /// override's callees.
    pub fn is_curve_in_param_domain_simple(&self, k: &Kernel, curve: &Curve) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Trims `param_box` to the natural parameter domain into `trim_box`
    /// (`TrimParamBoundingBoxSimple`, virtual): the overlap when the compound map
    /// is bounded (left unchanged when they are disjoint), else a copy.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] for the unported kinds.
    pub fn trim_param_bounding_box_simple(
        &self,
        param_box: &Extent3d,
        trim_box: &mut Extent3d,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Builds the out-space motion and scale into the simple map
    /// (`TransformSimple`, virtual): a transform concatenates them; the base class
    /// appends a copy of an `SmTransform` holding them to the next maps.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a B-spline volume (its control points cannot be transformed
    /// without `USE_VOLUMES`; [`BSplineVolume::transform_simple`]).
    /// [`SolidError::InvalidInput`] if appending would nest deeper than
    /// [`MAX_GEOMETRY_NESTING`].
    pub fn transform_simple(
        &mut self,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
    ) -> Result<()> {
        self.transform_simple_at_depth(rotate_n_move, scale, 0)
    }

    fn transform_simple_at_depth(
        &mut self,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
        mut depth: usize,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Whether the simple map has internal discontinuities
    /// (`HasDiscontinuitiesSimple`, virtual): never for the base class and
    /// transforms, which reset `disconts` to "none"; a B-spline volume reports its
    /// knot planes ([`BSplineVolume::has_discontinuities_simple`]).
    /// `calc_geometric` is `bCalcGeometric` (upstream default `TRUE`; only the
    /// B-spline override reads it).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from the B-spline override's callees.
    pub fn has_discontinuities_simple(
        &self,
        k: &Kernel,
        disconts: Option<&mut Discontinuities3d>,
        calc_geometric: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// The continuities of the simple map across its parameter planes in direction
    /// `param` into `out` (`CalculateContinuitiesSimple`, virtual): none for every
    /// kind but a B-spline volume ([`BSplineVolume::calculate_continuities_simple`]),
    /// whose outputs are written even when it fails. `calc_geometric` is
    /// `bCalcGeometric` (upstream default `TRUE`).
    ///
    /// # Errors
    ///
    /// Those of [`BSplineVolume::calculate_continuities_simple`].
    pub fn calculate_continuities_simple(
        &self,
        k: &Kernel,
        param: VolumeParam,
        out: &mut DirectionDiscontinuities,
        calc_geometric: bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }
}

/// `SmVolume::IsKindOf`: `SmVolume_TYPE` or a base class's type.
#[must_use]
pub const fn is_kind_of(t: i64) -> bool {
    t == VOLUME_TYPE || a_object::is_kind_of(t)
}

/// `SmVolume::Notify`: no volume-specific work (`SM_NO_UNKNOWN` only reports an
/// error upstream); the notification goes on to `SmAObject::Notify`.
///
/// # Errors
///
/// Those of `SmAObject::Notify`.
pub fn notify(
    attributes: &mut AttributeStore,
    context: Option<&mut Context>,
    operation: NotifyOperation,
    this: ObjectRef,
    data1: Option<ObjectRef>,
    data2: Option<ObjectRef>,
    data3: Option<ObjectRef>,
) -> Result<()> { panic!("not supported in this build (Molding)") }

// ---- inverse point solving ----------------------------------------------------------

/// The Newton-Raphson equations of a projection-space point on a volume
/// (`SmFindPVIntersectENFO`): `F = EvaluateSimple(u, v, w) - P`, Jacobian columns
/// the first partials `Du`, `Dv`, `Dw`.
#[derive(Debug, Clone, Copy)]
pub struct FindPvIntersect<'a> {
    /// `m_crProjSpacePoint`: the target point.
    proj_space_point: Point3,
    /// `m_crVolume`: the volume searched.
    volume: &'a Volume,
    /// `m_dSquaredTolerance`: the squared convergence gap (scaled).
    squared_tolerance: f64,
}

impl<'a> FindPvIntersect<'a> {
    /// The equations for `proj_space_point` on `volume` (the constructor).
    #[must_use]
    pub const fn new(proj_space_point: Point3, volume: &'a Volume, squared_tolerance: f64) -> Self {
        Self {
            proj_space_point,
            volume,
            squared_tolerance,
        }
    }
}

impl EvalNFunctions for FindPvIntersect<'_> {
    /// `Evaluate`: the gap and the Jacobian at `x = [u v w]`; `true` once the gap
    /// is below the tolerance scaled by `1 + max(|P|, |V|)`.
    ///
    /// Errors: `SM_ERR` when a first partial is (nearly) zero; the volume's
    /// evaluation failure; `InvalidInput` for `x` or `f` shorter than 3.
    fn evaluate(
        &mut self,
        x: &[f64],
        f: &mut [f64],
        jacobian: Option<&mut Matrix>,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }
}

// ---- chain-rule lifts ---------------------------------------------------------------

/// `smvol_LiftFirstDerivative` (curve form): the first derivative of `D(C(s))`
/// from the curve's first derivative `cs` and the volume's first partials
/// `[Du, Dv, Dw]`.
#[must_use]
pub fn lift_first_derivative(cs: Vec3, d1: [Vec3; 3]) -> Vec3 {
    let [du, dv, dw] = d1;
    cs.x * du + cs.y * dv + cs.z * dw
}

/// `smvol_LiftSecondDerivative` (curve form): from `[C', C'']`, the first partials
/// and the second partials `[Duu, Duv, Duw, Dvv, Dvw, Dww]`.
#[must_use]
pub fn lift_second_derivative(c: [Vec3; 2], d1: [Vec3; 3], d2: [Vec3; 6]) -> Vec3 { panic!("not supported in this build (Molding)") }

/// `smvol_LiftThirdDerivative` (curve form): from `[C', C'', C''']`, the first and
/// second partials and the third partials `[Duuu, Duuv, Duuw, Duvv, Duvw, Duww,
/// Dvvv, Dvvw, Dvww, Dwww]`.
#[must_use]
pub fn lift_third_derivative(c: [Vec3; 3], d1: [Vec3; 3], d2: [Vec3; 6], d3: [Vec3; 10]) -> Vec3 { panic!("not supported in this build (Molding)") }

/// `smvol_LiftFirstDerivative` (surface form): the first partials `[Du, Dv]` of
/// `D(S(u, v))` from the surface's `[Su, Sv]` and the volume's `[Dx, Dy, Dz]`.
#[must_use]
pub fn lift_first_derivative_srf(s1: [Vec3; 2], d1: [Vec3; 3]) -> [Vec3; 2] { panic!("not supported in this build (Molding)") }

/// `smvol_LiftSecondDerivative` (surface form): `[Duu, Duv, Dvv]` from the
/// surface's `[Su, Sv]` and `[Suu, Suv, Svv]`, the volume's first partials and its
/// second partials `[Dxx, Dxy, Dxz, Dyy, Dyz, Dzz]`.
#[must_use]
pub fn lift_second_derivative_srf(
    s1: [Vec3; 2],
    s2: [Vec3; 3],
    d1: [Vec3; 3],
    d2: [Vec3; 6],
) -> [Vec3; 3] { panic!("not supported in this build (Molding)") }

/// `smvol_LiftThirdDerivative` (surface form): `[Duuu, Duuv, Duvv, Dvvv]` from the
/// surface's first, second and third partials `[Suuu, Suuv, Suvv, Svvv]` and the
/// volume's first, second and third partials `[Dxxx, Dxxy, Dxxz, Dxyy, Dxyz, Dxzz,
/// Dyyy, Dyyz, Dyzz, Dzzz]`. `Duuv` and `Duvv` multiply their `x z^2` outer-derivative
/// coefficient by `Dxzz`, where upstream reuses `Dxxz` (WR-45).
#[must_use]
pub fn lift_third_derivative_srf(
    s1: [Vec3; 2],
    s2: [Vec3; 3],
    s3: [Vec3; 4],
    d1: [Vec3; 3],
    d2: [Vec3; 6],
    d3: [Vec3; 10],
) -> [Vec3; 4] { panic!("not supported in this build (Molding)") }

/// `smvol_LiftFirstDerivative` (volume form): the first partials `[Du, Dv, Dw]` of
/// `D(F(u, v, w))` from the base volume's `[Fu, Fv, Fw]` and the compounding
/// volume's `[Dx, Dy, Dz]`.
#[must_use]
pub fn lift_first_derivative_vol(f1: [Vec3; 3], d1: [Vec3; 3]) -> [Vec3; 3] { panic!("not supported in this build (Molding)") }

/// `smvol_LiftSecondDerivative` (volume form): `[Duu, Duv, Duw, Dvv, Dvw, Dww]` from
/// the base volume's first and second partials `[Fuu, Fuv, Fuw, Fvv, Fvw, Fww]` and
/// the compounding volume's first and second partials `[Dxx, Dxy, Dxz, Dyy, Dyz,
/// Dzz]`.
#[must_use]
pub fn lift_second_derivative_vol(
    f1: [Vec3; 3],
    f2: [Vec3; 6],
    d1: [Vec3; 3],
    d2: [Vec3; 6],
) -> [Vec3; 6] { panic!("not supported in this build (Molding)") }

/// `smvol_LiftThirdDerivative` (volume form): `[Duuu, Duuv, Duuw, Duvv, Duvw, Duww,
/// Dvvv, Dvvw, Dvww, Dwww]` from the base volume's first, second and third partials
/// `[Fuuu, Fuuv, Fuuw, Fuvv, Fuvw, Fuww, Fvvv, Fvvw, Fvww, Fwww]` and the
/// compounding volume's first, second and third partials. `Duuv`, `Duuw`, `Duvv`,
/// `Duww`, `Dvvw` and `Dvww` use `Dxzz` for their `x z^2` outer-derivative term, `Duww`
/// uses `Fuw` and `Fw`, and `Dvww` uses `Fvw` and `Fw`, where upstream reuses `Dxxz`
/// and builds `Duww` / `Dvww` from `Fuv`/`Fv` and `Fvv`/`Fv` (WR-45).
#[must_use]
pub fn lift_third_derivative_vol(
    f1: [Vec3; 3],
    f2: [Vec3; 6],
    f3: [Vec3; 10],
    d1: [Vec3; 3],
    d2: [Vec3; 6],
    d3: [Vec3; 10],
) -> [Vec3; 10] { panic!("not supported in this build (Molding)") }

/// `smvol_ConcatEvals`: the evaluations `0..=n` (`D[u][v][w]`, `(n+1)^3` each) of
/// `Second(First(uvw))` from `first` and `second` (taken at `first`'s position),
/// with the chain rule up to third derivatives. Slots the chain rule does not fill
/// (mixed partials above order `n`) are [`Vec3::UNDEF`].
///
/// # Errors
///
/// [`SolidError::InvalidInput`] when an array is shorter than `(n+1)^3` or the size
/// overflows.
pub fn concat_evals(n: usize, first: &[Vec3], second: &[Vec3]) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::extent2d::Extent2d;
    use crate::geom::vector2d::{Point2, Vec2};
    use crate::math::det;
    use crate::nurbs::b_spline_surface_n_lib::p2::EvaluateFlags;
    use crate::surface::plane::p1::Plane;
    use crate::surface::sphere::Sphere;
    use crate::surface::srf_in_volume::SrfInVolume;
    use crate::surface::surface::p2::Surface;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn close(a: Vec3, b: Vec3) -> bool {
        (a - b).length() < 1e-12
    }

    /// `p -> o + p.x X + p.y Y + p.z Z`.
    fn affine(o: Vec3, x: Vec3, y: Vec3, z: Vec3) -> Transform {
        Transform::new(o, x, y, Some(z))
    }

    fn sample() -> Transform {
        affine(
            v(1.0, -2.0, 0.5),
            v(2.0, 0.0, 0.0),
            v(0.0, 3.0, 1.0),
            v(0.5, 0.0, 1.0),
        )
    }

    fn rot_z() -> Transform {
        affine(
            v(0.0, 0.0, 1.0),
            v(0.0, 1.0, 0.0),
            v(-1.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
        )
    }

    fn tv(t: Transform) -> Volume {
        Volume::new(VolumeKind::Transform(t))
    }

    #[test]
    fn types_and_kinds() {
        let b = Volume::new(VolumeKind::Base);
        assert_eq!(b.type_code(), VOLUME_TYPE);
        assert_eq!(b.type_string(), "SmVolume_TYPE");
        assert_eq!(b.class_string(), "SmVolume");
        assert!(b.is_kind_of(VOLUME_TYPE) && b.is_kind_of(a_object::TYPE));
        assert!(!b.is_kind_of(TRANSFORM_TYPE));
        let t = tv(Transform::IDENTITY);
        assert!(t.is_kind_of(TRANSFORM_TYPE) && t.is_kind_of(VOLUME_TYPE));
        assert_eq!(
            Volume::new(VolumeKind::Twist(TwistVolume::new())).class_string(),
            "SmTwistVolume"
        );
        assert!(is_kind_of(VOLUME_TYPE) && !is_kind_of(1));
    }

    #[test]
    fn identity_orient_and_simple_maps() {
        let b = Volume::new(VolumeKind::Base);
        let d = b
            .orient(v(1.0, 2.0, 3.0), 2, [true; 3], true, true)
            .unwrap();
        assert_eq!(d.len(), 27);
        assert_eq!(d[0], v(1.0, 2.0, 3.0));
        assert_eq!(d[9], v(1.0, 0.0, 0.0));
        assert_eq!(d[3], v(0.0, 1.0, 0.0));
        assert_eq!(d[1], v(0.0, 0.0, 1.0));
        assert_eq!(d[18], Vec3::ZERO);
        assert!(b
            .orient(v(0.0, 0.0, 0.0), 6, [true; 3], true, true)
            .is_err());
        assert!(b
            .evaluate_simple(v(0.0, 0.0, 0.0), 0, &EvalOptions::default())
            .is_err());
        assert!(b.copy(false).is_err());
        assert!(!b
            .is_curve_in_param_domain_simple(
                &Kernel::default(),
                &Curve::from(Line::from_points(v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 3))
            )
            .unwrap());
        assert_eq!(b.orient_x_axis(), v(1.0, 0.0, 0.0));
        assert_eq!(b.orient_origin(), Vec3::ZERO);
    }

    #[test]
    fn evaluate_compounds_with_the_chain_rule() {
        // T2(R(T1(p))) for affine maps is affine: compare with direct composition
        let t1 = sample();
        let r = rot_z();
        let t2 = affine(
            v(0.0, 1.0, 0.0),
            v(1.0, 0.0, 0.0),
            v(0.0, 2.0, 0.0),
            v(0.0, 0.0, 1.0),
        );
        let vol = Volume::with_maps(VolumeKind::Transform(t1), Some(r), Some(tv(t2))).unwrap();
        let p = v(0.3, -0.7, 1.1);
        let d = vol.evaluate(p, 3, &EvalOptions::default()).unwrap();
        assert_eq!(d.len(), 64);
        let x = |q: Vec3| {
            let a = t1.evaluate_simple(q, 0).unwrap()[0];
            let b = r.evaluate_simple(a, 0).unwrap()[0];
            t2.evaluate_simple(b, 0).unwrap()[0]
        };
        assert!(close(d[0], x(p)));
        // first partials are differences of the affine map
        let o = x(v(0.0, 0.0, 0.0));
        assert!(close(d[16], x(v(1.0, 0.0, 0.0)) - o));
        assert!(close(d[4], x(v(0.0, 1.0, 0.0)) - o));
        assert!(close(d[1], x(v(0.0, 0.0, 1.0)) - o));
        // second and third partials vanish, unfilled cross slots are undefined
        assert_eq!(d[32], Vec3::ZERO);
        assert_eq!(d[48], Vec3::ZERO);
        assert_eq!(d[63], Vec3::UNDEF);
        // without compounding only the oriented first map counts
        let opts = EvalOptions {
            with_compounding: false,
            ..EvalOptions::default()
        };
        let d1 = vol.evaluate(p, 0, &opts).unwrap();
        let a = t1.evaluate_simple(p, 0).unwrap()[0];
        assert!(close(d1[0], r.evaluate_simple(a, 0).unwrap()[0]));
        assert!(vol.evaluate(p, 4, &opts).is_err());
    }

    #[test]
    fn map_inverts_the_orientation_first() {
        let r = rot_z();
        let vol =
            Volume::with_maps(VolumeKind::Transform(Transform::IDENTITY), Some(r), None).unwrap();
        // Orient(Identity(InvOrient(p))) = p
        let p = v(2.0, -1.0, 4.0);
        let d = vol.map(p, 1, &EvalOptions::default()).unwrap();
        assert!(close(d[0], p));
        assert!(close(d[4], v(1.0, 0.0, 0.0)));
        assert!(close(vol.map_point(p, true).unwrap(), p));
        let (is_in, q) = vol.is_point_in_in_space_domain(p, true).unwrap();
        assert!(is_in);
        assert!(close(r.evaluate_simple(q, 0).unwrap()[0], p));
        assert!(close(vol.orient_point(q).unwrap(), p));
    }

    #[test]
    fn transform_builds_into_the_last_map() {
        let ax = Axis2Placement::new(v(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        // a transform absorbs it
        let mut t = tv(Transform::IDENTITY);
        t.transform(&ax, None).unwrap();
        assert!(t.next_map().is_none());
        assert!(close(
            t.map_point(Vec3::ZERO, true).unwrap(),
            v(1.0, 2.0, 3.0)
        ));
        // a plain volume gets a transform appended
        let mut b = Volume::new(VolumeKind::Base);
        b.transform(&ax, None).unwrap();
        assert_eq!(b.last_map().map(Volume::type_code), Some(TRANSFORM_TYPE));
        // identity does nothing
        let mut c = Volume::new(VolumeKind::Base);
        let id = Axis2Placement::new(Vec3::ZERO, v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        c.transform(&id, Some(v(1.0, 1.0, 1.0))).unwrap();
        assert!(c.next_map().is_none());
        // a B-spline volume cannot (no USE_VOLUMES upstream)
        let mut s = Volume::new(VolumeKind::BSpline(b_spline()));
        let before = s.kind().clone();
        assert_eq!(
            s.transform(&ax, None).unwrap_err().upstream_status(),
            Some(1001)
        );
        assert_eq!(s.kind(), &before);
    }

    #[test]
    fn copies_drop_maps_they_cannot_copy() {
        let chain = Volume::with_maps(
            VolumeKind::Transform(sample()),
            None,
            Some(Volume::with_maps(VolumeKind::Base, None, Some(tv(Transform::IDENTITY))).unwrap()),
        )
        .unwrap();
        let full = chain.copy(false).unwrap();
        assert!(full.next_map().is_none());
        let simple = chain.copy(true).unwrap();
        assert!(simple.next_map().is_none());
        let mut a = tv(sample());
        assert!(a.add_next_map(Volume::new(VolumeKind::Base), 1).is_err());
        assert!(a.next_map().is_none());
        a.add_next_map(Volume::new(VolumeKind::Base), 2).unwrap();
        a.add_next_map(tv(rot_z()), 0).unwrap();
        assert_eq!(a.last_map().map(Volume::type_code), Some(TRANSFORM_TYPE));
        // an owned plain map is lost by the copy, a shared one is kept
        assert!(a.copy(false).unwrap().next_map().is_none());
        let mut s = tv(sample());
        s.add_next_map(Volume::new(VolumeKind::Base), 0).unwrap();
        let kept = s.copy(false).unwrap();
        assert_eq!(kept.next_map().map(Volume::type_code), Some(VOLUME_TYPE));
    }

    #[test]
    fn equality() {
        let a = Volume::with_maps(VolumeKind::Transform(sample()), Some(rot_z()), None).unwrap();
        let b = Volume::with_maps(VolumeKind::Transform(sample()), Some(rot_z()), None).unwrap();
        let c = Volume::with_maps(VolumeKind::Transform(sample()), None, None).unwrap();
        assert!(a.approx_eq(&b).unwrap());
        assert!(!a.approx_eq(&c).unwrap());
        assert!(!a.approx_eq(&Volume::new(VolumeKind::Base)).unwrap());
        let bend = Volume::new(VolumeKind::Bend(BendVolume::new()));
        assert!(!bend.approx_eq(&a).unwrap());
        assert!(bend.approx_eq(&bend).unwrap());
    }

    #[test]
    fn domains_and_discontinuities() {
        let t = tv(sample());
        assert!(!t.is_bounded().unwrap());
        let line = Curve::from(Line::from_points(Vec3::ZERO, v(1.0, 0.0, 0.0), 3));
        let chain =
            Volume::with_maps(VolumeKind::Transform(sample()), Some(rot_z()), Some(t)).unwrap();
        let k = Kernel::default();
        assert!(chain.is_curve_in_param_domain(&k, &line, true).unwrap());
        assert!(chain.is_curve_in_in_space_domain(&k, &line, true).unwrap());
        assert!(chain
            .is_line_in_param_domain(&k, Vec3::ZERO, v(1.0, 0.0, 0.0), true)
            .unwrap());
        let with_base = Volume::with_maps(
            VolumeKind::Transform(sample()),
            None,
            Some(Volume::new(VolumeKind::Base)),
        )
        .unwrap();
        assert!(!with_base
            .is_line_in_param_domain(&k, Vec3::ZERO, v(1.0, 0.0, 0.0), true)
            .unwrap());
        let bx = Extent3d::from_points(v(-1.0, -1.0, -1.0), v(1.0, 1.0, 1.0));
        let mut trim = Extent3d::new();
        chain
            .trim_param_bounding_box_simple(&bx, &mut trim)
            .unwrap();
        assert_eq!(trim, bx);
        let mut d = Discontinuities3d::new();
        d.set_unaligned();
        assert!(d.u.unaligned && d.min_continuity == ContinuityType::C0);
        assert!(!chain
            .has_discontinuities_simple(&k, Some(&mut d), true)
            .unwrap());
        assert_eq!(d, Discontinuities3d::default());
    }

    #[test]
    fn refresh_and_make_simple() {
        let mut a =
            Volume::with_maps(VolumeKind::Transform(sample()), Some(sample()), None).unwrap();
        let inv = *a.inv_orient_map().unwrap();
        let p = v(0.5, 0.25, -1.0);
        let q = inv
            .evaluate_simple(sample().evaluate_simple(p, 0).unwrap()[0], 0)
            .unwrap()[0];
        assert!(close(p, q));
        a.make_map_simple();
        assert!(a.orient_map().is_none() && a.inv_orient_map().is_none());
        assert!(a.refresh_inv_orient_map().is_err());
        // a singular orient map keeps its copy as the inverse
        let s = affine(
            Vec3::ZERO,
            v(1.0, 0.0, 0.0),
            v(1.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
        );
        let b = Volume::with_maps(VolumeKind::Base, Some(s), None).unwrap();
        assert_eq!(b.inv_orient_map(), Some(&s));
    }

    #[test]
    fn owner() {
        let mut a = Volume::new(VolumeKind::Base);
        assert_eq!(a.owner(), None);
        let r = ObjectRef {
            type_code: 1,
            key: crate::geom::attribute::ObjectKey(7),
        };
        assert_eq!(a.set_owner(Some(r)), None);
        assert_eq!(a.set_owner(None), Some(r));
    }

    #[test]
    fn lifts_match_the_chain_rule_of_linear_maps() {
        // a linear outer map: only the first partials matter
        let d1 = [v(1.0, 2.0, 0.0), v(0.0, 1.0, 3.0), v(4.0, 0.0, 1.0)];
        let z6 = [Vec3::ZERO; 6];
        let z10 = [Vec3::ZERO; 10];
        let cs = v(0.5, -1.0, 2.0);
        let css = v(1.0, 0.0, -1.0);
        let csss = v(0.0, 2.0, 1.0);
        let lin = |c: Vec3| c.x * d1[0] + c.y * d1[1] + c.z * d1[2];
        assert!(close(lift_first_derivative(cs, d1), lin(cs)));
        assert!(close(lift_second_derivative([cs, css], d1, z6), lin(css)));
        assert!(close(
            lift_third_derivative([cs, css, csss], d1, z6, z10),
            lin(csss)
        ));
        let [du, dv] = lift_first_derivative_srf([cs, css], d1);
        assert!(close(du, lin(cs)) && close(dv, lin(css)));
        let r = lift_first_derivative_vol([cs, css, csss], d1);
        assert!(close(r[2], lin(csss)));
        // identity inner map: the outer partials come through
        let f1 = [v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)];
        let d2 = [
            v(1.0, 0.0, 0.0),
            v(2.0, 0.0, 0.0),
            v(3.0, 0.0, 0.0),
            v(4.0, 0.0, 0.0),
            v(5.0, 0.0, 0.0),
            v(6.0, 0.0, 0.0),
        ];
        assert_eq!(lift_second_derivative_vol(f1, z6, d1, d2), d2);
        let s2 = lift_second_derivative_srf([f1[0], f1[1]], [Vec3::ZERO; 3], d1, d2);
        assert_eq!(s2, [d2[0], d2[1], d2[3]]);
        let d3: [Vec3; 10] = core::array::from_fn(|i| v(i as f64, 1.0, 0.0));
        let t = lift_third_derivative_vol(f1, z6, z10, d1, d2, d3);
        assert_eq!(t[0], d3[0]);
        assert_eq!(t[4], d3[4]);
        let s3 =
            lift_third_derivative_srf([f1[0], f1[1]], [Vec3::ZERO; 3], [Vec3::ZERO; 4], d1, d2, d3);
        assert_eq!(s3[0], d3[0]);
        assert_eq!(s3[3], d3[6]);
    }

    #[test]
    fn concat_with_identity_and_short_arrays() {
        let o = tv(Transform::IDENTITY);
        let first = o
            .orient(v(1.0, 2.0, 3.0), 2, [true; 3], true, true)
            .unwrap();
        let second = sample().evaluate_simple(first[0], 2).unwrap();
        let c = concat_evals(2, &first, &second).unwrap();
        assert_eq!(c[0], second[0]);
        assert_eq!(c[9], second[9]);
        assert_eq!(c[26], Vec3::UNDEF);
        assert!(concat_evals(2, &first[..5], &second).is_err());
        assert_eq!(concat_evals(0, &first, &second).unwrap(), vec![second[0]]);
    }

    #[test]
    fn find_pv_intersect() {
        let vol = tv(sample());
        let target = sample().evaluate_simple(v(0.5, 0.5, 0.5), 0).unwrap()[0];
        let mut e = FindPvIntersect::new(target, &vol, 1e-20);
        let mut f = [0.0; 3];
        let mut j = Matrix::new(3, 3);
        assert!(e.evaluate(&[0.5, 0.5, 0.5], &mut f, Some(&mut j)).unwrap());
        assert_eq!(f, [0.0; 3]);
        assert_eq!(j.at(0, 0).unwrap(), 2.0);
        assert!(!e.evaluate(&[0.0, 0.0, 0.0], &mut f, None).unwrap());
        assert!(e.evaluate(&[0.0, 0.0], &mut f, None).is_err());
        let flat = tv(affine(
            Vec3::ZERO,
            Vec3::ZERO,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 1.0),
        ));
        let mut e = FindPvIntersect::new(target, &flat, 1e-20);
        assert!(e.evaluate(&[0.0, 0.0, 0.0], &mut f, None).is_err());
    }

    fn b_spline() -> BSplineVolume {
        let mut n = crate::nurbs::spiral::allocate_nurb_volume([1; 3], [1; 3], [3; 3]).unwrap();
        for d in 0..3 {
            n.knots_mut(d).copy_from_slice(&[0.0, 0.0, 1.0, 1.0]);
        }
        for (i, c) in n.cpts_mut().iter_mut().enumerate() {
            let f = i as f64;
            *c = crate::nurbs::math::CPoint::new(f, f * f, 1.0 - f, 1.0);
        }
        BSplineVolume::new(n)
    }

    #[test]
    fn b_spline_overrides_and_inherited_base() {
        let k = &Kernel::default();
        // the B-spline volume's NLib overrides
        let bs = Volume::new(VolumeKind::BSpline(b_spline()));
        assert!(!bs.has_discontinuities_simple(k, None, true).unwrap());
        let mut d = DirectionDiscontinuities::none();
        assert!(bs
            .calculate_continuities_simple(k, VolumeParam::U, &mut d, false)
            .is_ok());
        assert!(!d.params.is_empty());
        assert!(bs.natural_param_domain().is_ok());
        assert!(bs.is_bounded().unwrap());
        assert!(bs
            .evaluate_simple(Vec3::ZERO, 0, &EvalOptions::default())
            .is_err());
        let copy = bs.copy(false).unwrap();
        assert!(bs.approx_eq(&bs).unwrap());
        assert!(!bs.approx_eq(&copy).unwrap());
        // inherited base behaviour still runs
        let mut twist = Volume::new(VolumeKind::Twist(TwistVolume::new()));
        assert!(!twist.has_discontinuities_simple(k, None, true).unwrap());
        let ax = Axis2Placement::new(v(1.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        twist.transform(&ax, None).unwrap();
        assert!(twist.next_map().is_some());
    }

    #[test]
    fn orient_directional_derivs() {
        let vol = Volume::with_maps(VolumeKind::Base, Some(sample()), None).unwrap();
        let d = vol
            .orient_directional_derivs(Vec3::ZERO, v(0.0, 0.0, 2.0), 3, [true; 3])
            .unwrap();
        assert_eq!(d.len(), 4);
        assert!(close(d[1], sample().to_z_axis()));
        assert!(close(
            vol.orient_vector(Vec3::ZERO, v(0.0, 0.0, 0.0), [true; 3])
                .unwrap(),
            sample().to_z_axis()
        ));
        assert!(vol
            .orient_directional_derivs(Vec3::ZERO, v(1.0, 0.0, 0.0), 4, [true; 3])
            .is_err());
    }

    fn deriv_1d(pow: u32, order: u32, val: f64) -> f64 {
        if order > pow {
            return 0.0;
        }
        let mut factor = 1.0;
        for k in 0..order {
            factor *= f64::from(pow - k);
        }
        factor * det::powi(val, (pow - order) as i32)
    }

    fn poly_partial(terms: &[(u32, u32, u32, Vec3)], p: Point3, ox: u32, oy: u32, oz: u32) -> Vec3 {
        let mut acc = Vec3::ZERO;
        for &(px, py, pz, coeff) in terms {
            let s = deriv_1d(px, ox, p.x) * deriv_1d(py, oy, p.y) * deriv_1d(pz, oz, p.z);
            acc += s * coeff;
        }
        acc
    }

    fn poly_eval_vol(
        terms: &[(u32, u32, u32, Vec3)],
        p: Point3,
    ) -> (Point3, [Vec3; 3], [Vec3; 6], [Vec3; 10]) {
        let pos = poly_partial(terms, p, 0, 0, 0);
        let d1 = [
            poly_partial(terms, p, 1, 0, 0),
            poly_partial(terms, p, 0, 1, 0),
            poly_partial(terms, p, 0, 0, 1),
        ];
        let d2 = [
            poly_partial(terms, p, 2, 0, 0),
            poly_partial(terms, p, 1, 1, 0),
            poly_partial(terms, p, 1, 0, 1),
            poly_partial(terms, p, 0, 2, 0),
            poly_partial(terms, p, 0, 1, 1),
            poly_partial(terms, p, 0, 0, 2),
        ];
        let d3 = [
            poly_partial(terms, p, 3, 0, 0),
            poly_partial(terms, p, 2, 1, 0),
            poly_partial(terms, p, 2, 0, 1),
            poly_partial(terms, p, 1, 2, 0),
            poly_partial(terms, p, 1, 1, 1),
            poly_partial(terms, p, 1, 0, 2),
            poly_partial(terms, p, 0, 3, 0),
            poly_partial(terms, p, 0, 2, 1),
            poly_partial(terms, p, 0, 1, 2),
            poly_partial(terms, p, 0, 0, 3),
        ];
        (pos, d1, d2, d3)
    }

    fn wr45_outer_terms() -> [(u32, u32, u32, Vec3); 21] {
        [
            (0, 0, 0, v(0.2, -0.1, 0.3)),
            (1, 0, 0, v(0.8, -0.3, 0.5)),
            (0, 1, 0, v(-0.4, 1.1, 0.2)),
            (0, 0, 1, v(0.6, 0.4, -0.9)),
            (2, 0, 0, v(0.3, 0.2, -0.1)),
            (1, 1, 0, v(-0.5, 0.4, 0.3)),
            (1, 0, 1, v(0.7, -0.6, 0.2)),
            (0, 2, 0, v(0.2, -0.3, 0.5)),
            (0, 1, 1, v(0.4, 0.5, -0.4)),
            (0, 0, 2, v(-0.3, 0.6, 0.3)),
            (3, 0, 0, v(0.2, -0.1, 0.15)),
            (2, 1, 0, v(0.5, 0.3, -0.2)),
            // Distinct large x^2 z vs x z^2 coefficients so Dxxz != Dxzz.
            (2, 0, 1, v(4.0, -2.5, 1.5)),
            (1, 2, 0, v(-0.4, 0.6, 0.25)),
            (1, 1, 1, v(0.8, -0.5, 0.7)),
            (1, 0, 2, v(-3.5, 2.0, -1.5)),
            (0, 3, 0, v(0.15, 0.25, -0.2)),
            (0, 2, 1, v(-0.3, 0.4, 0.5)),
            (0, 1, 2, v(0.45, -0.35, 0.6)),
            (0, 0, 3, v(-0.2, 0.3, 0.25)),
            // Quartic coupling so 3rd partials vary spatially as well.
            (2, 0, 2, v(0.6, -0.4, 0.3)),
        ]
    }

    fn wr45_pack_eval3(pos: Point3, d1: [Vec3; 3], d2: [Vec3; 6], d3: [Vec3; 10]) -> [Vec3; 64] {
        let mut a = [Vec3::UNDEF; 64];
        let sv = |u: usize, vv: usize, w: usize| (u * 4 + vv) * 4 + w;
        a[0] = pos;
        for (slot, val) in [(1, 0, 0), (0, 1, 0), (0, 0, 1)].into_iter().zip(d1) {
            a[sv(slot.0, slot.1, slot.2)] = val;
        }
        for (slot, val) in [
            (2, 0, 0),
            (1, 1, 0),
            (1, 0, 1),
            (0, 2, 0),
            (0, 1, 1),
            (0, 0, 2),
        ]
        .into_iter()
        .zip(d2)
        {
            a[sv(slot.0, slot.1, slot.2)] = val;
        }
        for (slot, val) in [
            (3, 0, 0),
            (2, 1, 0),
            (2, 0, 1),
            (1, 2, 0),
            (1, 1, 1),
            (1, 0, 2),
            (0, 3, 0),
            (0, 2, 1),
            (0, 1, 2),
            (0, 0, 3),
        ]
        .into_iter()
        .zip(d3)
        {
            a[sv(slot.0, slot.1, slot.2)] = val;
        }
        a
    }

    #[test]
    fn wr45_lift_third_derivative_srf_matches_finite_differences() {
        let s_terms = [
            (0, 0, 0, v(0.1, -0.2, 0.3)),
            (1, 0, 0, v(1.2, 0.5, 0.9)),
            (0, 1, 0, v(0.7, 1.3, 0.8)),
            (2, 0, 0, v(0.3, -0.2, 0.25)),
            (1, 1, 0, v(0.4, 0.3, -0.2)),
            (0, 2, 0, v(0.25, 0.15, -0.3)),
            (3, 0, 0, v(0.05, -0.04, 0.06)),
            (2, 1, 0, v(0.1, -0.15, 0.2)),
            (1, 2, 0, v(-0.12, 0.18, 0.14)),
            (0, 3, 0, v(-0.03, 0.07, 0.04)),
        ];
        let d_terms = wr45_outer_terms();
        let eval_srf = |u: f64, t: f64| {
            let (s_pos, f1, f2, f3) = poly_eval_vol(&s_terms, v(u, t, 0.0));
            let s1 = [f1[0], f1[1]];
            let s2 = [f2[0], f2[1], f2[3]];
            let s3 = [f3[0], f3[1], f3[3], f3[6]];
            let (_, d1, d2, d3) = poly_eval_vol(&d_terms, s_pos);
            (s1, s2, s3, d1, d2, d3)
        };
        let (u, t) = (0.25, 0.35);
        let (s1, s2, s3, d1, d2, d3) = eval_srf(u, t);
        let exact = lift_third_derivative_srf(s1, s2, s3, d1, d2, d3);

        let h = 1e-6;
        let second_at = |uu: f64, tt: f64| {
            let (s1q, s2q, _, d1q, d2q, _) = eval_srf(uu, tt);
            lift_second_derivative_srf(s1q, s2q, d1q, d2q)
        };
        let s2_up = second_at(u + h, t);
        let s2_um = second_at(u - h, t);
        let s2_vp = second_at(u, t + h);
        let s2_vm = second_at(u, t - h);
        let fd = [
            (s2_up[0] - s2_um[0]) / (2.0 * h),
            (s2_vp[0] - s2_vm[0]) / (2.0 * h),
            (s2_up[2] - s2_um[2]) / (2.0 * h),
            (s2_vp[2] - s2_vm[2]) / (2.0 * h),
        ];
        for (i, (got, want)) in exact.into_iter().zip(fd).enumerate() {
            assert!(
                (got - want).length() < 1e-7,
                "srf slot {i}: exact={got:?} fd={want:?}"
            );
        }
        assert!(((s2_up[1] - s2_um[1]) / (2.0 * h) - exact[1]).length() < 1e-7);
        assert!(((s2_vp[1] - s2_vm[1]) / (2.0 * h) - exact[2]).length() < 1e-7);
    }

    #[test]
    fn wr45_lift_third_derivative_vol_matches_finite_differences() {
        let f_terms = [
            (0, 0, 0, v(0.1, -0.2, 0.3)),
            (1, 0, 0, v(1.2, 0.5, 0.9)),
            (0, 1, 0, v(0.7, 1.3, 0.8)),
            (0, 0, 1, v(1.5, -0.6, 1.4)),
            (2, 0, 0, v(0.3, -0.2, 0.25)),
            (1, 1, 0, v(0.4, 0.3, -0.2)),
            (1, 0, 1, v(-0.35, 0.45, 0.3)),
            (0, 2, 0, v(0.25, 0.15, -0.3)),
            (0, 1, 1, v(-0.2, -0.4, 0.35)),
            (0, 0, 2, v(0.45, 0.25, 0.2)),
            (2, 1, 0, v(0.1, -0.15, 0.2)),
            (1, 0, 2, v(-0.12, 0.18, -0.1)),
            (0, 1, 2, v(0.14, -0.1, 0.16)),
            (1, 1, 1, v(0.08, 0.12, -0.09)),
            (3, 0, 0, v(0.05, -0.04, 0.06)),
            (0, 3, 0, v(-0.03, 0.07, 0.04)),
            (0, 0, 3, v(0.06, 0.05, -0.05)),
        ];
        let d_terms = wr45_outer_terms();
        let p = v(0.2, 0.3, 0.25);
        let (f_pos, f1, f2, f3) = poly_eval_vol(&f_terms, p);
        let (d_pos, d1, d2, d3) = poly_eval_vol(&d_terms, f_pos);

        let exact = lift_third_derivative_vol(f1, f2, f3, d1, d2, d3);

        let h = 1e-6;
        let second_at = |q: Point3| {
            let (fq, f1q, f2q, _) = poly_eval_vol(&f_terms, q);
            let (_, d1q, d2q, _) = poly_eval_vol(&d_terms, fq);
            lift_second_derivative_vol(f1q, f2q, d1q, d2q)
        };
        let s2_up = second_at(v(p.x + h, p.y, p.z));
        let s2_um = second_at(v(p.x - h, p.y, p.z));
        let s2_vp = second_at(v(p.x, p.y + h, p.z));
        let s2_vm = second_at(v(p.x, p.y - h, p.z));
        let s2_wp = second_at(v(p.x, p.y, p.z + h));
        let s2_wm = second_at(v(p.x, p.y, p.z - h));
        // [Duuu, Duuv, Duuw, Duvv, Duvw, Duww, Dvvv, Dvvw, Dvww, Dwww]
        // from [Duu(0), Duv(1), Duw(2), Dvv(3), Dvw(4), Dww(5)].
        let fd = [
            (s2_up[0] - s2_um[0]) / (2.0 * h),
            (s2_vp[0] - s2_vm[0]) / (2.0 * h),
            (s2_wp[0] - s2_wm[0]) / (2.0 * h),
            (s2_up[3] - s2_um[3]) / (2.0 * h),
            (s2_wp[1] - s2_wm[1]) / (2.0 * h),
            (s2_up[5] - s2_um[5]) / (2.0 * h),
            (s2_vp[3] - s2_vm[3]) / (2.0 * h),
            (s2_wp[3] - s2_wm[3]) / (2.0 * h),
            (s2_vp[5] - s2_vm[5]) / (2.0 * h),
            (s2_wp[5] - s2_wm[5]) / (2.0 * h),
        ];
        for (i, (got, want)) in exact.into_iter().zip(fd).enumerate() {
            assert!(
                (got - want).length() < 1e-7,
                "vol slot {i}: exact={got:?} fd={want:?}"
            );
        }
        // Verify concat_evals on full (n+1)^3 arrays.
        let first = wr45_pack_eval3(f_pos, f1, f2, f3);
        let second = wr45_pack_eval3(d_pos, d1, d2, d3);
        let c_opt = concat_evals(3, &first, &second).unwrap();
        let sv = |u: usize, vv: usize, w: usize| (u * 4 + vv) * 4 + w;
        let order3_slots = [
            (3, 0, 0),
            (2, 1, 0),
            (2, 0, 1),
            (1, 2, 0),
            (1, 1, 1),
            (1, 0, 2),
            (0, 3, 0),
            (0, 2, 1),
            (0, 1, 2),
            (0, 0, 3),
        ];
        for ((u, vv, w), want_opt) in order3_slots.into_iter().zip(exact) {
            assert_eq!(c_opt[sv(u, vv, w)], want_opt);
        }
        assert_eq!(c_opt[sv(3, 3, 3)], Vec3::UNDEF);
    }

    #[test]
    fn wr45_compound_volume_and_srf_in_volume_end_to_end() {
        let k_def = Kernel::default();
        let opts_opt = EvalOptions::default();

        let make_next_bend = || {
            BendVolume::create(
                v(-10.0, -10.0, -10.0),
                v(0.3, -0.7, 0.9),
                v(0.8, 0.5, 0.2),
                1.8,
                1e-3,
            )
        };
        let mut twist_compound = TwistVolume::create(
            v(0.2, -0.1, 0.3),
            v(0.5, 0.8, 0.6),
            v(0.7, -0.5, 0.2),
            4.0,
            1e-3,
        );
        twist_compound.add_next_map(make_next_bend(), 2).unwrap();

        let mut bend_compound = BendVolume::create(
            v(-2.0, -1.5, -1.0),
            v(0.6, 0.8, 0.3),
            v(0.8, -0.5, 0.2),
            1.5,
            1e-3,
        );
        bend_compound.add_next_map(make_next_bend(), 2).unwrap();

        let mut unbend_compound = UnbendVolume::create(
            v(-0.2, 0.3, 0.1),
            v(0.4, -0.6, 0.8),
            v(0.7, 0.6, 0.1),
            2.0,
            1e-3,
        );
        unbend_compound.add_next_map(make_next_bend(), 2).unwrap();

        let oriented_xform_compound = Volume::with_maps(
            VolumeKind::Transform(sample()),
            Some(rot_z()),
            Some(make_next_bend()),
        )
        .unwrap();

        let h = 1e-6;
        let sv2 = |u: usize, vv: usize, w: usize| (u * 3 + vv) * 3 + w;
        let sv3 = |u: usize, vv: usize, w: usize| (u * 4 + vv) * 4 + w;
        let order3_slots = [
            (3, 0, 0),
            (2, 1, 0),
            (2, 0, 1),
            (1, 2, 0),
            (1, 1, 1),
            (1, 0, 2),
            (0, 3, 0),
            (0, 2, 1),
            (0, 1, 2),
            (0, 0, 3),
        ];
        let check_vol = |vol: &Volume, p: Point3, use_map: bool, label: &str| {
            let eval_at = |q: Point3, n: usize, o: &EvalOptions| -> Vec<Vec3> {
                if use_map {
                    vol.map(q, n, o).unwrap()
                } else {
                    vol.evaluate(q, n, o).unwrap()
                }
            };
            let d3_opt = eval_at(p, 3, &opts_opt);
            let d2_up = eval_at(v(p.x + h, p.y, p.z), 2, &opts_opt);
            let d2_um = eval_at(v(p.x - h, p.y, p.z), 2, &opts_opt);
            let d2_vp = eval_at(v(p.x, p.y + h, p.z), 2, &opts_opt);
            let d2_vm = eval_at(v(p.x, p.y - h, p.z), 2, &opts_opt);
            let d2_wp = eval_at(v(p.x, p.y, p.z + h), 2, &opts_opt);
            let d2_wm = eval_at(v(p.x, p.y, p.z - h), 2, &opts_opt);
            let fd = [
                (d2_up[sv2(2, 0, 0)] - d2_um[sv2(2, 0, 0)]) / (2.0 * h),
                (d2_vp[sv2(2, 0, 0)] - d2_vm[sv2(2, 0, 0)]) / (2.0 * h),
                (d2_wp[sv2(2, 0, 0)] - d2_wm[sv2(2, 0, 0)]) / (2.0 * h),
                (d2_up[sv2(0, 2, 0)] - d2_um[sv2(0, 2, 0)]) / (2.0 * h),
                (d2_wp[sv2(1, 1, 0)] - d2_wm[sv2(1, 1, 0)]) / (2.0 * h),
                (d2_up[sv2(0, 0, 2)] - d2_um[sv2(0, 0, 2)]) / (2.0 * h),
                (d2_vp[sv2(0, 2, 0)] - d2_vm[sv2(0, 2, 0)]) / (2.0 * h),
                (d2_wp[sv2(0, 2, 0)] - d2_wm[sv2(0, 2, 0)]) / (2.0 * h),
                (d2_vp[sv2(0, 0, 2)] - d2_vm[sv2(0, 0, 2)]) / (2.0 * h),
                (d2_wp[sv2(0, 0, 2)] - d2_wm[sv2(0, 0, 2)]) / (2.0 * h),
            ];
            for (i, ((u, vv, w), fd_i)) in order3_slots.into_iter().zip(fd).enumerate() {
                let got_opt = d3_opt[sv3(u, vv, w)];
                assert!(
                    (got_opt - fd_i).length() < 1e-7,
                    "{label} slot {i}: opt={got_opt:?} fd={fd_i:?}"
                );
            }
        };

        check_vol(&twist_compound, v(1.3, -0.8, 0.5), false, "twist_eval");
        check_vol(&bend_compound, v(1.9, 0.7, 0.4), false, "bend_eval");
        check_vol(&bend_compound, v(1.9, 0.7, 0.4), true, "bend_map");
        check_vol(&unbend_compound, v(1.8, 1.1, 0.4), false, "unbend_eval");
        check_vol(
            &oriented_xform_compound,
            v(0.6, -0.4, 0.8),
            false,
            "oriented_xform_eval",
        );

        // SrfInVolume: tilted Plane in single TwistVolume (isolating surface lift)
        // and in compounded volumes (both param-space and in-space), plus curved Sphere.
        let tilted_plane = Surface::from(Plane::new(
            v(0.4, -0.2, 0.3),
            v(2.0, 2.0, 1.0),
            v(1.0, -2.0, 2.0),
            Vec2::new(1.0, 1.0),
            &Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0),
        ));
        let single_twist = TwistVolume::create(
            v(0.1, -0.2, 0.3),
            v(0.4, 0.5, 0.8),
            v(0.8, -0.5, 0.1),
            3.0,
            1e-3,
        );
        let flags = EvaluateFlags {
            only_upper_half: true,
            ..EvaluateFlags::default()
        };
        let check_siv = |siv: &SrfInVolume, uv: Point2, hu_step: f64, hv_step: f64, label: &str| {
            let d3_opt = siv.evaluate(&k_def, uv, 3, 3, flags).unwrap();
            let s2_up = siv
                .evaluate(&k_def, Point2::new(uv.x + hu_step, uv.y), 2, 2, flags)
                .unwrap();
            let s2_um = siv
                .evaluate(&k_def, Point2::new(uv.x - hu_step, uv.y), 2, 2, flags)
                .unwrap();
            let s2_vp = siv
                .evaluate(&k_def, Point2::new(uv.x, uv.y + hv_step), 2, 2, flags)
                .unwrap();
            let s2_vm = siv
                .evaluate(&k_def, Point2::new(uv.x, uv.y - hv_step), 2, 2, flags)
                .unwrap();
            let fd = [
                (s2_up[2][0] - s2_um[2][0]) / (2.0 * hu_step),
                (s2_vp[2][0] - s2_vm[2][0]) / (2.0 * hv_step),
                (s2_up[0][2] - s2_um[0][2]) / (2.0 * hu_step),
                (s2_vp[0][2] - s2_vm[0][2]) / (2.0 * hv_step),
            ];
            let got_opt = [d3_opt[3][0], d3_opt[2][1], d3_opt[1][2], d3_opt[0][3]];
            for (i, (opt_i, fd_i)) in got_opt.into_iter().zip(fd).enumerate() {
                let tol = 1e-6 * (1.0 + fd_i.length());
                assert!(
                    (opt_i - fd_i).length() <= tol,
                    "{label} srf3[{i}]: opt={opt_i:?} fd={fd_i:?}"
                );
            }
        };

        let siv_single =
            SrfInVolume::new(&k_def, tilted_plane.clone(), true, single_twist, 0, 0).unwrap();
        check_siv(
            &siv_single,
            Point2::new(0.3, 0.5),
            h,
            h,
            "plane_single_twist",
        );

        let siv_compound_param = SrfInVolume::new(
            &k_def,
            tilted_plane.clone(),
            true,
            twist_compound.clone(),
            0,
            0,
        )
        .unwrap();
        check_siv(
            &siv_compound_param,
            Point2::new(0.3, 0.5),
            h,
            h,
            "plane_twist_compound",
        );

        let siv_compound_inspace =
            SrfInVolume::new(&k_def, tilted_plane, false, bend_compound, 0, 0).unwrap();
        check_siv(
            &siv_compound_inspace,
            Point2::new(0.3, 0.5),
            h,
            h,
            "plane_bend_compound_inspace",
        );

        let sphere_frame =
            Axis2Placement::new(v(0.4, -0.2, 0.3), v(2.0, 2.0, 1.0), v(1.0, -2.0, 2.0));
        let sphere_srf =
            Surface::from(Sphere::create_canonical(&k_def, &sphere_frame, 1.5).unwrap());
        let dom = sphere_srf.natural_uv_domain_with_nurb(&k_def).unwrap();
        let (lo, hi) = (dom.min(), dom.max());
        let uv_s = Point2::new(lo.x + 0.37 * (hi.x - lo.x), lo.y + 0.41 * (hi.y - lo.y));
        let siv_sphere =
            SrfInVolume::new(&k_def, sphere_srf, true, twist_compound.clone(), 0, 0).unwrap();
        check_siv(
            &siv_sphere,
            uv_s,
            1e-6 * (hi.x - lo.x),
            1e-6 * (hi.y - lo.y),
            "sphere_twist_compound",
        );

        // CrvInVolume over the compounded volume also receives exact 3rd derivatives.
        let seg = Curve::from(
            Line::create_line_segment(3, v(0.4, -0.3, 0.2), v(1.5, 0.6, 1.1), None).unwrap(),
        );
        let civ = CrvInVolume::new(seg, true, twist_compound, 0, 0).unwrap();
        let t_param = 0.4;
        let c3_opt = civ.evaluate(&k_def, t_param, 3, true, false).unwrap();
        let c2_p = civ.evaluate(&k_def, t_param + h, 2, true, false).unwrap()[2];
        let c2_m = civ.evaluate(&k_def, t_param - h, 2, true, false).unwrap()[2];
        let c_fd3 = (c2_p - c2_m) / (2.0 * h);
        assert!((c3_opt[3] - c_fd3).length() < 1e-6 * (1.0 + c_fd3.length()));
    }
}
