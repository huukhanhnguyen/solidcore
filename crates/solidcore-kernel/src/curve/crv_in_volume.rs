// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! Curves in volumes: a curve mapped through a (compound) volume, from the volume's
//! parameter space or in-space to its final out-space (the generated curve
//! `SmCrvInVolume`).
//!
//! Upstream: `source/SMLib/src/SmCrvInVolume.cpp`, `source/SMLib/inc/SmCrvInVolume.h`.
//!
//! | Rust                                           | Upstream                                          |
//! |------------------------------------------------|---------------------------------------------------|
//! | [`CrvInVolume`]                                | `SmCrvInVolume`                                   |
//! | [`CrvInVolume::new`]                           | `SmCrvInVolume(SmCurve&, SmBoolean, SmVolume&, ULONG, ULONG, const SmContext*)` |
//! | [`CrvInVolume::copy`], `Clone`                 | copy constructor, `Copy`                          |
//! | `Drop` (implicit)                              | `~SmCrvInVolume`                                  |
//! | [`CrvInVolume::approx_eq`]                     | `operator==`                                      |
//! | [`CrvInVolume::TYPE`], [`CrvInVolume::type_code`], [`CrvInVolume::type_string`], [`CrvInVolume::class_string`] | `GetType`, `GetTypeString`, `GetClassString` (`SM_COMMON`) |
//! | [`CrvInVolume::is_kind_of`]                    | `IsKindOf`                                        |
//! | [`CrvInVolume::natural_interval`]              | `GetNaturalInterval`                              |
//! | [`CrvInVolume::owns_curve`], [`CrvInVolume::owns_volume`] | `OwnsCurve`, `OwnsVolume`              |
//! | [`CrvInVolume::is_analytic`], [`CrvInVolume::is_bounded`] | `IsAnalytic`, `IsBounded`              |
//! | [`CrvInVolume::evaluate`]                      | `Evaluate`                                        |
//! | [`CrvInVolume::evaluate_point`]                | `EvaluatePoint`                                   |
//! | [`CrvInVolume::calculate_continuities`]        | `CalculateContinuities`                           |
//! | [`CrvInVolume::knots`], [`CrvInVolume::knots_ref`] | `GetKnots`                                    |
//! | [`CrvInVolume::generate_mults`]    | `GenerateMults`                                   |
//! | [`CrvInVolume::number_natural_knots`]          | `GetNumberNaturalKnots`                           |
//! | [`CrvInVolume::edit_parameterization`]         | `EditParameterization`                            |
//! | [`CrvInVolume::reverse_parameterization`]      | `ReverseParameterization`                         |
//! | [`CrvInVolume::trim`]                          | `Trim`                                            |
//! | [`CrvInVolume::transform`]                     | `Transform`                                       |
//! | [`CrvInVolume::read_from_db`]                  | `ReadFromDB`                                      |
//! | [`CrvInVolume::make_exact_b_spline_if_possible_with`] | `MakeExactBSplineIfPossible`               |
//! | `make_exact_b_spline_out_curve_from_{in,param}_space` (private) | `SmVolume::MakeExactBSplineOutCurveFrom{In,Param}Space` |
//! | `make_exact_b_spline_1st_out_curve` (private)  | `SmVolume`/`SmBSplineVolume`/`SmTransform::MakeExactBSpline1stOutCurve` |
//! | `SetContext` (dropped)                         | `SetContext`                                      |
//!
//! Deviations:
//! - **Nesting.** `new` returns `InvalidInput` when the curve or the volume would nest
//!   deeper than [`MAX_GEOMETRY_NESTING`]
//!   (32; upstream fixtures nest at most 3), which bounds the recursive dispatch,
//!   cloning and dropping of nested geometry (no limit upstream). A database read bounds
//!   the same graph through `DatabaseReader::enter_nested` (32) on both nested readers.
//!   No method replaces the curve or the volume after construction, so every
//!   `CrvInVolume` holds a bounded graph; that is what [`CrvInVolume::copy`] and the
//!   infallible `Clone` rely on.
//! - **Volumes.** The volume is a [`Volume`] (units `surface.volume_p1`, `_p2`);
//!   the queries of the unported volume kinds return [`SolidError::Unported`].
//! - **Curve classification.** `GetKnots` classifies the base curve against the
//!   volume's knot iso-planes with `SmCurveClassification` (units
//!   `intersect.curve_class_p1`, `_p4`, `_p8`); that call returns
//!   [`SolidError::Unported`].
//! - **Ownership.** The base curve and the volume are held by value. Upstream either
//!   shares them with the caller or owns (and maybe copies) them, as the copy and
//!   owner flags say; here the copy flags only set the owner bits (the value moved
//!   in is already this object's copy) and the owner flag is kept as data: it
//!   decides [`CrvInVolume::owns_curve`], [`CrvInVolume::owns_volume`] and whether
//!   `Trim` / `ReverseParameterization` are allowed, as upstream. The copy
//!   constructor - [`CrvInVolume::copy`] and `Clone` alike - follows upstream part by
//!   part: a part this object owns is copied with that part's copy constructor, one it
//!   does not own is an exact copy that keeps its owner (upstream shares it), and the
//!   owner flag is normalized using the recognized ownership predicates, not a bit
//!   mask: noncanonical flags own neither part. The volume is copied field-wise; upstream
//!   copy-constructs the volume whenever it owns either part (also for flag 1, which
//!   owns only the curve) and shares it at flag 0, and the `Copy` knot fix-up of a
//!   B-spline volume is not modelled, as in [`CrvInVolume::copy`]. The break cache is
//!   copied only when `m_bNeedBreaks` is FALSE, as upstream; the operations here leave
//!   the cache empty whenever they invalidate it (`Trim` and `EditParameterization`
//!   clear both arrays when they set the flag), so that branch is not observable
//!   through them. The owner links of the contained objects (`SetOwner(this)`) are recorded
//!   as bits ([`CrvInVolume::owner_links`], read by `AssertValid`: `ReadFromDB` sets
//!   flag 3 without linking); the notifications (`Notify`) are not modelled; `SetContext` and the `SmContext`
//!   arguments (they only choose where upstream allocates) are dropped.
//! - **Equality.** Upstream first compares the curve and volume pointers; held by
//!   value, the parts are always compared by value ([`Volume::approx_eq`]), after the parameter-space flag and the curves, in
//!   upstream's order. `m_bInParamSpace` is a `bool` (upstream any nonzero
//!   `SmBoolean` is true in every test this unit makes).
//! - **Break cache.** `GetKnots` caches the breaks through a `const_cast`: here
//!   [`CrvInVolume::knots`] takes `&mut self` and stores them;
//!   [`CrvInVolume::knots_ref`] (used by the `&self` methods and the [`Curve`]
//!   dispatch) computes the same answer without storing it. A later call therefore
//!   recomputes instead of reading the cache. [`CrvInVolume::set_breaks_cache`]
//!   loads the cache as `ReadFromDB` does.
//! - **Out-params.** Outputs are return values; upstream appends to the caller's
//!   arrays (`GetKnots` on the cached path with an interval) or resizes them in
//!   place (`GenerateMults`), here they start empty. `GenerateMults` reports an
//!   error without the partly filled multiplicities; `GetKnots` ignores its status
//!   as upstream and keeps them.
//! - **Undefined behaviour.** Where upstream reads outside its arrays (`GetKnots`
//!   with an empty knot list or no classification interval, `GenerateMults` with
//!   more knots matched than continuities, `CalculateContinuities` without breaks)
//!   the port returns [`SolidError::InvalidInput`]. `CalculateContinuities` ignores
//!   `GetKnots`' and `EvaluateContinuity`'s statuses upstream (leaving an
//!   uninitialised continuity on failure); the port propagates a failed
//!   evaluation. `Evaluate` leaves derivatives the volume could not provide as the
//!   caller had them; the port returns [`Vec3::UNDEF`] there.
//! - **`ReadFromDB`** always builds a new object (the "fill the curve passed in"
//!   branch and its `IsKindOf` check have no counterpart; `lType`, `lDim` and the
//!   context are unused). A type header whose ASCII extraction was skipped (the
//!   stream had already failed) leaves upstream's variable uninitialised; the port
//!   returns [`SolidError::InvalidInput`]. Counts are bounded by the bytes left
//!   (finding "header-declared sizes").
//! - **Exact B-spline.** `MakeExactBSplineIfPossible` and the volume functions it
//!   needs (`MakeExactBSplineOutCurveFrom{Param,In}Space`, the
//!   `MakeExactBSpline1stOutCurve` of `SmVolume`, `SmBSplineVolume` (both `NULL`) and
//!   `SmTransform`) are in no unit in `units.json`; they are ported here as
//!   [`CrvInVolume::make_exact_b_spline_if_possible_with`], which takes the kernel the
//!   curve copies need (upstream's takes the context). The bend, unbend and twist
//!   overrides are ported beside their volumes
//!   ([`BendVolume::make_exact_b_spline_1st_out_curve`](crate::surface::bend_volume::BendVolume::make_exact_b_spline_1st_out_curve)
//!   and the unbend and twist counterparts). The compounding loops stop with
//!   `InvalidInput` past `MAX_GEOMETRY_NESTING` maps (upstream walks the whole chain);
//!   the result is a [`Curve`] (upstream an `SmBSplineCurve*`, which a twist fills with
//!   a copy of any input kind); a failed `Copy` (upstream then dereferences `NULL`) is
//!   returned as its error.
//! - **Not in this unit.** `EvaluateVolume`,
//!   `CreateMirrorCurve`, `SetBaseCurve`, `SetVolume`, `SetOwnerFlag`, `MakeOwner`,
//!   `GetMemoryUsed`, `WriteToDB`, `Dump`, `AssertValid` and `GetRootCurve` belong
//!   to other units or are out of scope; the base constructor `SmCurve(ULONG)`
//!   (unit `curve.curve_p5`) only sets the dimension, 3.
//! - **Derivative order bound.** `Evaluate` returns [`SolidError::InvalidInput`] when
//!   `num_derivs` exceeds [`crate::curve::MAX_EVAL_DERIVS`] (upstream fills a
//!   caller-supplied array of any length; the port's output `Vec` must not be sized by
//!   an unbounded caller value).
//! - **Break-continuity indexing (`WR-33`).** `GenerateMults` indexes `m_sConts` by the
//!   matched break index `bi`; upstream indexes it by the query knot index `ii`
//!   (`SmCrvInVolume.cpp:968`).

use crate::curve::curve::p2::{
    at, evaluate_continuity, is_kind_of as curve_is_kind_of, Curve, CurveEvaluate, KnotsWithStatus,
    BSPLINE_CURVE_TYPE, CRV_IN_VOLUME_TYPE,
};
use crate::error::curve::{CurveEdit, CurveFailure};
use crate::error::{ignored, Result, SolidError};
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::extent1d::Extent1d;
use crate::geom::geom_utility::p2::ContinuityType;
use crate::geom::tol::is_zero_to_tol;
use crate::geom::vector3d::{Point3, Vec3};
use crate::intersect::curve_class::p8::volume_discontinuity_intervals;
use crate::kernel::Kernel;
use crate::math::{max2, BIG_DOUBLE, BOUNDED_INFINITE_PARAM, EFF_ZERO};
use crate::nurbs::b_spline_curve_n_lib::TrimMode;
use crate::surface::srf_in_volume::transform_axis2_placement;
use crate::surface::surface::p2::{check_geometry_nesting, NestedGeometry, MAX_GEOMETRY_NESTING};
use crate::surface::volume::p1::{
    lift_first_derivative, lift_second_derivative, lift_third_derivative,
};
use crate::surface::volume::{EvalOptions, Volume, VolumeKind};
use crate::topology::database_io::{DatabaseReader, FileType};

const OP: &str = "curve::crv_in_volume::CrvInVolume";
const OP_KNOTS: &str = "curve::crv_in_volume::CrvInVolume::knots";
const OP_MULTS: &str = "curve::crv_in_volume::CrvInVolume::generate_mults";
const OP_CONTS: &str = "curve::crv_in_volume::CrvInVolume::calculate_continuities";
const OP_READ: &str = "curve::crv_in_volume::CrvInVolume::read_from_db";
const OP_EXACT: &str = "curve::crv_in_volume::CrvInVolume::make_exact_b_spline_if_possible_with";

/// `MAX_DERIVS` of `Evaluate`: the volume lifts go up to third derivatives.
const MAX_DERIVS: usize = 3;

/// `SM_CONTINUITY_ANGLE` (degrees): the default G1 angle tolerance.
pub const CONTINUITY_ANGLE: f64 = 0.5;

// ---- back-edges ----------------------------------------------------------------------

/// `SmVolume::EvaluatePoint` (with compounding).
fn volume_evaluate_point(volume: &Volume, point: Point3) -> Result<Point3> {
    volume.evaluate_point(point, true)
}

/// `SmVolume::ReadFromDB` of a volume of type `volume_type`.
fn volume_read_from_db(volume_type: i64, db: &mut DatabaseReader, version: u64) -> Result<Volume> {
    Volume::read_from_db(volume_type, db, version)
}

/// The parameter intervals of the `SmCurveClassification` of `curve` over `interval`
/// (tolerance `tol`) against the volume's discontinuity iso-planes
/// (`Intersect3DDiscontinuities`), in order.
fn classify_against_volume(
    k: &Kernel,
    curve: &Curve,
    interval: &Extent1d,
    tol: f64,
    volume: &Volume,
    in_param_space: bool,
) -> Result<Vec<Extent1d>> {
    volume_discontinuity_intervals(k, curve, *interval, tol, volume, in_param_space)
}

// ---- exact B-spline images ------------------------------------------------------------

/// `MakeExactBSpline1stOutCurve(eInputSpace, rInputCurve, rpNewCurve)` of one map (no
/// compounding), from in-space when `in_space` (`SM_VS_IN_SPACE`), else from parameter
/// space: `None` when the map cannot produce an exact B-spline.
///
/// `SmVolume` and `SmBSplineVolume` never can (header bodies); `SmTransform` copies a
/// B-spline-derived curve and transforms it by its placement when the matrix is a
/// right-handed unit orthonormal one (upstream asserts the orient map is NULL for a
/// parameter-space input and uses the same mapping either way); the bend, unbend and
/// twist overrides are [`BendVolume::make_exact_b_spline_1st_out_curve`](crate::surface::bend_volume::BendVolume::make_exact_b_spline_1st_out_curve)
/// and its unbend and twist counterparts.
fn make_exact_b_spline_1st_out_curve(
    k: &Kernel,
    map: &Volume,
    in_space: bool,
    curve: &Curve,
) -> Result<Option<Curve>> { panic!("not supported in this build (Molding)") }

/// `SmVolume::MakeExactBSplineOutCurveFromInSpace`: `curve` projected exactly through
/// every compounded map, or `None` when one cannot.
fn make_exact_b_spline_out_curve_from_in_space(
    k: &Kernel,
    volume: &Volume,
    in_space_curve: &Curve,
) -> Result<Option<Curve>> { panic!("not supported in this build (Molding)") }

/// `SmVolume::MakeExactBSplineOutCurveFromParamSpace`: the first map from parameter
/// space, then every compounded map from in-space; `None` when one cannot.
fn make_exact_b_spline_out_curve_from_param_space(
    k: &Kernel,
    volume: &Volume,
    param_space_curve: &Curve,
) -> Result<Option<Curve>> { panic!("not supported in this build (Molding)") }

// ---- continuity codes ---------------------------------------------------------------

/// The `SmContinuityType` of integer `code` (the C cast in `ReadFromDB`); `None`
/// outside the enum.
#[must_use]
pub const fn continuity_from_code(code: i64) -> Option<ContinuityType> { panic!("not supported in this build (Molding)") }

// ---- the curve ----------------------------------------------------------------------

/// A curve mapped through a volume (`SmCrvInVolume`): the base curve lives in the
/// volume's parameter space or in-space and is mapped to the volume's final
/// out-space. Its "knots" are the base curve's knots plus the parameters where the
/// base curve crosses the volume's discontinuity iso-planes, cached once computed.
#[derive(Debug)]
pub struct CrvInVolume {
    /// `m_pCurve`: the base curve.
    curve: Curve,
    /// `m_bInParamSpace`: the base curve is in the volume's parameter space (else
    /// in its in-space).
    in_param_space: bool,
    /// `m_pVolume`: the mapping volume.
    volume: Volume,
    /// `m_bNeedBreaks`: the break cache is not computed.
    need_breaks: bool,
    /// `m_sBreaks`: cached breaks (curve knots plus volume crossings).
    breaks: Vec<f64>,
    /// `m_sConts`: continuity at each cached break.
    conts: Vec<ContinuityType>,
    /// `m_lOwnerFlag`: bit 1 owns the curve, bit 2 owns the volume (only the values
    /// 1 and 3, and 2 and 3, count as owning).
    owner_flag: u64,
    /// Which parts upstream links back to this object (`SetOwner(this)`): bit 1 the
    /// curve, bit 2 the volume. The constructors, the copy constructor and `Copy` link
    /// what the owner flag owns; `ReadFromDB` sets flag 3 without linking.
    owner_links: u64,
}

/// The copy constructor `SmCrvInVolume::SmCrvInVolume(const SmCrvInVolume&)`
/// (`SmCrvInVolume.cpp:102-159`), not the virtual `Copy` (that is
/// [`CrvInVolume::copy`]): the owner flag is normalized from the recognized ownership
/// predicates, the break cache is kept only when it is current, and the base curve is
/// copied with the copy constructor (which fixes its knots up) when this object owns
/// it, but exactly - keeping the curve and its owner - when upstream would share it
/// instead. The volume is held by value, so it is a field-wise copy either way.
///
/// Infallible, unlike [`CrvInVolume::copy`]: the exact copy of a borrowed curve is
/// [`Curve`]'s `clone_exact_bounded`, which walks the same nesting-bounded graph the
/// derived `Clone` this replaces walked (see the module's nesting deviation).
impl Clone for CrvInVolume {
    fn clone(&self) -> Self { panic!("not supported in this build (Molding)") }
}

impl CrvInVolume {
    /// Exact evaluation copy after the caller validates the geometry depth.
    pub(crate) fn clone_exact_bounded(&self) -> Self { panic!("not supported in this build (Molding)") }

    /// An exact evaluation copy retaining owners, raw flags and cached breaks.
    /// Check the entire volume chain against the shared `MAX_GEOMETRY_NESTING` (32) bound before
    /// the volume's field-wise recursive `Clone`.
    pub(crate) fn clone_for_evaluation(&self, depth: usize) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// `SmCrvInVolume_TYPE`.
    pub const TYPE: i64 = CRV_IN_VOLUME_TYPE;

    /// A curve in `volume` (the constructor). `copy_flag` bit 1 (curve) and bit 2
    /// (volume) ask for copies, which upstream then owns: here they set those owner
    /// bits (the parts are held by value). `owner_flag` is the initial owner flag.
    ///
    /// # Errors
    ///
    /// `InvalidInput` when `curve` or `volume` nests deeper than
    /// [`MAX_GEOMETRY_NESTING`] - 1.
    pub fn new(
        curve: Curve,
        in_param_space: bool,
        volume: Volume,
        copy_flag: u64,
        owner_flag: u64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The copy constructor (`Copy`): copies both parts, keeps the break cache when
    /// it is current, and sets the owner flag to 3, 1, 2 or 0 from what this object
    /// owns. A curve this object does not own is shared upstream, so here it is an
    /// exact copy that keeps its owner (`Curve::clone` would fix its knots up).
    ///
    /// # Errors
    ///
    /// Those of `Curve::clone_for_evaluation` on a curve not owned (geometry
    /// nested too deeply).
    pub fn copy(&self) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// `CreateMirrorCurve`: a copy of this curve whose volume is mirrored about
    /// `mirror_plane`. The parts are held by value, so the copy never shares (and the
    /// mirror never edits) this curve's volume, which upstream does for a volume the
    /// curve does not own.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::mirror`].
    pub fn create_mirror_curve(&self, mirror_plane: &Axis2Placement) -> Result<Self> { panic!("not supported in this build (Molding)") }

    // ---- simple access --------------------------------------------------------------

    /// The base curve (`GetCurve`).
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The mapping volume (`GetVolume`).
    #[must_use]
    pub const fn volume(&self) -> &Volume {
        &self.volume
    }

    /// Whether the base curve is in the volume's parameter space (`GetInParamSpace`).
    #[must_use]
    pub const fn in_param_space(&self) -> bool {
        self.in_param_space
    }

    /// The owner flag (`m_lOwnerFlag`).
    #[must_use]
    pub const fn owner_flag(&self) -> u64 {
        self.owner_flag
    }

    /// Whether the break cache still has to be computed (`m_bNeedBreaks`).
    #[must_use]
    pub const fn need_breaks(&self) -> bool {
        self.need_breaks
    }

    /// The cached breaks (`m_sBreaks`).
    #[must_use]
    pub fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    /// The cached continuities (`m_sConts`).
    #[must_use]
    pub fn conts(&self) -> &[ContinuityType] {
        &self.conts
    }

    /// Loads the break cache, as `ReadFromDB` does: `need_breaks`, the breaks and
    /// their continuities (upstream reads the same count of each; any lengths are
    /// accepted here, [`Self::generate_mults`] checks them).
    pub fn set_breaks_cache(
        &mut self,
        need_breaks: bool,
        breaks: Vec<f64>,
        conts: Vec<ContinuityType>,
    ) {
        self.need_breaks = need_breaks;
        self.breaks = breaks;
        self.conts = conts;
    }

    /// Whether upstream's curve (bit 1) and volume (bit 2) name this object as their
    /// owner (`GetOwner() == this`; see the `owner_links` field).
    #[must_use]
    pub const fn owner_links(&self) -> u64 {
        self.owner_links
    }

    /// `OwnsCurve`: owner flag 1 or 3.
    #[must_use]
    pub const fn owns_curve(&self) -> bool {
        self.owner_flag == 1 || self.owner_flag == 3
    }

    /// `OwnsVolume`: owner flag 2 or 3.
    #[must_use]
    pub const fn owns_volume(&self) -> bool {
        self.owner_flag == 2 || self.owner_flag == 3
    }

    /// `IsAnalytic`: never.
    #[must_use]
    pub const fn is_analytic(&self) -> bool {
        false
    }

    /// `IsBounded`: the base curve's.
    #[must_use]
    pub fn is_bounded(&self) -> bool {
        self.curve.is_bounded()
    }

    /// `GetNaturalInterval`: the base curve's.
    #[must_use]
    pub fn natural_interval(&self) -> Extent1d {
        self.curve.natural_interval()
    }

    /// Image-space dimension (`GetDim`): always 3.
    #[must_use]
    pub const fn dim(&self) -> u64 {
        3
    }

    /// `GetType`.
    #[must_use]
    pub const fn type_code(&self) -> i64 {
        Self::TYPE
    }

    /// `GetTypeString`.
    #[must_use]
    pub const fn type_string(&self) -> &'static str {
        "SmCrvInVolume_TYPE"
    }

    /// `GetClassString`.
    #[must_use]
    pub const fn class_string(&self) -> &'static str {
        "SmCrvInVolume"
    }

    /// `IsKindOf`: `SmCrvInVolume_TYPE` or a base type.
    #[must_use]
    pub const fn is_kind_of(&self, t: i64) -> bool {
        t == Self::TYPE || curve_is_kind_of(t)
    }

    /// `operator==`: same parameter-space flag, equal base curves and equal volumes
    /// (`SmCurve::operator==` holds: same type, dimension 3).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from the curve comparison or from comparing an
    /// unported volume kind (reached only when the flags and curves agree).
    pub fn approx_eq(&self, k: &Kernel, other: &Self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- evaluation -----------------------------------------------------------------

    /// The volume's partial derivatives `0..=n` at the base curve point `crv[0]`,
    /// each direction evaluated from `from_left` where the curve tangent `crv[1]`
    /// points forward along it, else from the other side.
    fn volume_derivs(
        &self,
        crv: &[Vec3],
        n: usize,
        from_left: bool,
        non_zero_tangents: bool,
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// Position and derivatives `0..=num_derivs` at `t` (`Evaluate`): the base curve
    /// evaluated (up to third derivatives) and lifted through the volume. When the
    /// volume cannot give that many derivatives, fewer are tried; derivatives above
    /// the third are zero.
    ///
    /// # Errors
    ///
    /// Those of the base curve's evaluation; the volume's last failure;
    /// [`SolidError::Unported`] from the volume.
    pub fn evaluate(
        &self,
        k: &Kernel,
        t: f64,
        num_derivs: usize,
        from_left: bool,
        non_zero_tangents: bool,
    ) -> Result<Vec<Vec3>> { panic!("not supported in this build (Molding)") }

    /// The point at `t` (`EvaluatePoint`). Upstream maps the base curve point
    /// through `MapPoint` first in either case, then evaluates or maps it.
    ///
    /// # Errors
    ///
    /// Those of the base curve's evaluation; [`SolidError::Unported`] from the volume.
    pub fn evaluate_point(&self, k: &Kernel, t: f64) -> Result<Point3> { panic!("not supported in this build (Molding)") }

    // ---- breaks ---------------------------------------------------------------------

    /// The cached breaks inside `interval` (`ContainsValue`, no tolerance) or all of
    /// them, with their multiplicities from [`Self::generate_mults`] (status
    /// ignored, as upstream: none when its state check fails, else partly filled).
    fn cached_knots(&self, interval: Option<&Extent1d>) -> (Vec<f64>, Vec<usize>) { panic!("not supported in this build (Molding)") }

    /// The uncached breaks: the base curve's knots with multiplicities adjusted to
    /// a cubic, plus every classification boundary not already a knot (as a C1
    /// knot, multiplicity 2). Returns the breaks, multiplicities and status, and the
    /// UVW tolerance; a failing classification ends it with the adjusted base
    /// knots written (upstream's `SER`).
    fn compute_breaks(&self, k: &Kernel) -> Result<(KnotsWithStatus, f64)> { panic!("not supported in this build (Molding)") }

    /// The continuity of each break from its multiplicity on a cubic (the ends are
    /// discontinuous).
    fn conts_of(mults: &[usize]) -> Vec<ContinuityType> { panic!("not supported in this build (Molding)") }

    /// Drops the breaks (and multiplicities) outside `interval` (with `tol`) when the
    /// first or last break lies outside it.
    fn cull(
        knots: &mut Vec<f64>,
        mults: &mut Vec<usize>,
        interval: Option<&Extent1d>,
        tol: f64,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The breaks ("knots") and their effective multiplicities, optionally limited
    /// to `interval` (`GetKnots`), computing and caching them when needed; on a
    /// failing classification, the adjusted base curve knots with that status
    /// (nothing cached or culled, as upstream).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from the volume and the curve classification;
    /// [`SolidError::InvalidInput`] where upstream would read outside its arrays.
    pub fn knots_with_status(
        &mut self,
        k: &Kernel,
        interval: Option<&Extent1d>,
    ) -> Result<KnotsWithStatus> { panic!("not supported in this build (Molding)") }

    /// [`Self::knots_with_status`] without storing the cache (for `&self` callers):
    /// the same answer as upstream's first call.
    ///
    /// # Errors
    ///
    /// As [`Self::knots_with_status`].
    pub fn knots_with_status_ref(
        &self,
        k: &Kernel,
        interval: Option<&Extent1d>,
    ) -> Result<KnotsWithStatus> { panic!("not supported in this build (Molding)") }

    /// [`Self::knots_with_status`] with a failing status as the error.
    ///
    /// # Errors
    ///
    /// As [`Self::knots_with_status`], and its failing status.
    pub fn knots(
        &mut self,
        k: &Kernel,
        interval: Option<&Extent1d>,
    ) -> Result<(Vec<f64>, Vec<usize>)> {
        self.knots_with_status(k, interval)?.into_result()
    }

    /// [`Self::knots_with_status_ref`] with a failing status as the error.
    ///
    /// # Errors
    ///
    /// As [`Self::knots`].
    pub fn knots_ref(
        &self,
        k: &Kernel,
        interval: Option<&Extent1d>,
    ) -> Result<(Vec<f64>, Vec<usize>)> {
        self.knots_with_status_ref(k, interval)?.into_result()
    }

    /// Fills `mults` (one per knot, zero-initialised) from the cached continuities,
    /// indexing `self.conts` by the matched break index `bi` (`WR-33`).
    fn fill_mults(&self, knots: &[f64], mults: &mut [usize]) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The effective multiplicities of `knots` (ascending; expected among the cached
    /// breaks) from the cached continuities, as if the curve were a cubic
    /// (`GenerateMults`): 3 for a discontinuity, 2 up to G1-G2-G3, 1 up to
    /// C1-C2-G3, else 0; 0 for a knot that is not a break.
    ///
    /// Indexes `self.conts` by the matched break index (`WR-33`; upstream by the query
    /// knot index).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when the cache is not current, a knot lies past the last break or a
    /// continuity is undefined.
    pub fn generate_mults(&self, knots: &[f64]) -> Result<Vec<usize>> { panic!("not supported in this build (Molding)") }

    /// The sum of the break multiplicities (`GetNumberNaturalKnots`), caching the
    /// breaks. `GetKnots`' status is ignored upstream; here only an error before
    /// any break is known is reported.
    ///
    /// # Errors
    ///
    /// Those of [`Self::knots`].
    pub fn number_natural_knots(&mut self, k: &Kernel) -> Result<usize> {
        let mults = self.knots_with_status(k, None)?.mults;
        Ok(mults.iter().sum())
    }

    /// [`Self::number_natural_knots`] without storing the cache.
    ///
    /// # Errors
    ///
    /// Those of [`Self::knots_ref`].
    pub fn number_natural_knots_ref(&self, k: &Kernel) -> Result<usize> {
        let mults = self.knots_with_status_ref(k, None)?.mults;
        Ok(mults.iter().sum())
    }

    /// The continuities at `breaks`: the ends discontinuous, each interior break
    /// evaluated from both sides with `angle_tol`; and their minimum over the
    /// interior (`CInfinity` without interior breaks).
    fn continuities_at(
        &self,
        k: &Kernel,
        breaks: &[f64],
        angle_tol: f64,
    ) -> Result<(ContinuityType, Vec<ContinuityType>)> { panic!("not supported in this build (Molding)") }

    /// The minimum interior continuity and the continuity at every break
    /// (`CalculateContinuities`), caching the breaks.
    ///
    /// # Errors
    ///
    /// Those of [`Self::knots`] and of the evaluations;
    /// [`SolidError::InvalidInput`] without breaks.
    pub fn calculate_continuities(
        &mut self,
        k: &Kernel,
        angle_tol: f64,
    ) -> Result<(ContinuityType, Vec<ContinuityType>)> { panic!("not supported in this build (Molding)") }

    /// [`Self::calculate_continuities`] without storing the cache.
    ///
    /// # Errors
    ///
    /// As [`Self::calculate_continuities`].
    pub fn calculate_continuities_ref(
        &self,
        k: &Kernel,
        angle_tol: f64,
    ) -> Result<(ContinuityType, Vec<ContinuityType>)> { panic!("not supported in this build (Molding)") }

    // ---- editing --------------------------------------------------------------------

    /// `EditParameterization`: rescales the cached breaks to `new_param` (or drops
    /// the cache when either interval has zero length), then reparameterises the
    /// base curve.
    ///
    /// # Errors
    ///
    /// Those of the base curve's edit (the breaks are rescaled already).
    pub fn edit_parameterization(&mut self, k: &Kernel, new_param: &Extent1d) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// `ReverseParameterization`: reverses the base curve; returns the new interval
    /// of `old_interval`. The break cache is kept, as upstream.
    ///
    /// # Errors
    ///
    /// `SM_ERR` when the curve is not owned; those of the base curve's reversal.
    pub fn reverse_parameterization(
        &mut self,
        k: &Kernel,
        old_interval: &Extent1d,
    ) -> Result<Extent1d> { panic!("not supported in this build (Molding)") }

    /// `Trim`: trims the base curve (`trim_interval` may be snapped) and drops the
    /// break cache.
    ///
    /// # Errors
    ///
    /// `SM_ERR` when the curve is not owned; those of the base curve's trim.
    pub fn trim(&mut self, k: &Kernel, trim_interval: &mut Extent1d, mode: TrimMode) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Trims the owned curve with the caller-resolved owning object's tolerance.
    pub(crate) fn trim_with_zone_tol(
        &mut self,
        k: &Kernel,
        trim_interval: &mut Extent1d,
        mode: TrimMode,
        zone_tol_3d: f64,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// `Transform`: compounds the rotate-and-move (after the optional scale) onto
    /// the volume; nothing for the identity.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::transform`], including `InvalidInput` if appending a
    /// volume map would nest deeper than
    /// [`MAX_GEOMETRY_NESTING`].
    pub fn transform(&mut self, rotate_n_move: &Axis2Placement, scale: Option<Vec3>) -> Result<()> {
        self.transform_at_depth(rotate_n_move, scale, 0)
    }

    pub(crate) fn transform_at_depth(
        &mut self,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
        depth: usize,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    // ---- exact B-spline -------------------------------------------------------------

    /// `MakeExactBSplineIfPossible`: the exact B-spline equivalent (upstream an
    /// `SmBSplineCurve` or a derived kind) of the base curve mapped through every
    /// compounded map of the volume to its final out-space; `None` (upstream `NULL`
    /// with `SM_SUCCESS`) when a map cannot produce one.
    ///
    /// # Errors
    ///
    /// Those of the curve copies (a twist copies any input curve; upstream then
    /// dereferences the `NULL` a failed `Copy` leaves); [`SolidError::Unported`] from
    /// the curve and volume services; `InvalidInput` for a volume chain deeper than
    /// `MAX_GEOMETRY_NESTING`.
    pub fn make_exact_b_spline_if_possible_with(&self, k: &Kernel) -> Result<Option<Curve>> { panic!("not supported in this build (Molding)") }

    // ---- persistence ----------------------------------------------------------------

    /// Reads a curve in volume from `db` (database version `version`) (`ReadFromDB`):
    /// the cache flag, the base curve (type header and data), the parameter-space
    /// flag, the volume (type header and data) and, when cached, the breaks and
    /// their continuities. The new object owns both parts (owner flag 3).
    ///
    /// # Errors
    ///
    /// Those of the reads and of the base curve's reader; [`SolidError::Unported`]
    /// from the volume reader; [`SolidError::InvalidInput`] for an unreadable type
    /// header, a count larger than the input or an unknown continuity code.
    pub fn read_from_db(k: &Kernel, db: &mut DatabaseReader, version: u64) -> Result<Self> { panic!("not supported in this build (Molding)") }
}

impl CurveEvaluate for CrvInVolume {
    fn dim(&self) -> u64 {
        Self::dim(self)
    }

    fn natural_interval(&self) -> Extent1d {
        Self::natural_interval(self)
    }

    fn evaluate(
        &self,
        k: &Kernel,
        t: f64,
        num_derivs: usize,
        from_left: bool,
        non_zero_tangents: bool,
    ) -> Result<Vec<Vec3>> {
        Self::evaluate(self, k, t, num_derivs, from_left, non_zero_tangents)
    }

    fn evaluate_point(&self, k: &Kernel, t: f64) -> Result<Point3> {
        Self::evaluate_point(self, k, t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::transform::Transform;

    use crate::nurbs::b_spline_curve::BSplineCurve;
    use crate::nurbs::nurbs_crv::allocate_nurb_curve;
    use crate::surface::bend_volume::BendVolume;
    use crate::surface::volume::VolumeKind;
    use crate::topology::database_io::InputStream;

    /// A clamped cubic with one interior knot at 0.5 on `[0, 1]`.
    fn base() -> Curve {
        let mut cur = allocate_nurb_curve(4, 3, 8).unwrap();
        for (i, p) in cur.cpts_mut().iter_mut().enumerate() {
            p.x = i as f64;
            p.y = (i * i) as f64 * 0.1;
            p.z = 0.0;
            p.w = -f64::MAX;
        }
        cur.knots_mut()
            .copy_from_slice(&[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]);
        Curve::from(BSplineCurve::from_nurb(cur, 3, false))
    }

    fn civ(owner: u64) -> CrvInVolume {
        CrvInVolume::new(
            base(),
            true,
            Volume::new(VolumeKind::Bend(BendVolume::new())),
            0,
            owner,
        )
        .unwrap()
    }

    fn cached(owner: u64) -> CrvInVolume {
        let mut c = civ(owner);
        c.set_breaks_cache(
            false,
            vec![0.0, 0.25, 0.5, 1.0],
            vec![
                ContinuityType::Discontinuous,
                ContinuityType::C1,
                ContinuityType::G1,
                ContinuityType::Discontinuous,
            ],
        );
        c
    }

    #[test]
    fn huge_derivative_orders_are_rejected() {
        // fuzz: `n = usize::MAX` overflowed the output size (capacity overflow panic)
        let c = civ(0);
        for n in [crate::curve::MAX_EVAL_DERIVS + 1, 1 << 31, usize::MAX] {
            assert!(matches!(
                c.evaluate(&Kernel::default(), 0.3, n, true, false),
                Err(SolidError::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn construct_and_flags() {
        let c = CrvInVolume::new(
            base(),
            false,
            Volume::new(VolumeKind::Bend(BendVolume::new())),
            3,
            0,
        )
        .unwrap();
        assert_eq!(c.owner_flag(), 3);
        assert!(c.owns_curve() && c.owns_volume());
        let c = CrvInVolume::new(
            base(),
            false,
            Volume::new(VolumeKind::Bend(BendVolume::new())),
            1,
            4,
        )
        .unwrap();
        assert_eq!(c.owner_flag(), 5);
        assert!(!c.owns_curve() && !c.owns_volume());
        assert_eq!(c.copy().unwrap().owner_flag(), 0);
        assert!(c.need_breaks());
        assert!(c.is_kind_of(CrvInVolume::TYPE) && c.is_kind_of(crate::curve::curve::p2::TYPE));
        assert_eq!(c.natural_interval().max(), 1.0);
        assert_eq!(c.type_string(), "SmCrvInVolume_TYPE");
    }

    #[test]
    fn generate_mults_from_cache() {
        let c = cached(3);
        assert_eq!(
            c.generate_mults(&[0.0, 0.25, 0.5, 1.0]).unwrap(),
            vec![3, 1, 2, 3]
        );
        // a knot that is not a break gets 0; conts indexed by the matched break (WR-33):
        // 0.5 is break 2, G1 -> 2
        assert_eq!(c.generate_mults(&[0.1, 0.5]).unwrap(), vec![0, 2]);
        // past the last break
        let err = c.generate_mults(&[2.0]).unwrap_err();
        assert_eq!(
            err.curve_failure(),
            Some(&CurveFailure::KnotPastBreaks { knot: 2.0 })
        );
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
        // a cache marked out of date, and one loaded with an undefined continuity
        let mut stale = cached(3);
        stale.set_breaks_cache(
            true,
            vec![0.0, 1.0],
            vec![ContinuityType::Discontinuous, ContinuityType::Discontinuous],
        );
        assert_eq!(
            stale.generate_mults(&[0.0]).unwrap_err().curve_failure(),
            Some(&CurveFailure::BreaksNotCurrent)
        );
        let mut undefined = cached(3);
        undefined.set_breaks_cache(
            false,
            vec![0.0, 0.5, 1.0],
            vec![
                ContinuityType::Discontinuous,
                ContinuityType::Undefined,
                ContinuityType::Discontinuous,
            ],
        );
        assert_eq!(
            undefined
                .generate_mults(&[0.5])
                .unwrap_err()
                .curve_failure(),
            Some(&CurveFailure::ContinuityUndefined { at: 0.5 })
        );
        let k = &Kernel::default();
        let (kn, m) = c
            .knots_ref(k, Some(&Extent1d::from_min_max(0.2, 0.6)))
            .unwrap();
        assert_eq!(kn, vec![0.25, 0.5]);
        // breaks 1 (C1 -> 1) and 2 (G1 -> 2)
        assert_eq!(m, vec![1, 2]);
        assert_eq!(c.number_natural_knots_ref(k).unwrap(), 9);
    }

    #[test]
    fn uncached_knots_classify_against_the_volume() {
        let k = &Kernel::default();
        let mut c = civ(3);
        // GetKnots classifies the base curve (no longer deferred on ReSet)
        let r = c.knots(k, None);
        assert!(!matches!(r, Err(SolidError::Unported { .. })), "{r:?}");
        // the bend volume evaluates (a default bend divides by its zero neutral
        // distance)
        assert_eq!(c.evaluate(k, 0.5, 2, true, true).unwrap().len(), 3);
        assert!(c.evaluate_point(k, 0.5).is_ok());
    }

    #[test]
    fn edits() {
        let k = Kernel::default();
        let mut c = cached(3);
        c.edit_parameterization(&k, &Extent1d::from_min_max(0.0, 2.0))
            .unwrap();
        assert_eq!(c.breaks(), &[0.0, 0.5, 1.0, 2.0]);
        let mut ivl = Extent1d::from_min_max(0.25, 1.5);
        c.trim(&k, &mut ivl, TrimMode::Notify).unwrap();
        assert!(c.need_breaks() && c.breaks().is_empty());
        let mut d = cached(0);
        let err = d.trim(&k, &mut ivl, TrimMode::Notify).unwrap_err();
        assert_eq!(
            err.curve_failure(),
            Some(&CurveFailure::BaseCurveNotOwned {
                edit: CurveEdit::Trim
            })
        );
        assert_eq!(
            crate::error::upstream_status(&err),
            Some(crate::error::SM_ERR)
        );
        assert_eq!(
            d.reverse_parameterization(&k, &ivl)
                .unwrap_err()
                .curve_failure(),
            Some(&CurveFailure::BaseCurveNotOwned {
                edit: CurveEdit::Reparametrise
            })
        );
        let (min, conts) = cached(3).continuities_at(&k, &[0.0, 1.0], 0.5).unwrap();
        assert_eq!(min, ContinuityType::CInfinity);
        assert_eq!(conts.len(), 2);
    }

    #[test]
    fn read_stops_at_the_volume() {
        let text = "1 Has knots flag\n Begin\nObject Type 14033\nCurve Dim 3\n";
        let mut db = DatabaseReader::with_stream(FileType::Ascii, InputStream::new(text.into()));
        assert!(CrvInVolume::read_from_db(&Kernel::default(), &mut db, 0).is_err());
    }

    /// A clamped cubic on `[0, 1]` with simple interior knots at `0.25`, `0.75` and a
    /// triple (`C0`) interior knot at `0.5`, mapped by the identity `Transform` volume.
    fn mixed_cubic_in_identity_volume() -> CrvInVolume {
        let mut cur = allocate_nurb_curve(8, 3, 12).unwrap();
        for (i, p) in cur.cpts_mut().iter_mut().enumerate() {
            p.x = i as f64;
            p.y = ((i * i) % 5) as f64 * 0.2;
            p.z = (i % 3) as f64 * 0.1;
            p.w = -f64::MAX;
        }
        let ks = cur.knots_mut();
        ks[0..4].fill(0.0);
        ks[4] = 0.25;
        ks[5..8].fill(0.5);
        ks[8] = 0.75;
        ks[9..13].fill(1.0);
        let curve = Curve::from(BSplineCurve::from_nurb(cur, 3, false));
        let vol = Volume::new(VolumeKind::Transform(Transform::IDENTITY));
        CrvInVolume::new(curve, true, vol, 3, 0).unwrap()
    }

    #[test]
    fn wr33_cached_sub_interval_knots_and_curve_dispatch() {
        let k_fix = Kernel::default();

        let mut c = mixed_cubic_in_identity_volume();
        let (all_kn, uncached_m) = c.knots(&k_fix, None).unwrap();
        assert_eq!(all_kn, vec![0.0, 0.25, 0.5, 0.75, 1.0]);
        assert_eq!(uncached_m, vec![4, 1, 3, 1, 4]);
        let expected_conts = [
            ContinuityType::Discontinuous,
            ContinuityType::C1C2,
            ContinuityType::C0,
            ContinuityType::C1C2,
            ContinuityType::Discontinuous,
        ];
        assert_eq!(c.conts(), expected_conts.as_slice());

        let (_, cached_fix) = c.knots(&k_fix, None).unwrap();
        assert_eq!(cached_fix, vec![3, 1, 2, 1, 3]);

        // Sub-interval `[0.2, 0.6]` selects `0.25` (`bi = 1`) and `0.5` (`bi = 2`).
        let sub_a = Extent1d::from_min_max(0.2, 0.6);

        let (kn_fix, m_fix) = c.knots(&k_fix, Some(&sub_a)).unwrap();
        assert_eq!(kn_fix, vec![0.25, 0.5]);
        assert_eq!(m_fix, vec![1, 2]);
        let (_, m_ref_fix) = c.knots_ref(&k_fix, Some(&sub_a)).unwrap();
        assert_eq!(m_ref_fix, vec![1, 2]);

        // Sub-interval `[0.4, 0.8]` selects `0.5` (`bi = 2`) and `0.75` (`bi = 3`).
        let sub_b = Extent1d::from_min_max(0.4, 0.8);
        let (kb_fix, mb_fix) = c.knots(&k_fix, Some(&sub_b)).unwrap();
        assert_eq!(kb_fix, vec![0.5, 0.75]);
        assert_eq!(mb_fix, vec![2, 1]);

        // `Curve::knots` and `Curve::knots_with_status` forward `k` to `knots_ref`.
        let wrapped = Curve::from(c);
        let (_, mw_fix) = wrapped.knots(&k_fix, Some(&sub_a)).unwrap();
        assert_eq!(mw_fix, vec![1, 2]);
        let ws = wrapped.knots_with_status(&k_fix, Some(&sub_b)).unwrap();
        assert!(ws.status.is_ok());
        assert_eq!(ws.knots, vec![0.5, 0.75]);
        assert_eq!(ws.mults, vec![2, 1]);
    }

    #[test]
    fn wr33_generate_mults_subsets_and_non_break_queries() {
        let mut c = civ(3);
        let breaks = vec![0.0, 0.2, 0.5, 0.8, 1.0];
        let conts = vec![
            ContinuityType::Discontinuous,
            ContinuityType::CInfinity,
            ContinuityType::C1,
            ContinuityType::G1,
            ContinuityType::Discontinuous,
        ];
        c.set_breaks_cache(false, breaks.clone(), conts);

        // Full break list: all 4 multiplicity tiers (`3, 0, 1, 2, 3`).
        assert_eq!(c.generate_mults(&breaks).unwrap(), vec![3, 0, 1, 2, 3]);

        // Trailing subset `[0.5, 0.8, 1.0]` (`bi = 2, 3, 4`).
        let tail = [0.5, 0.8, 1.0];
        assert_eq!(c.generate_mults(&tail).unwrap(), vec![1, 2, 3]);

        // Interleaved non-break parameters (`0.1`, `0.35`) get `0` and shift `ii`.
        let mixed = [0.1, 0.2, 0.35, 0.5, 0.8];
        let mix_fix = c.generate_mults(&mixed).unwrap();
        assert_eq!(mix_fix, vec![0, 0, 0, 1, 2]);

        // More query points than cached breaks (`ii = 5 >= conts.len()`, `bi = 3`).
        let many = [0.05, 0.1, 0.15, 0.3, 0.4, 0.8];
        let many_fix = c.generate_mults(&many).unwrap();
        assert_eq!(many_fix, vec![0, 0, 0, 0, 0, 2]);
    }

    #[test]
    fn wr33_near_break_tolerance_and_repeated_queries() {
        let c = cached(3);
        let near = [0.25 - 0.5 * EFF_ZERO, 0.5 + 0.5 * EFF_ZERO];
        let near_fix = c.generate_mults(&near).unwrap();
        assert_eq!(near_fix, vec![1, 2]);

        // Repeated query parameters keep matching `bi` without advancing past the end.
        let q_mid = [0.5, 0.5];
        let q_end = [1.0, 1.0];
        let rep_mid = c.generate_mults(&q_mid).unwrap();
        let rep_end = c.generate_mults(&q_end).unwrap();
        assert_eq!(rep_mid, vec![2, 2]);
        assert_eq!(rep_end, vec![3, 3]);

        let empty_fix = c.generate_mults(&[]).unwrap();
        assert!(empty_fix.is_empty());
    }

    #[test]
    fn wr33_error_conditions() {
        let k = Kernel::default();

        // Uncached curve (`need_breaks == true`) -> `SM_ERR`.
        let uncached = civ(3);
        let unc_fix = uncached.generate_mults(&[0.0]);
        assert_eq!(
            unc_fix.unwrap_err().curve_failure(),
            Some(&CurveFailure::BreaksNotCurrent)
        );

        // Mismatched cache lengths -> `SM_ERR`, and empty `mults` on `knots_ref`.
        let mut mismatch = civ(3);
        mismatch.set_breaks_cache(false, vec![0.0, 1.0], vec![ContinuityType::C1]);
        let mis_res = mismatch.generate_mults(&[0.0]).unwrap_err();
        assert_eq!(
            mis_res.curve_failure(),
            Some(&CurveFailure::BreaksNotCurrent)
        );
        assert_eq!(
            crate::error::upstream_status(&mis_res),
            Some(crate::error::SM_ERR)
        );
        let (m_kn, m_mu) = mismatch.knots_ref(&k, None).unwrap();
        assert_eq!(m_kn, vec![0.0, 1.0]);
        assert!(m_mu.is_empty());

        // Parameter past the last break -> `SM_ERR`.
        let ok_cached = cached(3);
        let past_fix = ok_cached.generate_mults(&[0.5, 1.5]);
        assert_eq!(
            past_fix.unwrap_err().curve_failure(),
            Some(&CurveFailure::KnotPastBreaks { knot: 1.5 })
        );

        // `Undefined` continuity at `bi = 2`: `conts[2]` is checked and fails
        // (`knots_ref` keeps partial mults).
        let mut undef = civ(3);
        let u_conts = vec![
            ContinuityType::Discontinuous,
            ContinuityType::C1,
            ContinuityType::Undefined,
            ContinuityType::Discontinuous,
        ];
        undef.set_breaks_cache(false, vec![0.0, 0.25, 0.5, 1.0], u_conts);
        let sub_q = [0.25, 0.5];
        let u_err = undef.generate_mults(&sub_q);
        assert_eq!(
            u_err.unwrap_err().curve_failure(),
            Some(&CurveFailure::ContinuityUndefined { at: 0.5 })
        );
        let u_one = undef.generate_mults(&[0.25]).unwrap();
        assert_eq!(u_one, vec![1]);
        let sub_ivl = Extent1d::from_min_max(0.2, 0.6);
        let (u_kn, u_mu) = undef.knots_ref(&k, Some(&sub_ivl)).unwrap();
        assert_eq!(u_kn, vec![0.25, 0.5]);
        assert_eq!(u_mu, vec![1, 0]);
    }
}
