// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! Surfaces in volumes: a surface mapped through a (compound) volume, from the
//! volume's parameter space or in-space to its final out-space (the generated
//! surface `SmSrfInVolume`).
//!
//!
//! Upstream: `source/SMLib/src/SmSrfInVolume.cpp`, `source/SMLib/inc/SmSrfInVolume.h`.
//!
//! | Rust                                           | Upstream                                          |
//! |------------------------------------------------|---------------------------------------------------|
//! | [`SrfInVolume`]                                | `SmSrfInVolume`                                   |
//! | [`SrfInVolume::new`]                           | `SmSrfInVolume(SmSurface&, SmBoolean, SmVolume&, ULONG, ULONG, const SmContext*)` |
//! | [`SrfInVolume::copy`], `Clone`                 | copy constructor, `Copy`                          |
//! | `Drop` (implicit)                              | `~SmSrfInVolume`                                  |
//! | [`SrfInVolume::approx_eq`]                     | `operator==`                                      |
//! | [`SrfInVolume::TYPE`], [`SrfInVolume::type_code`], [`SrfInVolume::type_string`], [`SrfInVolume::class_string`] | `GetType`, `GetTypeString`, `GetClassString` (`SM_COMMON`) |
//! | [`SrfInVolume::is_kind_of`]                    | `IsKindOf`                                        |
//! | [`SrfInVolume::surface`], [`SrfInVolume::volume`], [`SrfInVolume::in_param_space`] | `GetSurface`, `GetVolume`, `GetInParamSpace` |
//! | [`SrfInVolume::natural_uv_domain`], [`SrfInVolume::step_uv_domain`], [`SrfInVolume::max_analytic_domain`] | `GetNaturalUVDomain`, `GetSTEPUVDomain`, `GetMaxAnalyticDomain` |
//! | [`SrfInVolume::degree`]                        | `GetDegree`                                       |
//! | [`SrfInVolume::convert_uv_from_step_to_nurbs`], [`SrfInVolume::convert_uv_from_nurbs_to_step`] | `ConvertUVFromSTEPToNURBS`, `ConvertUVFromNURBSToSTEP` |
//! | [`SrfInVolume::owns_surface`], [`SrfInVolume::owns_volume`] | `OwnsSurface`, `OwnsVolume`          |
//! | [`SrfInVolume::set_owner_flag`], [`SrfInVolume::make_owner`] | `SetOwnerFlag`, `MakeOwner`         |
//! | [`SrfInVolume::set_base_surface`], [`SrfInVolume::set_volume`] | `SetBaseSurface`, `SetVolume`     |
//! | [`SrfInVolume::knots`]                         | `GetKnots`                                        |
//! | [`SrfInVolume::evaluate`]                      | `Evaluate`                                        |
//! | [`SrfInVolume::evaluate_simple`]               | `EvaluateSimple`                                  |
//! | [`SrfInVolume::evaluate_point`]                | `EvaluatePoint`                                   |
//! | [`SrfInVolume::evaluate_normal`]               | `EvaluateNormal`                                  |
//! | [`SrfInVolume::step_inversion`]                | `STEPInversion`                                   |
//! | [`SrfInVolume::reverse`], [`SrfInVolume::swap_uv`], [`SrfInVolume::trim_with_domain`], [`SrfInVolume::transform`] | `Reverse`, `SwapUV`, `TrimWithDomain`, `Transform` |
//! | [`SrfInVolume::split_at`]                      | `SplitAt`                                         |
//! | [`SrfInVolume::create_mirror_surface`]         | `CreateMirrorSurface`                             |
//! | [`SrfInVolume::make_exact_b_spline_if_possible_with`] | `MakeExactBSplineIfPossible` |
//! | `make_exact_b_spline_out_surface_from_{in,param}_space` (private) | `SmVolume::MakeExactBSplineOutSurfaceFrom{In,Param}Space` |
//! | `make_exact_b_spline_1st_out_surface` (private) | `SmVolume`/`SmBSplineVolume`/`SmTransform::MakeExactBSpline1stOutSurface` |
//! | `transform_axis2_placement` (private) | `SmTransform::LoadAxis2Placement`, `IsUnitOrthonormal` |
//! | [`SrfInVolume::read_from_db`]                  | `ReadFromDB`                                      |
//! | [`SrfInVolume::write_to_db`]                   | `WriteToDB`                                       |
//!
//! Deviations:
//! - **Nesting.** `new`, `set_base_surface` and `set_volume` return `InvalidInput` when the surface or the volume would nest
//!   deeper than [`MAX_GEOMETRY_NESTING`]
//!   (32; upstream fixtures nest at most 3), which bounds the recursive dispatch,
//!   cloning and dropping of nested geometry (no limit upstream).
//! - Compound evaluation copies carry a depth counter checked by `Surface` against the same bound.
//! - **Volumes.** The volume is a [`Volume`] (unit `surface.volume_p1`).
//!   `InvEvaluatePoint`, `InvMapPoint` and `ReadFromDB` are wired to
//!   `surface.volume_p2`. `SmVolume::Mirror` is in no unit in `units.json`: co-ported
//!   here as [`Volume::mirror`] (with `MirrorSimple` of the base class, `SmTransform`
//!   and `SmBSplineVolume`). `MakeExactBSplineOutSurfaceFrom{Param,In}Space` are in no
//!   unit either (not `surface.volume_p2`): they are ported here with the
//!   `MakeExactBSpline1stOutSurface` of `SmVolume`, `SmBSplineVolume` (both `NULL`)
//!   and `SmTransform` (with `LoadAxis2Placement` / `IsUnitOrthonormal`), as
//!   [`SrfInVolume::make_exact_b_spline_if_possible_with`], which takes the kernel the
//!   surface copy and transform need. The bend, unbend and twist overrides (also in
//!   no unit) are ported beside their volumes
//!   ([`BendVolume::make_exact_b_spline_1st_out_surface`](crate::surface::bend_volume::BendVolume::make_exact_b_spline_1st_out_surface) and the unbend and twist
//!   counterparts). (There is no kernel-less variant: upstream's
//!   `MakeExactBSplineIfPossible` takes the context.) The compounding loops stop with
//!   `InvalidInput` past `MAX_GEOMETRY_NESTING` maps (upstream walks the whole chain);
//!   the result is a [`Surface`] (upstream an `SmBSplineSurface*` that may be a
//!   derived kind).
//! - **Ownership.** The base surface and the volume are held by value (the surface
//!   boxed: it is itself a [`Surface`]). Upstream either shares them with the caller
//!   or owns (and maybe copies) them, as the copy and owner flags say; here the copy
//!   flags only set the owner bits (the value moved in is already this object's
//!   copy) and the owner flag is kept as data: it decides
//!   [`SrfInVolume::owns_surface`], [`SrfInVolume::owns_volume`] and whether
//!   `Reverse`, `SwapUV` and `TrimWithDomain` are allowed, as upstream. `Clone` is the
//!   copy constructor: an owned base surface gets the ordinary copy constructor, which
//!   fixes near-coincident knots up, a borrowed one an exact copy (upstream shares it,
//!   so no copy fix-up ever reaches it), the volume is copied in either case (upstream
//!   also copies it for owner flag 1, whose result does not own it) and the owner flag
//!   is recomputed as upstream. The exact copy is infallible and does not re-check the
//!   nesting: the constructors, the setters and the database reader keep the graph
//!   within the bound it relies on. The owner links of the contained objects
//!   (`SetOwner(this)`), the notifications (`Notify`) and the `SmContext` arguments
//!   (they only choose where upstream allocates) are not modelled.
//! - **`Evaluate`.** Out-params become the matrix `D[u][v]` of the requested size.
//!   Upstream's flat arrays are reproduced index for index, including the stride
//!   quirks of the special cases (`bOnlyUpperHalf == FALSE`, unequal orders). The
//!   parameter is clamped into the base surface's domain. Orders above 3 overrun
//!   upstream's fixed arrays: the port returns [`SolidError::InvalidInput`].
//!   Entries upstream leaves unwritten are [`Vec3::UNDEF`] (the default constructor).
//!   `Evaluate(uv, 0, 0, .., bOnlyUpperHalf = FALSE)` also takes the two-derivative
//!   branch and writes `Duv` one slot past the single entry requested (the caller's
//!   array must be at least that long); the port skips that write and returns
//!   success with `D`, as upstream does.
//! - **Not in this unit.** `GetMemoryUsed`, `Draw`, `DrawUV`, `Dump` and `WriteToDB`
//!   are out of scope (no counterpart, as for `SmCrvInVolume`); `AssertValid` is ported
//!   with the other surface checks (`surface::surface::assert_valid`), with the volume
//!   checks it nests into ([`Volume::assert_valid`]).
//! - **`ReadFromDB`** always builds a new object (the "fill the surface passed in"
//!   branch and its `IsKindOf` check have no counterpart; `lType` and the context
//!   are unused). The nested surface read is depth-limited
//!   ([`DatabaseReader::enter_nested`]). A parameter-space flag whose extraction was
//!   skipped (the stream had already failed) leaves upstream's member uninitialised;
//!   the port returns [`SolidError::InvalidInput`].

use crate::error::surface::SurfaceFailure;
use crate::error::{ignored, Result, SolidError};
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::extent1d::Extent1d;
use crate::geom::extent2d::Extent2d;
use crate::geom::geom_utility::p1::determinate_4x4;
use crate::geom::object::NotifyOperation;
use crate::geom::tol::is_zero;
use crate::geom::transform::Transform;
use crate::geom::vector2d::Point2;
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::EFF_ZERO;
use crate::nurbs::b_spline_surface::p2::EditNotify;
use crate::nurbs::b_spline_surface::{LocationType, SurfParamType};
use crate::nurbs::b_spline_surface_n_lib::p2::EvaluateFlags;
use crate::nurbs::knots::Side;
use crate::surface::surface::p2::{
    check_geometry_nesting, is_kind_of as surface_is_kind_of, NestedGeometry, Surface, SurfaceKind,
    B_SPLINE_SURFACE_TYPE, MAX_GEOMETRY_NESTING, SRF_IN_VOLUME_TYPE,
};
use crate::surface::volume::p1::{
    lift_first_derivative_srf, lift_second_derivative_srf, lift_third_derivative_srf,
};
use crate::surface::volume::{EvalOptions, Volume, VolumeKind};
use crate::topology::database_io::{DatabaseReader, DatabaseWriter, FileType};
use crate::topology::geometry_write::write_surface_at;

const OP: &str = "surface::srf_in_volume::SrfInVolume";
const OP_EVAL: &str = "surface::srf_in_volume::SrfInVolume::evaluate";
const OP_NORMAL: &str = "surface::srf_in_volume::SrfInVolume::evaluate_normal";
const OP_STEP: &str = "surface::srf_in_volume::SrfInVolume::step_inversion";
const OP_EXACT: &str = "surface::srf_in_volume::SrfInVolume::make_exact_b_spline_if_possible_with";
const OP_READ: &str = "surface::srf_in_volume::SrfInVolume::read_from_db";

/// `MAX_DERIVS` of `Evaluate`: the volume lifts go up to third derivatives.
const MAX_DERIVS: usize = 3;

// ---- back-edges ----------------------------------------------------------------------

/// `SmVolume::Mirror` (in no unit in units.json; co-ported as [`Volume::mirror`]).
fn volume_mirror(volume: &mut Volume, plane: &Axis2Placement) -> Result<()> {
    volume.mirror(plane)
}

/// `SmTransform::LoadAxis2Placement`: the placement of a right-handed, unit,
/// orthonormal transform (`IsUnitOrthonormal`), else `None` (`SM_ERR`).
pub(crate) fn transform_axis2_placement(t: &Transform) -> Option<Axis2Placement> { panic!("not supported in this build (Molding)") }

/// `MakeExactBSpline1stOutSurface(eInputSpace, rInputSurface, rpNewSurface)` of one map
/// (no compounding), from in-space when `in_space` (`SM_VS_IN_SPACE`), else from
/// parameter space: `None` when the map cannot produce an exact B-spline.
///
/// `SmVolume` and `SmBSplineVolume` never can (header bodies); `SmTransform` copies a
/// B-spline-derived surface and transforms it by its placement when the matrix is a
/// right-handed unit orthonormal one (upstream asserts the orient map is NULL for a
/// parameter-space input and uses the same mapping either way); the bend, unbend and
/// twist overrides are [`BendVolume::make_exact_b_spline_1st_out_surface`](crate::surface::bend_volume::BendVolume::make_exact_b_spline_1st_out_surface) and its
/// unbend and twist counterparts.
fn make_exact_b_spline_1st_out_surface(
    k: &Kernel,
    map: &Volume,
    in_space: bool,
    surface: &Surface,
) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

/// `SmVolume::MakeExactBSplineOutSurfaceFromInSpace`: `surface` projected exactly
/// through every compounded map, or `None` when one cannot.
fn make_exact_b_spline_out_surface_from_in_space(
    k: &Kernel,
    volume: &Volume,
    in_space_surface: &Surface,
) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

/// `SmVolume::MakeExactBSplineOutSurfaceFromParamSpace`: the first map from parameter
/// space, then every compounded map from in-space; `None` when one cannot.
fn make_exact_b_spline_out_surface_from_param_space(
    k: &Kernel,
    volume: &Volume,
    param_space_surface: &Surface,
) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

/// `SmSurface::operator==` (the base comparison: the same type; the same-object test
/// is the caller's).
fn base_surface_eq(a: &SrfInVolume, b: &SrfInVolume) -> bool {
    a.type_code() == b.type_code()
}

// ---- helpers ------------------------------------------------------------------------

/// Entry `i` of an evaluation array, or `UNDEF` (an unwritten `SmVector3d`).
fn at(v: &[Vec3], i: usize) -> Vec3 {
    v.get(i).copied().unwrap_or(Vec3::UNDEF)
}

/// Writes entry `i` of an evaluation array.
fn put(v: &mut [Vec3], i: usize, x: Vec3) -> Result<()> { panic!("not supported in this build (Molding)") }

/// A copy of `volume` by its virtual `Copy`; when that fails (upstream ignores the
/// status and keeps the shared volume) the volume itself, cloned.
fn copy_volume(volume: &Volume) -> Result<Volume> {
    Ok(ignored(volume.copy(false))?.unwrap_or_else(|| volume.clone()))
}

// ---- the surface --------------------------------------------------------------------

/// A surface mapped through a volume (`SmSrfInVolume`): the base surface lives in
/// the volume's parameter space or in-space and is mapped to the volume's final
/// out-space.
#[derive(Debug)]
pub struct SrfInVolume {
    /// `m_pSurface`: the base surface.
    surface: Box<Surface>,
    /// `m_bInParamSpace`: the base surface is in the volume's parameter space (else
    /// in its in-space).
    in_param_space: bool,
    /// `m_pVolume`: the mapping volume.
    volume: Volume,
    /// `m_lOwnerFlag`: bit 1 owns the surface, bit 2 owns the volume (only the
    /// values 1 and 3, and 2 and 3, count as owning).
    owner_flag: u64,
}

/// The copy constructor: an owned base surface gets the ordinary copy constructor, a
/// borrowed one is an exact copy (upstream shares it, so the knot fix-up of a copy never
/// reaches it), the volume is always copied (upstream copies it whenever the original
/// owns either part, also for owner flag 1, whose result does not own that copy), and
/// the owner flag becomes 3, 1, 2 or 0 from what the original owns.
impl Clone for SrfInVolume {
    fn clone(&self) -> Self { panic!("not supported in this build (Molding)") }
}

impl From<SrfInVolume> for Surface {
    fn from(s: SrfInVolume) -> Self {
        Self::new(SurfaceKind::SrfInVolume(Box::new(s)))
    }
}

impl SrfInVolume {
    /// Exact evaluation copy; the caller validates the complete geometry graph first.
    pub(crate) fn clone_exact_bounded(&self) -> Self { panic!("not supported in this build (Molding)") }

    /// The base surface, mutable, for [`Surface::detach_nurb_cells`].
    pub(crate) fn nested_surfaces_mut(&mut self) -> Vec<&mut Surface> {
        vec![self.surface.as_mut()]
    }

    /// An evaluation copy retaining exact basis data, with Surface's `MAX_GEOMETRY_NESTING` bound.
    pub(crate) fn clone_for_evaluation(&self, depth: usize) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// `SmSrfInVolume_TYPE`.
    pub const TYPE: i64 = SRF_IN_VOLUME_TYPE;

    /// A surface in `volume` (the constructor). `copy_flag` bit 1 (surface) and
    /// bit 2 (volume) ask for copies (by the virtual `Copy`), which this object then
    /// owns. `owner_flag` is the initial owner flag.
    ///
    /// # Errors
    ///
    /// The failure of copying the surface (upstream ignores the status and keeps the
    /// shared surface; the port propagates it only for [`SolidError::Unported`]),
    /// [`SolidError::Unported`] from copying an unported volume kind; `InvalidInput`
    /// when `surface` or `volume` nests deeper than
    /// [`MAX_GEOMETRY_NESTING`] - 1.
    pub fn new(
        k: &Kernel,
        surface: Surface,
        in_param_space: bool,
        volume: Volume,
        copy_flag: u64,
        owner_flag: u64,
    ) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The copy constructor (`Copy`): copies both parts and sets the owner flag to
    /// 3, 1, 2 or 0 from what this object owns. A surface this object does not own is
    /// shared upstream, so here it is an exact copy that keeps its owner
    /// (`Surface::clone` would fix its knots up).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from copying an unported volume kind; those of
    /// [`Surface::clone_for_evaluation`] on a surface not owned (geometry nested too
    /// deeply).
    pub fn copy(&self, k: &Kernel) -> Result<Self> { panic!("not supported in this build (Molding)") }

    // ---- simple access --------------------------------------------------------------

    /// The base surface (`GetSurface`).
    #[must_use]
    pub fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The mapping volume (`GetVolume`).
    #[must_use]
    pub const fn volume(&self) -> &Volume {
        &self.volume
    }

    /// Whether the base surface is in the volume's parameter space
    /// (`GetInParamSpace`).
    #[must_use]
    pub const fn in_param_space(&self) -> bool {
        self.in_param_space
    }

    /// The owner flag (`m_lOwnerFlag`).
    #[must_use]
    pub const fn owner_flag(&self) -> u64 {
        self.owner_flag
    }

    /// `OwnsSurface`: owner flag 1 or 3.
    #[must_use]
    pub const fn owns_surface(&self) -> bool {
        self.owner_flag == 1 || self.owner_flag == 3
    }

    /// `OwnsVolume`: owner flag 2 or 3.
    #[must_use]
    pub const fn owns_volume(&self) -> bool {
        self.owner_flag == 2 || self.owner_flag == 3
    }

    /// `GetType`.
    #[must_use]
    pub const fn type_code(&self) -> i64 {
        Self::TYPE
    }

    /// `GetTypeString`.
    #[must_use]
    pub const fn type_string(&self) -> &'static str {
        "SmSrfInVolume_TYPE"
    }

    /// `GetClassString`.
    #[must_use]
    pub const fn class_string(&self) -> &'static str {
        "SmSrfInVolume"
    }

    /// `IsKindOf`: `SmSrfInVolume_TYPE` or a base type.
    #[must_use]
    pub const fn is_kind_of(&self, t: i64) -> bool {
        t == Self::TYPE || surface_is_kind_of(t)
    }

    /// `GetNaturalUVDomain`: the base surface's.
    #[must_use]
    pub fn natural_uv_domain(&self) -> Extent2d { panic!("not supported in this build (Molding)") }

    /// `GetSTEPUVDomain`: the base surface's.
    #[must_use]
    pub fn step_uv_domain(&self) -> Extent2d {
        self.surface.step_uv_domain()
    }

    /// `GetMaxAnalyticDomain`: the base surface's.
    ///
    /// # Errors
    ///
    /// Those of the base surface's query.
    pub fn max_analytic_domain(&self, k: &Kernel) -> Result<Extent2d> {
        self.surface.max_analytic_domain(k)
    }

    /// `GetDegree`: always 3.
    #[must_use]
    pub const fn degree(&self, _param: SurfParamType) -> usize {
        3
    }

    /// `ConvertUVFromSTEPToNURBS`: the base surface's.
    ///
    /// # Errors
    ///
    /// Those of the base surface's conversion.
    pub fn convert_uv_from_step_to_nurbs(&self, k: &Kernel, step_uv: Point2) -> Result<Point2> {
        self.surface.convert_uv_from_step_to_nurbs(k, step_uv)
    }

    /// `ConvertUVFromNURBSToSTEP`: the base surface's.
    ///
    /// # Errors
    ///
    /// Those of the base surface's conversion.
    pub fn convert_uv_from_nurbs_to_step(&self, k: &Kernel, nurbs_uv: Point2) -> Result<Point2> {
        self.surface.convert_uv_from_nurbs_to_step(k, nurbs_uv)
    }

    /// `operator==`: after the base comparison, the same parameter-space flag, equal
    /// base surfaces and equal volumes.
    ///
    /// # Errors
    ///
    /// Those of the base surface's and the volume's `operator==`.
    pub fn approx_eq(&self, k: &Kernel, other: &Self) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- owners and parts -----------------------------------------------------------

    /// `SetOwnerFlag`: sets which contained objects this surface owns.
    pub fn set_owner_flag(&mut self, owner_flag: u64) {
        self.owner_flag = owner_flag;
    }

    /// `MakeOwner`: ensures this surface owns its base surface and volume, copying
    /// any unowned one.
    ///
    /// # Errors
    ///
    /// Those of copying the base surface (`SM_ERR` for a kind without `Copy`) and the
    /// volume ([`SolidError::Unported`] for an unported kind).
    pub fn make_owner(&mut self, k: &Kernel) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// `SetBaseSurface`: replaces the base surface. With `copy_surface` the surface
    /// is copied (`Copy`, status ignored: a failed copy keeps the surface as is);
    /// `owns_surface` or a copy makes this object own it.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from copying an unported surface kind; `InvalidInput`
    /// when `surface` nests deeper than
    /// [`MAX_GEOMETRY_NESTING`] - 1 (nothing is changed).
    pub fn set_base_surface(
        &mut self,
        k: &Kernel,
        surface: Surface,
        in_param_space: bool,
        copy_surface: bool,
        owns_surface: bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// `SetVolume`: replaces the compounding volume, as [`Self::set_base_surface`].
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from copying an unported volume kind; `InvalidInput`
    /// when `volume` nests deeper than
    /// [`MAX_GEOMETRY_NESTING`] - 1 (nothing is changed).
    pub fn set_volume(&mut self, volume: Volume, copy: bool, owns_volume: bool) -> Result<()> { panic!("not supported in this build (Molding)") }

    // ---- exact B-spline and mirror --------------------------------------------------

    /// `MakeExactBSplineIfPossible`: the exact B-spline equivalent (upstream an
    /// `SmBSplineSurface` or a derived kind) of the base surface mapped through every
    /// compounded map of the volume to its final out-space; `None` (upstream `NULL`
    /// with `SM_SUCCESS`) when a map cannot produce one.
    ///
    /// # Errors
    ///
    /// Those of the surface copy and kind query; [`SolidError::Unported`] from the
    /// surface and volume services; `InvalidInput` for a volume chain deeper than
    /// `MAX_GEOMETRY_NESTING`.
    pub fn make_exact_b_spline_if_possible_with(&self, k: &Kernel) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

    /// `CreateMirrorSurface`: a copy of this surface whose volume is mirrored about
    /// `mirror_plane`.
    ///
    /// # Errors
    ///
    /// Those of the copy and of [`Volume::mirror`].
    pub fn create_mirror_surface(&self, k: &Kernel, mirror_plane: &Axis2Placement) -> Result<Self> { panic!("not supported in this build (Molding)") }

    // ---- knots ----------------------------------------------------------------------

    /// `GetKnots`: the base surface's knots and multiplicities, optionally limited
    /// to `interval`.
    ///
    /// # Errors
    ///
    /// Those of the base surface's query.
    pub fn knots(
        &self,
        param: SurfParamType,
        interval: Option<&Extent1d>,
    ) -> Result<(Vec<f64>, Vec<usize>)> {
        self.surface.knots(param, interval)
    }

    // ---- evaluation -----------------------------------------------------------------

    /// Position and derivatives at `uv` (`Evaluate`): `D[u][v]` is the derivative `u`
    /// times in `u` and `v` times in `v`, of the base surface evaluated (up to third
    /// derivatives) and lifted through the volume. Clamps `uv` to the base surface's
    /// domain. Unequal orders are supported when one of them is 0, and a full matrix
    /// (`only_upper_half == false`) for orders up to 1.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for an unsupported combination of orders; [`SolidError::InvalidInput`]
    /// for orders above 3 (upstream overruns its arrays); those of the base surface's
    /// evaluation and the volume's [`Volume::evaluate`] / [`Volume::map`].
    pub fn evaluate(
        &self,
        k: &Kernel,
        uv: Point2,
        highest_u_deriv: usize,
        highest_v_deriv: usize,
        flags: EvaluateFlags,
    ) -> Result<Vec<Vec<Vec3>>> { panic!("not supported in this build (Molding)") }

    /// `EvaluateSimple`: [`Self::evaluate`] without correcting zero-length first
    /// derivatives.
    ///
    /// # Errors
    ///
    /// Those of [`Self::evaluate`].
    pub fn evaluate_simple(
        &self,
        k: &Kernel,
        uv: Point2,
        highest_u_deriv: usize,
        highest_v_deriv: usize,
        u_side: Side,
        v_side: Side,
        only_upper_half: bool,
    ) -> Result<Vec<Vec<Vec3>>> { panic!("not supported in this build (Molding)") }

    /// The point at `uv` (`EvaluatePoint`).
    ///
    /// # Errors
    ///
    /// Those of [`Self::evaluate`].
    pub fn evaluate_point(&self, k: &Kernel, uv: Point2) -> Result<Point3> { panic!("not supported in this build (Molding)") }

    /// The unit normal at `uv` (`EvaluateNormal`): `Du x Dv`, unitized.
    ///
    /// # Errors
    ///
    /// Those of [`Self::evaluate`]; [`SolidError::InvalidInput`] for a zero-length
    /// normal (`Unitize`'s status).
    pub fn evaluate_normal(
        &self,
        k: &Kernel,
        uv: Point2,
        u_side: Side,
        v_side: Side,
    ) -> Result<Vec3> { panic!("not supported in this build (Molding)") }

    // ---- inversion ------------------------------------------------------------------

    /// The parameter of `point_on_surf` in `anal_domain` and its location
    /// (`STEPInversion`): the point is mapped back through the volume, then through
    /// the base surface.
    ///
    /// # Errors
    ///
    /// `SM_ERR` when the volume finds no inverse; the volume inversions' failures
    /// ([`Volume::inv_evaluate_point`], [`Volume::inv_map_point`]); those of the base
    /// surface's inversion.
    pub fn step_inversion(
        &self,
        k: &Kernel,
        anal_domain: &Extent2d,
        point_on_surf: Point3,
        distance_tolerance: f64,
    ) -> Result<(Point2, LocationType)> { panic!("not supported in this build (Molding)") }

    // ---- edits ----------------------------------------------------------------------

    /// Reverses the base surface's parameterisation in `param`'s direction
    /// (`Reverse`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when this object does not own the surface; those of the base
    /// surface's `Reverse`.
    pub fn reverse(&mut self, k: &Kernel, param: SurfParamType) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Swaps the base surface's `u` and `v` directions (`SwapUV`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when this object does not own the surface; those of the base
    /// surface's `SwapUV`.
    pub fn swap_uv(&mut self, k: &Kernel) -> Result<()> {
        // check input - Can not swap UV on an unowned surface
        self.owned_surface_mut()?.swap_uv(k)
    }

    /// The base surface, for an edit of it this object makes (`SM_ERR` when this
    /// object does not own it). `Surface::swap_uv_notifying` notifies this object
    /// around the base surface's swap, as upstream `SwapUV` does.
    ///
    /// # Errors
    ///
    /// `SM_ERR` when this object does not own the surface.
    pub(crate) fn owned_surface_mut(&mut self) -> Result<&mut Surface> {
        self.require_owned_surface()?;
        Ok(&mut self.surface)
    }

    /// Trims the base surface to `trim_domain` when possible (`TrimWithDomain`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when this object does not own the surface; those of the base
    /// surface's `TrimWithDomain`.
    pub fn trim_with_domain(&mut self, k: &Kernel, trim_domain: &mut Extent2d) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// `SM_ERR` unless this object owns its base surface.
    fn require_owned_surface(&self) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Scales (optional) then rotates and moves the surface (`Transform`): the
    /// compounding volume is transformed.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::transform`].
    pub fn transform(&mut self, rotate_n_move: &Axis2Placement, scale: Option<Vec3>) -> Result<()> {
        self.transform_at_depth(rotate_n_move, scale, 0, &mut |_| Ok(()))
    }

    /// [`SrfInVolume::transform`] at geometry depth `depth`, with this surface's
    /// `SM_NO_PRE_EDIT` and `SM_NO_POST_EDIT` notifications sent through `notify`.
    pub(crate) fn transform_at_depth(
        &mut self,
        rotate_n_move: &Axis2Placement,
        scale: Option<Vec3>,
        depth: usize,
        notify: &mut EditNotify<'_>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The two halves of the surface split at `param` in `surf_param`'s direction
    /// (`SplitAt`): each half is a new surface in (a copy of) the same volume.
    ///
    /// # Errors
    ///
    /// Those of the base surface's split.
    pub fn split_at(
        &self,
        k: &Kernel,
        param: f64,
        surf_param: SurfParamType,
    ) -> Result<(Self, Self)> { panic!("not supported in this build (Molding)") }

    // ---- database -------------------------------------------------------------------

    /// Reads a surface in a volume from `db` (`ReadFromDB`).
    ///
    /// # Errors
    ///
    /// Those of the base surface's reader and of [`Volume::read_from_db`];
    /// [`SolidError::InvalidInput`] for
    /// a header whose extraction was skipped or objects nested too deeply.
    pub fn read_from_db(k: &Kernel, db: &mut DatabaseReader, version: u64) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// `WriteToDB`, the record [`SrfInVolume::read_from_db`] reads: the base
    /// surface's type header and record, the parameter space flag (as text in either
    /// file type, as upstream writes and reads it), then the volume's type header and
    /// record, as a surface nested `depth` levels deep.
    ///
    /// # Errors
    ///
    /// Those of [`write_surface_at`] for the base surface and of
    /// [`Volume::write_to_db`].
    pub fn write_to_db(&self, db: &mut DatabaseWriter, version: u64, depth: usize) -> Result<()> { panic!("not supported in this build (Molding)") }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::plane::Plane;
    use crate::surface::twist_volume::TwistVolume;

    #[test]
    fn ssi_derivative_order_bitwise_equality() {
        let k = Kernel::default();
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::Z);
        let volume = TwistVolume::create(Vec3::ZERO, Vec3::Z, Vec3::X, 4.0, 1e-3);
        let surface = SrfInVolume::new(&k, Surface::from(plane), true, volume, 0, 3).unwrap();
        for u in [0.0, 0.3, 0.75, 1.0] {
            for v in [0.0, 0.7, 1.0] {
                for side in [Side::Left, Side::Right] {
                    let flags = EvaluateFlags {
                        u_side: side,
                        v_side: side,
                        only_upper_half: true,
                        non_zero_tangents: true,
                    };
                    let uv = Point2::new(u, v);
                    let a = surface.evaluate(&k, uv, 1, 1, flags).unwrap();
                    let b = surface.evaluate(&k, uv, 2, 2, flags).unwrap();
                    for (i, j) in [(0, 0), (1, 0), (0, 1)] {
                        let a = a[i][j];
                        let b = b[i][j];
                        assert_eq!(
                            [a.x.to_bits(), a.y.to_bits(), a.z.to_bits()],
                            [b.x.to_bits(), b.y.to_bits(), b.z.to_bits()],
                            "surface in volume uv={uv:?}, entry=({i},{j})"
                        );
                    }
                }
            }
        }
    }

    /// `Evaluate(uv, 0, 0, .., bOnlyUpperHalf = FALSE)` runs the second-derivative
    /// branch, writes `Duv` past the requested matrix (skipped here) and succeeds.
    #[test]
    fn point_evaluation_without_upper_half_succeeds() {
        let k = &Kernel::default();
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::new(0.0, 0.0, 1.0));
        let volume = TwistVolume::create(
            Vec3::ZERO,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            4.0,
            1e-3,
        );
        let siv =
            SrfInVolume::new(&Kernel::default(), Surface::from(plane), true, volume, 0, 3).unwrap();
        let uv = Point2::new(0.3, 0.7);
        let flags = EvaluateFlags {
            only_upper_half: false,
            ..EvaluateFlags::default()
        };
        let d = siv.evaluate(k, uv, 0, 0, flags).unwrap();
        let p = siv.evaluate_point(k, uv).unwrap();
        assert_eq!(d.first().and_then(|r| r.first()).copied(), Some(p));
    }

    /// `SmSrfInVolume::ConvertUVFromSTEPToNURBS` / `ConvertUVFromNURBSToSTEP`
    /// (`SmSrfInVolume.h`) forward to the base surface: through the `Surface`
    /// dispatch, a surface in volume over a cone converts as the cone does, not as the
    /// identity.
    #[test]
    fn surface_dispatch_converts_uv_like_the_base_surface() {
        let k = &Kernel::default();
        let cone = crate::surface::cone::Cone::create_canonical(
            k,
            &Axis2Placement::IDENTITY,
            2.0,
            1.0,
            3.0,
            false,
            false,
        )
        .unwrap();
        let base = Surface::from(cone);
        let volume = TwistVolume::create(
            Vec3::ZERO,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            4.0,
            1e-3,
        );
        let siv = Surface::from(SrfInVolume::new(k, base.clone(), true, volume, 0, 3).unwrap());
        let uv = Point2::new(1.1, 0.4);
        let to_nurbs = base.convert_uv_from_step_to_nurbs(k, uv).unwrap();
        assert_ne!(to_nurbs, uv);
        assert_eq!(siv.convert_uv_from_step_to_nurbs(k, uv).unwrap(), to_nurbs);
        let to_step = base.convert_uv_from_nurbs_to_step(k, uv).unwrap();
        assert_ne!(to_step, uv);
        assert_eq!(siv.convert_uv_from_nurbs_to_step(k, uv).unwrap(), to_step);
    }
}
