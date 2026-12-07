// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The second half of the volume base class `SmVolume`: compound domain checks of
//! lines and boxes, bounding boxes through the orient and next maps, compound point
//! evaluation, the inverse point solvers and the polymorphic database reader.
//!
//! Upstream: `source/SMLib/src/SmVolume.cpp`, `source/SMLib/inc/SmVolume.h`.
//!
//! | Rust                                         | Upstream                                  |
//! |----------------------------------------------|-------------------------------------------|
//! | [`Volume::is_point_in_param_domain`]         | `IsPointInParamDomain`                    |
//! | [`Volume::is_line_in_in_space_domain`]       | `IsLineInInSpaceDomain`                   |
//! | [`Volume::is_box_in_param_domain`]           | `IsBoxInParamDomain`                      |
//! | [`Volume::is_pseudo_box_in_in_space_domain`] | `IsPseudoBoxInInSpaceDomain`              |
//! | [`Volume::evaluate_bounding_box`]            | `EvaluateBoundingBox`                     |
//! | [`Volume::map_pseudo_box`]                   | `MapPseudoBox`                            |
//! | [`Volume::evaluate_point`]                   | `EvaluatePoint`                           |
//! | [`Volume::evaluate_1st_derivatives`]         | `Evaluate1stDerivatives`                  |
//! | [`Volume::inv_evaluate_point`]               | `InvEvaluatePoint`                        |
//! | [`Volume::inv_map_point`]                    | `InvMapPoint`                             |
//! | [`Volume::global_point_solve`]               | `GlobalPointSolve`                        |
//! | [`Volume::has_discontinuities`]              | `HasDiscontinuities`                      |
//! | [`Volume::evaluate_bounding_box_simple`]     | `EvaluateBoundingBoxSimple` (virtual)     |
//! | [`Volume::evaluate_pseudo_box_simple`]       | `EvaluatePseudoBoxSimple`                 |
//! | [`Volume::inv_evaluate_point_simple`]        | `InvEvaluatePointSimple`                  |
//! | [`Volume::global_point_solve_simple`]        | `GlobalPointSolveSimple` (virtual)        |
//! | [`Volume::local_point_solve_simple`]         | `LocalPointSolveSimple` (virtual)         |
//! | [`Volume::read_from_db`]                     | `ReadFromDB` (static, by type)            |
//! | [`Volume::read_base_from_db`]                | `ReadFromDB(SmVolume_TYPE, ..)` (base data of an existing volume) |
//! | [`Volume::write_to_db`]                      | `WriteToDB` of the volume kinds and `SmVolume::WriteToDB` (the base data) |
//!
//! Deviations:
//! - **Out-params** become return values ([`InvPoints`], tuples) or `Option<&mut _>`
//!   outputs where upstream reads the outputs' previous state (the boxes). Upstream's
//!   copies for aliased inputs and outputs are not needed: Rust borrows cannot alias.
//!   On an error the partial outputs upstream may leave are not returned.
//! - **Ignored statuses.** Where upstream ignores a status (`EvaluatePoint` in the
//!   box samplers and gap loops, `Evaluate1stDerivatives` for the box bases, the
//!   steps of `MapPseudoBox`, the nested reads of `ReadFromDB`, ...) the port does
//!   too: the value keeps what it held (a fresh `SmPoint3d` is [`Vec3::UNDEF`]),
//!   except that a failed `EvaluatePoint` of a twist, an unbend or a bend with
//!   next maps leaves that map's own image, which its `Evaluate` override writes
//!   before compounding.
//!   [`SolidError::Unported`] always propagates.
//! - **Undefined behaviour** upstream is [`SolidError::Unsupported`] here, which no
//!   caller ignores: a transform's `EvaluateBoundingBoxSimple` reached without a
//!   parameter pseudo box, a twist's with an unbounded box and no box output (both
//!   dereference null; see their units), and in `ReadFromDB` a top-level or
//!   next-map `SmVolume_TYPE` (null volume), an unreadable map type after a "has
//!   map" flag (uninitialised type), an orient map whose read fails or that is not a
//!   transform (null or mistyped `SmTransform`).
//! - **Solution objects.** The solvers take the volume's handle `this` (any
//!   [`SolutionObject`]); the inverse point maps, which drop the solutions, use a
//!   private handle.
//! - **Recursion.** The next-map chain is walked recursively as upstream (one level
//!   per map; chains are built by the caller). `ReadFromDB` recursion is input
//!   driven and bounded by [`DatabaseReader::enter_nested`] (32 levels); past the
//!   bound the read fails with [`SolidError::InvalidInput`], which the nested reads
//!   whose statuses upstream ignores propagate rather than drop. `WriteToDB` counts
//!   the same levels: a volume or an orient map the reader would read past
//!   [`MAX_READ_NESTING`] is refused with [`SolidError::InvalidInput`].
//! - **Writing what cannot be read.** `ReadFromDB` refuses a plain `SmVolume` and a
//!   B-spline volume, so their records are refused when written, with the reader's
//!   errors: a plain volume is [`SolidError::Unsupported`], a B-spline volume `SM_ERR`.
//!   An orient map is read back as its transform alone, so it is written as a
//!   transform without maps of its own.
//! - **Contexts** and `bCalcGeometric` (unused by the ported simple maps) are dropped.

use crate::error::surface::SurfaceFailure;
use crate::error::{ignore_status, ignored, Failure, Result, SolidError};
use crate::geom::extent1d::{Extent1d, ExtentNd};
use crate::geom::extent3d::Extent3d;
use crate::geom::geom_utility::p2::ContinuityType;
use crate::geom::local_solve_nd::{BoundaryHandler, LocalSolveNd};
use crate::geom::pseudo_box::PseudoBox;
use crate::geom::solution_array::{
    ObjectKind, Solution, SolutionArray, SolutionObject, SolutionType,
};
use crate::geom::transform::Transform;
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::{EFF_ZERO, EFF_ZERO_SQRT};
use crate::surface::b_spline_volume::BSplineVolume;
use crate::surface::bend_volume::BendVolume;
use crate::surface::twist_volume::TwistVolume;
use crate::surface::unbend_volume::UnbendVolume;
use crate::topology::database_io::{
    DatabaseReader, DatabaseWriter, FileType, InputStream, MAX_READ_NESTING, NESTING_LIMIT_REASON,
};

use super::p1::{
    Discontinuities3d, EvalOptions, FindPvIntersect, Volume, VolumeKind, BEND_VOLUME_TYPE,
    B_SPLINE_VOLUME_TYPE, TRANSFORM_TYPE, TWIST_VOLUME_TYPE, UNBEND_VOLUME_TYPE, VOLUME_TYPE,
};

const OP_BOX: &str = "surface::volume::p2::Volume::evaluate_bounding_box";
const OP_MAP_BOX: &str = "surface::volume::p2::Volume::map_pseudo_box";
const OP_INV: &str = "surface::volume::p2::Volume::inv_evaluate_point";
const OP_READ: &str = "surface::volume::p2::Volume::read_from_db";
const OP_WRITE: &str = "surface::volume::p2::Volume::write_to_db";

/// The ASCII label after the next-map flag (`SmVolume::WriteToDB`).
const NEXT_MAP_LABEL: &str = " : 1 = with NextMap, 0 = without \n";
/// The ASCII label after the orient-map flag (`SmVolume::WriteToDB`).
const ORIENT_MAP_LABEL: &str = " : 1 = with OrientMap, 0 = without \n";

/// Samples per box edge and per face iso line of the box samplers (`lSmpCnt`).
const SAMPLE_COUNT: usize = 5;

/// The edges of the box samplers as corner index pairs, over the corner order
/// `000 010 100 110 001 011 101 111`.
const SAMPLE_EDGES: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
];

/// The faces of the box samplers as two corner index pairs (`i0 i1`, `j0 j1`).
const SAMPLE_FACES: [[usize; 4]; 6] = [
    [0, 1, 2, 3],
    [4, 5, 6, 7],
    [0, 4, 1, 5],
    [2, 6, 3, 7],
    [0, 4, 2, 6],
    [1, 5, 3, 7],
];

/// The result of an inverse point map (`InvEvaluatePoint`, `InvMapPoint`): the
/// success flag, the found points and their gaps (the distance from the target to
/// each point's image).
#[derive(Debug, Clone, PartialEq)]
pub struct InvPoints {
    /// `rbSuccess`.
    pub success: bool,
    /// The parameter-space (`InvEvaluatePoint`) or in-space (`InvMapPoint`) points.
    pub points: Vec<Point3>,
    /// `rdGaps`, one per point.
    pub gaps: Vec<f64>,
}

/// The solution handle of the inverse point maps, whose solutions never leave them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct NoHandle;

impl SolutionObject for NoHandle {
    fn kind(&self) -> ObjectKind {
        ObjectKind::Volume
    }
}

/// A simple transform volume (the orient maps are simple `SmTransform`s).
const fn simple(t: &Transform) -> Volume {
    Volume::new(VolumeKind::Transform(*t))
}

/// `EvaluatePointSimple` of a simple transform.
fn transform_point(t: &Transform, p: Point3) -> Result<Point3> {
    simple(t).evaluate_point_simple(p)
}

/// `a * p + (1 - a) * q` as upstream writes it.
fn blend(a: f64, p: Point3, q: Point3) -> Point3 {
    a * p + (1.0 - a) * q
}

/// `b.x * dx + b.y * dy + b.z * dz` (a basis vector mapped by the first partials).
fn project_basis(b: Vec3, dx: Vec3, dy: Vec3, dz: Vec3) -> Vec3 {
    b.x * dx + b.y * dy + b.z * dz
}

/// Optional box outputs of the samplers.
struct BoxOuts<'a> {
    proj_box: Option<&'a mut Extent3d>,
    proj_pseudo_box: Option<&'a mut PseudoBox>,
}

impl BoxOuts<'_> {
    fn add(&mut self, p: Point3) { panic!("not supported in this build (Molding)") }

    fn set_unbounded(&mut self) { panic!("not supported in this build (Molding)") }
}

impl Volume {
    // ---- domains --------------------------------------------------------------------

    /// Whether the parameter point lies in the natural parameter domain and, with
    /// `with_compounding`, its image in every next map's domain
    /// (`IsPointInParamDomain`). Upstream maps the point with the compounding
    /// `EvaluatePoint` (to the last out-space) before asking the next map; kept.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind.
    pub fn is_point_in_param_domain(
        &self,
        param_point: Point3,
        with_compounding: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether the in-space segment maps through the inverse orient map to a
    /// parameter segment in the domain (`IsLineInInSpaceDomain`), with that
    /// segment's ends.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::is_line_in_param_domain`].
    pub fn is_line_in_in_space_domain(
        &self,
        k: &Kernel,
        start: Point3,
        end: Point3,
        with_compounding: bool,
    ) -> Result<(bool, Point3, Point3)> { panic!("not supported in this build (Molding)") }

    /// Whether every edge of the parameter box lies in the domain
    /// (`IsBoxInParamDomain`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::is_line_in_param_domain`].
    pub fn is_box_in_param_domain(
        &self,
        k: &Kernel,
        param_box: &Extent3d,
        with_compounding: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// Whether every edge of the in-space pseudo box maps into the domain
    /// (`IsPseudoBoxInInSpaceDomain`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::is_line_in_in_space_domain`].
    pub fn is_pseudo_box_in_in_space_domain(
        &self,
        k: &Kernel,
        in_space_pseudo_box: &PseudoBox,
        with_compounding: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- bounding boxes -------------------------------------------------------------

    /// The in-space and out-space boxes of the parameter box (`EvaluateBoundingBox`):
    /// the requested outputs among `out_box` / `out_pseudo_box` (the last out-space
    /// with `with_compounding`, else the first) and `in_box` / `in_pseudo_box`.
    /// `param_pseudo_box` orients the output pseudo boxes. Nothing happens without an
    /// output.
    ///
    /// # Errors
    ///
    /// `SM_ERR` when the box is not in the parameter domain
    /// ([`Volume::is_box_in_param_domain`]); the failures of the simple maps' box
    /// mappings and of [`Volume::map_pseudo_box`].
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_bounding_box(
        &self,
        k: &Kernel,
        param_box: &Extent3d,
        param_pseudo_box: Option<&PseudoBox>,
        mut out_box: Option<&mut Extent3d>,
        out_pseudo_box: Option<&mut PseudoBox>,
        in_box: Option<&mut Extent3d>,
        in_pseudo_box: Option<&mut PseudoBox>,
        with_compounding: bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The in-space pseudo box of `param_box` without an orient map (the branch of
    /// `EvaluateBoundingBox` building `pInSpacePseudoBox`).
    fn param_pseudo_box_in_space(
        param_box: &Extent3d,
        param_pseudo_box: Option<&PseudoBox>,
        ipb: &mut PseudoBox,
    ) { panic!("not supported in this build (Molding)") }

    /// The out-space boxes of the in-space pseudo box (`MapPseudoBox`): mapped
    /// through the inverse orient map, the simple map and the orient map, then (with
    /// `with_compounding`) through the next maps. With `trim_to_legal_param_space`
    /// the parameter boxes are trimmed to the natural domain; otherwise a box not
    /// mapping inside it is an error. Upstream ignores the steps' statuses.
    ///
    /// # Errors
    ///
    /// `SM_ERR` for a box outside the domain (without trimming);
    /// [`SolidError::Unsupported`] for the undefined cases (module docs);
    /// [`SolidError::Unported`] from an unported kind.
    pub fn map_pseudo_box(
        &self,
        k: &Kernel,
        in_space_pseudo_box: &PseudoBox,
        mut out_box: Option<&mut Extent3d>,
        out_pseudo_box: Option<&mut PseudoBox>,
        with_compounding: bool,
        trim_to_legal_param_space: bool,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The projection-space boxes of the parameter box (`EvaluateBoundingBoxSimple`,
    /// virtual): a transform maps it exactly (sampling the compound map at the
    /// corners for an unaligned pseudo box), a B-spline volume boxes its control
    /// points, a twist sweeps its corners; the base class samples the compound map
    /// (`EvaluatePoint`) at the corners, 5 points per edge and 5 x 5 per face, and
    /// orients the pseudo box by the mapped basis at the box centre.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unsupported`] where upstream dereferences null: a transform
    /// without `param_pseudo_box`, a twist with an unbounded box and no
    /// `proj_box`. The derived classes' failures (see
    /// [`Transform::evaluate_bounding_box_simple`],
    /// [`BSplineVolume::evaluate_bounding_box_simple`],
    /// [`TwistVolume::evaluate_bounding_box_simple`],
    /// [`UnbendVolume::evaluate_bounding_box_simple`]; a bend's analytic box cannot
    /// fail), including [`SolidError::Unported`] from an unbend's edge boxes.
    pub fn evaluate_bounding_box_simple(
        &self,
        k: &Kernel,
        param_box: &Extent3d,
        param_pseudo_box: Option<&PseudoBox>,
        proj_box: Option<&mut Extent3d>,
        proj_pseudo_box: Option<&mut PseudoBox>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// The projection-space boxes of the parameter pseudo box
    /// (`EvaluatePseudoBoxSimple`, not overridden): the base sampler of
    /// [`Volume::evaluate_bounding_box_simple`] over the pseudo box, its basis mapped
    /// to orient the output pseudo box.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind (the statuses of the
    /// evaluations are ignored).
    pub fn evaluate_pseudo_box_simple(
        &self,
        param_pseudo_box: &PseudoBox,
        proj_box: Option<&mut Extent3d>,
        proj_pseudo_box: Option<&mut PseudoBox>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Orients the output pseudo box of the samplers: the parameter `basis` (else
    /// the axes) mapped by the compound first partials at `centre`, unitized, and
    /// "inside out" intervals.
    fn orient_sample_pseudo_box(
        &self,
        centre: Point3,
        basis: Option<[Vec3; 3]>,
        proj_point: &mut Point3,
        outs: &mut BoxOuts<'_>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// Adds the compound images of the corners, edge samples and face samples of
    /// the box with `corners` (order `000 010 100 110 001 011 101 111` for an
    /// [`Extent3d`]) to the outputs.
    fn sample_box(
        &self,
        corners: [Point3; 8],
        proj_point: &mut Point3,
        outs: &mut BoxOuts<'_>,
    ) -> Result<()> { panic!("not supported in this build (Molding)") }

    // ---- compound evaluation --------------------------------------------------------

    /// The out-space image of the parameter point (`EvaluatePoint`): position only,
    /// through the next maps with `with_compounding`.
    ///
    /// # Errors
    ///
    /// Those of [`Volume::evaluate`].
    pub fn evaluate_point(&self, param_point: Point3, with_compounding: bool) -> Result<Point3> { panic!("not supported in this build (Molding)") }

    /// The point `EvaluatePoint` writes when its caller ignores the status: the image
    /// on success; on failure nothing (`None`), except that a twist's, an unbend's or a
    /// bend's `Evaluate` override writes its own (first out-space) image before its next map
    /// fails.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind.
    fn evaluate_point_written(
        &self,
        param_point: Point3,
        with_compounding: bool,
    ) -> Result<Option<Point3>> { panic!("not supported in this build (Molding)") }

    /// Out-space position and first partials `[P, Du, Dv, Dw]` of the parameter
    /// point (`Evaluate1stDerivatives`).
    ///
    /// # Errors
    ///
    /// Those of [`Volume::evaluate`].
    pub fn evaluate_1st_derivatives(
        &self,
        param_point: Point3,
        from_left: [bool; 3],
        non_zero_tangents: bool,
        with_compounding: bool,
    ) -> Result<[Vec3; 4]> { panic!("not supported in this build (Molding)") }

    /// Whether this map or a compounded one has internal discontinuities
    /// (`HasDiscontinuities`). With `disconts` the details are written there: this
    /// map's, made "unaligned" (keeping the lower minimum continuity) when a next map
    /// has discontinuities.
    ///
    /// `calc_geometric` (upstream `bCalcGeometric`) is passed to the simple map and
    /// down the chain (without `disconts` the next maps get `false`, as upstream).
    ///
    /// # Errors
    ///
    /// [`SolidError::Unported`] from an unported kind.
    pub fn has_discontinuities(
        &self,
        k: &Kernel,
        mut disconts: Option<&mut Discontinuities3d>,
        calc_geometric: bool,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    // ---- inverse point solving ------------------------------------------------------

    /// The parameter points mapping to the out-space point (`InvEvaluatePoint`):
    /// with `with_compounding` the point is first mapped back through the next maps
    /// ([`Volume::inv_map_point`], from the image of `param_guess` and inside the
    /// image of `param_domain`), then through the inverse orient map and
    /// [`Volume::inv_evaluate_point_simple`]. The gaps are the distances from the
    /// target to the points' images. `success` is `true` on return, as upstream.
    ///
    /// # Errors
    ///
    /// The failures of the inversions; [`SolidError::Unported`] from an unported
    /// kind.
    pub fn inv_evaluate_point(
        &self,
        k: &Kernel,
        out_point: Point3,
        param_guess: Option<Point3>,
        param_domain: Option<&Extent3d>,
        with_compounding: bool,
    ) -> Result<InvPoints> { panic!("not supported in this build (Molding)") }

    /// The in-space points mapping to the out-space point (`InvMapPoint`): with
    /// `with_compounding` mapped back through the next maps first, then through the
    /// inverse orient map, [`Volume::inv_evaluate_point_simple`] and the orient map.
    /// `in_guess` and `in_domain` (an in-space pseudo box) guide the search.
    /// `success` is `true` on return, as upstream.
    ///
    /// # Errors
    ///
    /// The failures of the inversions; [`SolidError::Unported`] from an unported
    /// kind.
    pub fn inv_map_point(
        &self,
        k: &Kernel,
        out_point: Point3,
        in_guess: Option<Point3>,
        in_domain: Option<&PseudoBox>,
        with_compounding: bool,
    ) -> Result<InvPoints> { panic!("not supported in this build (Molding)") }

    /// The parameter-space solutions of the out-space point without a guess
    /// (`GlobalPointSolve`): mapped back through the next maps (inside the image of
    /// `param_domain`) and the inverse orient map, then solved by
    /// [`Volume::global_point_solve_simple`] for each first out-space point. Returns
    /// the last solve's found flag and all solutions (object `this`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` when the next maps cannot map the point back; the solvers' failures;
    /// [`SolidError::Unported`] from an unported kind.
    pub fn global_point_solve<O: SolutionObject>(
        &self,
        k: &Kernel,
        out_point: Point3,
        param_domain: Option<&Extent3d>,
        with_compounding: bool,
        this: O,
    ) -> Result<(bool, SolutionArray<O>)> { panic!("not supported in this build (Molding)") }

    /// The parameter points mapping to the projection-space point
    /// (`InvEvaluatePointSimple`): [`Volume::local_point_solve_simple`] from the
    /// guess, else (or when that fails) [`Volume::global_point_solve_simple`].
    /// Returns the success flag, the points and their gaps (the solution values);
    /// a failed local solve forces the flag to `false` even when the global solve
    /// succeeds, as upstream.
    ///
    /// # Errors
    ///
    /// The global solve's failure; [`SolidError::Unported`] from an unported kind.
    pub fn inv_evaluate_point_simple(
        &self,
        proj_point: Point3,
        param_guess: Option<Point3>,
        param_domain: Option<&Extent3d>,
    ) -> Result<(bool, Vec<Point3>, Vec<f64>)> { panic!("not supported in this build (Molding)") }

    /// The parameter-space solutions of the projection-space point without a guess
    /// (`GlobalPointSolveSimple`, virtual), written to `solutions`; returns
    /// `rbFoundAnswer`. A transform inverts its matrix, a twist its rotation; the
    /// base class runs [`Volume::local_point_solve_simple`] from every
    /// [`Volume::inv_evaluate_guess_point_simple`] guess (none when that fails).
    ///
    /// # Errors
    ///
    /// A singular transform's `SM_ERR`; the local solves' failures (a bend's
    /// solves cannot fail).
    pub fn global_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        solutions: &mut SolutionArray<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// The parameter-space solution of the projection-space point from the guess
    /// (`LocalPointSolveSimple`, virtual), written to `solution`; returns
    /// `rbFoundAnswer`. The base class runs a Newton solve of
    /// [`FindPvIntersect`] (tolerance `SM_EFF_ZERO^2`, clamped to `param_domain` or
    /// the natural domain, three boundary hits, acceptable accuracy
    /// `100 SM_EFF_ZERO_SQRT`); its solution value is the distance from the target
    /// to the compound image of the found point.
    ///
    /// # Errors
    ///
    /// The solver's and the evaluation's failures; a singular transform's `SM_ERR`
    /// (a bend's solves cannot fail).
    pub fn local_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        param_guess: Point3,
        solution: &mut Solution<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// `SmVolume::LocalPointSolveSimple`.
    fn base_local_point_solve_simple<O: SolutionObject>(
        &self,
        proj_point: Point3,
        param_guess: Point3,
        solution: &mut Solution<O>,
        param_domain: Option<&Extent3d>,
        this: O,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }

    /// The inverse orient map when there is an orient map (upstream tests
    /// `m_pOrientMap` and uses `m_pInvOrientMap`).
    fn orient_inv(&self) -> Result<Option<&Transform>> { panic!("not supported in this build (Molding)") }

    // ---- persistence ----------------------------------------------------------------

    /// Reads a volume of type `volume_type` from a database stream (`ReadFromDB`):
    /// the derived class reads its data and then the base data
    /// ([`Volume::read_base_from_db`]).
    ///
    /// # Errors
    ///
    /// `SM_ERR` for an unknown type and a B-spline volume (not readable in
    /// upstream's build); the derived readers' failures; [`SolidError::Unsupported`]
    /// for `SmVolume_TYPE` (upstream fills a null volume) and the undefined base
    /// reads; [`SolidError::InvalidInput`] past the nesting bound.
    pub fn read_from_db(volume_type: i64, db: &mut DatabaseReader, version: u64) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The type switch of `ReadFromDB`.
    fn read_dispatch(volume_type: i64, db: &mut DatabaseReader, version: u64) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// Reads the base-class data into this (derived) volume
    /// (`ReadFromDB(SmVolume_TYPE, ..)`): the next-map flag and next map (owned,
    /// owner flag 1), then the orient-map flag and orient map (whose inverse is
    /// rebuilt). Upstream ignores the nested reads' statuses: a next map that fails
    /// to read is left out.
    ///
    /// # Errors
    ///
    /// A failed binary flag read; [`SolidError::Unsupported`] for the undefined
    /// cases (module docs); [`SolidError::Unported`] from an unported kind.
    pub fn read_base_from_db(&mut self, db: &mut DatabaseReader, version: u64) -> Result<()> { panic!("not supported in this build (Molding)") }

    /// `WriteToDB` of this volume's kind, the record [`Volume::read_from_db`] reads:
    /// the kind's own data, then the base data (the next-map flag and next map, the
    /// orient-map flag and orient map, each map with its type header), as a volume
    /// nested `depth` levels deep. No volume record depends on the database version.
    ///
    /// # Errors
    ///
    /// [`SolidError::Unsupported`] for a plain volume and `SM_ERR` for a B-spline
    /// volume (the module docs); [`SolidError::InvalidInput`] for a volume or an
    /// orient map the reader would read past [`MAX_READ_NESTING`].
    pub fn write_to_db(&self, db: &mut DatabaseWriter, depth: usize) -> Result<()> { panic!("not supported in this build (Molding)") }
}

/// [`SolidError::Unsupported`] marking undefined behaviour upstream in the reader.
const fn unsupported(reason: &'static str) -> SolidError {
    SolidError::Unsupported {
        operation: OP_READ,
        reason,
    }
}

/// The result of a read whose status upstream ignores: `None` on failure, but
/// [`SolidError::Unported`], the undefined cases ([`SolidError::Unsupported`]) and
/// the nesting bound of [`DatabaseReader::enter_nested`] (not upstream: swallowing
/// it would return a shorter chain instead of an error) propagate.
pub(crate) fn ignore_read<T>(r: Result<T>) -> Result<Option<T>> { panic!("not supported in this build (Molding)") }

/// The status of a call upstream ignores, except that [`SolidError::Unported`] and
/// the undefined cases ([`SolidError::Unsupported`]) propagate.
fn ignore_defined(r: Result<()>) -> Result<()> {
    ignore_read(r).map(|_| ())
}

/// [`SolidError::Unsupported`] for a box mapping upstream reaches through a null
/// pointer.
const fn undefined_box(reason: &'static str) -> SolidError {
    SolidError::Unsupported {
        operation: OP_BOX,
        reason,
    }
}

/// A `SmBoolean` flag: `>>` then `GoToNextLine` in ASCII (an extraction that cannot
/// start leaves `FALSE`), `ReadBoolean` in binary.
fn read_flag(db: &mut DatabaseReader) -> Result<i32> { panic!("not supported in this build (Molding)") }

/// A `SmBoolean` flag with its ASCII label (`<< flag << label`), `WriteBoolean` in
/// binary: the write side of [`read_flag`].
fn write_flag(db: &mut DatabaseWriter, flag: i32, label: &str) { panic!("not supported in this build (Molding)") }

/// A map type after a "has map" flag (`ReadType`, status ignored); a type that is
/// never assigned is undefined upstream.
fn read_map_type(db: &mut DatabaseReader) -> Result<i64> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, Clone, Copy, PartialEq)]
    struct Me;

    impl SolutionObject for Me {
        fn kind(&self) -> ObjectKind {
            ObjectKind::Volume
        }
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn close(a: Vec3, b: Vec3) -> bool {
        a.distance(b) < 1e-12
    }

    fn affine(o: Vec3, x: Vec3, y: Vec3, z: Vec3) -> Transform {
        Transform::new(o, x, y, Some(z))
    }

    fn shift(o: Vec3) -> Transform {
        affine(o, Vec3::X, Vec3::Y, Vec3::Z)
    }

    fn scaled() -> Transform {
        affine(
            v(1.0, 2.0, 3.0),
            v(2.0, 0.0, 0.0),
            v(0.0, 3.0, 0.0),
            v(0.0, 0.0, 4.0),
        )
    }

    fn tv(t: Transform) -> Volume {
        Volume::new(VolumeKind::Transform(t))
    }

    fn unit_box() -> Extent3d {
        Extent3d::from_points(v(0.0, 0.0, 0.0), v(1.0, 1.0, 1.0))
    }

    #[test]
    fn evaluate_point_compounds() {
        let vol = Volume::with_maps(
            VolumeKind::Transform(scaled()),
            Some(shift(v(10.0, 0.0, 0.0))),
            Some(tv(shift(v(0.0, 0.0, 5.0)))),
        )
        .unwrap();
        let p = vol.evaluate_point(v(1.0, 1.0, 1.0), true).unwrap();
        let q = vol.evaluate_point(v(1.0, 1.0, 1.0), false).unwrap();
        assert!(close(p - q, v(0.0, 0.0, 5.0)));
        let [p1, du, dv, dw] = vol
            .evaluate_1st_derivatives(v(1.0, 1.0, 1.0), [true; 3], true, true)
            .unwrap();
        assert!(close(p1, p));
        assert!(close(du, v(2.0, 0.0, 0.0)));
        assert!(close(dv, v(0.0, 3.0, 0.0)));
        assert!(close(dw, v(0.0, 0.0, 4.0)));
        // a plain volume cannot evaluate
        assert!(Volume::new(VolumeKind::Base)
            .evaluate_point(v(0.0, 0.0, 0.0), true)
            .is_err());
    }

    #[test]
    fn domain_checks_of_unbounded_maps() {
        let vol = tv(scaled());
        assert!(vol
            .is_point_in_param_domain(v(5.0, 5.0, 5.0), true)
            .unwrap());
        let k = Kernel::default();
        assert!(vol.is_box_in_param_domain(&k, &unit_box(), true).unwrap());
        let (inside, a, b) = vol
            .is_line_in_in_space_domain(&k, v(0.0, 0.0, 0.0), v(1.0, 1.0, 1.0), true)
            .unwrap();
        assert!(inside);
        assert!(close(a, v(0.0, 0.0, 0.0)) && close(b, v(1.0, 1.0, 1.0)));
        let pb = PseudoBox::from_extent3d(&unit_box());
        assert!(vol.is_pseudo_box_in_in_space_domain(&k, &pb, true).unwrap());
    }

    #[test]
    fn bounding_boxes_of_a_transform() {
        let vol = Volume::with_maps(VolumeKind::Transform(scaled()), None, None).unwrap();
        let ppb = PseudoBox::new();
        let mut out = Extent3d::new();
        let mut in_box = Extent3d::new();
        let k = Kernel::default();
        vol.evaluate_bounding_box(
            &k,
            &unit_box(),
            Some(&ppb),
            Some(&mut out),
            None,
            Some(&mut in_box),
            None,
            true,
        )
        .unwrap();
        assert_eq!(in_box, unit_box());
        assert!(out.is_bounded());
        // no outputs - no work
        vol.evaluate_bounding_box(&k, &unit_box(), None, None, None, None, None, true)
            .unwrap();
        // a transform without a parameter pseudo box dereferences null upstream
        assert!(vol
            .evaluate_bounding_box(
                &k,
                &unit_box(),
                None,
                Some(&mut out),
                None,
                None,
                None,
                true
            )
            .is_err());
    }

    #[test]
    fn base_sampler_samples_the_compound_map() {
        let k = &Kernel::default();
        // a plain volume with a transform next map: the sampler's evaluations fail
        // (the plain simple map), so every sample is the undefined point
        let vol = Volume::with_maps(VolumeKind::Base, None, Some(tv(scaled()))).unwrap();
        let mut b = Extent3d::new();
        let mut pb = PseudoBox::new();
        vol.evaluate_bounding_box_simple(k, &unit_box(), None, Some(&mut b), Some(&mut pb))
            .unwrap();
        assert_eq!(b.min(), Vec3::UNDEF);
        // unbounded input boxes give unbounded output boxes
        let mut unb = Extent3d::new();
        unb.set_unbounded();
        vol.evaluate_bounding_box_simple(k, &unb, None, Some(&mut b), None)
            .unwrap();
        assert!(!b.is_bounded());
        // the pseudo-box sampler of a transform volume maps exactly at the corners
        let t = tv(scaled());
        let mut pbox = Extent3d::new();
        t.evaluate_pseudo_box_simple(
            &PseudoBox::from_extent3d(&unit_box()),
            Some(&mut pbox),
            None,
        )
        .unwrap();
        assert!(close(pbox.min(), v(1.0, 2.0, 3.0)));
        assert!(close(pbox.max(), v(3.0, 5.0, 7.0)));
    }

    #[test]
    fn inverse_points_of_transforms() {
        let vol = Volume::with_maps(
            VolumeKind::Transform(scaled()),
            Some(shift(v(10.0, 0.0, 0.0))),
            Some(tv(shift(v(0.0, 0.0, 5.0)))),
        )
        .unwrap();
        let target = vol.evaluate_point(v(0.25, 0.5, 0.75), true).unwrap();
        let k = Kernel::default();
        let r = vol
            .inv_evaluate_point(&k, target, None, None, true)
            .unwrap();
        assert!(r.success);
        assert_eq!(r.points.len(), 1);
        assert!(close(r.points[0], v(0.25, 0.5, 0.75)));
        assert!(r.gaps[0] < 1e-12);
        let m = vol
            .inv_map_point(&k, target, Some(v(0.0, 0.0, 0.0)), None, true)
            .unwrap();
        assert_eq!(m.points.len(), 1);
        let (found, sols) = vol.global_point_solve(&k, target, None, true, Me).unwrap();
        assert!(found);
        assert_eq!(sols.len(), 1);
        // a singular transform fails
        let flat = tv(affine(v(0.0, 0.0, 0.0), Vec3::X, Vec3::Y, Vec3::ZERO));
        assert!(flat
            .inv_evaluate_point(&k, v(1.0, 1.0, 1.0), None, None, true)
            .is_err());
    }

    #[test]
    fn base_solvers_without_an_evaluation() {
        let vol = Volume::new(VolumeKind::Base);
        let mut sols: SolutionArray<Me> = SolutionArray::new();
        // the base guess fails: no guesses, nothing found
        assert!(!vol
            .global_point_solve_simple(v(1.0, 2.0, 3.0), &mut sols, None, Me)
            .unwrap());
        assert!(sols.is_empty());
        let (ok, pts, gaps) = vol
            .inv_evaluate_point_simple(v(1.0, 2.0, 3.0), None, None)
            .unwrap();
        assert!(!ok && pts.is_empty() && gaps.is_empty());
    }

    #[test]
    fn discontinuities_of_chains() {
        let k = &Kernel::default();
        let vol =
            Volume::with_maps(VolumeKind::Transform(scaled()), None, Some(tv(scaled()))).unwrap();
        let mut d = Discontinuities3d::new();
        d.set_unaligned();
        assert!(!vol.has_discontinuities(k, Some(&mut d), true).unwrap());
        assert_eq!(d, Discontinuities3d::new());
        assert!(!vol.has_discontinuities(k, None, true).unwrap());
    }

    fn ascii(s: &str) -> DatabaseReader {
        let mut db = DatabaseReader::new();
        db.open_for_read(s.as_bytes().to_vec(), FileType::Ascii);
        db
    }

    #[test]
    fn reads_chains() {
        let text = format!(
            "1 0 0 0\n0 1 0 0\n0 0 1 0\n1 2 3 1\n1\nObject Type {TRANSFORM_TYPE}\n\
             2 0 0 0\n0 2 0 0\n0 0 2 0\n0 0 0 1\n0\n0\n1\nObject Type {TRANSFORM_TYPE}\n\
             1 0 0 0\n0 1 0 0\n0 0 1 0\n5 0 0 1\n0\n0\n"
        );
        let mut db = ascii(&text);
        let vol = Volume::read_from_db(TRANSFORM_TYPE, &mut db, 30).unwrap();
        assert!(vol.next_map().is_some());
        assert!(vol.orient_map().is_some() && vol.inv_orient_map().is_some());
        // a top-level plain volume has nothing to fill
        let mut db = ascii("0\n0\n");
        assert!(matches!(
            Volume::read_from_db(VOLUME_TYPE, &mut db, 30),
            Err(SolidError::Unsupported { .. })
        ));
        // unknown types and B-spline volumes fail
        assert!(Volume::read_from_db(12345, &mut ascii(""), 30).is_err());
        assert!(Volume::read_from_db(B_SPLINE_VOLUME_TYPE, &mut ascii(""), 30).is_err());
        // a failed next map is left out
        let text = format!(
            "1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n1\nObject Type {B_SPLINE_VOLUME_TYPE}\n0\n"
        );
        let vol = Volume::read_from_db(TRANSFORM_TYPE, &mut ascii(&text), 30).unwrap();
        assert!(vol.next_map().is_none());
    }

    #[test]
    fn reads_unbend_volumes() {
        let text = format!("2.5\n0.01\n0\n1\nObject Type {TRANSFORM_TYPE}\n1 0 0 0\n0 1 0 0\n0 0 1 0\n1 2 3 1\n0\n0\n");
        let vol = Volume::read_from_db(UNBEND_VOLUME_TYPE, &mut ascii(&text), 30).unwrap();
        match vol.kind() {
            VolumeKind::Unbend(u) => {
                assert_eq!(u.unbend_neutral_dist(), 2.5);
                assert_eq!(u.singularity_tol(), 0.01);
            }
            k => panic!("not an unbend: {k:?}"),
        }
        assert!(vol.next_map().is_none());
        assert!(close(vol.orient_origin(), v(1.0, 2.0, 3.0)));
    }

    #[test]
    fn unbend_overrides_are_dispatched() {
        let k = &Kernel::default();
        let vol = UnbendVolume::create(
            v(0.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 0.0),
            2.0,
            0.01,
        );
        // the unbend's solvers invert exactly
        let target = vol.evaluate_point(v(1.5, 0.5, 0.25), true).unwrap();
        let mut sols = SolutionArray::new();
        assert!(vol
            .global_point_solve_simple(target, &mut sols, None, Me)
            .unwrap());
        let p = sols.get(0).unwrap().start.parameters;
        assert!(close(v(p[0], p[1], p[2]), v(1.5, 0.5, 0.25)));
        // its box covers the mapped corners
        let mut b = Extent3d::new();
        vol.evaluate_bounding_box_simple(k, &unit_box(), None, Some(&mut b), None)
            .unwrap();
        assert!(b.contains_point(vol.evaluate_point(v(1.0, 1.0, 1.0), true).unwrap(), 1e-9));
        // a zero-length box edge is refused (upstream reads a null line)
        let flat = Extent3d::from_points(v(0.5, 0.5, 0.5), v(0.5, 1.0, 1.0));
        assert!(vol
            .evaluate_bounding_box_simple(k, &flat, None, Some(&mut b), None)
            .is_err());
    }

    #[test]
    fn unbend_leaves_its_own_image_when_the_next_map_fails() {
        let mut vol = UnbendVolume::create(
            v(0.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 0.0),
            2.0,
            0.01,
        );
        vol.add_next_map(Volume::new(VolumeKind::Base), 2).unwrap();
        let p = v(1.5, 0.5, 0.25);
        assert!(vol.evaluate_point(p, true).is_err());
        let own = vol.evaluate_point(p, false).unwrap();
        assert_eq!(vol.evaluate_point_written(p, true).unwrap(), Some(own));
    }

    #[test]
    fn nesting_bound_is_not_an_ignored_status() {
        // MAX_READ_NESTING + 1 (33) twists chained by next maps, one past the bound;
        // the twist data and base flags are zeros, so a swallowed bound error would
        // leave a stream that still reads as a shorter (32-map) chain
        let max = MAX_READ_NESTING as usize;
        assert_eq!(max, 32);
        let twist = format!("0\n0\n1\nObject Type {TWIST_VOLUME_TYPE}\n");
        let mut text = twist.repeat(max);
        text.push_str("0\n0\n0\n0\n");
        text.push_str(&"0\n".repeat(max));
        assert!(matches!(
            Volume::read_from_db(TWIST_VOLUME_TYPE, &mut ascii(&text), 30),
            Err(SolidError::InvalidInput { reason, .. }) if reason == NESTING_LIMIT_REASON
        ));
        // MAX_READ_NESTING (32) maps read
        let mut text = twist.repeat(max - 1);
        text.push_str("0\n0\n0\n0\n");
        text.push_str(&"0\n".repeat(max - 1));
        let vol = Volume::read_from_db(TWIST_VOLUME_TYPE, &mut ascii(&text), 30).unwrap();
        let mut n = 0;
        let mut p = Some(&vol);
        while let Some(q) = p {
            n += 1;
            p = q.next_map();
        }
        assert_eq!(n, max);
    }

    #[test]
    fn nested_reads_are_bounded() {
        let text = format!("1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n1\nObject Type {TRANSFORM_TYPE}\n")
            .repeat(1000);
        assert!(Volume::read_from_db(TRANSFORM_TYPE, &mut ascii(&text), 30).is_err());
    }
}
