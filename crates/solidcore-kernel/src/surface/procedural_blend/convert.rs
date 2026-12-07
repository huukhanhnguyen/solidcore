// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
// `face_definition` was also rewritten (marked `Not upstream (Molding)`).
//! A procedural blend to its record and back (#2388): [`to_record`] writes the definition
//! and the net as plain data, [`from_record`] makes the blend from it exactly, and
//! [`rebuild`] also re-certifies the net against the definition
//! ([`ProceduralBlend::recertify`]), refusing a net that is off it. This is the record ↔
//! kernel conversion `docs/layers.md` gives `solidcore-ops`: it copies numbers and computes
//! nothing, and moves there when that crate exists.
//!
//! Not upstream. The fork carries a definition through its database only
//! (`SmProceduralBlend::WriteToDB`, [`ProceduralBlend::read_from_db`]).
//!
//! Deviations: none (no upstream counterpart). Recursion: nested supports are walked at
//! most [`BLEND_MAX_DEPTH`] deep, with an explicit depth refused past it.

use super::chamfer::{ChamferDefinition, ChamferSize};
use super::corner::{CornerDefinition, SetbackFill};
use super::exact::{ExactClass, ExactRound};
use super::record::{
    BeadEndRecord, EndOrderRecord, FootBlendRecord, FootRampRecord, MotionRecord,
    SectionBlendRecord, SectionFrameRecord,
};
use super::record::{
    BezierCurveRecord, BlendDefinitionRecord, ChamferKindRecord, ChamferRecord, ChamferSizeRecord,
    ClassInputsRecord, CornerRecord, DraftRecord, EndCornerRecord, ExactClassRecord,
    ExactNetKindRecord, ExactNetRecord, ExactRoundDefinition, ExactRoundRecord, FaceDefinition,
    LeaderMapRecord, MixedCornerRecord, MixedSideRecord, NurbsCurveRecord, NurbsSurfaceRecord,
    OffsetDefinitionRecord, ParameterMapRecord, PlaneRecord, PlaneSupportRecord,
    ProceduralBlendRecord, QuadricKindRecord, QuadricRecord, RadiusRecord, RevolutionRecord,
    SetbackCornerRecord, SetbackRoundRecord, SupportKindRecord, SupportRecord, SweptCornerRecord,
    TightCornerRecord,
};
use super::{BlendDefinitionInput, BlendRef, ProceduralBlend, BLEND_MAX_DEPTH};
use crate::blend::blend_corner::mixed::algebra::{Crv, Side};
use crate::blend::blend_setback::{Face, FaceKind, Round};
use crate::blend::fillet_exact::class::{classify_supports, BlendSpine, ClassInputs};
use crate::blend::fillet_section::section::GnSectionFsg;
use crate::blend::fillet_section::station::as_b_spline;
use crate::error::surface::SurfaceFailure;
use crate::error::{EntityRef, Failure, Result, SolidError, SM_ERR};
use crate::geom::axis2_placement::Axis2Placement;
use crate::geom::vector2d::Point2;
use crate::kernel::Kernel;
use crate::math::Point3;
use crate::nurbs::b_spline_curve::BSplineCurve;
use crate::nurbs::b_spline_surface::BSplineSurface;
use crate::nurbs::b_spline_surface::SurfParamType;
use crate::nurbs::crv_basic::Curve as NurbCurve;
use crate::nurbs::knots::MAX_DEGREE;
use crate::nurbs::math::{CPoint, NOW, NOZ};
use crate::nurbs::srf_basic::Surface as NurbSurface;
use crate::surface::ball_patch::BallPatch;
use crate::surface::implicit::{AnalyticSupport, LeaderMap, SupportKind};
use crate::surface::offset_definition::OffsetDefinition;
use crate::surface::surface::{Surface, SurfaceKind};
use crate::topology::FaceId;

const OP_TO: &str = "surface::procedural_blend::convert::to_record";
const OP_SUPPORT: &str = "surface::procedural_blend::convert::surface_of_support";
const OP_FROM: &str = "surface::procedural_blend::convert::from_record";
const OP_FACE: &str = "surface::procedural_blend::convert::rebuild_for_face";

/// The record of a procedural blend: its definition (supports by value, nested blends as
/// their own records) and its net, every number as the kernel stores it.
///
/// # Errors
///
/// `Unsupported` for a support that is not a NURBS surface (an offset, a curve-bounded or a
/// STEP surface: the definition's stations evaluate those by their own evaluators, which a
/// record does not carry); `SM_ERR` for a curve or surface without NURB data; those of
/// making an analytic support's NURBS form.
pub fn to_record(k: &Kernel, pb: &ProceduralBlend) -> Result<ProceduralBlendRecord> {
    to_record_at(k, pb, 1)
}

fn to_record_at(k: &Kernel, pb: &ProceduralBlend, depth: u32) -> Result<ProceduralBlendRecord> { panic!("not supported in this build (Molding)") }

/// A support's record: a nested blend's own record, or the NURBS form its stations are
/// solved on ([`as_b_spline`]: an analytic support is evaluated as its net), labelled with
/// its analytic kind where reading the record derives that surface back from the form
/// written ([`AnalyticSupport::derive`], then [`AnalyticSupport::build`], as
/// [`exact_from_record`], [`from_record`] and [`corner_from_record`] do), or where the
/// cone or cylinder the surface is places onto that form ([`proved_revolution`]). A circle
/// is its chord and its middle weight, so a span of a few degrees proves by evaluation. A
/// shorter arc fixes its centre only to about the radius over the square of the sweep. The
/// cone or cylinder, when [`proved_revolution`] places it, is written beside the form
/// ([`RevolutionRecord`]). A form that is neither that cone nor proved from its rows goes
/// unlabelled, as a face whose form does not prove its label does
/// (`face_surface::record_face`, owner 22254), and the record reads back.
fn support_record(k: &Kernel, s: &Surface, depth: u32) -> Result<SupportRecord> {
    nurbs_record(k, s, depth, true)
}

/// A corner's net or a draft's source or net: its record with its analytic label as it is,
/// proved or not, since the record requires the label (a swept turn's net is a torus, a
/// drafted plane a plane and a drafted cone a cone: [`CornerRecord::validate`],
/// [`DraftRecord::validate`]).
fn face_record(k: &Kernel, s: &Surface) -> Result<SupportRecord> {
    nurbs_record(k, s, 1, false)
}

/// [`support_record`] (`proved`: a label only where reading derives it back) or
/// [`face_record`].
fn nurbs_record(k: &Kernel, s: &Surface, depth: u32, proved: bool) -> Result<SupportRecord> { panic!("not supported in this build (Molding)") }

/// Whether deriving a plane from `form` already reproduces `plane` bit-for-bit, so storing
/// `plane` beside `form` would be redundant.
fn plane_derives_identically(
    k: &Kernel,
    form: &BSplineSurface,
    plane: &PlaneSupportRecord,
) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// The plane `s` is, as stored. `None` for any other surface.
fn plane_record(s: &Surface) -> Option<PlaneSupportRecord> { panic!("not supported in this build (Molding)") }

/// `form` as the plane `plane` names, when the form lies on it and reproduces its affine
/// parametrisation. `None` when the numbers are not a valid plane placement or disagree with
/// the form.
fn proved_plane(
    k: &Kernel,
    form: &BSplineSurface,
    kind: SupportKindRecord,
    plane: &PlaneSupportRecord,
) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

/// The cone or cylinder `s` is, as stored. `None` for any other surface.
fn revolution_record(s: &Surface) -> Option<RevolutionRecord> { panic!("not supported in this build (Molding)") }

/// `form` as the cone or cylinder `revolution` names, when the form lies on it and those
/// numbers place a cone on the form. `None` when the numbers are not a placement or the
/// form does not lie on that cone. The caller then derives the label from the form.
fn proved_revolution(
    k: &Kernel,
    form: &BSplineSurface,
    kind: SupportKindRecord,
    revolution: &RevolutionRecord,
) -> Result<Option<Surface>> { panic!("not supported in this build (Molding)") }

/// A NURBS support read back. A stored cone, cylinder or plane places on the form, or the
/// read is refused. A support with neither is the surface derived from its label.
fn surface_of_support(
    k: &Kernel,
    kind: SupportKindRecord,
    form: BSplineSurface,
    revolution: Option<&RevolutionRecord>,
    plane: Option<&PlaneSupportRecord>,
) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// A labelled form's analytic surface, as every reader of a record makes it and
/// [`support_record`] proves it before it writes the label: derived from the form
/// ([`AnalyticSupport::derive`]) and proved its parametrisation ([`AnalyticSupport::build`]).
fn labelled(k: &Kernel, kind: SupportKind, form: BSplineSurface) -> Result<Surface> {
    AnalyticSupport::derive(k, kind, &form).and_then(|a| a.build(k, form))
}

/// The kernel's kind a record's label names.
const fn kind_of(k: SupportKindRecord) -> Option<SupportKind> { panic!("not supported in this build (Molding)") }

fn to_u32(x: usize) -> Result<u32> {
    u32::try_from(x).map_err(|_| SolidError::invalid_input(OP_TO, "a count past u32"))
}

/// A NURBS curve's stored numbers.
pub(crate) fn curve_record(c: &BSplineCurve) -> Result<NurbsCurveRecord> { panic!("not supported in this build (Molding)") }

/// A NURBS surface's stored numbers.
pub(crate) fn surface_record(s: &BSplineSurface) -> Result<NurbsSurfaceRecord> { panic!("not supported in this build (Molding)") }

/// The blend a record holds, exactly: its supports, curves and net as their stored
/// numbers, the definition made by [`ProceduralBlend::create`] (which refuses an order,
/// side, radius, thumbweight or bound out of range) with the record's map. The net is
/// taken as it is, not checked against the definition: [`rebuild`] does that.
///
/// # Errors
///
/// `InvalidInput` for a record its structural check refuses
/// ([`ProceduralBlendRecord::validate`]), a degree past the kernel's, knots that decrease,
/// a weight that is not positive, or a singular map; those of
/// [`ProceduralBlend::create`].
pub fn from_record(k: &Kernel, rec: &ProceduralBlendRecord) -> Result<ProceduralBlend> { panic!("not supported in this build (Molding)") }

/// [`from_record`] and the net re-certified against the definition
/// ([`ProceduralBlend::recertify`]): the blend a record holds, refused unless its net is
/// proved within the record's bound of its definition.
///
/// # Errors
///
/// Those of [`from_record`] and [`ProceduralBlend::recertify`].
pub fn rebuild(k: &Kernel, rec: &ProceduralBlendRecord) -> Result<ProceduralBlend> {
    let pb = from_record(k, rec)?;
    pb.recertify(k)?;
    Ok(pb)
}

/// [`rebuild`] for the face `face` of a body: a refusal names the face
/// (`SM_ERR_INVALID_INPUT` with [`EntityRef::Face`]), as a body read back from its record
/// reports it; a cancel passes through as it is.
///
/// # Errors
///
/// Those of [`rebuild`], naming `face`.
pub fn rebuild_for_face(
    k: &Kernel,
    face: FaceId,
    rec: &ProceduralBlendRecord,
) -> Result<ProceduralBlend> { panic!("not supported in this build (Molding)") }

fn from_record_at(k: &Kernel, rec: &ProceduralBlendRecord, depth: u32) -> Result<ProceduralBlend> { panic!("not supported in this build (Molding)") }

/// `degree` as a kernel degree: 1 to `NL_MAXDEG` (the NURBS evaluators size their stack
/// arrays by it, as the database readers check).
fn degree_of(degree: u32) -> Result<usize> { panic!("not supported in this build (Molding)") }

fn non_decreasing(knots: &[f64]) -> Result<()> { panic!("not supported in this build (Molding)") }

/// The stored point `i` of a record (weighted when rational).
fn stored_point(
    points: &[[f64; 3]],
    weights: Option<&Vec<f64>>,
    i: usize,
    z: bool,
) -> Result<CPoint> { panic!("not supported in this build (Molding)") }

/// The curve a record holds, its NURB as stored (no knot fix-up).
pub(crate) fn curve_of(r: &NurbsCurveRecord) -> Result<BSplineCurve> { panic!("not supported in this build (Molding)") }

/// The surface a record holds, its NURB as stored (no knot fix-up).
pub(crate) fn surface_of(r: &NurbsSurfaceRecord) -> Result<BSplineSurface> { panic!("not supported in this build (Molding)") }

const OP_EXACT_TO: &str = "surface::procedural_blend::convert::exact_to_record";
const OP_EXACT_FROM: &str = "surface::procedural_blend::convert::exact_from_record";

/// The record of an exact round (#2485): its definition and its net, the exact surface,
/// as its analytic kind's label and its NURBS form, every number as the kernel stores it.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not an exact round; `Unsupported` for a net of a
/// kind with no label and for a chord with a sagitta (a weld bead's, #15129, which no record
/// holds yet); those of [`to_record`]'s supports and forms.
pub fn exact_to_record(k: &Kernel, surface: &Surface) -> Result<ExactRoundRecord> { panic!("not supported in this build (Molding)") }

/// The exact round a record holds: its supports and net derived from their forms by their
/// labels (the analytic surfaces exact to rounding, their NURBS forms as stored), its
/// definition as stored. The net is not checked against the definition:
/// [`exact_rebuild`] does that.
///
/// # Errors
///
/// `InvalidInput` for a record its structural check refuses
/// ([`ExactRoundRecord::validate`]) or a form not of its label's kind; those of making the
/// supports, the leader and the net.
pub fn exact_from_record(k: &Kernel, rec: &ExactRoundRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// [`exact_from_record`] and the net re-certified against the definition
/// ([`ExactRound::recertify`]: the class read again from the supports, the net on its
/// surface), refused unless it is.
///
/// # Errors
///
/// Those of [`exact_from_record`] and [`ExactRound::recertify`].
pub fn exact_rebuild(k: &Kernel, rec: &ExactRoundRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

const OP_ADOPT: &str = "surface::procedural_blend::convert::adopt_definitions";

/// The definition a face's surface carries, without its net, when a body's record keeps it as
/// the face's blend: a procedural blend's, or a round of an exact class's whose net has no
/// analytic label of its own (a surface of revolution, or the rational classes' B-spline). A
/// round whose net is an analytic surface (a plane, cylinder, cone, sphere or torus) or a ball
/// patch keeps that label in the record, and its definition is not written; nor is a definition
/// whose supports a record cannot hold (`Unsupported`, [`to_record`]), which then goes as its
/// net. `None` for any other surface.
///
/// # Errors
///
/// Those of [`to_record`] and [`exact_to_record`] other than `Unsupported`.
pub fn face_definition(k: &Kernel, surface: &Surface) -> Result<Option<FaceDefinition>> {
    // Not upstream (Molding): this build makes no offset or blend surface, so an ordinary face has no definition
    // (`Ok(None)`, as upstream returns for it) and a face that does carry one is refused rather than written as its net.
    // Called by `to_record` for every spline face, so it must not be a stub.
    let _ = k;
    if surface.offset_definition().is_some()
        || surface.procedural_blend().is_some()
        || matches!(surface.kind(), SurfaceKind::ProceduralBlend(_))
    {
        return Err(SolidError::Unsupported {
            operation: "face_definition",
            reason: "this build has no offset or fillet support",
        });
    }
    Ok(None)
}

/// The surface a face's definition makes on its net `net` (the face's surface as built from its
/// record, a NURBS surface): the definition made from the record exactly ([`from_record`],
/// [`exact_from_record`]) and the net certified against it again. `Ok(Err(eps))`, with the bound
/// the definition states, where the net is not certified: the definition and its net disagree.
///
/// # Errors
///
/// `InvalidInput` for a net that is not a NURBS surface; those of the rebuilds; a cancel as it is.
pub fn definition_surface(
    k: &Kernel,
    definition: &FaceDefinition,
    net: &Surface,
) -> Result<std::result::Result<Surface, f64>> { panic!("not supported in this build (Molding)") }

/// [`RecertifyMemo`]'s cap on the bytes its keys hold, the loop area memo's 8 MiB: past it the
/// memo starts again empty. A round's key is about 45 KB (its definition's supports and its net
/// as text), so the cap holds about 180 of them.
const RECERTIFY_MEMO_BYTES: usize = 8 << 20;

/// The memo of the certificates a kernel holds for the blend and offset faces of a record (not
/// upstream): the bound proved for each by [`ProceduralBlend::recertify`], an exact round's
/// recertify or [`OffsetDefinition::recertify`], by what was proved and every bit of the face's
/// record (its definition and its net, by their debug text, which writes each double so that it
/// reads back exactly) and of the kernel's tolerances and fixes ([`proof_key`]). The certificate
/// reads nothing else, so a hit stands for the proof run again.
///
/// It is filled where a face's certificate is known to hold: when a reader's proof finishes, and
/// when a body is written to its record ([`face_definition`]), since every blend face of a body is
/// certified within its bound (docs/definitions-and-certificates.md §7 inv. 1) and its record
/// rebuilds bit for bit (inv. 9). An offset sheet's bound is proved once for its writer and kept
/// for its reader. A body that goes through one operation after another comes back from each as
/// a record, and its blends are certified once where they are made, not again at every import.
/// A procedural blend's entry written that way is its stated bound, at least what the proof
/// gives; the reader asks only whether the net is certified within it. Only a certificate that
/// finished is kept, not a refusal or a cancel. [`Kernel::memoize_curve_caches`] turns it off,
/// with the curve cache memo.
#[derive(Debug, Default)]
pub struct RecertifyMemo {
    bounds: std::collections::HashMap<Box<str>, f64>,
    bytes: usize,
}

impl RecertifyMemo {
    /// The blends the memo keeps.
    #[must_use]
    pub fn len(&self) -> usize {
        self.bounds.len()
    }

    /// Whether it keeps none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.bounds.is_empty()
    }

    /// Keeps `bound` for `key`, its keys holding at most `cap` bytes: past the cap the memo
    /// starts again empty. A key larger than the cap on its own is not kept, and the memo is
    /// left as it was, since emptying it would not make room for that key.
    fn remember(&mut self, key: String, bound: f64, cap: usize) { panic!("not supported in this build (Molding)") }
}

/// The key a proof of `record` is kept under in [`RecertifyMemo`]: what is proved (`kind`), every
/// bit of the record (its debug text, which writes each double so that it reads back exactly), and
/// the kernel's tolerances and fixes. `None` when the kernel keeps no memo
/// ([`Kernel::memoize_curve_caches`] off).
fn proof_key(k: &Kernel, kind: &str, record: &dyn std::fmt::Debug) -> Option<String> { panic!("not supported in this build (Molding)") }

/// The proof `prove` gives for `record` (`kind` says what it proves; [`proof_key`]), from the
/// kernel's [`RecertifyMemo`] when it finished that proof before, else proved now and kept. Only
/// a proof that finished is kept, never a refusal or a cancel.
fn proved_remembered(
    k: &Kernel,
    kind: &str,
    record: &dyn std::fmt::Debug,
    prove: impl FnOnce() -> Result<f64>,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// Keeps `bound` as the proof of `key` in the kernel's [`RecertifyMemo`]. A kernel with
/// "Certify geometry" off keeps nothing: what it takes as stated it has not proved, and the memo
/// is shared with kernels that certify.
fn remember_proof(k: &Kernel, key: String, bound: f64) { panic!("not supported in this build (Molding)") }

/// What [`proved_remembered`] proves for a procedural blend's record.
const PROOF_PROCEDURAL: &str = "procedural blend";
/// What it proves for an exact round's record.
const PROOF_EXACT: &str = "exact round";
/// What it proves for an offset sheet: its definition's record with the bound left out (the bound
/// is what the proof gives), and its net.
const PROOF_OFFSET: &str = "offset sheet";

/// `pb`'s [`ProceduralBlend::recertify`], from the kernel's [`RecertifyMemo`] when it
/// recertified the same `record` (the one `pb` was made from) before.
fn recertify_remembered(
    k: &Kernel,
    pb: &ProceduralBlend,
    record: &ProceduralBlendRecord,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// Keeps `bound`, the bound a certified offset sheet was built with ([`sheet_bound`] of its
/// definition's base, distance and map on `net`), as the proof of its record: the one its writer
/// ([`face_definition`]) and a reader ([`definition_surface`]) would run, on the same numbers. A
/// thickened body's sheets are then proved once, where they are made, not again when the body is
/// written. A sheet whose record cannot be written keeps nothing (its writer then says why).
///
/// [`sheet_bound`]: crate::surface::offset_definition::sheet_bound
pub fn remember_offset_sheet_proof(
    k: &Kernel,
    definition: &OffsetDefinition,
    net: &BSplineSurface,
    bound: f64,
) { panic!("not supported in this build (Molding)") }

/// The distance an offset sheet's net (`sheet`, its stored numbers `net`) is proved within of its
/// definition `d` (`definition`, made from it): the proof its record's reader runs
/// ([`definition_surface`]), from the kernel's memo when it ran on the same numbers before, else
/// run now and kept. "Certify geometry" off takes the stated bound as it is (§4.7).
fn proved_offset(
    k: &Kernel,
    d: &OffsetDefinitionRecord,
    definition: &OffsetDefinition,
    sheet: &BSplineSurface,
    net: &NurbsSurfaceRecord,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// The bound to store for an offset face whose definition is `d` and whose net, as its record
/// stores it, is `net`: the distance a reader of the record proves ([`definition_surface`]), on
/// these very numbers, so the reader proves what is stored and finds the proof kept on a kernel
/// sharing this one's memo. A record moved outside the kernel (a rigid placement moves its
/// numbers by its own rounding) stores this for its moved numbers, as the kernel's writer
/// ([`face_definition`]) does for the numbers it writes.
///
/// # Errors
///
/// Those of making the definition and the net from their records, and of the proof (a rational
/// net, a net past the base's domain, a cancel).
pub fn offset_record_bound(
    k: &Kernel,
    d: &OffsetDefinitionRecord,
    net: &NurbsSurfaceRecord,
) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// An offset sheet's definition record and net as [`PROOF_OFFSET`] keys them: the record's bound
/// set to 0, since the proof reads every field but that one.
fn offset_proof_record(
    d: &OffsetDefinitionRecord,
    net: &NurbsSurfaceRecord,
) -> (OffsetDefinitionRecord, NurbsSurfaceRecord) { panic!("not supported in this build (Molding)") }

/// Give each face of `faces` its definition back: its net is the face's surface as it was
/// built (a NURBS surface), the definition is made from the record exactly ([`from_record`],
/// [`exact_from_record`]) and the net certified against it again, and the face's surface becomes
/// the blend (`SetSurface`; `key_of` names a face as the body's notifications do). A net its
/// definition does not certify refuses the face ([`SolidError::DefinitionNotCertified`]): a
/// record's blend is never an operand until it is certified (docs/definitions-and-certificates.md
/// §7 inv. 8).
///
/// # Errors
///
/// [`SolidError::DefinitionNotCertified`] naming the first face refused; `InvalidInput` for a
/// face without a NURBS surface; those of the rebuilds and of `SetSurface`. A cancel passes
/// through as it is.
pub fn adopt_definitions(
    k: &Kernel,
    b: &mut crate::topology::Brep,
    key_of: &dyn Fn(EntityRef) -> crate::geom::object::ObjectRef,
    faces: &[(FaceId, FaceDefinition)],
) -> Result<()> { panic!("not supported in this build (Molding)") }

/// A face use's UV trim and the drop record beside it, as [`take_uv_trims`] takes them.
type HeldTrim = (
    crate::topology::EdgeuseId,
    crate::curve::curve::Curve,
    Option<Box<crate::surface::surface::p2::DropCurveFail<crate::topology::ObjectHandle>>>,
);

/// Takes the UV trims (and their drop records) off the uses of face `f`'s loops, on both of
/// its face uses, for [`put_back_uv_trims`].
fn take_uv_trims(b: &mut crate::topology::Brep, f: FaceId) -> Result<Vec<HeldTrim>> { panic!("not supported in this build (Molding)") }

/// Gives each use the UV trim [`take_uv_trims`] took off it back, as it held it.
fn put_back_uv_trims(b: &mut crate::topology::Brep, held: Vec<HeldTrim>) -> Result<()> { panic!("not supported in this build (Molding)") }

/// [`adopt_definitions`] for faces the caller knows were built with "Certify geometry" off
/// (docs/definitions-and-certificates.md §4.7): a procedural blend's definition is made from
/// the record and marked ([`ProceduralBlend::is_uncertified`]), its stated bound taken as it is
/// and never refused; any other definition is adopted as [`adopt_definitions`] adopts it.
///
/// # Errors
///
/// Those of [`adopt_definitions`], but for a procedural blend's net not certified.
pub fn adopt_unchecked_definitions(
    k: &Kernel,
    b: &mut crate::topology::Brep,
    key_of: &dyn Fn(EntityRef) -> crate::geom::object::ObjectRef,
    faces: &[(FaceId, FaceDefinition)],
) -> Result<()> { panic!("not supported in this build (Molding)") }

/// [`adopt_unchecked_definitions`] for an offset sheet built with "Certify geometry" off: its
/// definition made from the record exactly, its stated bound taken as it is and marked
/// ([`crate::surface::offset_definition::OffsetDefinition::is_uncertified`]), never refused for
/// want of a proof.
fn adopt_unchecked_offset(
    k: &Kernel,
    b: &mut crate::topology::Brep,
    key_of: &dyn Fn(EntityRef) -> crate::geom::object::ObjectRef,
    face: FaceId,
    d: &OffsetDefinitionRecord,
) -> Result<()> { panic!("not supported in this build (Molding)") }

/// A chamfer's sizes as their record (#2486).
fn chamfer_record(c: ChamferDefinition) -> ChamferRecord { panic!("not supported in this build (Molding)") }

/// The refusal of a chamfer whose setbacks hold at every station
/// ([`ChamferKindRecord::Setbacks`], [`RadiusRecord::Edge`]): its record is defined, its
/// construction and certificate not yet, and reading it as offsets would build another body.
fn setbacks_not_built() -> SolidError { panic!("not supported in this build (Molding)") }

const OP_CHAMFER_OF: &str = "surface::procedural_blend::convert::chamfer_of";

/// The chamfer's sizes a record holds, checked ([`ChamferDefinition::new`]); a chamfer of
/// setbacks is refused ([`setbacks_not_built`]).
///
/// # Errors
///
/// `Unsupported` for a chamfer of setbacks; those of [`ChamferDefinition::new`].
pub(crate) fn chamfer_of(c: &ChamferRecord) -> Result<ChamferDefinition> { panic!("not supported in this build (Molding)") }

const OP_CORNER_TO: &str = "surface::procedural_blend::convert::corner_to_record";
const OP_CORNER_FROM: &str = "surface::procedural_blend::convert::corner_from_record";

/// The record of a blend corner's face (#2488): its definition and its net (its analytic
/// kind's label and its NURBS form), every number as the kernel stores it.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not a corner's face; those of [`to_record`]'s
/// supports and forms.
pub fn corner_to_record(k: &Kernel, surface: &Surface) -> Result<CornerRecord> { panic!("not supported in this build (Molding)") }

/// A corner's face or support a record holds: its analytic surface derived from its NURBS
/// form by its label (exact to rounding, the form as stored), or the form.
fn corner_surface_of(k: &Kernel, s: &SupportRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// The corner's face a record holds: its net and supports derived from their forms by
/// their labels, its definition as stored. The net is not checked against the definition:
/// [`corner_rebuild`] does that.
///
/// # Errors
///
/// `InvalidInput` for a record its structural check refuses ([`CornerRecord::validate`])
/// or a form not of its label's kind; those of making the supports, curves and net.
pub fn corner_from_record(k: &Kernel, rec: &CornerRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// [`corner_from_record`] and the net re-certified against the definition
/// ([`CornerDefinition::recertify`]), refused unless it is.
///
/// # Errors
///
/// Those of [`corner_from_record`] and [`CornerDefinition::recertify`].
pub fn corner_rebuild(k: &Kernel, rec: &CornerRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// A piecewise Bezier curve's record.
/// A Setback face's quadric as a record (#2343); `None` for a plane.
fn quadric_record(f: &Face) -> Option<QuadricRecord> { panic!("not supported in this build (Molding)") }

/// A Setback face from its record: its plane, or the quadric it is (#2343).
fn setback_face_of(f: &PlaneRecord) -> Face { panic!("not supported in this build (Molding)") }

fn bezier_record(c: &Crv) -> BezierCurveRecord {
    BezierCurveRecord {
        brk: c.brk.clone(),
        seg: c.seg.clone(),
    }
}

/// The piecewise Bezier curve a record holds.
fn bezier_of(r: &BezierCurveRecord) -> Crv {
    Crv {
        brk: r.brk.clone(),
        seg: r.seg.clone(),
    }
}

/// A Mixed side's record.
fn side_record(s: &Side) -> MixedSideRecord { panic!("not supported in this build (Molding)") }

/// The Mixed side a record holds.
fn side_of(r: &MixedSideRecord) -> Side { panic!("not supported in this build (Molding)") }

const OP_DRAFT_TO: &str = "surface::procedural_blend::convert::draft_to_record";

/// The record of a drafted face's surface (`offset::draft`): its definition and its net (its
/// analytic kind's label and its NURBS form), every number as the kernel stores it.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not a drafted face's; those of the forms.
pub fn draft_to_record(k: &Kernel, surface: &Surface) -> Result<DraftRecord> { panic!("not supported in this build (Molding)") }

/// The drafted face's surface a record holds, its definition kept on it, not yet
/// re-certified: [`draft_rebuild`] does that.
///
/// # Errors
///
/// `InvalidInput` for a record its structural check refuses ([`DraftRecord::validate`]) or
/// a form not of its label's kind; those of making the surfaces.
pub fn draft_from_record(k: &Kernel, rec: &DraftRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// [`draft_from_record`] and the net re-certified against the definition
/// ([`crate::offset::draft::definition::DraftDefinition::recertify`]), refused unless it is.
///
/// # Errors
///
/// Those of [`draft_from_record`] and of the re-certification.
pub fn draft_rebuild(k: &Kernel, rec: &DraftRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

const OP_SECTION_TO: &str = "surface::procedural_blend::convert::section_blend_to_record";
const OP_SECTION_FROM: &str = "surface::procedural_blend::convert::section_blend_from_record";

/// The record of a multi-section blend's surface (`sweep::section_blend`, #3140): its
/// definition and its net, every number as the kernel stores it.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not a section blend's, or a net that is not a
/// B-spline surface; those of the form.
pub fn section_blend_to_record(surface: &Surface) -> Result<SectionBlendRecord> { panic!("not supported in this build (Molding)") }

/// The multi-section blend's surface a record holds, its definition kept on it, not yet
/// re-certified: [`section_blend_rebuild`] does that.
///
/// # Errors
///
/// `InvalidInput` for a record its structural check refuses
/// ([`SectionBlendRecord::validate`]); those of making the net.
pub fn section_blend_from_record(rec: &SectionBlendRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// [`section_blend_from_record`] and the net re-certified against the definition
/// ([`crate::sweep::section_blend::SectionBlendDefinition::recertify`]): refused unless the
/// definition rebuilds it exactly.
///
/// # Errors
///
/// Those of [`section_blend_from_record`] and of the re-certification.
pub fn section_blend_rebuild(rec: &SectionBlendRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

const OP_FOOT_TO: &str = "surface::procedural_blend::convert::foot_blend_to_record";
const OP_FOOT_FROM: &str = "surface::procedural_blend::convert::foot_blend_from_record";

/// The record of a foot blend's section face (`blend::foot_blend`, a weld bead's, #15129): its
/// definition and its net, every number as the kernel stores it.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not a foot blend's, a net that is neither a B-spline
/// surface nor a plane, or a plane whose NURBS form does not read back as a plane;
/// `Unsupported` for a support with no NURBS form; those of the forms.
pub fn foot_blend_to_record(k: &Kernel, surface: &Surface) -> Result<FootBlendRecord> { panic!("not supported in this build (Molding)") }

/// A face's surface a record holds as a support: read back as every record's support is
/// ([`surface_of_support`]: its stored cone or cylinder, else derived from its label), or the
/// form.
fn face_surface_of(k: &Kernel, s: &SupportRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// The foot blend's section face a record holds, its definition kept on it, not yet checked
/// against it: [`foot_blend_rebuild`] does that.
///
/// # Errors
///
/// `InvalidInput` for a record its structural check refuses ([`FootBlendRecord::validate`]) or
/// a support form, or the net's, not of its label's kind; those of making the supports, the
/// leader and the net.
pub fn foot_blend_from_record(k: &Kernel, rec: &FootBlendRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// [`foot_blend_from_record`] and the net checked against the definition
/// ([`crate::blend::foot_blend::FootBlendDefinition::recertify`]): refused unless the
/// definition rebuilds it, to rounding.
///
/// # Errors
///
/// Those of [`foot_blend_from_record`] and of the check.
pub fn foot_blend_rebuild(k: &Kernel, rec: &FootBlendRecord) -> Result<Surface> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;

    /// A one-degree cone reads back as the axis, radius and semi-angle it was built with.
    /// A placement the patch does not lie on contributes no surface.
    #[test]
    fn a_one_degree_cone_keeps_the_axis_it_was_built_with() {
        use crate::nurbs::knots::Side;
        use crate::surface::cone::Cone;
        use crate::surface::surface::Surface;
        let k = Kernel::default();
        let origin = Point3::new(1000.0, 500.0, 40.0);
        let mut cone = Cone::new_bounded(
            origin,
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            28.5,
            33.0,
            0.0,
            1.0,
            8.0,
            false,
            false,
            false,
        );
        cone.make_nurb(&k).unwrap();
        let built = cone.rev.position.origin();
        let want_radius = cone.base_radius;
        let want_angle = cone.semi_angle_deg;
        let want_x = cone.rev.position.x_axis();
        let surface = Surface::from(cone);
        let rec = nurbs_record(&k, &surface, 1, true).unwrap();
        let SupportRecord::Nurbs {
            kind,
            form,
            revolution: Some(revolution),
            ..
        } = rec
        else {
            panic!("the cone was not stored");
        };
        assert_eq!(kind, SupportKindRecord::Cone);
        let back = surface_of_support(
            &k,
            SupportKindRecord::Cone,
            surface_of(&form).unwrap(),
            Some(&revolution),
            None,
        )
        .unwrap();
        let read = AnalyticSupport::of(&back).unwrap();
        let AnalyticSupport::Cone {
            placement,
            base_radius,
            semi_angle_deg,
        } = read
        else {
            panic!("the support did not read back as a cone");
        };
        assert!(
            (placement.origin() - built).length() < 1e-9,
            "origin moved from {built:?} to {:?}",
            placement.origin()
        );
        assert!(
            (placement.x_axis() - want_x).length() < 1e-9,
            "x axis moved to {:?}",
            placement.x_axis()
        );
        assert!((base_radius - want_radius).abs() < 1e-9);
        assert!((semi_angle_deg - want_angle).abs() < 1e-9);
        let nurbs = surface_of(&form).unwrap();
        let mut forged = revolution;
        forged.origin[0] += 1.0;
        let refused = proved_revolution(&k, &nurbs, SupportKindRecord::Cone, &forged).unwrap();
        assert!(
            refused.is_none(),
            "a centre the patch does not lie on was used"
        );

        // A one-degree cylinder: semi-angle 0, the same placement and radius.
        let mut cylinder = Cone::new_cylinder_bounded(
            origin,
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            28.5,
            0.0,
            1.0,
            8.0,
            false,
            false,
            false,
        );
        cylinder.make_nurb(&k).unwrap();
        let cyl_origin = cylinder.rev.position.origin();
        let cyl = Surface::from(cylinder);
        let rec = nurbs_record(&k, &cyl, 1, true).unwrap();
        let SupportRecord::Nurbs {
            kind,
            form,
            revolution: Some(revolution),
            ..
        } = rec
        else {
            panic!("the cylinder was not stored");
        };
        assert_eq!(kind, SupportKindRecord::Cylinder);
        assert_eq!(revolution.semi_angle_deg, 0.0);
        let back = surface_of_support(
            &k,
            SupportKindRecord::Cylinder,
            surface_of(&form).unwrap(),
            Some(&revolution),
            None,
        )
        .unwrap();
        let AnalyticSupport::Cylinder { placement, radius } = AnalyticSupport::of(&back).unwrap()
        else {
            panic!("the support did not read back as a cylinder");
        };
        assert!((placement.origin() - cyl_origin).length() < 1e-9);
        assert!((radius - 28.5).abs() < 1e-9);

        // SolidCraft #26082: a cylinder whose sweep starts 90° from its placement's x-axis
        // must round-trip with consistent STEP points and NURBS normals (not 90° out of phase).
        let rot_origin = Point3::new(18.8, 5.55, 1.75);
        let rot_x = Point3::new(0.0, 0.0, 1.0);
        let rot_y = Point3::new(1.0, 0.0, 0.0);
        let rot_z = rot_x.cross(rot_y);
        let mut rot_cyl = Cone::new_cylinder_bounded(
            rot_origin, rot_x, rot_y, 0.85, 90.0, 270.0, 3.0, false, false, false,
        );
        rot_cyl.make_nurb(&k).unwrap();
        let rot_surf = Surface::from(rot_cyl);
        let rec = nurbs_record(&k, &rot_surf, 1, true).unwrap();
        let SupportRecord::Nurbs {
            kind: SupportKindRecord::Cylinder,
            form,
            revolution: Some(revolution),
            ..
        } = rec
        else {
            panic!("quarter-rotated cylinder was not stored with its revolution record");
        };
        let back = surface_of_support(
            &k,
            SupportKindRecord::Cylinder,
            surface_of(&form).unwrap(),
            Some(&revolution),
            None,
        )
        .unwrap();
        let dom = surface_of(&form).unwrap().natural_uv_domain();
        for fu in [0.1, 0.5, 0.9] {
            let uv = dom.evaluate(fu, 0.5);
            let pt = back.evaluate_point(&k, uv).unwrap();
            let n = back
                .evaluate_normal(&k, uv, Side::Right, Side::Right)
                .unwrap();
            let radial = (pt - rot_origin) - rot_z * (pt - rot_origin).dot(rot_z);
            let unit_radial = radial / radial.length();
            assert!(
                n.dot(unit_radial).abs() > 0.999_999,
                "quarter-rotated cylinder normal disagrees with point: dot={}",
                n.dot(unit_radial)
            );
        }
    }

    /// SolidCraft #24772: a wide planar patch (such as a ±2000 or asymmetric [1000, 5000] sheet
    /// tilted at 60°) keeps the exact placement and parameter scales it was built with when
    /// round-tripped through a support record, and refuses a forged placement that disagrees
    /// with its NURBS form.
    #[test]
    fn a_wide_plane_keeps_the_placement_it_was_built_with() {
        use crate::geom::extent2d::Extent2d;
        use crate::math::Vec2;
        use crate::surface::plane::Plane;
        let k = Kernel::default();
        let x_dir = Point3::new(0.0, 0.0, -1.0);
        let y_dir = Point3::new(-0.866_025_403_784_438_6, 0.500_000_000_000_000_1, 0.0);
        let normal = x_dir.cross(y_dir);
        let origin = normal * 2.5;
        for dom in [
            Extent2d::from_points(Point2::new(-2000.0, -2000.0), Point2::new(2000.0, 2000.0)),
            Extent2d::from_points(Point2::new(1000.0, 1000.0), Point2::new(5000.0, 5000.0)),
        ] {
            let mut pl = Plane::new(origin, x_dir, y_dir, Vec2::new(1.0, 1.0), &dom);
            pl.make_nurb().unwrap();
            let built_pos = *pl.position();
            let built_scale = pl.uv_scale();
            let surface = Surface::from(pl);
            let rec = nurbs_record(&k, &surface, 1, true).unwrap();
            let SupportRecord::Nurbs {
                kind,
                form,
                revolution: None,
                plane: Some(stored_plane),
            } = rec
            else {
                panic!("the plane was not stored: {rec:?}");
            };
            assert_eq!(kind, SupportKindRecord::Plane);
            let back = surface_of_support(
                &k,
                SupportKindRecord::Plane,
                surface_of(&form).unwrap(),
                None,
                Some(&stored_plane),
            )
            .unwrap();
            let AnalyticSupport::Plane {
                placement,
                uv_scale,
                ..
            } = AnalyticSupport::of(&back).unwrap()
            else {
                panic!("the support did not read back as a plane");
            };
            assert_eq!(placement.origin(), built_pos.origin());
            assert_eq!(placement.x_axis(), built_pos.x_axis());
            assert_eq!(placement.y_axis(), built_pos.y_axis());
            assert_eq!(uv_scale, built_scale);

            let nurbs = surface_of(&form).unwrap();
            let mut forged = stored_plane;
            forged.origin[0] += 1.0;
            let refused = proved_plane(&k, &nurbs, SupportKindRecord::Plane, &forged).unwrap();
            assert!(refused.is_none(), "a forged plane placement was accepted");
        }
    }

    /// The memo keeps keys up to its cap, starts again empty when the next key would pass it,
    /// and keeps no key larger than the cap on its own, so no such allocation outlives the call.
    #[test]
    fn the_recertify_memo_keeps_no_key_larger_than_its_cap() {
        let mut memo = RecertifyMemo::default();
        memo.remember("a".repeat(6), 1.0, 10);
        memo.remember("b".repeat(4), 2.0, 10);
        assert_eq!(
            (memo.len(), memo.bytes),
            (2, 10),
            "two keys fill the cap exactly"
        );
        memo.remember("c".repeat(3), 3.0, 10);
        assert_eq!(
            (memo.len(), memo.bytes),
            (1, 3),
            "a key past the cap starts the memo again"
        );
        assert_eq!(memo.bounds.get("ccc"), Some(&3.0));
        memo.remember("d".repeat(11), 4.0, 10);
        assert_eq!(
            (memo.len(), memo.bytes),
            (1, 3),
            "a key larger than the cap is not kept"
        );
        assert_eq!(memo.bounds.get("d".repeat(11).as_str()), None);
    }

    /// The record conversion's named causes keep the status of the phrase causes they replaced
    /// (a site whose status differs from the cause's own keeps it through `with_status`), with
    /// the kind their condition is: the caller's blend, curve or surface, or a surface kind the
    /// conversion has no code for.
    #[test]
    fn the_record_conversion_causes_keep_the_status_they_replaced() {
        use crate::error::surface::SurfaceFailure;
        use crate::error::ErrorKind;
        let no_nurb = Failure::new(OP_TO, SurfaceFailure::NoNurb)
            .with_status(SM_ERR)
            .into_error();
        let samples = [
            (
                no_nurb,
                SurfaceFailure::NoNurb,
                SM_ERR,
                ErrorKind::InvalidInput,
            ),
            (
                SolidError::surface(OP_TO, SurfaceFailure::CurveWithoutNurb),
                SurfaceFailure::CurveWithoutNurb,
                SM_ERR,
                ErrorKind::InvalidInput,
            ),
            (
                SolidError::surface(OP_TO, SurfaceFailure::CurveDimensionTooLarge),
                SurfaceFailure::CurveDimensionTooLarge,
                SM_ERR,
                ErrorKind::InvalidInput,
            ),
            (
                SolidError::surface(OP_CORNER_TO, SurfaceFailure::NoBSplineForm),
                SurfaceFailure::NoBSplineForm,
                SM_ERR,
                ErrorKind::Unsupported,
            ),
        ];
        for (typed, failure, code, kind) in samples {
            assert_eq!(typed.sm_status(), Some(code), "{typed:?}");
            assert_eq!(typed.upstream_status(), Some(code), "{typed:?}");
            assert_eq!(typed.kind(), kind, "{typed:?}");
            assert_eq!(typed.entity(), None, "{typed:?}");
            assert!(!typed.is_defect(), "{typed:?}");
            assert_eq!(typed.surface_failure(), Some(&failure));
        }
    }

    /// The rebuild refusal keeps the face and status the bare status named, and the rebuild's
    /// own error as its cause.
    #[test]
    fn the_rebuild_refusal_keeps_its_face_and_cause() {
        use crate::error::surface::SurfaceFailure;
        let face = EntityRef::Face(FaceId::from_index(3));
        let why = SolidError::invalid_input(OP_FROM, "its parametrization is singular");
        let typed = Failure::new(OP_FACE, SurfaceFailure::RecordDoesNotRebuild)
            .at(face)
            .caused_by(why.clone())
            .into_error();
        let before = SolidError::Upstream {
            operation: OP_FACE,
            code: crate::error::SM_ERR_INVALID_INPUT,
            entity: Some(face),
        };
        assert_eq!(typed.sm_status(), before.sm_status());
        assert_eq!(typed.upstream_status(), before.upstream_status());
        assert_eq!(typed.kind(), before.kind());
        assert_eq!(typed.operation(), before.operation());
        assert_eq!(typed.entity(), Some(face));
        assert_eq!(typed.is_status_answer(), before.is_status_answer());
        assert_eq!(typed.cause(), Some(&why));
    }
}
