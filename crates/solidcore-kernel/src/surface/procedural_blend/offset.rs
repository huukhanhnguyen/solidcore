// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The offset of a blend by its definition (#2487): built from the definition S, never by
//! offsetting its net B.
//!
//! A rolling-ball round of radius r on supports F1 and F2 is the envelope of a ball whose
//! centre runs on the spine. Its offset by d along its normal is the envelope of the ball
//! of radius `r' = r + tau d` about the same centres (`tau` is +1 where the round's normal
//! points away from the ball's centre, -1 where it points at it), and that ball touches
//! each support offset by `sigma_i d` along the support's own normal, `sigma_i = -tau
//! side_i`: at the foot the round's normal is `-tau side_i` times the support's. So the
//! offset is the round of radius `r'` on the supports so offset, on the same spine:
//!
//! - a [`ProceduralBlend`] of the ball's circle (order 1, one radius) offsets to the
//!   procedural blend of radius `r'` on the offset supports, the same leader, seeds and
//!   map; its net is built on the definition's stations and certified
//!   ([`crate::blend::fillet_section::recertify::net_of_definition`]), its bound recorded,
//!   and the result re-certified against it;
//! - a round of an exact class ([`ExactRound`]) offsets to its kind's own exact offset (a
//!   cylinder of r to the cylinder of `r'`), which carries the definition of radius `r'`
//!   on the offset supports, re-certified (an identity: the supports classified again give
//!   the class, the offset on its surface). Where its kind is its B-spline net (a round
//!   on a conic spine), its kind's offset is an offset surface of the net with no NURBS
//!   form; the round of `r'` has one, the canal surface of radius `r'` about the same
//!   centre line ([`canal_of_radius`]: each point of the net moved along its radius, over
//!   the net's own spans), and that carries the definition. A net with no centre line
//!   kept, or one not paired with it span by span, stays the offset surface of the net,
//!   without a definition.
//!
//! Where `r'` is not positive (an inward offset at or past the radius) the round collapses
//! onto its spine: no surface, as a cylinder's offset collapses
//! ([`crate::surface::surface::Surface::offset_collapses`]). A section of order 2 and up,
//! or a radius law, has no such identity and is not built here; nor is a round on a
//! B-spline face, whose offset is an offset surface the round's certificate does not
//! enclose. Those offset as the offset surface of S itself (the blend, evaluated from its
//! definition).
//!
//! `tau` is read off the round's curvature: across the section the round is the ball's
//! circle, a principal curvature of `-tau / r` along the round's normal.
//!
//! Not upstream. Deviations: none (no upstream counterpart). No recursion: a support that
//! is itself a blend is offset by its own kind's offset, which comes back here once, at
//! most [`super::BLEND_MAX_DEPTH`] deep.

use super::exact::ExactRound;
use super::{BlendDefinitionInput, ProceduralBlend};
use crate::blend::fillet_section::recertify::net_of_definition;
use crate::blend::fillet_section::section::GnSectionFsg;
use crate::blend::fillet_section::station::as_b_spline;
use crate::error::surface::SurfaceFailure;
use crate::error::{Result, SolidError};
use crate::geom::extent2d::Extent2d;
use crate::kernel::Kernel;
use crate::math::{Point2, Vec3};
use crate::nurbs::b_spline_surface::{BSplineSurface, SurfParamType};
use crate::nurbs::b_spline_surface_n_lib::p2::EvaluateFlags;
use crate::surface::implicit::canal_of_radius;
use crate::surface::surface::{Surface, SurfaceKind};

const OP: &str = "surface::procedural_blend::offset";

/// The offset of a round by its definition.
#[derive(Debug)]
pub enum BlendOffset {
    /// The round of the moved radius on the offset supports.
    Round(Box<Surface>),
    /// The round collapses onto its spine (its radius moved to zero or past it).
    Collapsed,
}

/// The ball's side of the round `s` at `uv` along its normal `S_u x S_v`: +1 where the
/// normal points away from the ball's centre, -1 where it points at it. Across the
/// section the round is the ball's circle of radius `r`, a principal curvature of
/// `-tau / r`; the principal curvature nearest `+-1 / r` names `tau`.
///
/// # Errors
///
/// `InvalidInput` where no principal curvature is the ball's (the surface is not a round
/// of radius `r` there); those of the evaluation.
fn ball_side(k: &Kernel, s: &Surface, uv: Point2, r: f64) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// The middle of a surface's natural domain.
fn middle(k: &Kernel, s: &Surface) -> Result<Point2> {
    Ok(s.natural_uv_domain_with_nurb(k)?.evaluate(0.5, 0.5))
}

/// The support offset by `distance` along its own normal.
///
/// # Errors
///
/// `InvalidInput` where the support collapses (a cylinder offset onto its axis); those of
/// its offset.
fn offset_support(k: &Kernel, s: &Surface, distance: f64, tol: f64) -> Result<Surface> { panic!("not supported in this build (Molding)") }

/// The new radius `r + tau d`, or `None` where the round collapses (at most `tol`).
fn moved_radius(r: f64, tau: f64, distance: f64, tol: f64) -> Option<f64> {
    let moved = r + tau * distance;
    (moved > tol).then_some(moved)
}

/// Whether the offset of a procedural round `p` (the definition of `surface`) by
/// `distance` collapses onto its spine ([`procedural_offset`]'s [`BlendOffset::Collapsed`]),
/// or `None` where its definition has no offset identity.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not its round's ball's; those of the evaluation.
pub fn procedural_collapses(
    k: &Kernel,
    surface: &Surface,
    p: &ProceduralBlend,
    distance: f64,
    tol: f64,
) -> Result<Option<bool>> { panic!("not supported in this build (Molding)") }

/// The offset of a procedural round's surface by `distance`, or `None` where its
/// definition has no offset identity (a section of order 2 and up, or a radius law).
///
/// # Errors
///
/// `InvalidInput` for a surface that is not its round's ball's, a support that collapses
/// and a net not certified; those of the supports' offsets, the net's construction and the
/// re-certification.
pub fn procedural_offset(
    k: &Kernel,
    surface: &Surface,
    p: &ProceduralBlend,
    distance: f64,
    tol: f64,
) -> Result<Option<BlendOffset>> { panic!("not supported in this build (Molding)") }

/// Puts `made`, a procedural blend over its definition's own (s, t), into the parameters
/// of `like`: `like`'s map from its (u, v) to (s, t), the net swapped, reversed and
/// reparametrized to match, so that the face's uv curves on `like` lie on `made` at the
/// same (u, v). The map is then `like`'s exactly (the net's knots are the reparametrized
/// ones, to rounding, which the re-certification takes in).
fn into_parameters_of(k: &Kernel, made: &mut Surface, like: &ProceduralBlend) -> Result<()> { panic!("not supported in this build (Molding)") }

/// The offset of an exact round's surface `surface` (`offset`, its kind's own exact
/// offset by `distance`, or `None` where that collapses) carrying the definition of the
/// moved radius on the offset supports, re-certified. An `offset` with no NURBS form (the
/// offset surface of a round stored as a B-spline net) is replaced by the canal surface of
/// the moved radius about the round's centre line ([`canal_of_radius`]); where the net has
/// no such canal it is returned as it is, keeping no definition: there is no form to
/// certify the moved one on.
///
/// # Errors
///
/// `InvalidInput` for a surface that is not its round's ball's, a support that collapses
/// and an offset not on the class's surface of the offset supports; those of the
/// supports' offsets and the re-certification.
pub fn exact_offset(
    k: &Kernel,
    surface: &Surface,
    round: &ExactRound,
    offset: Option<Surface>,
    distance: f64,
    tol: f64,
) -> Result<BlendOffset> { panic!("not supported in this build (Molding)") }
