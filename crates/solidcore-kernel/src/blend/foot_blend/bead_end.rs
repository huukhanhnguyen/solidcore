// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! A weld bead's end on the foot blend: the faces it holds, the edge use it reads, the pair
//! of faces it is built between.

use crate::error::blend::BlendFailure;
use crate::error::{Result, SolidError};
use crate::geom::extent2d::Extent2d;
use crate::geom::vector2d::Point2;
use crate::geom::vector3d::{Point3, Vec3};
use crate::kernel::Kernel;
use crate::math::EFF_ZERO_RAD;
use crate::nurbs::b_spline_surface_n_lib::p2::{EvaluateFlags, OrientType};
use crate::nurbs::knots::Side;
use crate::surface::surface::Surface;
use crate::topology::edge;
use crate::topology::edgeuse::p1 as eu1;
use crate::topology::{Brep, EdgeId, EdgeuseId, FaceId};

/// The operation a weld bead's failures name.
pub const OP: &str = "blend::weld_bead";

/// The parameters of `surface` (over `domain`) nearest `point`, from `near` when given;
/// `None` where the drop finds none.
///
/// # Errors
///
/// Those of the drop.
pub fn dropped(
    k: &Kernel,
    surface: &Surface,
    domain: &Extent2d,
    point: Point3,
    near: Option<Point2>,
) -> Result<Option<Point2>> { panic!("not supported in this build (Molding)") }

/// Whether `uv`, parameters of the support of `face`, lies on `face` of `target`, its boundary
/// included, by the kernel's classification, leaving `target` as it came in. Where every trim
/// curve the classification visits is already made it reads the part
/// ([`crate::query::face::p2::point_classify_prepared`]). Where one is not (a part saved
/// without some edge uses' uv curves), the classification would make it in the part, so it
/// runs on an exact copy of the part, which is then dropped
/// ([`Brep::with_rollback_untouched`], [`crate::query::face::p2::point_classify`]): one copy
/// per point classified, so each answer is the same whatever was classified before it (a copy
/// kept between points would carry the trims and the trim cache the earlier points made, which
/// the classification reads first).
///
/// # Errors
///
/// Those of the classification and of the copy.
pub fn face_holds(k: &Kernel, target: &mut Brep, face: FaceId, uv: Point2) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// One face of a bead's pair, read at a station of its edge ([`bead_pair`]).
#[derive(Debug, Clone, Copy)]
pub struct PairSide {
    /// The face.
    pub face: FaceId,
    /// Its edge use the bead's side is read on: on the void's side, its face's normal toward
    /// the other face of the pair.
    pub eu: EdgeuseId,
    /// The unit direction from the edge into the face, square to the edge use's tangent.
    pub into: Vec3,
    /// The face use's normal there, as the surface gives it.
    pub normal: Vec3,
    /// The point's parameters on the face's surface.
    pub uv: Point2,
}

/// Edge use `eu` of `target` at its edge's curve parameter `t` (clamped to the edge's
/// interval), the part only read: `(into, normal, uv)`, the unit direction from the edge into
/// the face (the face use's normal crossed with the edge use's tangent), that normal, and the
/// point's parameters on the face's surface: from the edge use's uv trim where it has one whose
/// point lies over the edge's (within twice the edge's tolerance, measured square to the
/// surface's normal), else the edge's point dropped onto the surface. These are the readings
/// of [`crate::topology::edgeuse::p3::evaluate_binormal`] in 3D, which builds the face's trimmed
/// surface cache where the edge use has no uv trim, and so attaches uv trims to the face's edge
/// uses that had none: the part's file would change.
///
/// shortcut: no step-off where the tangent or the normal vanishes (refused); upgrade if a
/// joint's middle or a check station can land on a degenerate point of its curve or surface
///
/// # Errors
///
/// Native invalid input for an edge use with no edge or face, an edge with no curve, a face
/// with no surface, a point that does not drop onto the surface, and a zero tangent or
/// normal there; those of the evaluations.
pub fn read_edge_use(
    k: &Kernel,
    target: &Brep,
    eu: EdgeuseId,
    t: f64,
) -> Result<(Vec3, Vec3, Point2)> { panic!("not supported in this build (Molding)") }

/// The two faces a bead along `edge_id` of `target` lies between, read at its curve parameter
/// `t`, the part only read: `pair` in its order (the first is the one the first leg runs
/// along), or the edge's two faces in the order of its edge uses. Of each face's edge uses on
/// the void's side (the infinite region's shell: one on a solid, both on a sheet) the one
/// whose face normal points toward the other face's direction into it, so the bead lies in the
/// angle under 180 degrees between the two, whichever way a sheet's faces run. On a solid that
/// is its one use there, as before the pair.
///
/// # Errors
///
/// Native invalid input for a pair that is not two different faces of the edge, no pair on an
/// edge with more than two faces, fewer than two faces, faces that meet in an outside or a
/// tangent edge (no use of one points toward the other), and another face of the edge whose
/// direction lies strictly between the two (it stands in the corner); those of
/// [`read_edge_use`].
pub fn bead_pair(
    k: &Kernel,
    target: &Brep,
    edge_id: EdgeId,
    pair: Option<[FaceId; 2]>,
    t: f64,
) -> Result<[PairSide; 2]> { panic!("not supported in this build (Molding)") }

/// How a bead's span ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BeadEnd {
    /// Cut off square to the edge: the bead's section is the end face.
    #[default]
    Square,
    /// A 45-degree ramp down to the end's point on the edge, as long as the bead is high.
    Taper,
    /// Rounded: the bead shrinks to the end's point on the edge within one bead reach, its
    /// outline on each plate ending in a round.
    Round,
}
