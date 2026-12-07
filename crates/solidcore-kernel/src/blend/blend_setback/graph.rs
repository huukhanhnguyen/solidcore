// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The fill of a corner as a graph over the corner's axis (the fork's `sm_SbGraphG1`,
//! `sm_SbFillFrom`; tangency-labs/smlib 590a7f3, 08d4b02, f1d81f4; smlib#104), built for
//! either order ([`graph_gk`]). [`super::fill_hole`] takes it for G1 ([`graph_g1`]); a G2
//! fill keeps the least-energy construction until the graph's certificate meets the seams
//! where G2 forces `K = 0` (tangency-labs/solidcore#2347).
//!
//! The fill keeps the setback split's layout and its continuity by construction, of order k
//! at the rounds and between its own parts and of order `kf <= k` at the faces
//! ([`super::FillOrders`]: the rounds' rows 0 .. k, Hahn's connecting map to order k, the
//! faces' columns 0 .. kf: a setback patch is of degree `2k + 1` across), but every patch is a graph over the plane
//! square to the corner's axis e (into the material at a convex corner, into the void at a
//! concave one): the interior map is `F = xi_1 a_1 + xi_2 a_2 + h(xi) e` over the projection
//! of the base points, and each setback patch's projection along e is fixed by its round's
//! rows, its speed off the round and F's projection; only heights along e are free. Each
//! patch's `l`, `m`, `n` are then affine in the heights, and the side its normal faces, `o`,
//! depends on the projection only: certified of one sign, or the fill folds and is refused.
//! The body stays convex where `s [[l, m], [m, n]]` is positive semidefinite on every patch;
//! linear sufficient conditions on the Bernstein coefficient matrices of the patches' pieces
//! (sector conditions over directions on a half turn) hold the heights to it, by the dual
//! active-set method ([`super::qp`]), at degree 9 first (proven infeasible there, at every
//! lower degree: the search stops), then up from the least degree, each result certified
//! ([`super::certify::certified_convex`]) before it is taken. Nothing in this depends on the
//! order (`super::convexity`): at order 2 the rows a round or a face fixes (where `K = 0`
//! along a seam with a cylinder or a plane) carry no free height and are left to the
//! certificate, which checks them to `1e-12` of their scale.
//!
//! Deviations: the fork's `Probe *` is `Option<&mut Probe>`; its `Fill::m_lSolves` and
//! `m_bUncertified` are [`super::FillStats`]. A probe that asks neither the fill nor its
//! margin answers feasibility with an empty fill, as the fork's leaves `rFill` empty.

use super::certify::{
    affine_net, certified_convex, net_surface, sides_on_planes, t_make, AffinePatch,
};
use super::convexity::{patch_curvatures, sector_conditions, sector_rows, SectorConditions};
use super::qp::{dual_qp_rows_with_stats, dual_qp_source, QpOutcome, QpStats};
use super::{
    affine_solutions, along_line, axpy, bern_elevate, bern_mul, binomial, corner_step, el, el_mut,
    el_ref, monomials, over_patch, past_table, second, smax, tensor_elevate, Face, Fill,
    FillOrders, FillStats, Hom, Net, Probe, Refusal, Round, Tensor, GW, GX, HOM_ZERO,
};
use crate::error::blend::CornerStep;
use crate::error::{Result, SolidError};
use crate::geom::vector3d::sqrt;
use crate::math::det;
use crate::math::{Point3, Vec3, PI};

/// `SM_SB_GRAPH_DEPTH`: the certificate's halvings.
pub(super) const GRAPH_DEPTH: usize = 6;

/// A 2D point or vector (`SmPoint2d`, `SmVector2d`).
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct P2 {
    pub x: f64,
    pub y: f64,
}

/// `sm_SbFillFrom`: the fill's surfaces from its nets.
pub(super) fn fill_from(
    nets: &[Net],
    round: &[usize],
    face: &[usize],
    rev: &[bool],
    degree: usize,
) -> Result<Fill> { panic!("not supported in this build (Molding)") }

/// The solution of the 3 x 3 system `A x = b` by Cramer's rule, `None` where
/// `|det A| <= 1e-12` (the fork's corner vertex: the faces' planes' common point, least
/// squares; `sm_SbGraphG1` and `sm_SbModelRounds` alike).
pub(super) fn faces_common_point(faces: &[Face]) -> Option<Vec3> { panic!("not supported in this build (Molding)") }

/// A face point snapped onto its plane: `h` moved along the normal by its offset, and a
/// coordinate set exactly where the normal is an axis.
fn snap(h: &mut Hom, face: &Face) { panic!("not supported in this build (Molding)") }

/// The coordinates of `h` set exactly to the face's point where its normal is an axis.
fn snap_axes(h: &mut Hom, face: &Face) { panic!("not supported in this build (Molding)") }

/// The offset of `h` from the face's plane (homogeneous).
fn offset(h: &Hom, face: &Face) -> f64 {
    let nrm = face.normal;
    nrm.x * h[0] + nrm.y * h[1] + nrm.z * h[2] - nrm.dot(face.point) * h[3]
}

/// What the corner's G1 fill is built from (`sm_SbGraphG1`'s arguments).
pub(super) struct GraphInput<'a, 'r> {
    /// `crWorldFaces`.
    pub faces: &'a [Face],
    /// `crRounds`.
    pub rounds: &'a [Round<'r>],
    /// `crWorldJets`.
    pub jets: &'a [Vec<Vec<Hom>>],
    /// `crQ`.
    pub qs: &'a [usize],
    /// `crRound`.
    pub round: &'a [usize],
    /// `crFace`.
    pub face: &'a [usize],
    /// `crRev`.
    pub rev: &'a [bool],
    /// `dTol`.
    pub tol: f64,
}

/// `sm_SbGraphG1`: the G1 fill (module docs), [`graph_gk`] at orders 1, 1.
pub(super) fn graph_g1(
    input: &GraphInput<'_, '_>,
    stats: &mut FillStats,
    probe: Option<&mut Probe>,
) -> core::result::Result<Fill, Refusal> {
    let g1 = FillOrders {
        rounds: 1,
        faces: 1,
    };
    graph_gk(input, g1, stats, probe)
}

/// The fill of orders `orders` as a graph over the corner's axis (module docs), with
/// `order = orders.rounds` (1: G1, 2: G2) and `kf = orders.faces` (at most `order`): its
/// setback patches of degree `2 order + 1` across, their first `order + 1` rows the round's
/// (its end row and its derivatives across, at the speed lambda off it) and their last
/// `order + 1` the interior map's (along the n-gon's edge and its derivatives along the field
/// d), their first and last `kf + 1` columns on their faces' planes. The rounds' end columns
/// lie on the faces (within the tolerance), and at order 2 their first and last `kf + 1`
/// columns, or the fill is refused.
#[allow(clippy::too_many_lines)] // the fork's one function
pub(super) fn graph_gk(
    input: &GraphInput<'_, '_>,
    orders: FillOrders,
    stats: &mut FillStats,
    mut probe: Option<&mut Probe>,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }
