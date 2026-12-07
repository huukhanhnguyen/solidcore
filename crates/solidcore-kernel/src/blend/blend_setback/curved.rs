// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The G1 fill of a setback corner beside curved faces (cylinders, cones, spheres), as a
//! graph over the corner's axis, certified no more concave than what each patch is G1 to
//! (solidcore#2343, built in solidcore from the SolidCraft fork's work in progress on
//! smlib#85 part C, tangency-labs/smlib 37c9e1d: `sm_SbGraphG1Curved`, `sm_SbGeometricRows`,
//! `sm_SbLineSpine`, `sm_SbRoundRowK`, `sm_SbTDetWith`, `sm_SbNormalField`,
//! `sm_SbNoMoreConcave`; no fork commit).
//!
//! As the planar fill ([`super::graph`]), with three changes where a face is curved (every
//! face of such a corner is taken this way, planes too):
//! - Each face's spring curve is [`super::spring::spring_curve`]'s, exactly on the face; its
//!   half from round m's rail end is setback patch m's side on that face (a fixed column). It
//!   is matched to the round there by a scale c, the Moebius weight ratio rho and the round's
//!   speed lambda off its end (`rho = w0 / (alpha - kappa mu)`, `lambda = d c rho kappa`, from
//!   the half's second control point `alpha (P, 1) + kappa nu'` and the round's
//!   along-derivative `mu (P, 1) + nu'`: both along the rail), then multiplied at the base
//!   point by the cubic `[1, 1, q2, q3]` that makes its last two weights 1 and keeps its first
//!   two control points (so the polynomial interior map meets it there): degree + 3.
//! - The column next to it is G1 to the face by construction (Hahn's connecting functions;
//!   Liu and Hoschek 1989; `DeRose` 1990): `column 1 = column 0 + (alpha T1 + beta T2 +
//!   gamma H0) / q`, T1 and T2 the face's parametric partials along the spring curve, alpha
//!   and beta polynomials, gamma cubic; chosen first (its rows 0, 1 the round's, its
//!   projections and weights at rows `N - 1`, N the interior map's, the rest the least second
//!   differences), then fixed. The interior map's heights there must equal the fixed
//!   columns': equalities, as a plane's were.
//! - The convexity conditions are the owner's ruling (a) on #85: each patch no more concave
//!   than what it is G1 to, `II + |k| I` PSD, k the most negative normal curvature of its faces
//!   and of its round's end row (0 where all are convex); sufficient, and affine in the
//!   heights: `w^3 s (l, m, n) + |k| o J` PSD, J the first fundamental form of the projection
//!   times `w^4` (`I >= I` of the projection; `w^4 |Pu x Pv| >= w |o|`). A setback patch beside
//!   a face where `k < 0` is certified by the faces' normal field ([`no_more_concave`]), exact
//!   along its columns.
//!
//! Each round's end rows come from its geometry ([`geometric_rows`]: the arc about its
//! ball's centre and its derivative across the end along the rails), not from its
//! parametrization; its raw jets give its own curvature ([`round_row_k`]).
//!
//! Not in the fork (the owner's answers on #2243, solidcore-native under the same flag):
//! - The programme also minimises the net's own thin-plate energy (`net_fairness_rows`):
//!   the surface's energy, taken at 8 x 8 Gauss points, does not see a high-degree net that
//!   rings between them, and the certificate's search raised the degree until such a net
//!   certified (net test #5 failing, the net 1.5 mm past a face).
//! - A patch is certified only with its net: never turning back (`check_brep`'s test #5,
//!   `net_monotone`) and contained (`net_contained`).
//! - Its rows are solved continued and violated only past their rounding
//!   (`dual_qp_rows`'s `native`), and its slack for rounding grows with the corner's
//!   distance from the origin (`Strict`).
//! - With `margin` (the growth naming a setback), every test of the certificate on the
//!   programme's solution must hold by more than its own rounding bound (`Strict`), so that
//!   the same corner built afresh (the programme the same, strictly convex, its solution
//!   the same to rounding) is certified too: the setback named builds when asked for.
//!
//! | Rust                          | Fork (37c9e1d)              |
//! |-------------------------------|-----------------------------|
//! | `graph_g1_curved` (crate)     | `sm_SbGraphG1Curved`        |
//! | `geometric_rows` (private)    | `sm_SbGeometricRows`        |
//! | `line_spine` (private)        | `sm_SbLineSpine`            |
//! | `round_row_k` (private)       | `sm_SbRoundRowK`            |
//! | `t_det_with` (private)        | `sm_SbTDetWith`             |
//! | `normal_field` (private)      | `sm_SbNormalField`          |
//! | [`no_more_concave`]           | `SmBlendSetback::NoMoreConcave`, `sm_SbNoMoreConcave` |
//! | [`round_end_curvature`]       | `SmBlendSetback::RoundEndCurvature` |
//!
//! | `net_fairness_rows` (private) | none (#2243)                |
//! | `net_monotone` (private)      | none (#2243)                |
//! | `net_contained` (private)     | none (#2243)                |
//!
//! Deviations: the fork's process-wide work counters (`CurvedCounts`) are the fill's
//! [`FillStats`]; its degree search is least degree first, as the fork's caller asks it
//! (`bLeastFirst`). The certificate's subdivision is bounded by [`GRAPH_DEPTH`]; no other
//! recursion.

use super::certify::{
    affine_fundamentals, affine_net, fundamentals, minor_without, t_axpy, t_det3, t_du, t_dv,
    t_make, t_mul_fast, t_nonneg, t_scale, AffinePatch,
};
use super::convexity::{sector_pieces, SectorPieces, SectorRows};
use super::graph::{fill_from, GRAPH_DEPTH, P2};
use super::qp::{dual_qp_source, QpOutcome, QpStats};
use super::spring::spring_curve;
use super::{
    affine_solutions, along_line, axpy, bern_elevate, bern_mul, binomial, corner_step, defect, el,
    el_mut, el_ref, fill_not_from_split, least_squares, monomials, over_patch, past_table,
    round_jets, row_middle, second, smax, smax_usize, smin, Bern, Face, FaceKind, Fill, FillStats,
    Hom, Net, Refusal, Round, RoundJets, Tensor, GW, GX, HOM_ZERO,
};
use crate::blend::fillet_exact::class::{
    classify_blend_spine, BlendQuadric, BlendSpine, ExactBlend, QuadricKind,
};
use crate::error::blend::CornerStep;
use crate::error::Result;
use crate::geom::vector3d::sqrt;
use crate::kernel::Kernel;
use crate::math::det;
use crate::math::{Point3, Vec3, BIG_DOUBLE, PI};
use crate::nurbs::b_spline_surface::BSplineSurface;

/// A homogeneous point's Euclidean point.
fn pt(h: &Hom) -> Vec3 {
    Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// Component `c` of homogeneous points, as Bernstein coefficients.
fn comp_of(v: &[Hom], c: usize) -> Result<Bern> {
    v.iter().map(|h| el(h, c)).collect()
}

/// The circumcentre of three points (`B + ((b |a|^2 - a |b|^2) x (a x b)) / 2 |a x b|^2`,
/// `a = A - B'`, `b = M - B'` about the third), `None` where they are collinear.
fn circumcentre(a: Vec3, m: Vec3, b: Vec3) -> Option<Vec3> { panic!("not supported in this build (Molding)") }

/// A net's four components as polynomials.
pub(super) fn comps(net: &Net) -> Result<[Tensor; 4]> { panic!("not supported in this build (Molding)") }

/// `w^4` times the first fundamental form of the net with the components `h`: `J_k` from
/// `X_u = w H_u - w_u H`, `X_v` likewise (`(Xu . Xu, Xu . Xv, Xv . Xv)`).
fn first_form(h: &[Tensor; 4]) -> Result<[Tensor; 3]> { panic!("not supported in this build (Molding)") }

/// `-t`.
fn negated(t: &Tensor) -> Tensor {
    let mut n = t.clone();
    for x in &mut n.c {
        *x = -*x;
    }
    n
}

/// `s t`.
fn scaled(t: &Tensor, s: f64) -> Tensor {
    let mut n = t.clone();
    for x in &mut n.c {
        *x *= s;
    }
    n
}

/// The thin-plate energy of a net's own control points, as rows whose squares sum to it: the
/// functional of [`second`] with each derivative of the Bezier patch replaced by its net's
/// degree-scaled differences (`X_uu ~ p (p - 1) D2_u P`, `X_uv ~ p q D_u D_v P`,
/// `X_vv ~ q (q - 1) D2_v P`, the Euclidean points P), each difference standing for its
/// share of the unit square. For a net close to its surface (a low-degree surface raised)
/// it is close to the surface's energy; unlike the surface's at its Gauss points, it sees a
/// net that rings between them.
fn net_fairness_rows(net: &Net) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

/// How strictly the fill's certificate is taken. Its tests allow rounding a slack of `1e-12`
/// of each quantity's scale (two orders above the coefficients' own rounding, about `1e-14`
/// of it), times `factor`, `1 + |o| / size`: the fill's inputs were made in world
/// coordinates, `|o|` from the origin (`world`), the corner `size` across, and carry
/// rounding of that size (#2343: a fill made again after its corner was moved far). With
/// `margin` (the growth naming a setback), half the slack: the certificate then holds by
/// half its slack more than it asks, far above the rounding by which the same corner built
/// afresh differs, so that build holds it too. (Not `a >= +eps`: a G1 patch's conditions
/// vanish exactly along its columns on a plane, where no margin is possible.)
#[derive(Debug, Clone, Copy)]
struct Strict {
    factor: f64,
    world: f64,
    margin: bool,
}

impl Strict {
    /// The plain certificate of a corner at the origin ([`no_more_concave`]'s).
    const PLAIN: Self = Self {
        factor: 1.0,
        world: 0.0,
        margin: false,
    };

    /// The slack allowed below 0 for a quantity of `scale`.
    fn eps(self, scale: f64) -> f64 { panic!("not supported in this build (Molding)") }
}

/// Whether a net's rows and columns never turn back: `check_brep`'s `SmBSplineSurface` test
/// #5 on its Euclidean points, the patch open both ways (a turn of more than 170 degrees
/// between neighbouring steps). With `margin`, also every turn below 170 degrees by more than
/// its rounding bound, `4 eps (|P| / |a| + |P| / |b|)` radians for steps a and b between
/// points of size up to |P| (in world coordinates).
fn net_monotone(net: &Net, strict: Strict) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// Whether a patch's net is contained (#2343; owner on #2243): every control point on the
/// fill's side of every face (`convex`: in the material; else out of it), past a plane by at
/// most `tol`, past a curved face by at most `tol` plus how far that face's tangent planes
/// leave it within the net, `kappa L^2 / 2` (kappa its largest normal curvature there, L the
/// diagonal of the net's box): where the patch is G1 to a curved face, its next column lies on
/// those tangent planes by construction. With `margin`, by more than the rounding of the
/// distances, `16 eps` times the points' and faces' size in world coordinates.
fn net_contained(
    net: &Net,
    faces: &[Face],
    convex: bool,
    tol: f64,
    strict: Strict,
) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// The sign `t` is certified to have over the whole square (1 or -1, to `strict`'s slack),
/// 0 where neither.
fn certified_sign(t: &Tensor, strict: Strict) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// `sm_SbTDetWith`: `det(H, Hu, Hv, (V, 0))` of a homogeneous net and a polynomial vector
/// field V (3 components).
fn t_det_with(net: &Net, v: &[Tensor; 3]) -> Result<Tensor> { panic!("not supported in this build (Molding)") }

/// `sm_SbNormalField`: a setback patch's normal field (ruling (a)'s certificate): V (3
/// components) and `g > 0` with `V / g = (1 - v) N_A + v N_B`, `N_F` the unit normal field of
/// face F (`a` on the column `v = 0`, `b` on `v = 1`) from F's implicit form at the patch's
/// own points, turned to e's side: `N_F = G_F / q_F`, `G_F` and `q_F` polynomial in the net,
/// `|G_F| = q_F` wherever the point is on F. Cleared: `V = (1 - v) q_B G_A + v q_A G_B`,
/// `g = q_A q_B`. Along a column where the patch is G1 to its face, `V / g` is the patch's
/// unit normal there.
fn normal_field(net: &Net, a: &Face, b: &Face, e: Vec3) -> Result<([Tensor; 3], Tensor)> { panic!("not supported in this build (Molding)") }

/// `sm_SbNoMoreConcave`: ruling (a)'s certificate on a patch G1 to its faces `a` (along
/// `v = 0`) and `b` (`v = 1`): `II >= k I` (`k < 0`), II with the unit normal toward e's side.
/// With `Phi = w^3 |Pu x Pv|` and any `Q > 0`, `Phi >= 2 Q Phi^2 / (Q^2 + Phi^2)`
/// (`(Phi - Q)^2 >= 0`), equal where `Q = Phi`. `Q = s ot / g`, `ot = det(H, Hu, Hv, (V, 0))`
/// (V, g: [`normal_field`]), certified one-signed (s): `Q = Phi` along a column where the
/// patch is G1 to its face. Cleared of `(ot^2 + g^2 Phi^2) w^2 > 0`, with
/// `S = w^2 Phi^2 = J0 J2 - J1^2` (J the net's first fundamental form times `w^4`):
/// `s [D w^3 (l, m, n) + 2 |k| ot g S J]` PSD, `D = w^2 ot^2 + g^2 S`, certified as `s C11`,
/// `s C22`, `C11 C22 - C12^2 >= 0`. 1 certified, 0 a negative value found, -1 undecided (ot
/// not certified one-signed counts as undecided).
fn no_more_concave_net(
    net: &Net,
    a: &Face,
    b: &Face,
    e: Vec3,
    k: f64,
    strict: Strict,
) -> Result<i32> { panic!("not supported in this build (Molding)") }

/// `SmBlendSetback::NoMoreConcave`: the owner's ruling (a) on #85 on one setback patch (a
/// single Bezier span, as [`super::fill_hole`] makes them) G1 to `a` along its `v = 0` and to
/// `b` along `v = 1`: whether `II >= k I` (`k < 0`) over the whole patch, II taken with the
/// unit normal on `into`'s side (into the fill's convex side), certified by the faces' normal
/// field (exact along the columns): `Some(true)` certified, `Some(false)` refused (a value
/// below), `None` undecided.
///
/// # Errors
/// `SM_ERR_INVALID_INPUT` for a patch of more than one span or a k that is not negative.
pub fn no_more_concave(
    patch: &BSplineSurface,
    a: &Face,
    b: &Face,
    into: Vec3,
    k: f64,
) -> Result<Option<bool>> { panic!("not supported in this build (Molding)") }

/// `sm_SbGeometricRows`: a round's end rows from its geometry (owner, section 24): `jets`
/// (its jets at its end, 0 and 1) replaced by its end section as the rational quadratic arc
/// about its ball's centre (raised to the degree of the derivative's) and its derivative
/// across the end `T + beta(t) V(t)` in the round's tangent plane (T the unit normal of the
/// section's plane toward the rails' increasing parameter, V the arc's homogeneous tangent,
/// beta linear, set so that it runs along the rails at the ends): two parametrizations of
/// one round give the same rows. Returns the rows' degree.
fn geometric_rows(jets: &mut Vec<Vec<Hom>>, q: usize) -> core::result::Result<usize, Refusal> { panic!("not supported in this build (Molding)") }

/// `sm_SbLineSpine`: whether a constant round between faces `a` (its row's start `ends[0]`
/// on it) and `b` (`ends[1]`) has a line for its spine, by the one classification
/// ([`classify_blend_spine`]): the faces as their natural quadrics, offset through the
/// ball's centre (the row's circumcentre).
fn line_spine(a: &Face, b: &Face, ends: [Point3; 2], row: &[Hom], tol: f64) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// A round's end curvature is read from its jets, which every caller takes to second
/// order or more: `round_end_curvature` calls `round_jets(.., 2)`, and the curved fill takes
/// them to at least 2.
const WHY_CURVATURE_JETS: &str = "a round's end curvature is read from its jets, which every caller takes to second order or more (three rows)";

/// `sm_SbRoundRowK`: a round's least normal curvature along its end row (the owner's ruling
/// (a), the rounds' part of k), II with the unit normal toward e's side, to rounding. `jets`:
/// its jets there (0 ..= 2), the row a circular arc (a constant round's section about its
/// ball's centre C, radius r: its unit normal `(P - C) / r`, exactly, so `|Pu x Pv|` is
/// polynomial there). On the degree 2 net with those jets at `u = 0` (`P0 = H`,
/// `P1 = H + Hs / 2`, `P2 = H + Hs + Hss / 2`) restricted to `u = 0`: k is certified a lower
/// bound where `s w^4 r (l, m, n) - k sigma Dc J` is PSD on the row (`sigma Dc =
/// |det(H, Hs, Ht, (H_xyz - w C, 0))|`, s the side of o); the largest such k (bisection to
/// `1e-13` of it, each step certified) is taken, 0 where the row is certified not concave (an
/// end on a plane face exactly 0 along its rail, `plane_end`; a line spine's round, a
/// cylinder, 0 along its rails everywhere, `line`).
fn round_row_k(
    jets: &[Vec<Hom>],
    e: Vec3,
    plane_end: [bool; 2],
    line: bool,
) -> core::result::Result<f64, Refusal> { panic!("not supported in this build (Molding)") }

/// `SmBlendSetback::RoundEndCurvature`: a constant round's least normal curvature along its
/// end section (its `end`), II with the unit normal toward `into`, to rounding (the rounds'
/// part of ruling (a)'s k); 0 where the section is nowhere concave.
///
/// # Errors
/// [`Refusal`] where the section is not a circular arc, or its jets cannot be taken.
pub fn round_end_curvature(
    kernel: &Kernel,
    round: &Round<'_>,
    into: Vec3,
) -> core::result::Result<f64, Refusal> {
    let RoundJets { h, .. } = round_jets(kernel, round, 2)?;
    round_row_k(&h, into, [false, false], false)
}

/// A spring half matched to its round and to the interior map (`Side`).
#[derive(Debug, Clone, Default)]
struct Side {
    /// `m_vCol`: the column, degree `deg`.
    col: Vec<Hom>,
    /// `m_lDeg`.
    deg: usize,
    /// `m_vT`: the face's partials along it (Moebius applied).
    t: [Vec<Hom>; 2],
    /// `m_dLambda`: the round's speed off its end there.
    lambda: f64,
    /// `m_sD`: the interior map's field there (the column's derivative at the base point,
    /// negated, in the plane).
    d: P2,
}

/// What the corner's curved G1 fill is built from (`sm_SbGraphG1Curved`'s arguments).
pub(super) struct CurvedInput<'a, 'r> {
    /// `crWorldFaces`.
    pub faces: &'a [Face],
    /// `crRounds`.
    pub rounds: &'a [Round<'r>],
    /// `crWorldJets` (to order 2).
    pub jets: &'a [Vec<Vec<Hom>>],
    /// `crQIn`.
    pub qs: &'a [usize],
    /// `crRound`.
    pub round: &'a [usize],
    /// `crFace`.
    pub face: &'a [usize],
    /// `crRev`.
    pub rev: &'a [bool],
    /// `dTol`.
    pub tol: f64,
    /// Whether the certificate must hold by more than its own rounding bound (each test's
    /// slack halved: the growth naming a setback, #2343).
    pub margin: bool,
}

/// `sm_SbGraphG1Curved`: the G1 fill beside curved faces (module docs), least degree first.
#[allow(clippy::too_many_lines)] // the fork's one function
pub(super) fn graph_g1_curved(
    input: &CurvedInput<'_, '_>,
    stats: &mut FillStats,
) -> core::result::Result<Fill, Refusal> { panic!("not supported in this build (Molding)") }

/// [`super::containment`] beside a curved face (the fork's `Containment`, 37c9e1d): 0 where
/// every patch of `fill` is certified on the material's side of every face, out of the
/// material at a convex corner (`convex`), into it at a concave one; `f64::INFINITY` (the
/// fork's `HUGE_VAL`) where that is not certified. Each face's implicit form at a patch, of
/// the sign of its distance times its side: a plane's `w (X - X0) . N`; a cylinder's or cone's
/// `|U - h a|^2 - rho_w^2`, `U = H_xyz - w X0`, `h = U . a`, `rho_w = R w + slope h`; a
/// sphere's `|U|^2 - R^2 w^2`. It is certified one-signed over the patch in Bernstein form
/// (subdivided up to [`GRAPH_DEPTH`] times), the sign the material's. Along a setback
/// patch's column on the face (`v = 0` or `1`) the form vanishes to second order (the column
/// on the face, the patch G1 to it): there it is `v^2 R` (or `(1 - v)^2 R`), the division
/// exact in Bernstein form, and `R` is certified instead, its dropped coefficients checked to
/// be rounding (within `1e-11` of the form's scale; the sign test's slack `1e-12` of it).
///
/// # Errors
/// [`CornerInput::FillNotFromSetbackSplit`](crate::error::blend::CornerInput::FillNotFromSetbackSplit)
/// (`SM_ERR`) for a patch with a weight not positive, of more than one span, with fewer
/// control points than a one-span net of its degrees, or of degree below 2 across a face it
/// lies on: the fill is the caller's ([`super::containment`]).
pub(super) fn containment_curved(fill: &Fill, faces: &[Face], convex: bool) -> Result<f64> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nurbs::b_spline_curve::KnotType;
    use crate::nurbs::b_spline_surface::{BSplineSurfaceForm, CanonicalSurfaceData, SurfParamType};
    use crate::surface::surface::Surface;

    /// The quarter circle about the z axis from (1, 0) to (0, 1): its rational quadratic
    /// control points' (x, y) and weights.
    const QX: [f64; 3] = [1.0, 1.0, 0.0];
    const QY: [f64; 3] = [0.0, 1.0, 1.0];

    fn qw() -> [f64; 3] {
        [1.0, 0.5f64.sqrt(), 1.0]
    }

    /// A one-span patch of degree (2, q) swept about the z axis: u the quarter circle, v the
    /// rows `(rho, z, weight)` (`q + 1` of them), control point `(i, j)` at
    /// `(rho_j QX_i, rho_j QY_i, z_j)` of weight `QW_i weight_j`.
    fn swept(rows: &[[f64; 3]]) -> BSplineSurface {
        let q = rows.len() - 1;
        let (mut pts, mut ws) = (Vec::new(), Vec::new());
        for i in 0..3 {
            for row in rows {
                pts.push(Point3::new(row[0] * QX[i], row[0] * QY[i], row[1]));
                ws.push(qw()[i] * row[2]);
            }
        }
        BSplineSurface::create_canonical(&CanonicalSurfaceData {
            u_degree: 2,
            v_degree: q,
            control_points: &pts,
            form: BSplineSurfaceForm::Unspecified,
            u_multiplicities: &[3, 3],
            v_multiplicities: &[q + 1, q + 1],
            u_knots: &[0.0, 1.0],
            v_knots: &[0.0, 1.0],
            knot_type: KnotType::Unspecified,
            weights: Some(ws.as_slice()),
            uv_domain: None,
        })
        .unwrap()
    }

    /// A concave quadric about the z axis through the origin, the material outside it
    /// (side -1): a bore (cylinder R 5), a spherical cavity (R 5) or a countersink (cone of
    /// radius `4 + z`).
    fn bore() -> Face {
        Face {
            kind: FaceKind::Cylinder,
            radius: 5.0,
            side: -1.0,
            ..Face::default()
        }
    }

    fn cavity() -> Face {
        Face {
            kind: FaceKind::Sphere,
            ..bore()
        }
    }

    fn countersink() -> Face {
        Face {
            kind: FaceKind::Cone,
            radius: 4.0,
            slope: 1.0,
            ..bore()
        }
    }

    /// `no_more_concave` on patches lying ON a concave face, so G1 to it along both columns:
    /// a quarter of the bore (z 0 to 4), a piece of the spherical cavity (latitudes 0 to 45
    /// degrees) and a quarter of the countersink (z 0 to 3). On each, `II + |k| I` is
    /// singular wherever the face's least normal curvature k is reached (the cylinder's
    /// circumferential direction everywhere, every direction on the sphere, the cone's
    /// circumferential direction at z = 0). So the certificate must accept k = that least
    /// curvature (-1/5, -1/5, and the cone's `-1 / (rho sqrt(1 + slope^2))` at rho 4,
    /// `-1 / (4 sqrt 2)`): an equality, which a bound short of `|Pu x Pv|` on the columns
    /// refuses. It must refuse a k of smaller size, where the face is more concave than k
    /// allows (-1/10, -1/10, and 0.9 x the cone's): the check is not vacuous. A k that is
    /// not negative, NaN included, is invalid input.
    #[test]
    fn no_more_concave_accepts_the_equality_and_refuses_a_smaller_k_on_quadrics() {
        let (c45, t22, c22) = (0.5f64.sqrt(), det::tan(PI / 8.0), det::cos(PI / 8.0));
        // Each face's least normal curvature, from its geometry, II taken with the unit normal
        // into the material (away from the axis or centre), so a concave face curves away
        // from that normal and its normal curvatures are <= 0:
        // - bore, a cylinder of radius R = 5: the rulings are straight (0); the
        //   circumferential circle of radius R curves toward the axis, against the normal:
        //   -1/R = -1/5, the least, everywhere.
        let (bore, cavity, cone) = (bore(), cavity(), countersink());
        let k_bore = -1.0 / bore.radius;
        // - spherical cavity of radius R = 5: an umbilic surface, every direction -1/R = -1/5.
        let k_cavity = -1.0 / cavity.radius;
        // - countersink, a cone of radius rho = 4 + z (slope 1): its half-angle alpha has
        //   tan alpha = slope (45 degrees). The rulings are straight (0). The circumferential
        //   circle of radius rho has curvature 1/rho toward the axis, at the angle alpha to the
        //   surface normal, so by Meusnier its normal curvature is -cos(alpha) / rho =
        //   -1 / (rho sqrt(1 + slope^2)). It is most negative where rho is least: on the
        //   patch (z 0 to 3) at z = 0, rho = 4: -1 / (4 sqrt 2).
        let alpha = det::atan(cone.slope);
        let k_cone = -det::cos(alpha) / cone.radius;
        assert!((k_cone + 1.0 / (4.0 * 2f64.sqrt())).abs() <= 1e-15);
        // The smaller k (of less size): -1/10, half the bore's and cavity's, and 0.9 x the
        // cone's. Each face reaches its own least curvature on the patch, below that k, so
        // II >= k I fails there and the certificate must refuse.
        let cases = [
            (
                "bore",
                bore,
                vec![[5.0, 0.0, 1.0], [5.0, 4.0, 1.0]],
                k_bore,
                0.5 * k_bore,
            ),
            (
                "spherical cavity",
                cavity,
                // the meridian arc from latitude 0 to 45 degrees, the rational quadratic about
                // the centre: its middle control point at the tangents' meeting, (R, R tan
                // 22.5 deg), of weight cos 22.5 deg
                vec![
                    [5.0, 0.0, 1.0],
                    [5.0, 5.0 * t22, c22],
                    [5.0 * c45, 5.0 * c45, 1.0],
                ],
                k_cavity,
                0.5 * k_cavity,
            ),
            (
                "countersink",
                cone,
                // the ruling from (rho 4, z 0) to (rho 7, z 3), on rho = 4 + z
                vec![[4.0, 0.0, 1.0], [7.0, 3.0, 1.0]],
                k_cone,
                0.9 * k_cone,
            ),
        ];
        // into the material (outside the cavity): the fill's convex side were it a fill
        let into = Vec3::new(c45, c45, 0.0);
        for (name, face, rows, k, smaller) in cases {
            let patch = swept(&rows);
            assert_eq!(
                no_more_concave(&patch, &face, &face, into, k).unwrap(),
                Some(true),
                "{name}: the equality k {k} is certified"
            );
            assert_eq!(
                no_more_concave(&patch, &face, &face, into, smaller).unwrap(),
                Some(false),
                "{name}: k {smaller}, the face more concave than it allows, is refused"
            );
            for bad in [0.0, 0.1, f64::NAN] {
                assert!(
                    no_more_concave(&patch, &face, &face, into, bad).is_err(),
                    "{name}: k {bad} is invalid input"
                );
            }
        }
    }

    /// `round_end_curvature` on a torus round inside a bore: axis z, the tube's centre
    /// circle radius 10, tube radius 2; its section from -45 to 45 degrees about the tube's
    /// innermost point (rho 8), the rails along u (the circumferential quarter circle), ending
    /// at u = 0. With the normal toward the tube's centre the section's own curvature is
    /// +1/2 and the circumferential `-cos(phi) / (10 - 2 cos phi)`, least -1/8 at the
    /// section's MIDDLE (phi 0, not an end): k = -1/8. Turned the other way (the normal away
    /// from the tube's centre) the section is convex circumferentially and concave across:
    /// k = -1/2. Each is found by a certified bisection to `1e-13` of itself, each step's
    /// certificate within `1e-12` of its terms' size (a few times the curvature here): k
    /// within `1e-11` of itself. That bound holds because the least curvature sits at
    /// phi = 0, the row's parameter 1/2: the first midpoint split of this symmetric
    /// -45 to 45 degree section, where the halves' Bernstein end coefficients are the
    /// values there exactly, so the certificate's slack is not spent on the subdivision's
    /// enclosure (not because of the subdivision's depth). A section whose least point is
    /// not at a split (an asymmetric one) would need a looser bound.
    #[test]
    fn round_end_curvature_of_a_torus_round_in_a_bore() {
        // the tube's centre circle radius A = 10, its radius a = 2; the section's point at
        // angle phi from the innermost point is at rho = A - a cos(phi), z = a sin(phi):
        // phi = -45, 45 degrees at (A - a / sqrt 2, -+a / sqrt 2), and the middle control
        // point where their tangents meet, (A - a sqrt 2, 0), of weight cos 45 deg
        let (big_a, a) = (10.0, 2.0);
        let s2 = 2f64.sqrt();
        let c45 = 0.5f64.sqrt();
        let torus = Surface::from(swept(&[
            [big_a - a / s2, -a / s2, 1.0],
            [big_a - a * s2, 0.0, c45],
            [big_a - a / s2, a / s2, 1.0],
        ]));
        let round = Round {
            surface: &torus,
            along: SurfParamType::U,
            end: 0.0,
            corner_above: false,
        };
        let kernel = Kernel::default();
        let k_in = round_end_curvature(&kernel, &round, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let k_out = round_end_curvature(&kernel, &round, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        // The expected values from the radii. On a surface of revolution the principal
        // directions are the section and the circumferential circle, so the least normal
        // curvature at a point is the lesser of those two. With the unit normal n toward the
        // tube's centre:
        // - the section is a circle of radius a curving toward the tube's centre, along n:
        //   +1/a = +1/2;
        // - the circumferential circle of radius rho = A - a cos(phi) curves toward the z
        //   axis; n points away from the axis by cos(phi) (radially outward component), so by
        //   Meusnier its normal curvature is -cos(phi) / (A - a cos(phi)). Over |phi| <= 45
        //   deg it is least where cos(phi) is greatest, phi = 0 (the section's middle, not an
        //   end): -1 / (A - a) = -1/8.
        // So k = min(1/a, -1/(A - a)) = -1/8. Turned over (n away from the tube's centre)
        // both signs flip: the section -1/a = -1/2, the circumferential cos(phi) / rho >= 0,
        // so k = -1/a = -1/2.
        let want_in = (1.0 / a).min(-1.0 / (big_a - a));
        let want_out = -1.0 / a;
        assert_eq!((want_in, want_out), (-0.125, -0.5));
        assert!(
            (k_in - want_in).abs() <= 1e-11 * want_in.abs(),
            "toward the tube's centre: k {k_in}, not -1/8"
        );
        assert!(
            (k_out - want_out).abs() <= 1e-11 * want_out.abs(),
            "away from the tube's centre: k {k_out}, not -1/2"
        );
    }

    /// `containment_curved` beside a concave quadric (material outside, side -1): a
    /// quarter-cylinder patch about the bore's axis at radius 5.5 (z 0 to 3) lies in the
    /// material and is certified contained (0); at 4.5 it lies in the bore and is refused
    /// (infinite). Likewise a patch 0.5 outside and 0.5 inside the countersink (radius
    /// `4 + z`, so `4.5 + z` and `3.5 + z`). The patches are not setback patches of a cycle
    /// (`face` empty): no column is taken as lying on the face.
    #[test]
    fn containment_curved_accepts_a_contained_patch_and_refuses_one_past_the_face() {
        for (name, face) in [("bore", bore()), ("countersink", countersink())] {
            for off in [0.5, -0.5] {
                let rows: Vec<[f64; 3]> = [0.0, 3.0]
                    .iter()
                    .map(|&z| [face.radius + face.slope * z + off, z, 1.0])
                    .collect();
                let fill = Fill {
                    patches: vec![swept(&rows)],
                    ..Fill::default()
                };
                // The expected sign from the geometry: each patch's points lie at
                // distance rho_face(z) + off from the axis (a quarter circle at each z,
                // linear between z 0 and 3 along the face's own ruling direction, so the
                // radial offset is off all along). The material is outside the face
                // (side -1): off = +0.5 is in it, -0.5 is in the hole.
                let worst = containment_curved(&fill, &[face], true).unwrap();
                if off > 0.0 {
                    assert_eq!(worst, 0.0, "{name}, {off} into the material: contained");
                } else {
                    assert_eq!(worst, f64::INFINITY, "{name}, {off} past the face: refused");
                }
            }
        }
    }

    /// `containment_curved` on a setback patch's column lying on a face (`fill.face` names
    /// the face, so the form's `v^2` is divided out and its dropped `v^0`, `v^1`
    /// coefficients checked to be rounding), on a concave corner's side (`convex = false`)
    /// beside a sphere of radius 5 about the origin with the material inside it (side +1).
    /// There the fill must lie outside the sphere, out of the material. Each patch is the
    /// quarter circle in u swept along v by the rows `(rho, z)` `(5, 0)`, `(5 + b, 1)`,
    /// `(5 + c, 2)` (weights 1 in v), so `rho(v) = 5 + 2 b v + (c - 2 b) v^2`, `z = 2 v`,
    /// and its column v = 0 is the sphere's equator. The sphere's form at a point is
    /// `rho^2 + z^2 - 25` times the u-weight squared:
    /// - `b = 0, c = 1`: `rho = 5 + v^2`, the patch leaves the equator vertically, tangent to
    ///   the sphere (G1 to it there), and `rho^2 + z^2 - 25 = 14 v^2 + v^4 >= 0`: outside
    ///   the sphere everywhere, so contained (0). The form is `v^2 (14 + v^2)`, its `v^0`,
    ///   `v^1` coefficients 0.
    /// - `b = 0, c = -1`: `rho = 5 - v^2`, still tangent, but `-6 v^2 + v^4 < 0` on
    ///   `0 < v <= 1`: inside the sphere, in the material: refused (infinite). The defect
    ///   next to the accepted case is still caught after the division by `v^2`.
    /// - `b = 1/2, c = 1`: `rho = 5 + v`, outside the sphere (`10 v + 5 v^2 > 0`) but not
    ///   tangent to it along the column: the form's `v^1` coefficient is not rounding, so
    ///   the patch is not G1 to its face there and is refused (infinite), the conservative
    ///   side.
    #[test]
    fn containment_curved_on_a_column_lying_on_a_sphere() {
        let sphere = Face {
            kind: FaceKind::Sphere,
            radius: 5.0,
            side: 1.0,
            ..Face::default()
        };
        for (b, c, contained) in [(0.0, 1.0, true), (0.0, -1.0, false), (0.5, 1.0, false)] {
            let fill = Fill {
                patches: vec![swept(&[
                    [5.0, 0.0, 1.0],
                    [5.0 + b, 1.0, 1.0],
                    [5.0 + c, 2.0, 1.0],
                ])],
                face: vec![0],
                ..Fill::default()
            };
            let worst = containment_curved(&fill, &[sphere], false).unwrap();
            let want = if contained { 0.0 } else { f64::INFINITY };
            assert_eq!(worst, want, "rows b {b}, c {c}: {worst}");
        }
    }
}
