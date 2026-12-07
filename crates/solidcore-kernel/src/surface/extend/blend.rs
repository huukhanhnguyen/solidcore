// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! A procedural blend extended by its definition ([`Surface::extended_by_distance`] on a
//! [`ProceduralBlend`]): across its section, past a side the definition's t runs across.
//!
//! Not upstream: upstream extends a blend's net as any B-spline's (the base class), which
//! leaves the definition behind. Here the result is again a blend: the same definition, its
//! net continued, and its bound against the definition re-derived for the continued part.
//!
//! **Across (t).** The definition's section is exact in t: the chord (order 0, linear,
//! weight 1) or the ball's circle (order 1, the rational quadratic arc with weights 1,
//! `c = cos(theta / 2)`, 1, `c` in `(0, 1]` for an arc under a half turn). Past a foot, the
//! section continued is the same chord or circle. The net is continued Natural across the
//! side ([`Continuity::Natural`] on the net: on its homogeneous rows, the same rational
//! polynomial continued). Its distance from the definition there, at a fixed s (the map
//! `(s, t) = a + b (p, q)` is separable), follows from the source's bound `eps` in closed
//! form: with `W` the section's weight and `V` the net's (polynomials in t of degrees `d_S`
//! and `d_B`), `E = V (W S) - W (V B)` is a polynomial of degree `m = d_S + d_B` with
//! `|E| <= max W max V eps` on the source's t range `[t0, t1]`; past it, by Chebyshev's
//! extremal property, `|E(t)| <= max |E| T_m(x)`, `x = |2 t - t0 - t1| / (t1 - t0)`, so
//!
//! `|S - B|(t) <= eps T_m(x) (max_[t0, t1] W max V) / (min W min V)`
//!
//! over the extension. `W` is 1 for the chord; for the arc `1 - 2 t (1 - t) (1 - c)`: at
//! most `1 + 2 max(0, t (t - 1))` (1 on `[0, 1]`), at least 1 off `(0, 1)` and above 1/2 on
//! it. `max V` is the source net's largest control weight, `min V` the result's least (its
//! convex hull: every weight positive, as the Natural extension proves). The result's
//! bound is `max(eps, eps G + the extension's rounding)`, the growth `G` rounded up.
//!
//! A G^n section (order `n >= 2`) is the same argument with `d_S = 3 n + 1` and its weight
//! `W = A B^n C^n` (`A = (1 - t)^(n+1) + t^(n+1)`, `B = 1 - w + w t`, `C = 1 - w t`), bounded
//! in closed form over a proved range of its thumbweight `w`: a constant one, or the equal
//! area one's enclosure from its certificate's interval Newton roots (the stations' own w's
//! padded would be no proof). `A` grows with `|t - 1/2|`; `B` and `C` are bilinear in `(t,
//! w)`, their extremes at the corners of the (t range) x (w range) box. A corner past which
//! `B` or `C` is not positive is a weight that vanishes: refused.
//!
//! **Along the spine (s).** Past the definition's end station (the side its last or first
//! station, the net on its whole section `t in [0, 1]`, s along u): the definition is
//! continued to a new station `s_new` (its leader and law by their end spans' polynomials,
//! its seeds by a span to the new station, as the construction's seeds are the feet's
//! Hermite curves on the stations), and the net gains that span of the construction's:
//! the stations at the end and at `s_new` solved, the span's Hermite rows
//! ([`span_of_definition`], the construction's `NetForm::span`) certified against the
//! definition ([`gn_certify_span`]'s bound), and joined after the source's net at
//! multiplicity 3 (the construction's own joints), scaled to its weights. A side INSIDE the
//! spine (a piece of the blend cut across it) runs the definition's spans already there
//! first: each span the extension crosses solved and certified the same way, the part of
//! it past the side (or up to `s_new`) its Hermite rows' cubic Bezier cut there (blossoms),
//! each part joined at multiplicity 3 and scaled to the row before it; then past the end
//! as above. The source's net is kept bit for bit; each part's first row is the row before
//! it, so its bound against its span's rows is the joint's row difference
//! ([`net_distance`]). The result's bound: `max(eps, the largest part's certificate +
//! joint, + three floors + rounding)`. The distance is solved as any extension's
//! ([`Surface::extended_by_distance`]), measured on the net; an ask whose station does not
//! solve, whose foot leaves a B-spline support's box (an analytic support continued is still itself), or whose span is not proved, works as one
//! whose weights are not positive: the refusal names the longest that does.
//!
//! [`gn_certify_span`]: crate::blend::fillet_section::certificate::gn_certify_span
//!
//! Deviations: none (no upstream counterpart). No recursion.

use super::{keeps, op_err, solve, Continuity, Extended, Local, Made, H, OP, REL};
use crate::blend::fillet_section::continuation::{
    growth, net_weights, section_degree, section_weight_range,
};
use crate::blend::fillet_section::recertify::recertify_with_thumbweight;
use crate::blend::fillet_section::recertify::{
    net_distance, precision_floor, span_of_definition, DefinitionSpan,
};
use crate::blend::fillet_section::section::{param, param_in, GN_THUMBWEIGHT_EQUAL_AREA};
use crate::blend::fillet_section::station::GnStation;
use crate::error::surface::SurfaceFailure;
use crate::error::{Failure, Result, SolidError, SM_ERR};
use crate::geom::extent2d::Extent2d;
use crate::kernel::Kernel;
use crate::math::Vec3;
use crate::nurbs::b_spline_curve::BSplineCurve;
use crate::nurbs::b_spline_surface::BSplineSurface;
use crate::nurbs::math::{gamma, CPoint, NOW};
use crate::surface::implicit::AnalyticSupport;
use crate::surface::procedural_blend::ProceduralBlend;
use crate::surface::side::BoxSide;
use crate::surface::surface::{Surface, SurfaceKind};

/// The blend `pb` extended `distance` past side `side` of `dom` (module docs).
pub(super) fn blend_extended(
    k: &Kernel,
    pb: &ProceduralBlend,
    dom: &Extent2d,
    at: &Extent2d,
    side: BoxSide,
    distance: f64,
) -> Result<Option<Extended>> { panic!("not supported in this build (Molding)") }

/// The thumbweight of `pb`'s G^n section over its face, `[lo, hi]`: a constant one, or the
/// equal area one's proved enclosure from its certificate's interval Newton roots
/// ([`recertify_with_thumbweight`]).
fn thumbweight(k: &Kernel, pb: &ProceduralBlend) -> Result<[f64; 2]> { panic!("not supported in this build (Molding)") }

/// Along the spine: the definition continued past its end station and its net by one more
/// span of the construction's (module docs).
fn along(
    k: &Kernel,
    pb: &ProceduralBlend,
    dom: &Extent2d,
    at: &Extent2d,
    side: BoxSide,
    distance: f64,
) -> Result<Option<Extended>> { panic!("not supported in this build (Molding)") }

/// One span of a definition an extension along its spine runs: the span, the part of it
/// it runs (`[x, y]` of its own parameter in `[0, 1]`, in s's direction) and that part's
/// length in the net's parameter.
#[derive(Clone)]
struct Piece {
    span: DefinitionSpan,
    part: [f64; 2],
    length: f64,
}

/// The span an ask along the spine runs (`span`, [`span_of_definition`]'s), or `None` for an
/// ask that does not work, as a weight not positive: a station that does not solve, a foot
/// off its support (`feet`, [`feet_on`]), a span not proved, or a span that failed with an
/// invalid input or a routine's failure ([`SolidError::is_failed_routine`]). Work given up (a
/// cancellation, or a certificate that spent its work budget:
/// [`SolidError::is_unported_or_cancelled`]) is passed on, never another ask.
pub(super) fn span_of_ask(
    span: Result<DefinitionSpan>,
    feet: impl FnOnce(&DefinitionSpan) -> Result<bool>,
) -> Result<Option<DefinitionSpan>> { panic!("not supported in this build (Molding)") }

/// The knots after the source's joint for `pieces` from `end` by `e` in all: each part's
/// end at multiplicity 3 (the construction's own joints), the last clamped (4), at exactly
/// `end + e`.
fn joints(end: f64, e: f64, pieces: &[Piece]) -> Vec<f64> { panic!("not supported in this build (Molding)") }

/// The cubic Bezier `p` over `[t0, t1]` of its parameter: its blossoms `B(t0^(3-i), t1^i)`.
fn sub_bezier(p: [H; 4], t0: f64, t1: f64) -> [H; 4] { panic!("not supported in this build (Molding)") }

/// The extension's rows past the source's joint for `pieces` (outward), each part's rows
/// scaled to the weight of the row before it (the source's joint row for the first), and
/// for each piece its rows against its span's ([`piece_distance`]) with its scale.
#[allow(clippy::type_complexity)]
fn pieces_rows(
    source: &Local,
    pieces: &[Piece],
    up: bool,
    t_reversed: bool,
) -> Result<(Vec<Vec<H>>, Vec<(Vec<(Vec<H>, Vec<H>)>, f64)>)> { panic!("not supported in this build (Molding)") }

/// `|B - H|` over the piece: `piece[j]` the net's rows along s at across index j (the
/// source's joint row, then the scaled span rows) and the span's own rows (scaled by
/// `scale`, the same surface), as [`net_distance`] bounds two nets.
fn piece_distance(piece: &[(Vec<H>, Vec<H>)], scale: f64) -> Result<f64> { panic!("not supported in this build (Molding)") }

/// A curve of the definition (its leader, law or a seed) continued to `s_new` past its
/// high end (`up`) or its low end: its end span's polynomial continued
/// ([`Local::natural`]), its own points and knots kept. A curve already reaching `s_new`
/// is itself.
fn continued_curve(c: &BSplineCurve, s_new: f64, up: bool) -> Result<BSplineCurve> { panic!("not supported in this build (Molding)") }

/// The definition continued to `s_new` past its end station (`up`: its last), on the
/// source's net: its leader and law continued ([`continued_curve`]), and its seeds given a
/// station at `s_new`, their end span continued (the stations' Newton guesses there).
fn continued_definition(pb: &ProceduralBlend, s_new: f64, up: bool) -> Result<ProceduralBlend> { panic!("not supported in this build (Molding)") }

/// The seeds as the feet's Hermite curves on the stations (as the construction makes
/// them): each seed's new span's three points from the end span's stations `[lo, hi]` (in
/// s), its own points before kept.
fn hermite_seeds(next: &mut ProceduralBlend, stations: &[GnStation], up: bool) -> Result<()> { panic!("not supported in this build (Molding)") }

/// Whether every foot of the span's stations is on its support: on its natural box, or
/// anywhere on an analytic support (plane, cone, sphere, torus). The stations are solved on
/// the support's net continued past its knots ([`crate::blend::fillet_section::station`]);
/// an analytic's net continued is still on the analytic (its implicit equation composed
/// with the homogeneous net is a polynomial identity, so it holds on the continuation,
/// wherever the weight is not zero), so a foot off its box is still on the surface. A
/// B-spline's continuation is no longer its face's surface: a foot off its box is not on it.
fn feet_on(k: &Kernel, pb: &ProceduralBlend, span: &DefinitionSpan) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// Maximum number of cubic spans added past a blend's end station in a single spine extension.
const MAX_EXT_SPANS: usize = 32;

/// One marched span past the definition's end station, with the definition after its
/// certified Hermite seeds were installed.
struct MarchedSpan {
    s_start: f64,
    s_end: f64,
    span: DefinitionSpan,
    def_after: ProceduralBlend,
}

/// Incremental prefix cache of spans marched outward past a blend's end station.
struct MarchCache {
    base: ProceduralBlend,
    start_s: f64,
    cur_def: ProceduralBlend,
    s_cur: f64,
    h_cur: f64,
    spans: Vec<MarchedSpan>,
    /// True once further marching past `s_cur` cannot advance (failed certification or hit cap).
    blocked: bool,
}

impl MarchCache {
    fn new(base: ProceduralBlend, start_s: f64, h_init: f64) -> Self { panic!("not supported in this build (Molding)") }

    #[allow(clippy::too_many_arguments)]
    fn take_to(
        &mut self,
        k: &Kernel,
        target: f64,
        s_new: f64,
        up: bool,
        rate: f64,
        least: f64,
        least_s: f64,
        finalize: bool,
    ) -> Result<Option<(ProceduralBlend, Vec<Piece>)>> { panic!("not supported in this build (Molding)") }
}
