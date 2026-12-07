// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! Offset of a NURBS surface: exact for planes, offset generator curves for surfaces
//! of revolution and planar extrusions, point sampling, interpolation and knot removal
//! for free-form surfaces.
//!
//! Upstream: `source/SMLib/src/NL_SrfOffset.cpp` (only `N_SrfOffset`; the rest of the
//! file is compiled out by `NLIB_UNUSED`).
//!
//! | Rust                 | Upstream                        |
//! |----------------------|---------------------------------|
//! | [`Surface::offset`], [`Surface::offset_with`] | `N_SrfOffset` |
//! | `SLM`, `TOTAL_MAX`   | `slm`, `totalmax` (file statics) |
//! | `UNIT_SQUARE`        | `NL_UNITSQUARE`                 |
//!
//! Deviations:
//! - The output surface `surQ` and the memory stacks become the return value; errors
//!   are [`SolidError::Failed`] values (a [`NurbsFailure`] reason) with the upstream `NL_*_ERR` number instead of a
//!   flag plus the global `NL_ERROR` record. The `par` flag is
//!   [`OffsetParam`] (shared with [`Curve::offset_pt_sampling`]).
//! - Upstream ignores the error of two `N_SrfEvalPtPtDerivNormalFast` calls (the
//!   input's normal on the extrusion path, the result's normal on the revolution and
//!   extrusion paths) and reads the normal those calls left behind. The port
//!   reproduces that normal (`normal_left_by_failed_eval`) and, as upstream, returns
//!   the result's evaluation error unless the `N_SwapUV` that follows clears it.
//! - Upstream reads an unset tangent when `N_CrvEvalTangent` of the generator curve
//!   fails (its error is not checked); the port returns [`SolidError::InvalidInput`].
//!   The same holds when a revolution or extrusion comes back without a generator
//!   curve, and when a per-patch sample count `ceil(...)` is not finite or does not
//!   fit `NL_INDEX` (upstream casts it unchecked). Every other array access is bounds
//!   checked.
//! - `N_SrfReparamToInterval` errors are ignored, as upstream. `N_SrfCompress` only
//!   trims storage and is kept for fidelity. The unreachable `mu < 0 || mv < 0`
//!   check has no counterpart.
//! - Issue #471: [`OffsetOptions`] explicitly opts into a unit-direction extrusion
//!   test (and inherited-domain restoration on that path), plus independent u/v
//!   sampling. The latter scales the minimum density by relative span width, uses
//!   directional second derivatives with `|d|`, keeps one step on flat slivers even
//!   when capping the grid, and reserves part of `tol` for knot removal. Defaults
//!   retain the unmodified C++ algorithm and differential-test tolerances.
//!   With inherited parameters, fits are checked on cell edges and centers and
//!   refined for at most 24 iterations, still within the 10000-point grid budget;
//!   exhausting either bound returns an error instead of an unchecked surface.
//! - Cancellation: `offset_cancellable` (crate-private) passes a cancel token (#2136, #2372) to its profile offsets; `offset` and `offset_with` pass none.

use crate::error::{nurbs::NurbsFailure, Result, SolidError};
use crate::math::det;
use crate::math::{max2, Vec3};
use crate::nurbs::crv_basic::{ConicType, Curve};
use crate::nurbs::crv_fit::p1::interp_knot_vector;
use crate::nurbs::crv_offset::OffsetParam;
use crate::nurbs::geom::{normalize, pt_along_vector, Rectangle, LINE_TOL};
use crate::nurbs::index::{get, set, storage, sx, ux};
use crate::nurbs::knots::{KnotVector, Side};
use crate::nurbs::math::{float_op_is_bad, CPoint, FloatOp, MODEL_TOL};
use crate::nurbs::srf_adv::p1::offset_get_max_deriv;
use crate::nurbs::srf_adv::p3::grid_pts_normals;
use crate::nurbs::srf_basic::{Direction, Surface};
use crate::nurbs::srf_common::{corner_pts, extrude_crv, revolved_srf};
use crate::nurbs::srf_fit::{interp_given_knots, lst_sq_approx, param_values};
use crate::nurbs::srf_nurb::SurfaceKind;
use crate::nurbs::srf_tool::p1::decompose_to_bez;
use crate::nurbs::srf_tool::p3::remove_all_knots;

const OP: &str = "nurbs::srf_offset::Surface::offset";

/// Upstream `slm`: sample count above which a patch's count is bounded by its area.
const SLM: f64 = 1000.0;
/// Upstream `totalmax`: largest number of sampled grid points.
const TOTAL_MAX: isize = 10000;

/// Upstream `NL_UNITSQUARE`.
const UNIT_SQUARE: Rectangle = Rectangle::new(0.0, 1.0, 0.0, 1.0);

/// Optional corrections to `N_SrfOffset` (issue #471). The default preserves SMLib.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct OffsetOptions {
    /// Compare unit extrusion and profile-normal directions, independent of extrusion
    /// length. Preserve the input domain when the inherited extrusion shortcut runs.
    pub normalize_extrusion_direction: bool,
    /// Choose independent u/v sample counts from each patch's directional curvature
    /// and relative span width, instead of a shared minimum for every patch.
    /// Inherited fits also refine cells whose sampled offset error exceeds `tol/2`.
    pub condition_sampling: bool,
}

const fn invalid(reason: &'static str) -> SolidError {
    SolidError::InvalidInput {
        operation: OP,
        reason,
    }
}

/// `(NL_INDEX)del` of a sample count (`del >= 0`, already rounded up): errors where
/// upstream's cast to the 64-bit `NL_INDEX` is undefined (not finite, negative or
/// `>= 2^63`). A count above `isize::MAX` (32-bit targets) saturates; every caller
/// only compares such a count with [`SLM`].
fn count(del: f64) -> Result<isize> { panic!("not supported in this build (Molding)") }

/// The normal `N_SrfEvalPtPtDerivNormalFast` leaves in its `N` output when it fails
/// (upstream reads it without checking the error): zero when the derivatives fail or
/// a partial derivative cannot be normalised, the unnormalised cross product of the
/// unit partials when only its normalisation fails, else whatever the pole evaluator
/// `N_SrfEvalPtNormalAtPole` left there.
fn normal_left_by_failed_eval(sur: &Surface, u: f64, v: f64, ufl: Side, vfl: Side) -> Vec3 { panic!("not supported in this build (Molding)") }

/// `N` after `N_SrfEvalPtNormalAtPole` with `n` in it on entry.
fn pole_normal(sur: &Surface, u: f64, v: f64, ufl: Side, vfl: Side, n: Vec3) -> Vec3 { panic!("not supported in this build (Molding)") }

/// `N_SrfEvalPtPtDerivNormalFast` at `(u, v)` with `NL_RIGHT` flags whose error
/// upstream does not check: the error and the normal left in `N`.
fn unchecked_normal(sur: &Surface, u: f64, v: f64) -> (Result<()>, Vec3) { panic!("not supported in this build (Molding)") }

/// Unit tangent of `cur` at its start (`N_CrvEvalTangent` with `NL_RIGHT`), whose
/// error upstream does not check.
fn start_tangent(cur: &Curve) -> Result<Vec3> { panic!("not supported in this build (Molding)") }

/// The common tail of the revolution and extrusion paths: swap u and v of `sur_q`
/// when its normal at the domain corner opposes `np`. Returns the result's
/// evaluation error unless the swap clears it, as upstream.
fn orient(mut sur_q: Surface, np: Vec3) -> Result<Surface> { panic!("not supported in this build (Molding)") }

impl Surface {
    /// Offset at distance `d` of this G1 continuous surface along its unit normal
    /// (`N_SrfOffset`).
    ///
    /// The type is recognised with [`Surface::surface_type`] and tolerance `eps`. A
    /// plane is offset exactly (translated, or with `par` other than
    /// [`OffsetParam::Inherited`] rebuilt as a bilinear patch on `[0,1]^2`). A sphere,
    /// torus, cone, cylinder or surface of revolution with a profile plane offsets
    /// its profile ([`Curve::offset_pt_sampling`]) and revolves it again; an
    /// extrusion of a planar curve along the plane normal offsets and extrudes the
    /// curve. Either result has u and v swapped when its normal at the domain corner
    /// opposes the input's. Any other surface is sampled on every Bezier patch with a
    /// density from [`offset_get_max_deriv`] and `tol` (at most 10000 points), the
    /// offset points are interpolated with degrees `(pp, qq)` (or approximated by a
    /// bicubic least-squares fit for a computed parametrisation), knots are removed
    /// within `tol`, and the result is reparametrised to the input's domain.
    /// Self-intersections and other offset anomalies are not checked.
    ///
    /// # Errors
    ///
    /// The errors of [`Surface::surface_type`], [`normalize`] (a degenerate plane),
    /// [`Surface::eval_pt_deriv_normal_fast`], [`Curve::offset_pt_sampling`], the
    /// surface constructors, [`decompose_to_bez`], [`offset_get_max_deriv`],
    /// [`grid_pts_normals`], the fitting routines and [`remove_all_knots`];
    /// [`NurbsFailure::Numerical`] when `1 / tol` is not computable;
    /// [`SolidError::InvalidInput`] where upstream's behaviour is undefined (see the
    /// module docs).
    pub fn offset(
        &self,
        d: f64,
        pp: usize,
        qq: usize,
        par: OffsetParam,
        eps: f64,
        tol: f64,
    ) -> Result<Surface> {
        self.offset_with(d, pp, qq, par, eps, tol, OffsetOptions::default())
    }

    /// [`Surface::offset`] with explicit corrections to upstream's extrusion test
    /// and sliver-span sampling. See [`OffsetOptions`].
    pub fn offset_with(
        &self,
        d: f64,
        pp: usize,
        qq: usize,
        par: OffsetParam,
        eps: f64,
        tol: f64,
        options: OffsetOptions,
    ) -> Result<Surface> {
        self.offset_cancellable(d, pp, qq, par, eps, tol, options, None)
    }

    /// [`Surface::offset_with`] whose profile offsets poll `cancel` (#2136, #2372)
    /// ([`Curve::offset_pt_sampling`]'s sample and knot removal loops) and return
    /// `Cancelled` once it fires; `None`, or a token that never fires, changes nothing.
    ///
    /// # Errors
    ///
    /// As [`Surface::offset_with`]; `Cancelled` when `cancel` fires.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn offset_cancellable(
        &self,
        d: f64,
        pp: usize,
        qq: usize,
        par: OffsetParam,
        eps: f64,
        tol: f64,
        options: OffsetOptions,
        cancel: Option<&crate::kernel::CancelToken>,
    ) -> Result<Surface> { panic!("not supported in this build (Molding)") }

    /// The free-form path of [`Surface::offset`].
    fn offset_general(
        &self,
        d: f64,
        pp: usize,
        qq: usize,
        par: OffsetParam,
        tol: f64,
        condition_sampling: bool,
    ) -> Result<Surface> { panic!("not supported in this build (Molding)") }

    /// Fit inherited parameters and refine only directions with measured error.
    /// This is a bounded sampling check, not a proof against offset singularities.
    fn offset_refined(
        &self,
        d: f64,
        p: usize,
        q: usize,
        mut u: Vec<f64>,
        mut v: Vec<f64>,
        tol: f64,
    ) -> Result<Surface> { panic!("not supported in this build (Molding)") }

    /// The `del >= slm` branch of `N_SrfOffset` on this unit-square Bezier patch:
    /// moves every control point along the unit normal at its uniform parameter.
    fn offset_patch_net(&mut self, d: f64, p: usize, q: usize) -> Result<()> { panic!("not supported in this build (Molding)") }
}

/// Insert each requested midpoint, keeping the existing parameters and their order.
fn refine_parameters(parameters: &[f64], refine: &[bool]) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

/// Sample parameters of one direction: `ns[j]` equal steps on the `j`-th non-zero
/// knot span of `kn` (degree `p`, highest knot index `r`), `hi + 1` values.
fn sample_params(kn: &[f64], p: isize, r: isize, ns: &[isize], hi: isize) -> Result<Vec<f64>> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nurbs::crv_fit::p1::ParamMethod;
    use crate::nurbs::math::NOW;
    use crate::nurbs::srf_tool::p1::insert_knot;

    fn check_offset(s: &Surface, q: &Surface, d: f64, tol: f64) {
        assert_eq!(s.parameter_bounds(), q.parameter_bounds());
        let b = s.parameter_bounds();
        for i in 0..=40 {
            for j in 0..=20 {
                let u = b.ul + (b.ur - b.ul) * (f64::from(i) / 40.0);
                let v = b.vb + (b.vt - b.vb) * (f64::from(j) / 20.0);
                let e = s
                    .eval_pt_deriv_normal_fast(u, v, Side::Left, Side::Left)
                    .unwrap();
                let p = q.eval(u, v, Side::Left, Side::Left).unwrap();
                let error = (p - pt_along_vector(e.p, d, e.n)).length();
                assert!(error <= tol, "u={u} v={v} error={error} tol={tol}");
            }
        }
    }

    #[test]
    fn conditioned_sampling_handles_slivers_in_either_parameter_direction() {
        for width in [2.1e-4, 1e-6] {
            let s = grid(3, 3, |x, y| 0.2 * x * x - 0.1 * y * y + 0.05 * x * y);
            let s = insert_knot(&s, 0.5, 3, Direction::U).unwrap();
            let mut s = insert_knot(&s, 0.5 + width, 3, Direction::U).unwrap();
            s.reparam_to_interval(Rectangle::new(20.0, 60.0, -2.0, 3.0), Direction::UV)
                .unwrap();
            for _ in 0..2 {
                for d in [-0.25, 0.25] {
                    let q = s
                        .offset_with(
                            d,
                            3,
                            3,
                            OffsetParam::Inherited,
                            1e-6,
                            1e-4,
                            OffsetOptions {
                                condition_sampling: true,
                                ..OffsetOptions::default()
                            },
                        )
                        .unwrap();
                    check_offset(&s, &q, d, 1e-4);
                    assert!(q
                        .cpts()
                        .iter()
                        .flatten()
                        .all(|p| p.to_euclid().length() < 10.0));
                }
                s.swap_uv();
            }
        }
    }

    #[test]
    fn extrusion_test_is_independent_of_length_and_rejects_oblique_axes() {
        let options = OffsetOptions {
            normalize_extrusion_direction: true,
            ..OffsetOptions::default()
        };
        for length in [0.1, 100.0] {
            for tilt in [1e-8, 1e-3] {
                for dir in [Direction::U, Direction::V] {
                    let mut curve = Curve::new(
                        vec![
                            CPoint::from_point(Vec3::new(0.0, 0.0, 0.0)),
                            CPoint::from_point(Vec3::new(1.0, 2.0, 0.0)),
                            CPoint::from_point(Vec3::new(3.0, 1.0, 0.0)),
                            CPoint::from_point(Vec3::new(4.0, 0.0, 0.0)),
                        ],
                        3,
                        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                    )
                    .unwrap();
                    let mut s =
                        extrude_crv(&mut curve, Vec3::new(tilt, 0.0, 1.0), length, dir).unwrap();
                    s.reparam_to_interval(Rectangle::new(20.0, 60.0, -2.0, 3.0), Direction::UV)
                        .unwrap();
                    let q = s
                        .offset_with(0.1, 3, 3, OffsetParam::Inherited, 1e-6, 1e-4, options)
                        .unwrap();
                    let expected = if tilt == 1e-3 {
                        (3, 3)
                    } else if dir == Direction::U {
                        (1, 3)
                    } else {
                        (3, 1)
                    };
                    assert_eq!(q.degrees(), expected);
                    check_offset(&s, &q, 0.1, 1e-4);
                }
            }
        }
    }

    fn grid(n: usize, m: usize, f: impl Fn(f64, f64) -> f64) -> Surface {
        let net: Vec<Vec<CPoint>> = (0..=n)
            .map(|i| {
                (0..=m)
                    .map(|j| {
                        let (x, y) = (i as f64, j as f64);
                        CPoint::new(x, y, f(x, y), NOW)
                    })
                    .collect()
            })
            .collect();
        let kn = |n: usize| {
            let mut k = vec![0.0; 4];
            for i in 1..n - 2 {
                k.push(i as f64 / (n - 2) as f64);
            }
            k.extend([1.0; 4]);
            k
        };
        Surface::new(net, 3, 3, kn(n), kn(m)).unwrap()
    }

    #[test]
    fn plane_offset_translates() {
        let s = grid(3, 3, |_, _| 0.0);
        let q = s
            .offset(0.5, 3, 3, OffsetParam::Inherited, 1e-3, 1e-4)
            .unwrap();
        for row in q.cpts() {
            for pw in row {
                assert!((pw.to_euclid().z.abs() - 0.5).abs() < 1e-12);
            }
        }
        let q = s
            .offset(
                0.5,
                3,
                3,
                OffsetParam::Fit(ParamMethod::ChordLength),
                1e-3,
                1e-4,
            )
            .unwrap();
        assert_eq!(q.degrees(), (1, 1));
    }

    #[test]
    fn freeform_offset_is_at_distance() {
        let s = grid(4, 4, |x, y| 0.2 * x * x - 0.1 * y * y + 0.05 * x * y);
        let d = 0.25;
        let q = s
            .offset(d, 3, 3, OffsetParam::Inherited, 1e-6, 1e-4)
            .unwrap();
        let e = s
            .eval_pt_deriv_normal_fast(0.0, 0.0, Side::Left, Side::Left)
            .unwrap();
        let o = pt_along_vector(e.p, d, e.n);
        let a = q.cpt(0, 0).unwrap().to_euclid();
        assert!((a - o).length() < 1e-6);
    }

    #[test]
    fn large_patches_take_area_bound_and_total_cap() {
        let s = grid(5, 5, |x, y| 300.0 * (x * x - y * y) + 100.0 * x * y);
        let tol: f64 = 1e-4;
        // The sample count of some patch exceeds `slm`.
        let f1 = det::powf(1.0 / tol, 0.34);
        let big = decompose_to_bez(&s).unwrap().iter().flatten().any(|b| {
            let mut b = b.clone();
            b.reparam_to_interval(UNIT_SQUARE, Direction::UV).unwrap();
            let md = offset_get_max_deriv(&b, 0.5).unwrap();
            let num = 0.125 * (md.muu + md.mvv) + 0.25 * md.muv;
            (f1 * max2(6.0, num.sqrt())).ceil() >= SLM
        });
        assert!(big);
        let q = s
            .offset(0.5, 3, 3, OffsetParam::Inherited, 1e-2, tol)
            .unwrap();
        assert_eq!(q.degrees(), (3, 3));
    }

    #[test]
    fn bad_tolerance() {
        let s = grid(4, 4, |x, y| 0.2 * x * x - 0.1 * y * y);
        let e = s.offset(0.1, 3, 3, OffsetParam::Inherited, 1e-6, 0.0);
        assert!(matches!(
            e,
            Err(ref e) if matches!(e.nurbs_failure(), Some(NurbsFailure::Numerical))
        ));
    }

    #[test]
    fn sample_counts_follow_the_nl_index_cast() {
        assert_eq!(count(3.0).unwrap(), 3);
        // Finite counts beyond 1e15 cast fine upstream (and lose to `slm`).
        assert!(count(1.0e16).unwrap() >= 1000);
        assert!(count(f64::INFINITY).is_err());
        assert!(count(f64::NAN).is_err());
        assert!(count(9.3e18).is_err());
        assert!(count(-1.0).is_err());
    }
}
