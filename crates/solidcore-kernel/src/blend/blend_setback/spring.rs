// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The spring curve on a face at a setback corner: the curve from one round's rail end to the
//! next one's, exactly on the face and tangent to both rails, built in the face's rational
//! parameter plane (solidcore#2343, built in solidcore from the SolidCraft fork's work in
//! progress on smlib#85 part C, `SmBlendSetback::SpringCurve` at tangency-labs/smlib
//! 37c9e1d; no fork commit).
//!
//! The parameter plane: a plane's own coordinates along two unit directions in it; a
//! cylinder's or cone's `(t, h)`, `t = tan(theta / 2)` about the axis from the radial
//! direction `e1` halfway between P's and Q's, h along the axis; a sphere's stereographic
//! plane `(a, b)` from the point opposite the middle of P's and Q's directions. A tangent T
//! at a point maps by the parametrization's differential: `dtheta = T . e_theta / rho`,
//! `dt = (1 + t^2) dtheta / 2`, `dh = T . axis`; on the sphere `(a, b) = (u1, u2) / (R + u3)`,
//! u the point's coordinates from the centre along `(e1, e2, m)`, so
//! `da = (du1 (R + u3) - u1 du3) / (R + u3)^2`. The parabola `(P^, X^, Q^)`, `X^` where
//! `P^ + a dP^` meets `Q^ - b dQ^` (`a, b > 0`), mapped up (Hoschek 1992: a quadric's
//! quadratic rational parametrization maps a parameter-plane curve of degree n to a rational
//! curve of degree 2n on it; Dietz, Hoschek and Juttler 1993):
//! - cylinder: `W = 1 + t^2`, `(X, Y) = R (1 - t^2, 2 t)`, the axial `h W` of degree 6
//!   replaced by the quartic with its end values and derivatives (its middle coefficient its
//!   neighbours' mean): the curve stays on the cylinder (`X^2 + Y^2 = R^2 W^2` whatever the
//!   axial coordinate) and keeps its end tangents, degree 4;
//! - cone: `W = 1 + t^2`, `(X, Y) = rho(h) (1 - t^2, 2 t)`, the axial `h W`, all of degree 6;
//! - sphere: `W = 1 + a^2 + b^2`, `R (2 a, 2 b, 1 - a^2 - b^2)` about the centre, degree 4;
//! - plane: the parabola itself, degree 2.
//!
//! | Rust                 | Fork (`SmBlendSetback`, 37c9e1d)  |
//! |----------------------|-----------------------------------|
//! | [`spring_curve`]     | `SmBlendSetback::SpringCurve`     |
//! | [`SpringCurve`], [`SpringHalf`] | its out-params `rFromP`, `rFromQ`, `pTanP`, `pTanQ` |
//!
//! Deviations: the halves and their partials are returned as homogeneous control points, not
//! as flat arrays; the reason of a refusal is the [`Refusal`]'s. The parameter plane, its
//! frame and the closures `toPlane` and `tangents` are [`FacePlane`]'s (moved unchanged). No
//! recursion.

use super::face_plane::FacePlane;
use super::{axpy, bern_elevate, bern_mul, el, el_mut, past_table, Bern, Refusal, HOM_ZERO};
use super::{Face, FaceKind};
use crate::math::{Point3, Vec3, EFF_ZERO};

/// One half of a spring curve, from its rail end (`curve[0]`) to the base point (its last
/// control point).
#[derive(Debug, Clone, PartialEq)]
pub struct SpringHalf {
    /// Its homogeneous Bernstein coefficients `(x w, y w, z w, w)`: of degree 2 on a plane, 4
    /// on a cylinder or sphere, 6 on a cone.
    pub curve: Vec<[f64; 4]>,
    /// Two homogeneous polynomials along it (Bernstein, `(x, y, z, w)`) that with the half
    /// span the face's tangent plane there projectively: the face's parametric partials along
    /// the parameter-plane parabola (a plane's two directions, degree 0; a cylinder's
    /// circumferential direction, 4, and its axis, 0; a cone's circumferential direction and
    /// generator, 4 and 4; a sphere's stereographic partials, 2 and 2). A column next to the
    /// half is G1 to the face exactly where it differs from the half by
    /// `alpha T1 + beta T2 + gamma H0` (Hahn's connecting functions).
    pub partials: [Vec<[f64; 4]>; 2],
}

/// [`spring_curve`]'s two halves, meeting at its middle (the base point).
#[derive(Debug, Clone, PartialEq)]
pub struct SpringCurve {
    /// The half from P (`rFromP`, `pTanP`).
    pub from_p: SpringHalf,
    /// The half from Q (`rFromQ`, `pTanQ`).
    pub from_q: SpringHalf,
}

/// `SmBlendSetback::SpringCurve`: the spring curve on `face` from `p` to `q`, tangent there
/// to the unit directions `tp` (leaving P) and `tq` (arriving at Q), in the face's rational
/// parameter plane (module docs), returned as its two halves meeting at its middle (the base
/// point), each from its rail end, with the face's partials along it.
///
/// # Errors
/// [`Refusal`] with `SM_ERR_INVALID_INPUT` and its reason where the tangent lines' images
/// run parallel or cross behind P or Q (no corner region between the rails), or a weight
/// would not stay positive; `SM_ERR` (no reason) where the frame cannot be made, or a point
/// lies on a quadric's axis or pole or more than a half turn about its axis from the other.
pub fn spring_curve(
    face: &Face,
    p: Point3,
    tp: Vec3,
    q: Point3,
    tq: Vec3,
) -> Result<SpringCurve, Refusal> { panic!("not supported in this build (Molding)") }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::det;

    /// A homogeneous Bezier curve at `t` (de Casteljau), as a Euclidean point.
    fn at(h: &[[f64; 4]], t: f64) -> Point3 {
        let mut c = h.to_vec();
        for r in 1..c.len() {
            for i in 0..c.len() - r {
                let next = c[i + 1];
                for (a, b) in c[i].iter_mut().zip(next) {
                    *a = (1.0 - t) * *a + t * b;
                }
            }
        }
        Vec3::new(c[0][0] / c[0][3], c[0][1] / c[0][3], c[0][2] / c[0][3])
    }

    fn euclid_of(h: &[f64; 4]) -> Point3 {
        Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
    }

    /// The spring curve from `p` (leaving along `tp`) to `q` (arriving along `tq`) on `face`
    /// lies on it to 1e-12 of `size` (33 stations a half), starts at P and Q, leaves them
    /// along their tangents, and its halves meet. The tangents to 1e-10 rad: each passes
    /// through the face's parameter-plane map and back (tan of half the angle about the
    /// axis), which leaves a rounding of order 1e-11 at these sizes.
    fn on_face(face: &Face, p: Point3, tp: Vec3, q: Point3, tq: Vec3, size: f64) {
        let sc = spring_curve(face, p, tp, q, tq).unwrap();
        for half in [&sc.from_p, &sc.from_q] {
            for i in 0..=32 {
                let x = at(&half.curve, f64::from(i) / 32.0);
                let d = face.distance(x).0.abs();
                assert!(d <= 1e-12 * size, "{:?}: {d} off at {i}", face.kind);
            }
        }
        let (fp, fq) = (&sc.from_p.curve, &sc.from_q.curve);
        assert!(euclid_of(&fp[0]).distance(p) <= 1e-12 * size);
        assert!(euclid_of(&fq[0]).distance(q) <= 1e-12 * size);
        let (ep, eq) = (euclid_of(fp.last().unwrap()), euclid_of(fq.last().unwrap()));
        assert!(
            ep.distance(eq) <= 1e-12 * size,
            "halves apart by {}",
            ep.distance(eq)
        );
        let angle = |a: Vec3, b: Vec3| det::atan2(a.cross(b).length(), a.dot(b));
        let leave_p = euclid_of(&fp[1]) - euclid_of(&fp[0]);
        let leave_q = euclid_of(&fq[1]) - euclid_of(&fq[0]);
        assert!(angle(leave_p, tp) <= 1e-10, "{}", angle(leave_p, tp));
        assert!(angle(leave_q, -tq) <= 1e-10, "{}", angle(leave_q, -tq));
    }

    /// A point and the unit tangent of the curve `(theta, h)(s)` on a surface of revolution
    /// about z of radius `rho(h)`, at s (central differences of the closed form, 1e-6).
    fn on_revolution(
        rho: impl Fn(f64) -> f64,
        theta: impl Fn(f64) -> f64,
        h: impl Fn(f64) -> f64,
        s: f64,
    ) -> (Point3, Vec3) {
        let x = |s: f64| {
            let (t, z) = (theta(s), h(s));
            Vec3::new(rho(z) * det::cos(t), rho(z) * det::sin(t), z)
        };
        let d = 1e-6;
        (x(s), (x(s + d) - x(s - d)).unitize().unwrap())
    }

    #[test]
    fn spring_curves_lie_on_a_cylinder_a_cone_and_a_sphere() {
        let cylinder = Face {
            point: Vec3::new(0.0, 0.0, 0.0),
            kind: FaceKind::Cylinder,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 10.0,
            ..Face::default()
        };
        let theta = |s: f64| 0.3 + 0.6 * s;
        let h = |s: f64| 2.0 + s + 0.5 * s * (1.0 - s);
        let (p, tp) = on_revolution(|_| 10.0, theta, h, 0.0);
        let (q, tq) = on_revolution(|_| 10.0, theta, h, 1.0);
        on_face(&cylinder, p, tp, q, tq, 10.0);

        // a cone of apex the origin, radius h / 2 at h along z
        let cone = Face {
            point: Vec3::new(0.0, 0.0, 0.0),
            kind: FaceKind::Cone,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 0.0,
            slope: 0.5,
            ..Face::default()
        };
        let h = |s: f64| 6.0 + 2.0 * s + 0.5 * s * (1.0 - s);
        let (p, tp) = on_revolution(|z| 0.5 * z, theta, h, 0.0);
        let (q, tq) = on_revolution(|z| 0.5 * z, theta, h, 1.0);
        on_face(&cone, p, tp, q, tq, 8.0);

        // a sphere of radius 10: latitude phi, longitude theta
        let sphere = Face {
            point: Vec3::new(0.0, 0.0, 0.0),
            kind: FaceKind::Sphere,
            radius: 10.0,
            ..Face::default()
        };
        let x = |s: f64| {
            let (t, f) = (0.3 + 0.6 * s, 0.2 + 0.3 * s + 0.2 * s * (1.0 - s));
            Vec3::new(
                10.0 * det::cos(f) * det::cos(t),
                10.0 * det::cos(f) * det::sin(t),
                10.0 * det::sin(f),
            )
        };
        let d = 1e-6;
        let tan = |s: f64| (x(s + d) - x(s - d)).unitize().unwrap();
        on_face(&sphere, x(0.0), tan(0.0), x(1.0), tan(1.0), 10.0);

        // a plane
        let plane = Face::plane(Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0));
        on_face(
            &plane,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.2, 0.0).unitize().unwrap(),
            Vec3::new(3.0, 2.0, 1.0),
            Vec3::new(0.2, 1.0, 0.0).unitize().unwrap(),
            3.0,
        );
    }
}
