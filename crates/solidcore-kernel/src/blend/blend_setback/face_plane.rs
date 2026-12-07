// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! A corner face's rational parameter plane: the plane a Setback's spring curve is built in
//! ([`super::spring_curve`]), and the plane the corner's piece of the face is decided in
//! (solidcore#2343 (d)).
//!
//! The plane: a plane's own coordinates along two unit directions in it; a cylinder's or
//! cone's `(t, h)`, `t = tan(theta / 2)` about the axis from the radial direction `e1` halfway
//! between P's and Q's, h along the axis; a sphere's stereographic plane `(a, b)` from the
//! point opposite the middle of P's and Q's directions. On the face each coordinate is
//! linear-fractional in the point's: `t = u2 / (rho(u3) + u1)` with `rho(h) = R + slope h` the
//! radius at h (half the angle's tangent, `sin / (1 + cos)`), and `(a, b) = (u1, u2) / (R +
//! u3)`, u the point's coordinates from the frame's origin along `(e1, e2, e3)`. A rational
//! curve on the face maps to a rational curve in the plane ([`FacePlane::net`]): of its own
//! degree on a plane or sphere, of twice it on a cylinder or cone (t's denominator and h's
//! differ).
//!
//! | Rust                  | Fork (`SmBlendSetback`, 37c9e1d)          |
//! |-----------------------|-------------------------------------------|
//! | [`FacePlane::new`]    | `SpringCurve`'s frame                     |
//! | [`FacePlane::to_plane`] | `SpringCurve`'s closure `toPlane`       |
//! | [`FacePlane::partials`] | `SpringCurve`'s closure `tangents`      |
//! | [`FacePlane::net`], [`FacePlane::point`] | none (solidcore#2343 (d)) |
//!
//! Deviations: moved out of `spring.rs` unchanged (the frame, `to_plane` and `partials` are
//! the same operations in the same order); the frame is a value of its own. No recursion.

use super::{bern_elevate, bern_mul, corner_step, el, Face, FaceKind, Hom};
use crate::error::blend::CornerStep;
use crate::error::Result;
use crate::geom::vector3d::sqrt;
use crate::math::det;
use crate::math::{Point3, Vec3, EFF_ZERO, PI};

/// A point in homogeneous plane coordinates `(x w, y w, w)`.
pub type Hom2 = [f64; 3];

/// A corner face's rational parameter plane (module docs): its kind and size, and the frame
/// `(o, e1, e2, e3)` it is taken in.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FacePlane {
    /// What the face is.
    pub kind: FaceKind,
    /// A quadric's radius at `o`.
    pub radius: f64,
    /// A cone's change of radius along its axis.
    pub slope: f64,
    /// The frame's origin: the face's point (a quadric's axis point or centre).
    pub o: Vec3,
    /// The frame's first direction: a plane's from P to Q, a quadric's radial halfway
    /// between P's and Q's (a sphere's along Q's direction less P's).
    pub(crate) e1: Vec3,
    /// `e3 x e1`.
    pub(crate) e2: Vec3,
    /// A plane's normal, a cylinder's or cone's axis, a sphere's middle of P's and Q's
    /// directions.
    pub(crate) e3: Vec3,
}

impl FacePlane {
    /// The plane of `face` for a spring curve from `p` to `q` (`SpringCurve`'s frame).
    ///
    /// # Errors
    /// `SM_ERR` where a direction of the frame is zero.
    pub fn new(face: &Face, p: Point3, q: Point3) -> Result<Self> { panic!("not supported in this build (Molding)") }

    /// The parameter-plane point and tangent of a point `x` with a tangent `t` on the face
    /// (the closure `toPlane`). `SM_ERR` where the point is at a sphere's pole
    /// ([`CornerStep::SetbackSpringPointAtPole`]) or on a cylinder's or cone's axis
    /// ([`CornerStep::SetbackSpringPointOnAxis`]), or a quarter turn or more about the axis
    /// from the frame's radial direction, P and Q a half turn or more apart
    /// ([`CornerStep::SetbackSpringEndsHalfTurnApart`]).
    pub(crate) fn to_plane(self, x: Point3, t: Vec3) -> Result<([f64; 2], [f64; 2])> { panic!("not supported in this build (Molding)") }

    /// The face's parametric partials along the parameter-plane parabola `(cu, cv)` (the
    /// closure `tangents`).
    pub(crate) fn partials(&self, cu: &[f64], cv: &[f64]) -> Result<[Vec<Hom>; 2]> { panic!("not supported in this build (Molding)") }

    /// The homogeneous Bernstein coefficients in this plane of the rational Bezier curve on
    /// the face with homogeneous coefficients `net` (module docs): `(U1, U2, W)` on a plane,
    /// `(U1, U2, R W + U3)` on a sphere, `(U2 W, U3 D, D W)` on a cylinder or cone with `D = R
    /// W + slope U3 + U1`, U the coefficients' coordinates from the frame's origin (`x w - o
    /// w`) and W their weights. Exact (but for rounding) for a curve on the face, where
    /// `rho(u3) = sqrt(u1^2 + u2^2)`. `None` where a weight of the result is not positive or a
    /// coordinate not finite (a curve through a sphere's pole or a quadric's opposite line, or
    /// one whose hull reaches past it): such a curve has no hull in the plane.
    pub fn net(&self, net: &[Hom]) -> Option<Vec<Hom2>> { panic!("not supported in this build (Molding)") }

    /// The point in this plane of the point `x` on the face ([`FacePlane::net`] of it);
    /// `None` on a sphere's pole or a quadric's opposite line, or where it is not finite.
    pub fn point(&self, x: Point3) -> Option<[f64; 2]> { panic!("not supported in this build (Molding)") }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A point on each kind of face maps by [`FacePlane::point`] to [`FacePlane::to_plane`]'s
    /// point, and a rational curve on it to the curve of its points.
    #[test]
    fn the_plane_of_a_net_is_the_plane_of_its_points() {
        let cylinder = Face {
            kind: FaceKind::Cylinder,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 10.0,
            ..Face::default()
        };
        let cone = Face {
            kind: FaceKind::Cone,
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 2.0,
            slope: 0.5,
            ..Face::default()
        };
        let sphere = Face {
            kind: FaceKind::Sphere,
            radius: 10.0,
            ..Face::default()
        };
        let plane = Face::plane(Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0));
        let on = |f: &Face, a: f64, h: f64| -> Point3 {
            match f.kind {
                FaceKind::Plane => Vec3::new(a, h, 1.0),
                FaceKind::Sphere => Vec3::new(
                    10.0 * det::cos(h) * det::cos(a),
                    10.0 * det::cos(h) * det::sin(a),
                    10.0 * det::sin(h),
                ),
                FaceKind::Cylinder | FaceKind::Cone => {
                    let rho = f.radius + f.slope * h;
                    Vec3::new(rho * det::cos(a), rho * det::sin(a), h)
                }
            }
        };
        for f in [cylinder, cone, sphere, plane] {
            let (p, q) = (on(&f, 0.3, 0.4), on(&f, 0.9, 0.6));
            let fp = FacePlane::new(&f, p, q).unwrap();
            for (a, h) in [(0.3, 0.4), (0.5, 0.45), (0.9, 0.6)] {
                let x = on(&f, a, h);
                let (want, _) = fp.to_plane(x, Vec3::new(1.0, 0.0, 0.0)).unwrap();
                let got = fp.point(x).unwrap();
                assert!(
                    (got[0] - want[0]).abs() <= 1e-13 && (got[1] - want[1]).abs() <= 1e-13,
                    "{:?}: {got:?} against {want:?}",
                    f.kind
                );
            }
            // the segment between two points, as a weighted net: its plane net's points are
            // the points' planes
            let (x0, x1) = (on(&f, 0.4, 0.5), on(&f, 0.6, 0.5));
            let seg = [
                [x0.x, x0.y, x0.z, 1.0],
                [x1.x * 2.0, x1.y * 2.0, x1.z * 2.0, 2.0],
            ];
            let pn = fp.net(&seg).unwrap();
            let first = pn.first().unwrap();
            let last = pn.last().unwrap();
            let (w0, w1) = (fp.point(x0).unwrap(), fp.point(x1).unwrap());
            assert!((first[0] / first[2] - w0[0]).abs() <= 1e-13);
            assert!((last[1] / last[2] - w1[1]).abs() <= 1e-13);
        }
    }
}
