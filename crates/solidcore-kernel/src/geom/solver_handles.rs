// Modified by Molding (a fork of solidcore, Apache-2.0): this file is new. The two handle types below were each defined, with the same
// fields and the same `SolutionObject` impl, in a dozen modules (`CurveHandle` in nine, `SelfHandle` in three, `NoObject` in four, and the same again for the shapes `(Extent1d)` and `(u8, Extent1d)` under other names). Every
// distinct handle type makes the compiler instantiate the whole generic solver stack (`GlobalSolver<O>`, `CurveClassification<O>`, ...) once
// more, so the copies were also copies of that code in the wasm. One definition each: same behaviour, one instantiation.
use crate::geom::extent1d::Extent1d;
use crate::geom::solution_array::{ObjectKind, SolutionObject};

/// The handle of a curve inside a unit's own solves: a curve with its natural interval.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct CurveHandle(pub(crate) Extent1d);

impl SolutionObject for CurveHandle {
    fn kind(&self) -> ObjectKind {
        ObjectKind::Curve
    }

    fn natural_interval(&self) -> Option<Extent1d> {
        Some(self.0)
    }
}

/// A curve with its natural interval and a small tag that tells the curves of one solve apart (handles are equal when the tag and the
/// interval are).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TaggedCurveHandle(pub(crate) u8, pub(crate) Extent1d);

impl SolutionObject for TaggedCurveHandle {
    fn kind(&self) -> ObjectKind {
        ObjectKind::Curve
    }

    fn natural_interval(&self) -> Option<Extent1d> {
        Some(self.1)
    }
}

/// The objects of the curve solves (no solution keeps one).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct NoObject;

impl SolutionObject for NoObject {
    fn kind(&self) -> ObjectKind {
        ObjectKind::Curve
    }
}

/// The objects of the surface solves (no solution keeps one).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct NoSurface;

impl SolutionObject for NoSurface {
    fn kind(&self) -> ObjectKind {
        ObjectKind::Surface
    }
}
