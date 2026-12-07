// Modified by Molding (a fork of solidcore, Apache-2.0): this file is new.
//
// Why: every solver is generic in `O: SolutionObject`, and the compiler writes one copy of each solver per handle type that
// reaches it (113 copies of `add_sorted_solution` alone, 25% of the wasm in generic copies). Upstream defines about 36 handle
// types, and every one of them answers only plain data: its kind, its natural interval, its natural UV domain, and an
// identity it is compared by. One handle type that holds exactly that data gives each solver a single copy, with the same
// answers and the same equality.
use crate::geom::extent1d::Extent1d;
use crate::geom::extent2d::Extent2d;
use crate::geom::solution_array::{ObjectKind, SolutionObject};

/// The handle of every solver object: what it is, the parameter domain it answers, and the identity it is compared by.
///
/// Two handles are the same object when every field is equal, which is what the derived `PartialEq` of the handle types it
/// replaces compared (the tag and id carry the fields that identified an object there: an operand number, an index into an
/// arena, a record key).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SolverObject {
    kind: ObjectKind,
    tag: u8,
    id: u64,
    natural_interval: Option<Extent1d>,
    natural_uv_domain: Option<Extent2d>,
}

impl SolverObject {
    /// An object of `kind` with no parameter domain, told apart from the others of its solve by `tag` and `id`.
    #[must_use]
    pub(crate) const fn new(kind: ObjectKind, tag: u8, id: u64) -> Self {
        Self { kind, tag, id, natural_interval: None, natural_uv_domain: None }
    }

    /// The same object with the natural interval (`SmCurve::GetNaturalInterval`) of a curve.
    #[must_use]
    pub(crate) const fn with_interval(mut self, interval: Extent1d) -> Self {
        self.natural_interval = Some(interval);
        self
    }

    /// The same object with the natural UV domain (`SmSurface::GetNaturalUVDomain`) of a surface.
    #[must_use]
    pub(crate) const fn with_uv_domain(mut self, domain: Extent2d) -> Self {
        self.natural_uv_domain = Some(domain);
        self
    }

    /// The tag it was built with.
    #[must_use]
    pub(crate) const fn tag(&self) -> u8 {
        self.tag
    }

    /// The id it was built with.
    #[must_use]
    pub(crate) const fn id(&self) -> u64 {
        self.id
    }
}

impl SolutionObject for SolverObject {
    fn kind(&self) -> ObjectKind {
        self.kind
    }

    fn natural_interval(&self) -> Option<Extent1d> {
        self.natural_interval
    }

    fn natural_uv_domain(&self) -> Option<Extent2d> {
        self.natural_uv_domain
    }
}

// The four handles this file held before, kept under their names (type and constructor) so the modules that use them keep
// their upstream text.

/// A curve with its natural interval.
pub(crate) type CurveHandle = SolverObject;

/// `CurveHandle(interval)`.
#[allow(non_snake_case)]
#[must_use]
pub(crate) const fn CurveHandle(interval: Extent1d) -> SolverObject {
    SolverObject::new(ObjectKind::Curve, 0, 0).with_interval(interval)
}

/// A curve with its natural interval and a small tag that tells the curves of one solve apart.
pub(crate) type TaggedCurveHandle = SolverObject;

/// `TaggedCurveHandle(tag, interval)`.
#[allow(non_snake_case)]
#[must_use]
pub(crate) const fn TaggedCurveHandle(tag: u8, interval: Extent1d) -> SolverObject {
    SolverObject::new(ObjectKind::Curve, tag, 0).with_interval(interval)
}

/// The objects of the curve solves (no solution keeps one).
pub(crate) type NoObject = SolverObject;

/// The value of [`NoObject`].
#[allow(non_upper_case_globals)]
pub(crate) const NoObject: SolverObject = SolverObject::new(ObjectKind::Curve, 0, 0);

/// The objects of the surface solves (no solution keeps one).
pub(crate) type NoSurface = SolverObject;

/// The value of [`NoSurface`].
#[allow(non_upper_case_globals)]
pub(crate) const NoSurface: SolverObject = SolverObject::new(ObjectKind::Surface, 0, 0);

/// The objects of the volume solves (no solution keeps one).
pub(crate) type NoVolume = SolverObject;

/// The value of [`NoVolume`].
#[allow(non_upper_case_globals)]
pub(crate) const NoVolume: SolverObject = SolverObject::new(ObjectKind::Volume, 0, 0);
