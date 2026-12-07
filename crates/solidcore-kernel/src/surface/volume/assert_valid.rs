// Modified by Molding (a fork of solidcore, Apache-2.0): function bodies in this file were replaced by
// `panic!("not supported in this build (Molding)")` because this build never creates offset, blend or
// volume surfaces. The original file is in the upstream solidcore repository; see NOTICE.
//! The volume `AssertValid` checks (`SmVolume` and its derived classes), reached from
//! `SmCrvInVolume::AssertValid` (test 1, "Compounding Volume").
//!
//! Upstream: `source/SMLib/src/SmVolume.cpp`, `SmTransform.cpp`, `SmBSplineVolume.cpp`,
//! `SmBendVolume.cpp`, `SmUnbendVolume.cpp`, `SmTwistVolume.cpp`.
//!
//! | Rust                    | Upstream                                              |
//! |-------------------------|-------------------------------------------------------|
//! | [`Volume::assert_valid`] | the virtual `AssertValid` of every volume class      |
//! | `volume_assert_valid` (private) | `SmVolume::AssertValid`                       |
//! | `frame_assert_valid` (private) | `SmBendVolume::AssertValid`, `SmUnbendVolume::AssertValid`, `SmTwistVolume::AssertValid` |
//!
//! Deviations: the release `SM_ASSERT_*_REPORT` macros; every volume test is
//! `SM_LEVEL_0`, so the level only selects whether the base classes run
//! (`SM_LEVEL_GIVEN` skips `SmAObject::AssertValid`, which has no failing test) and is
//! passed down. Orient maps are [`Transform`](crate::geom::transform::Transform)
//! values with no next or orient maps of their own, so their nested check
//! (`SmTransform::AssertValid` of a simple map) and the simple-map tests 3..8 always
//! pass (they still run, in native order). Upstream builds without `USE_VOLUMES`, so
//! `SmBSplineVolume::PassesValidityCheck` returns `SM_ERR`, which the report reads as
//! true; the port's B-spline volume always holds its NURBS record (test 0). The
//! next-map recursion is bounded at [`MAX_VOLUME_CHAIN`] maps
//! ([`SolidError::InvalidInput`] past it; upstream has no bound). Contained objects
//! report under the keys `contained_key` hands out, in traversal order.

use super::{Volume, VolumeKind};
use crate::error::{Result, SolidError};
use crate::geom::a_object;
use crate::geom::assert_array::labels::{
    BEND_VOLUME_TYPE, B_SPLINE_VOLUME_TYPE, TWIST_VOLUME_TYPE, UNBEND_VOLUME_TYPE, VOLUME_TYPE,
};
use crate::geom::assert_array::{AssertArray, AssertReport, ObjectKey, ReportSpec};
use crate::geom::tol::{tol3d, ZONE_TOL_3D};
use crate::math::{EFF_ZERO, UNDEF_DOUBLE};

/// The longest next-map chain [`Volume::assert_valid`] walks (upstream: none).
pub const MAX_VOLUME_CHAIN: usize = 256;

/// `SM_LEVEL_GIVEN`.
const LEVEL_GIVEN: u8 = 4;

const OP: &str = "surface::volume::assert_valid";

/// `SM_ASSERT_BOOLEAN_REPORT` / `SM_ASSERT_VALUE_REPORT` (release) of an
/// `SM_LEVEL_0` test `test` in the `AssertValid` of class `class`, run by the
/// object `key` whose class name is `class_string`.
#[allow(clippy::too_many_arguments)]
fn report(
    list: Option<&mut AssertArray>,
    key: ObjectKey,
    class: i64,
    class_string: &'static str,
    test: u64,
    passed: bool,
    tol: f64,
    val: f64,
) -> Result<bool> { panic!("not supported in this build (Molding)") }

impl Volume {
    /// `AssertValid(pAList, eTestLevel, eWalkTree)` (virtual): the checks of this
    /// volume's class and of `SmVolume`, reporting failures about `key` into `list`.
    /// A next map reports under the key `contained_key` returns for it. Returns
    /// `true` when every check passed.
    ///
    /// # Errors
    ///
    /// [`SolidError::InvalidInput`] for a next-map chain longer than
    /// [`MAX_VOLUME_CHAIN`]; those of `contained_key` and of [`AssertReport::new`].
    pub fn assert_valid(
        &self,
        list: Option<&mut AssertArray>,
        level: u8,
        key: ObjectKey,
        contained_key: &mut dyn FnMut() -> Result<ObjectKey>,
    ) -> Result<bool> {
        self.assert_valid_at(list, level, key, contained_key, 0)
    }

    fn assert_valid_at(
        &self,
        list: Option<&mut AssertArray>,
        level: u8,
        key: ObjectKey,
        contained_key: &mut dyn FnMut() -> Result<ObjectKey>,
        depth: usize,
    ) -> Result<bool> { panic!("not supported in this build (Molding)") }
}

/// `SmVolume::AssertValid`.
fn volume_assert_valid(
    v: &Volume,
    list: Option<&mut AssertArray>,
    level: u8,
    key: ObjectKey,
    contained_key: &mut dyn FnMut() -> Result<ObjectKey>,
    depth: usize,
) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// The in-space frame of a bend, unbend or twist volume (`Get*Axis`, `Get*MidDir`,
/// `Get*Binormal`).
struct Frame {
    axis: crate::math::Vec3,
    mid_dir: crate::math::Vec3,
    binormal: crate::math::Vec3,
}

/// Tests 0..4 of `SmBendVolume`, `SmUnbendVolume` and `SmTwistVolume::AssertValid`:
/// unit axis, mid direction and binormal, and an orthonormal right-handed basis.
fn frame_assert_valid(
    f: &Frame,
    list: Option<&mut AssertArray>,
    key: ObjectKey,
    class: i64,
    s: &'static str,
) -> Result<bool> { panic!("not supported in this build (Molding)") }

/// Tests 5 and 6 of `SmBendVolume` / `SmUnbendVolume::AssertValid`: the neutral
/// distance is at least the singularity tolerance, which is at least
/// `SM_ZONE_TOL_3D`.
fn neutral_checks(
    neutral_dist: f64,
    singularity_tol: f64,
    list: Option<&mut AssertArray>,
    key: ObjectKey,
    class: i64,
    s: &'static str,
) -> Result<bool> { panic!("not supported in this build (Molding)") }
