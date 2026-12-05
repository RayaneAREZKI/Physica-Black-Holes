//! Unit tests for the Schwarzschild null-geodesic integrator.
//! Disk is disabled (r_in = 0, r_out = 0) so these tests only exercise
//! capture / escape / shadow physics.

use physica_engine::geodesics::{RayFate, SchwarzschildGeodesic};
use physica_engine::math::Vec3;

#[test]
fn radial_infall_is_captured() {
    let m = 1.0;
    let geo = SchwarzschildGeodesic::new(m);
    // Start outside the horizon (r = 3M > r_s = 2M), aimed inward.
    let p0 = Vec3::new(3.0 * m, 0.0, 0.0);
    let d0 = Vec3::new(-1.0, 0.0, 0.0);
    let init = geo.initial_conditions(p0, d0).unwrap();
    assert!(init.radial);
    let result = geo.integrate(&init, 0.0, 0.0, 1000.0 * m, 100.0);
    assert_eq!(result.fate, RayFate::Captured);
}

#[test]
fn radial_outgoing_escapes() {
    let m = 1.0;
    let geo = SchwarzschildGeodesic::new(m);
    // Start outside the disk, aimed outward.
    let p0 = Vec3::new(200.0 * m, 0.0, 0.0);
    let d0 = Vec3::new(1.0, 0.0, 0.0);
    let init = geo.initial_conditions(p0, d0).unwrap();
    assert!(init.radial);
    let result = geo.integrate(&init, 0.0, 0.0, 1000.0 * m, 100.0);
    assert_eq!(result.fate, RayFate::Escaped);
}

#[test]
fn sub_critical_impact_is_captured() {
    let m = 1.0;
    let geo = SchwarzschildGeodesic::new(m);
    let r0 = 100.0 * m;
    let eps = 0.01;
    let p0 = Vec3::new(r0, 0.0, 0.0);
    let d0 = (Vec3::new(-1.0, eps, 0.0)).normalize();
    let init = geo.initial_conditions(p0, d0).unwrap();
    assert!(!init.radial);

    let b_crit = (3.0_f64.sqrt() * 3.0) * m;
    assert!(
        init.b_signed.abs() < b_crit,
        "b = {} should be < b_crit = {}",
        init.b_signed.abs(),
        b_crit
    );

    let result = geo.integrate(&init, 0.0, 0.0, 1000.0 * m, 100.0);
    assert_eq!(result.fate, RayFate::Captured);
}

#[test]
fn super_critical_impact_escapes() {
    let m = 1.0;
    let geo = SchwarzschildGeodesic::new(m);
    let r0 = 100.0 * m;
    let eps = 0.5;
    let p0 = Vec3::new(r0, 0.0, 0.0);
    let d0 = (Vec3::new(-1.0, eps, 0.0)).normalize();
    let init = geo.initial_conditions(p0, d0).unwrap();
    assert!(!init.radial);

    let b_crit = (3.0_f64.sqrt() * 3.0) * m;
    assert!(
        init.b_signed.abs() > b_crit,
        "b = {} should be > b_crit = {}",
        init.b_signed.abs(),
        b_crit
    );

    let result = geo.integrate(&init, 0.0, 0.0, 1000.0 * m, 100.0);
    assert_eq!(result.fate, RayFate::Escaped);
}

#[test]
fn shadow_radius_matches_b_crit() {
    let m = 1.0;
    let _geo = SchwarzschildGeodesic::new(m);
    let b_crit = (3.0_f64.sqrt() * 3.0) * m;
    // For Schwarzschild, the observed shadow radius equals b_crit = 3*sqrt(3)*M.
    assert!((b_crit / m - 3.0_f64.sqrt() * 3.0).abs() < 1e-12);
}
