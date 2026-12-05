//! Simulation "Physica" — rendu ultra-réaliste d'un trou noir de Schwarzschild.
//!
//! Pour chaque pixel : ray-tracing rétro dans l'espace-temps courbe, intégration
//! de la géodésique nulle, ombre, disque d'accrétion (Novikov–Thorne), décalage
//! rouge gravitationnel + Doppler, lentille gravitationnelle et anneau de photons.
//!
//! L'image générée produit elle-même la forme (ombre), les couleurs (corps noir
//! du disque) et la lumière (lentille, anneau de photons) — pas de texture placée
//! à la main.
//!
//! Plusieurs itérations sont rendues : black_hole_1.png … black_hole_N.png,
//! chacune avec une position de caméra différente.

mod camera;
mod disk;
mod image_out;
mod raytrace;

use physica_engine::math::Vec3;
use physica_engine::units::MSUN_KG;
use physica_engine::{optics::BlackHole, geodesics::SchwarzschildGeodesic};
use std::sync::atomic::Ordering;
use std::time::Instant;

use crate::camera::Camera;
use crate::disk::Disk;
use crate::image_out::save_png;
use crate::raytrace::{render, DISK_HITS, CAPTURED, ESCAPED, RenderConfig};

/// Une itération de rendu : position de caméra + nom de fichier de sortie.
struct Iter {
    i: u32,
    pos: Vec3,
    fov_y: f64,
    exposure: f64,
}

fn main() {
    let start = Instant::now();

    // ---------- Paramètres physiques ----------
    let mass_kg = 10.0 * MSUN_KG; // trou noir stellaire de 10 masses solaires
    let bh = BlackHole::new(mass_kg);
    let geo: &SchwarzschildGeodesic = &bh.geo;
    let m = geo.m_meters();

    let rs = bh.rs;                    // rayon de Schwarzschild
    let r_in = bh.isco();              // bord intérieur du disque (ISCO = 6M)
    let r_out = 20.0 * m;              // bord extérieur du disque
    let mdot = 5.0e17;                 // taux d'accrétion [kg/s] (disque plus brillant)
    let disk = Disk::new(mass_kg, mdot, r_in, r_out);

    let cfg_base = RenderConfig {
        width: 640,
        height: 360,
        r_max: 400.0 * m,      // "infinity" for integration
        phi_max: 50.0 * std::f64::consts::PI,
    };

    let samples: u32 = 2; // supersampling: 2x2 sub-pixels per pixel

    // ---------- Rendering passes ----------
    let iters: Vec<Iter> = vec![
        // 1. Distant view: full context, black hole in its environment
        Iter { i: 1, pos: Vec3::new(120.0 * m, 0.0, 40.0 * m), fov_y: 0.60, exposure: 6.0 },
        // 2. Medium view: disk and shadow clearly visible
        Iter { i: 2, pos: Vec3::new(50.0 * m, 0.0, 15.0 * m),  fov_y: 1.00, exposure: 10.0 },
        // 3. Close view: dominant shadow, photon ring
        Iter { i: 3, pos: Vec3::new(25.0 * m, 0.0, 8.0 * m),   fov_y: 1.40, exposure: 14.0 },
    ];

    println!(
        "Physica — rendering a {} solar-mass black hole",
        mass_kg / MSUN_KG
    );
    println!("  Schwarzschild radius rs = {:.2} m", rs);
    println!("  ISCO = {:.2} m ({:.1} M)", r_in, r_in / m);
    println!("  b_crit = {:.2} M", 3.0_f64.sqrt() * 3.0);
    println!("  {} rendering passes planned", iters.len());

    for it in &iters {
        let cam = Camera::new(
            it.pos,
            Vec3::zero(),
            Vec3::z_axis(),
            it.fov_y,
            16.0 / 9.0,
        );

        println!(
            "\n--- Pass {} : camera at {:.1} M, FOV {:.2} rad ---",
            it.i,
            cam.position.norm() / m,
            it.fov_y
        );

        let pixels = render(&cfg_base, &cam, geo, &disk, samples);

        let total = cfg_base.width * cfg_base.height;
        let dh = DISK_HITS.swap(0, Ordering::Relaxed);
        let cap = CAPTURED.swap(0, Ordering::Relaxed);
        let esc = ESCAPED.swap(0, Ordering::Relaxed);
        println!(
            "  Fates : disk={} ({:.1}%), captured={} ({:.1}%), escaped={} ({:.1}%)",
            dh,
            100.0 * dh as f64 / total as f64,
            cap,
            100.0 * cap as f64 / total as f64,
            esc,
            100.0 * esc as f64 / total as f64
        );

        let path = format!("output/black_hole_{}.png", it.i);
        save_png(&path, &pixels, cfg_base.width, cfg_base.height, it.exposure)
            .expect(&format!("failed to write {}", path));

        println!("  Image saved : {}", path);
    }

    let elapsed = start.elapsed();
    println!(
        "\nFinished in {:.2} s. Images : physica/output/black_hole_*.png",
        elapsed.as_secs_f64()
    );
}
