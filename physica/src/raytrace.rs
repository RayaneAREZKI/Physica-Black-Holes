//! Rendu par ray-tracing rétro relativiste : pour chaque pixel, on lance un rayon
//! depuis la caméra, on intègre sa géodésique nulle, et on shade le résultat.

use physica_engine::geodesics::{RayFate, SchwarzschildGeodesic};
use physica_engine::math::Rgb;
use physica_engine::optics::{background_stars, shade_disk};
use rayon::iter::{IndexedParallelIterator, ParallelIterator};
use rayon::slice::ParallelSliceMut;
use std::sync::atomic::AtomicU64;

use crate::camera::Camera;
use crate::disk::Disk;

pub static DISK_HITS: AtomicU64 = AtomicU64::new(0);
pub static CAPTURED: AtomicU64 = AtomicU64::new(0);
pub static ESCAPED: AtomicU64 = AtomicU64::new(0);

pub struct RenderConfig {
    pub width: u32,
    pub height: u32,
    /// Rayon au-delà duquel on considère le rayon échappé à l'infini (mètres géométrisés).
    pub r_max: f64,
    /// Angle azimutal maximal intégré (sécurité contre les boucles infinies près de la sphère des photons).
    pub phi_max: f64,
}

/// Rendu de l'image complète (lignes parallèles, supersampling anti-aliasing).
/// `samples` est le nombre de sous-echantillons par pixel (ex: 4 pour une grille 2x2).
pub fn render(
    cfg: &RenderConfig,
    cam: &Camera,
    geo: &SchwarzschildGeodesic,
    disk: &Disk,
    samples: u32,
) -> Vec<Rgb> {
    let total = (cfg.width * cfg.height) as usize;
    let mut pixels: Vec<Rgb> = vec![Rgb::black(); total];

    let sub = (samples as f64).sqrt().round() as u32;
    let sub = sub.max(1);
    let inv_sub = 1.0 / sub as f64;

    pixels
        .par_chunks_mut(cfg.width as usize)
        .enumerate()
        .for_each(|(y, row)| {
            for (x, p) in row.iter_mut().enumerate() {
                let mut acc = Rgb::black();
                let mut weight = 0.0;
                for sy in 0..sub {
                    for sx in 0..sub {
                        let u =
                            ((x as f64) + (sx as f64 + 0.5) * inv_sub) / cfg.width as f64;
                        let v =
                            ((y as f64) + (sy as f64 + 0.5) * inv_sub) / cfg.height as f64;
                        let d0 = cam.ray_direction(u, v);
                        let p0 = cam.position;
                        if let Some(init) = geo.initial_conditions(p0, d0) {
                            let result =
                                geo.integrate(&init, disk.r_in, disk.r_out, cfg.r_max, cfg.phi_max);
                            let color = match result.fate {
                                RayFate::Captured => Rgb::black(),
                                RayFate::Escaped => {
                                    let dir = result
                                        .escape_direction
                                        .unwrap_or(d0)
                                        .normalize();
                                    background_stars(dir)
                                }
                                RayFate::DiskHit => {
                                    let hit = result.hit.expect("DiskHit without hit");
                                    let shaded = shade_disk(geo, &disk.nt, &hit);
                                    shaded.color * shaded.intensity
                                }
                            };
                            acc = acc + color;
                            weight += 1.0;
                        }
                    }
                }
                *p = acc * (1.0 / weight);
            }
        });

    pixels
}
