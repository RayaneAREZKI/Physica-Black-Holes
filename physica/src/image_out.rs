//! Écriture de l'image : tonemapping (Reinhard) + encodage sRGB + PNG.

use image::{ImageBuffer, Rgb as ImageRgb};
use physica_engine::math::Rgb;
use std::path::Path;

/// Courbe de transfert sRGB (approximée).
fn srgb(c: f64) -> f64 {
    let c = c.clamp(0.0, 1.0);
    if c <= 0.0031308 {
        c * 12.92
    } else {
        1.055 * c.powf(1.0 / 2.4) - 0.055
    }
}

/// Tonemapping Reinhard simple : compresse la haute dynamique sans écraser les couleurs.
pub fn tonemap(linear: Rgb, exposure: f64) -> ImageRgb<u8> {
    let r = (linear.r * exposure) / (1.0 + linear.r * exposure);
    let g = (linear.g * exposure) / (1.0 + linear.g * exposure);
    let b = (linear.b * exposure) / (1.0 + linear.b * exposure);
    ImageRgb([
        (srgb(r) * 255.0).round().clamp(0.0, 255.0) as u8,
        (srgb(g) * 255.0).round().clamp(0.0, 255.0) as u8,
        (srgb(b) * 255.0).round().clamp(0.0, 255.0) as u8,
    ])
}

/// Sauvegarde l'image au format PNG après tonemapping.
pub fn save_png(
    path: &str,
    pixels: &[Rgb],
    width: u32,
    height: u32,
    exposure: f64,
) -> std::io::Result<()> {
    if let Some(parent) = Path::new(path).parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut img = ImageBuffer::new(width, height);
    for (i, p) in pixels.iter().enumerate() {
        let x = (i % width as usize) as u32;
        let y = (i / width as usize) as u32;
        img.put_pixel(x, y, tonemap(*p, exposure));
    }
    img.save(path).map_err(|e| std::io::Error::other(e.to_string()))
}
