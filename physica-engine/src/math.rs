//! Mathématiques de base : vecteurs 3D, couleurs linéaires, spectre du corps noir.

use crate::units::{C, H, K_B, SIGMA_SB};
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// Vecteur 3D cartésien.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }
    pub const fn zero() -> Self {
        Self { x: 0.0, y: 0.0, z: 0.0 }
    }
    pub const fn x_axis() -> Self {
        Self { x: 1.0, y: 0.0, z: 0.0 }
    }
    pub const fn y_axis() -> Self {
        Self { x: 0.0, y: 1.0, z: 0.0 }
    }
    pub const fn z_axis() -> Self {
        Self { x: 0.0, y: 0.0, z: 1.0 }
    }
    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    pub fn cross(self, o: Vec3) -> Vec3 {
        Vec3::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    pub fn norm2(self) -> f64 {
        self.dot(self)
    }
    pub fn norm(self) -> f64 {
        self.norm2().sqrt()
    }
    pub fn normalize(self) -> Vec3 {
        let n = self.norm();
        if n < 1e-15 {
            Vec3::zero()
        } else {
            self * (1.0 / n)
        }
    }
    pub fn is_zero(self) -> bool {
        self.norm2() < 1e-24
    }
    /// Vecteur unitaire orthogonal à `self`.
    pub fn orthonormal_perpendicular(self) -> Vec3 {
        let a = if self.x.abs() < 0.9 {
            Vec3::x_axis()
        } else {
            Vec3::z_axis()
        };
        self.cross(a).normalize()
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, o: Vec3) -> Vec3 {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, s: f64) -> Vec3 {
        Vec3::new(self.x * s, self.y * s, self.z * s)
    }
}
impl Div<f64> for Vec3 {
    type Output = Vec3;
    fn div(self, s: f64) -> Vec3 {
        self * (1.0 / s)
    }
}
impl Neg for Vec3 {
    type Output = Vec3;
    fn neg(self) -> Vec3 {
        self * (-1.0)
    }
}
impl AddAssign for Vec3 {
    fn add_assign(&mut self, o: Vec3) {
        *self = *self + o;
    }
}
impl SubAssign for Vec3 {
    fn sub_assign(&mut self, o: Vec3) {
        *self = *self - o;
    }
}
impl MulAssign<f64> for Vec3 {
    fn mul_assign(&mut self, s: f64) {
        *self = *self * s;
    }
}

/// Couleur lumière linéaire (canaux dans [0, 1] pour la chromaticité).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rgb {
    pub r: f64,
    pub g: f64,
    pub b: f64,
}

impl Rgb {
    pub fn new(r: f64, g: f64, b: f64) -> Self {
        Self { r, g, b }
    }
    pub const fn black() -> Self {
        Self { r: 0.0, g: 0.0, b: 0.0 }
    }
    pub const fn white() -> Self {
        Self { r: 1.0, g: 1.0, b: 1.0 }
    }
    pub fn mul(self, s: f64) -> Rgb {
        Rgb::new(self.r * s, self.g * s, self.b * s)
    }
    pub fn clamp(self, lo: f64, hi: f64) -> Rgb {
        Rgb::new(self.r.clamp(lo, hi), self.g.clamp(lo, hi), self.b.clamp(lo, hi))
    }
}

impl Add for Rgb {
    type Output = Rgb;
    fn add(self, o: Rgb) -> Rgb {
        Rgb::new(self.r + o.r, self.g + o.g, self.b + o.b)
    }
}
impl Mul<f64> for Rgb {
    type Output = Rgb;
    fn mul(self, s: f64) -> Rgb {
        self.mul(s)
    }
}

/// Radiance spectrale du corps noir de Planck (loi de Planck par longueur d'onde).
/// B_lambda(T) [W sr^-1 m^-3 = W sr^-1 m^-2 / m]
pub fn planck_b_lambda(lambda_m: f64, temperature_k: f64) -> f64 {
    if lambda_m <= 0.0 || temperature_k <= 0.0 {
        return 0.0;
    }
    let hc = H * C;
    let x = hc / (lambda_m * K_B * temperature_k);
    if x > 700.0 {
        return 0.0; // underflow-safe
    }
    2.0 * H * C.powi(2) / lambda_m.powi(5) / (x.exp() - 1.0)
}

/// Approximation du lieu de Planck (corps noir -> RGB chromaticité).
/// Formule couramment utilisée en astrophysique, valide de 1000 K à 40000 K.
pub fn planck_rgb(temperature_k: f64) -> Rgb {
    let t = (temperature_k / 100.0).clamp(10.0, 400.0);
    let r = if t <= 66.0 {
        255.0
    } else {
        (329.698727446 * (t - 60.0).powf(-0.1332047592)).clamp(0.0, 255.0)
    };
    let g = if t <= 66.0 {
        (99.4708025861 * t.ln() - 161.1195681661).clamp(0.0, 255.0)
    } else {
        (288.1221695283 * (t - 60.0).powf(-0.0755148492)).clamp(0.0, 255.0)
    };
    let b = if t <= 19.0 {
        0.0
    } else if t <= 66.0 {
        (138.5177312231 * (t - 10.0).ln() - 305.0447927307).clamp(0.0, 255.0)
    } else {
        255.0
    };
    Rgb::new(r / 255.0, g / 255.0, b / 255.0)
}

/// Flux bolométrique du corps noir (loi de Stefan-Boltzmann) [W m^-2].
pub fn stefan_boltzmann(temperature_k: f64) -> f64 {
    SIGMA_SB * temperature_k.powi(4)
}
