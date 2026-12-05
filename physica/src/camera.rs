//! Modèle de caméra sténopé pour le rendu.

use physica_engine::math::Vec3;

pub struct Camera {
    pub position: Vec3,
    pub target: Vec3,
    pub up: Vec3,
    pub fov_y: f64, // radians
    pub aspect: f64, // largeur / hauteur
}

impl Camera {
    pub fn new(position: Vec3, target: Vec3, up: Vec3, fov_y: f64, aspect: f64) -> Self {
        Self {
            position,
            target,
            up,
            fov_y,
            aspect,
        }
    }

    /// Repère orthonormé de la caméra : (vers l'avant, vers la droite, vers le haut).
    pub fn frame(&self) -> (Vec3, Vec3, Vec3) {
        let forward = (self.target - self.position).normalize();
        let right = forward.cross(self.up).normalize();
        let up = right.cross(forward);
        (forward, right, up)
    }

    /// Direction du rayon pour le pixel normalisé (u, v) dans [0, 1]^2.
    pub fn ray_direction(&self, u: f64, v: f64) -> Vec3 {
        let (forward, right, up) = self.frame();
        let half_h = (self.fov_y * 0.5).tan();
        let half_w = half_h * self.aspect;
        let x = (2.0 * u - 1.0) * half_w;
        let y = (1.0 - 2.0 * v) * half_h; // v = 0 en haut de l'image
        (forward + right * x + up * y).normalize()
    }
}
