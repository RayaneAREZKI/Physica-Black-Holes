//! Métriques d'espace-temps : Schwarzschild (geodesiques intégrées) et Kerr
//! (structure, horizons, ergosphere — extension future de l'intégrateur).
//!
//! Signature (-,+,+,+), unités geometrisees G = c = 1.

use crate::units::mass_to_geometrized_length;

/// Métrique d'espace-temps (statique, axiellement symétrique).
pub trait Metric: Send + Sync {
    fn mass_kg(&self) -> f64;
    fn m_meters(&self) -> f64 {
        mass_to_geometrized_length(self.mass_kg())
    }
    /// Rayon de Schwarzschild associé r_s = 2M.
    fn rs(&self) -> f64 {
        2.0 * self.m_meters()
    }
    /// Composantes métriques en coordonnées adaptées (r, θ).
    fn g_tt(&self, r: f64, theta: f64) -> f64;
    fn g_rr(&self, r: f64, theta: f64) -> f64;
    fn g_thth(&self, r: f64, theta: f64) -> f64;
    fn g_phph(&self, r: f64, theta: f64) -> f64;
    fn g_tph(&self, r: f64, theta: f64) -> f64;
    /// Horizons des événements (r_- interne, r_+ externe) s'ils existent.
    fn horizons(&self) -> (Option<f64>, Option<f64>);
    /// Limite statique de l'ergosphère (g_tt = 0) à la colatitude θ.
    fn static_limit(&self, theta: f64) -> Option<f64>;
    /// Sphères des photons équatoriales (prograde, rétrograde), si connues.
    fn photon_sphere_equatorial(&self) -> (Option<f64>, Option<f64>);
    /// ISCO équatoriales (prograde, rétrograde).
    fn isco_equatorial(&self) -> (Option<f64>, Option<f64>);
    /// Vitesse angulaire de traînage de cadre d'un observateur ZAMO.
    fn zamo_angular_velocity(&self, r: f64, theta: f64) -> f64;
}

/// Trou noir non tournant — solution de Schwarzschild (1916).
#[derive(Clone, Copy, Debug)]
pub struct Schwarzschild {
    pub mass_kg: f64,
}

impl Schwarzschild {
    pub fn new(mass_kg: f64) -> Self {
        Self { mass_kg }
    }
    pub fn photon_sphere(&self) -> f64 {
        3.0 * self.m_meters()
    }
    pub fn isco(&self) -> f64 {
        6.0 * self.m_meters()
    }
}

impl Metric for Schwarzschild {
    fn mass_kg(&self) -> f64 {
        self.mass_kg
    }
    fn g_tt(&self, r: f64, _theta: f64) -> f64 {
        -(1.0 - self.rs() / r)
    }
    fn g_rr(&self, r: f64, _theta: f64) -> f64 {
        1.0 / (1.0 - self.rs() / r)
    }
    fn g_thth(&self, r: f64, _theta: f64) -> f64 {
        r * r
    }
    fn g_phph(&self, r: f64, _theta: f64) -> f64 {
        r * r
    } // sin²θ appliqué par l'appelant selon la convention
    fn g_tph(&self, _r: f64, _theta: f64) -> f64 {
        0.0
    }
    fn horizons(&self) -> (Option<f64>, Option<f64>) {
        (Some(self.rs()), None)
    }
    fn static_limit(&self, _theta: f64) -> Option<f64> {
        Some(self.rs())
    }
    fn photon_sphere_equatorial(&self) -> (Option<f64>, Option<f64>) {
        (Some(3.0 * self.m_meters()), Some(3.0 * self.m_meters()))
    }
    fn isco_equatorial(&self) -> (Option<f64>, Option<f64>) {
        (Some(6.0 * self.m_meters()), Some(6.0 * self.m_meters()))
    }
    fn zamo_angular_velocity(&self, _r: f64, _theta: f64) -> f64 {
        0.0
    }
}

/// Trou noir tournant — solution de Kerr (1963), coordonnées de Boyer-Lindquist.
/// a = J / (M c), exprimé en mètres (a = spin * M_geom).
#[derive(Clone, Copy, Debug)]
pub struct Kerr {
    pub mass_kg: f64,
    pub a_meters: f64,
}

impl Kerr {
    pub fn new(mass_kg: f64, spin: f64) -> Self {
        Self {
            mass_kg,
            a_meters: spin * mass_to_geometrized_length(mass_kg),
        }
    }
    fn sigma(&self, r: f64, theta: f64) -> f64 {
        r * r + self.a_meters.powi(2) * theta.cos().powi(2)
    }
    fn delta(&self, r: f64) -> f64 {
        r * r - self.rs() * r + self.a_meters.powi(2)
    }
}

impl Metric for Kerr {
    fn mass_kg(&self) -> f64 {
        self.mass_kg
    }
    fn g_tt(&self, r: f64, theta: f64) -> f64 {
        let m = self.m_meters();
        -(1.0 - 2.0 * m * r / self.sigma(r, theta))
    }
    fn g_rr(&self, r: f64, theta: f64) -> f64 {
        self.sigma(r, theta) / self.delta(r)
    }
    fn g_thth(&self, r: f64, theta: f64) -> f64 {
        self.sigma(r, theta)
    }
    fn g_phph(&self, r: f64, theta: f64) -> f64 {
        let m = self.m_meters();
        let a = self.a_meters;
        let s = theta.sin();
        (r * r + a * a + 2.0 * m * r * a * a * s.powi(2) / self.sigma(r, theta)) * s.powi(2)
    }
    fn g_tph(&self, r: f64, theta: f64) -> f64 {
        let m = self.m_meters();
        let a = self.a_meters;
        -2.0 * m * r * a * theta.sin().powi(2) / self.sigma(r, theta)
    }
    fn horizons(&self) -> (Option<f64>, Option<f64>) {
        let m = self.m_meters();
        let a = self.a_meters;
        let disc = (1.0 - (a / m).powi(2)).max(0.0).sqrt();
        (Some(m * (1.0 + disc)), Some(m * (1.0 - disc))) // (r_+, r_-)
    }
    fn static_limit(&self, theta: f64) -> Option<f64> {
        let m = self.m_meters();
        let a = self.a_meters;
        let disc = (1.0 - (a / m).powi(2) * theta.cos().powi(2)).max(0.0).sqrt();
        Some(m * (1.0 + disc)) // limite statique externe (bord de l'ergosphere)
    }
    fn photon_sphere_equatorial(&self) -> (Option<f64>, Option<f64>) {
        // Formules de Bardeen (1973). a=0 -> 3M ; a=M extremal -> M (prograde), 4M (retrograde).
        let m = self.m_meters();
        let alpha = (self.a_meters / m).clamp(-1.0, 1.0);
        let r_pro = 2.0 * m * (1.0 + ((2.0 / 3.0) * (-alpha).acos()).cos());
        let r_ret = 2.0 * m * (1.0 + ((2.0 / 3.0) * alpha.acos()).cos());
        (Some(r_pro), Some(r_ret))
    }
    fn isco_equatorial(&self) -> (Option<f64>, Option<f64>) {
        // ISCO equatoriale de Kerr (Bardeen et al. 1972).
        let m = self.m_meters();
        let alpha = (self.a_meters / m).clamp(-1.0, 1.0);
        let z1 = 1.0 + (1.0 - alpha.powi(2)).cbrt() * ((1.0 + alpha).cbrt() + (1.0 - alpha).cbrt());
        let z2 = (3.0 * alpha.powi(2) + z1 * z1).sqrt();
        let radicand = ((3.0 - z1) * (3.0 + z1 + 2.0 * z2)).max(0.0).sqrt();
        let r_pro = m * (3.0 + z2 - radicand);
        let r_ret = m * (3.0 + z2 + radicand);
        (Some(r_pro), Some(r_ret))
    }
    fn zamo_angular_velocity(&self, r: f64, theta: f64) -> f64 {
        let m = self.m_meters();
        let a = self.a_meters;
        let _sigma = self.sigma(r, theta);
        let delta = self.delta(r);
        2.0 * m * r * a / ((r * r + a * a).powi(2) - a * a * delta * theta.sin().powi(2))
    }
}
