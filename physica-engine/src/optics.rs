//! Optique relativiste : décalage rouge, disque d'accrétion (modèle Novikov–Thorne),
//! ombrage et spectre du corps noir observé.

use crate::geodesics::{DiskHit, SchwarzschildGeodesic};
use crate::math::{planck_rgb, Rgb, Vec3};
use crate::units::{self, G, SIGMA_SB};

/// Disque d'accrétion mince, optiquement épais, en équilibre thermique local.
/// Modèle Novikov–Thorne (1973) : rayonnement de corps noir à température
/// T_eff(r), bord intérieur à l'ISCO.
pub struct NovikovThorne {
    pub mass_kg: f64,
    pub mdot: f64, // taux d'accrétion [kg/s]
    pub r_in: f64, // rayon intérieur (ISCO), mètres géométrisés
    pub r_out: f64, // rayon extérieur, mètres géométrisés
    pub f_max: f64, // flux maximal sur le disque (normalisation d'affichage)
}

impl NovikovThorne {
    pub fn new(mass_kg: f64, mdot: f64, r_in: f64, r_out: f64) -> Self {
        let nt = Self {
            mass_kg,
            mdot,
            r_in,
            r_out,
            f_max: 0.0,
        };
        let f_max = nt.compute_f_max();
        Self { f_max, ..nt }
    }

    fn compute_f_max(&self) -> f64 {
        let mut best = 0.0f64;
        // Échantillonnage logarithmique entre r_in et r_out.
        for i in 0..=200 {
            let t = i as f64 / 200.0;
            let r = self.r_in * (self.r_out / self.r_in).powf(t);
            best = best.max(self.flux(r));
        }
        best.max(1e-30)
    }

    /// Flux rayonné par unité de surface du disque [W m^-2].
    /// F(r) = (3 G M Mdot) / (8 pi r^3) * (1 - sqrt(r_in / r))
    pub fn flux(&self, r: f64) -> f64 {
        if r < self.r_in || r > self.r_out || self.r_out <= self.r_in {
            return 0.0;
        }
        let x = self.r_in / r;
        3.0 * G * self.mass_kg * self.mdot / (8.0 * std::f64::consts::PI * r.powi(3))
            * (1.0 - x.sqrt())
    }

    /// Température effective de corps noir [K].
    pub fn t_eff(&self, r: f64) -> f64 {
        (self.flux(r) / SIGMA_SB).max(0.0).powf(0.25)
    }
}

/// Résultat de l'ombrage d'un pixel frappé par le disque.
pub struct ShadedPixel {
    pub color: Rgb,      // chromaticité du corps noir observé (lumière linéaire)
    pub intensity: f64,  // poids bolométrique (g^4 * cos(i) * F/F_max)
}

/// Ombrage relativiste d'un impact sur le disque.
///
/// Décalage total observé à l'infini (décalage gravitationnel de Schwarzschild +
/// dédoublement Doppler de premier ordre dû à la rotation keplérienne du disque) :
///
///     Redshift factor g = nu_obs / nu_emit = sqrt(1 - 3m/r) / (1 - b * Omega)
///
/// avec Omega = sqrt(M/r^3) et b le paramètre d'impact signé (signe = sens de
/// rotation du disque vu depuis l'axe z). Le signe de b Omega donne le côté
/// approchant (Doppler bleu, brillant) ou reculant (rouge, sombre).
///
/// L'intensité bolométrique observée varie comme g^4 (invariance de I_nu/nu^3)
/// et la couleur observée est celle d'un corps noir de température
/// T_obs = g * T_eff(r).
pub fn shade_disk(geo: &SchwarzschildGeodesic, disk: &NovikovThorne, hit: &DiskHit) -> ShadedPixel {
    let m = geo.m_meters();
    let r = hit.r;

    let f = disk.flux(r);
    let t_eff = disk.t_eff(r);

    // Vitesse angulaire keplérienne (unités géométrisées).
    let omega = (m / r.powi(3)).sqrt();
    let mut denom = 1.0 - hit.b_signed * omega;
    if denom.abs() < 1e-9 {
        denom = 1e-9 * denom.signum();
    }
    // Décalage gravitationnel sqrt(1 - 3M/r) (valide pour r > 3M, le disque est à r >= 6M).
    let grav = (1.0 - 3.0 * m / r).max(0.0).sqrt();
    let mut g = grav / denom;
    g = g.clamp(1e-3, 1e3);

    let t_obs = g * t_eff;
    let chroma = planck_rgb(t_obs);

    // Intensité bolométrique : transfert radiatif I_obs ~ g^4 I_emit,
    // projetée par cos(i), normalisée par le flux maximal du disque.
    let intensity = g.powi(4) * hit.cos_i * (f / disk.f_max).max(0.0);

    ShadedPixel {
        color: chroma,
        intensity,
    }
}

/// Fond d'étoiles pour un rayon qui s'échappe à l'infini.
/// Champ d'étoiles déterministe (hash de la direction) sur fond noir.
pub fn background_stars(dir: Vec3) -> Rgb {
    let h1 = hash3(dir.x, dir.y, dir.z);
    let h2 = hash3(dir.z, dir.x, dir.y);
    let h3 = hash3(dir.y, dir.z, dir.x);

    let mut color = Rgb::black();

    // Étoiles ponctuelles (densité ~0.2% du ciel = fond étoilé réaliste, peu dense
    // pour ne pas noyer le trou noir et son disque d'accrétion).
    if h1 < 0.002 {
        let bright = (0.15 + 0.35 * h2).powi(2);
        let temp = 3500.0 + 11000.0 * h3;
        color = color + planck_rgb(temp) * bright;
    }

    color
}

fn hash3(x: f64, y: f64, z: f64) -> f64 {
    let mut h = x.to_bits()
        ^ y.to_bits().rotate_left(17)
        ^ z.to_bits().rotate_left(31);
    h = h.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    h ^= h >> 30;
    h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    h ^= h >> 27;
    h as f64 / 18_446_744_073_709_551_615.0
}

/// Conversion des unités physiques vers les paramètres du moteur.
pub struct BlackHole {
    pub mass_kg: f64,
    pub geo: SchwarzschildGeodesic,
    pub rs: f64,
}

impl BlackHole {
    pub fn new(mass_kg: f64) -> Self {
        let m = units::mass_to_geometrized_length(mass_kg);
        Self {
            rs: 2.0 * m,
            geo: SchwarzschildGeodesic::new(m),
            mass_kg,
        }
    }
    pub fn isco(&self) -> f64 {
        self.geo.isco()
    }
    pub fn photon_sphere(&self) -> f64 {
        self.geo.photon_sphere()
    }
}
