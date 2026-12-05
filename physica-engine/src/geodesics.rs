//! Intégration des géodésiques nulles (propagation de la lumière) dans
//! l'espace-temps de Schwarzschild.
//!
//! Méthode : intégrale première exacte. Le mouvement d'un photon est plan
//! (symétrie sphérique). Dans le plan orbitaire, avec u = 1/r et phi comme
//! paramètre monotone le long du rayon :
//!     du/dphi = w
//!     dw/dphi = -u + 3 M u^2          (M en mètres, unités G = c = 1)
//!
//! Un rayon lancé depuis la caméra est suivi jusqu'à ce qu'il soit capturé par
//! l'horizon (ombre noire), qu'il s'échappe à l'infini (fond d'étoiles lentillé),
//! ou qu'il frappe le disque d'accrétion.

use crate::math::Vec3;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RayFate {
    Captured,   // absorbe par l'horizon -> pixel noir
    Escaped,    // echappe a l'infini -> fond d'etoiles (lentille gravitationnelle)
    DiskHit,    // frappe le disque d'accrétion
}

#[derive(Clone, Copy, Debug)]
pub struct DiskHit {
    pub r: f64,             // rayon de l'impact (mètres géométrisés)
    pub phi: f64,           // angle azimutal dans le plan orbitaire
    pub position: Vec3,     // point d'impact dans l'espace 3D
    pub b_signed: f64,      // paramètre d'impact signé (mètres)
    pub cos_i: f64,         // cosine de l'incidence du rayon sur le disque
}

#[derive(Clone, Copy, Debug)]
pub struct RayResult {
    pub fate: RayFate,
    pub hit: Option<DiskHit>,
    pub steps: u64,
    pub phi_total: f64,
    pub escape_direction: Option<Vec3>, // direction de sortie à l'infini
}

/// Conditions initiales du photon (énergie à l'infini E normalisée à 1)
/// au point P0, dans la direction D0 (vecteur unitaire).
#[derive(Clone, Copy, Debug)]
pub struct Initial {
    pub phi0: f64,
    pub u0: f64,          // 1 / r0
    pub w0: f64,          // du/dphi au départ
    pub b_signed: f64,    // paramètre d'impact signé
    pub e1: Vec3,         // base du plan orbitaire : e1 = P0 / |P0|
    pub e2: Vec3,         // base du plan orbitaire : e1 x e2 = normale au plan
    pub ez1: f64,         // e1 · z (axe du disque)
    pub ez2: f64,         // e2 · z
    pub r0: f64,
    pub radial: bool,     // vrai si rayon radial (L = 0)
    pub radial_sign: f64, // +1 sortant / -1 entrant (cas radial uniquement)
}

pub struct SchwarzschildGeodesic {
    m: f64, // geometrized mass (meters)
    rs: f64, // Schwarzschild radius = 2M
}

const TOL: f64 = 1e-7;
const MAX_STEPS: u64 = 120_000;

fn derivatives(u: f64, w: f64, m: f64) -> (f64, f64) {
    (w, -u + 3.0 * m * u * u)
}

fn rk4_step(u: f64, w: f64, h: f64, m: f64) -> (f64, f64) {
    let (k1u, k1w) = derivatives(u, w, m);
    let (k2u, k2w) = derivatives(u + 0.5 * h * k1u, w + 0.5 * h * k1w, m);
    let (k3u, k3w) = derivatives(u + 0.5 * h * k2u, w + 0.5 * h * k2w, m);
    let (k4u, k4w) = derivatives(u + h * k3u, w + h * k3w, m);
    (
        u + h / 6.0 * (k1u + 2.0 * k2u + 2.0 * k3u + k4u),
        w + h / 6.0 * (k1w + 2.0 * k2w + 2.0 * k3w + k4w),
    )
}

/// Un pas de Runge-Kutta 4 de précision double (deux demi-pas) avec estimation
/// de l'erreur par comparaison avec un pas simple.
fn rk4_richardson(u: f64, w: f64, h: f64, m: f64) -> ((f64, f64), f64) {
    let (u1, w1) = rk4_step(u, w, h, m);
    let (uh, wh) = rk4_step(u, w, 0.5 * h, m);
    let (u2, w2) = rk4_step(uh, wh, 0.5 * h, m);
    let err = ((u1 - u2).abs() + (w1 - w2).abs()) / (1.0 + u1.abs() + w1.abs());
    ((u2, w2), err)
}

impl SchwarzschildGeodesic {
    pub fn new(m_meters: f64) -> Self {
        Self {
            m: m_meters,
            rs: 2.0 * m_meters,
        }
    }
    pub fn m_meters(&self) -> f64 {
        self.m
    }
    pub fn rs(&self) -> f64 {
        self.rs
    }
    /// Photon sphere (unstable circular light orbit).
    pub fn photon_sphere(&self) -> f64 {
        3.0 * self.m
    }
    /// ISCO (innermost stable circular orbit for a massive particle).
    pub fn isco(&self) -> f64 {
        6.0 * self.m
    }

    /// Constantes du mouvement et conditions initiales d'un photon (E = 1)
    /// partant de P0 dans la direction D0.
    pub fn initial_conditions(&self, p0: Vec3, d0: Vec3) -> Option<Initial> {
        let r0 = p0.norm();
        if r0 <= self.rs {
            return None; // départ à l'intérieur de l'horizon
        }
        let e1 = p0 * (1.0 / r0);
        let normal = p0.cross(d0);
        let ez1 = e1.z;
        if normal.is_zero() {
            // Rayon radial : moment angulaire L = 0, phi constant.
            let e2 = e1.orthonormal_perpendicular();
            return Some(Initial {
                phi0: 0.0,
                u0: 1.0 / r0,
                w0: 0.0,
                b_signed: 0.0,
                e1,
                e2,
                ez1,
                ez2: e2.z,
                r0,
                radial: true,
                radial_sign: if d0.dot(e1) > 0.0 { 1.0 } else { -1.0 },
            });
        }
        let n_plane = normal.normalize();
        let e2 = n_plane.cross(e1); // e1 x e2 = n_plane, base directe du plan
        let ez2 = e2.z;
        let c1 = d0.dot(e1);
        let c2 = d0.dot(e2);

        if c2.abs() < 1e-10 {
            // Quasi-radial : moment angulaire L ≈ 0.
            // Seuil relevé car p0 × d0 n'est pas exactement nul en float64
            // quand la caméra regarde presque le centre (erreur d'arrondi sur le produit vectoriel).
            return Some(Initial {
                phi0: 0.0,
                u0: 1.0 / r0,
                w0: 0.0,
                b_signed: 0.0,
                e1,
                e2,
                ez1,
                ez2: e2.z,
                r0,
                radial: true,
                radial_sign: if c1 > 0.0 { 1.0 } else { -1.0 },
            });
        }

        // b^2 = L^2 (E = 1), deduced from (dphi/dlambda)/(dr/dlambda) = c2/c1 :
        // b^2 = c2^2 * r0^2 / f0   with f0 = 1 - 2M/r0 (static observer lapse)
        let f0 = 1.0 - 2.0 * self.m / r0;
        let b2 = c2.powi(2) * (r0 * r0) / f0;
        let b = b2.sqrt();
        let b_signed = if c2 > 0.0 { b } else { -b }; // sign(L) = sign(c2)
        // du/dphi = -(1/r^2) dr/dphi ; dr/dphi = r * c1/c2
        let w0 = -(1.0 / r0) * (c1 / c2) * f0.sqrt();

        Some(Initial {
            phi0: 0.0,
            u0: 1.0 / r0,
            w0,
            b_signed,
            e1,
            e2,
            ez1,
            ez2,
            r0,
            radial: false,
            radial_sign: 0.0,
        })
    }

    /// Coordonnée z (hauteur au-dessus du plan du disque, axe z du trou noir)
    /// au point (phi, u) du rayon.
    fn z_of(&self, phi: f64, u: f64, init: &Initial) -> f64 {
        let r = 1.0 / u;
        r * (init.ez1 * phi.cos() + init.ez2 * phi.sin())
    }

    /// Direction du rayon (non normalisée, base e1, e2) au point (w, u).
    fn ray_direction(&self, w: f64, u: f64, init: &Initial) -> Vec3 {
        let rad = 1.0 - (1.0 - 2.0 * self.m * u) * init.b_signed.powi(2) * u.powi(2);
        let sqrt_rad = rad.max(0.0).sqrt();
        // signe(dr/dlambda) = signe(-w) * signe(L)
        let sigma = if (-w) * init.b_signed >= 0.0 {
            1.0
        } else {
            -1.0
        };
        init.e1 * (sigma * sqrt_rad) + init.e2 * (init.b_signed * u)
    }

    /// Cosine de l'incidence du rayon sur le plan du disque (axe z).
    fn cosine_incidence(&self, w: f64, u: f64, init: &Initial) -> f64 {
        let dir = self.ray_direction(w, u, init);
        let n = dir.norm();
        if n < 1e-15 {
            return 0.0;
        }
        (dir.z / n).abs().clamp(0.0, 1.0)
    }

    /// Intègre l'ODE de (from_phi, u0, w0) jusqu'à to_phi (RK4 à pas fixe, suffisant
    /// pour l'affinage par dichotomie à l'intérieur d'un pas déjà accepté).
    fn integrate_to(&self, from_phi: f64, mut u: f64, mut w: f64, to_phi: f64) -> (f64, f64) {
        let d = to_phi - from_phi;
        let n = (d.abs() / 0.0005).ceil().max(2.0) as u64;
        let h = d / n as f64;
        for _ in 0..n {
            let (u2, w2) = rk4_step(u, w, h, self.m);
            u = u2;
            w = w2;
        }
        (u, w)
    }

    /// Recherche par dichotomie la première traversée du plan du disque (z = 0)
    /// entre phi0 et phi1, dans l'intervalle d'angles porté par [step_phi, phi].
    fn bisect_disk(
        &self,
        step_phi: f64,
        step_u: f64,
        step_w: f64,
        phi_end: f64,
        _end_u: f64,
        _end_w: f64,
        init: &Initial,
        rin: f64,
        rout: f64,
    ) -> Option<DiskHit> {
        let mut lo = step_phi;
        let mut hi = phi_end;
        let mut u_lo = step_u;
        let mut w_lo = step_w;
        let mut z_lo = self.z_of(lo, u_lo, init);
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            let (u_mid, w_mid) = self.integrate_to(lo, u_lo, w_lo, mid);
            let z_mid = self.z_of(mid, u_mid, init);
            if z_lo * z_mid <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
                u_lo = u_mid;
                w_lo = w_mid;
                z_lo = z_mid;
            }
        }
        let phi_h = 0.5 * (lo + hi);
        let (u_h, w_h) = self.integrate_to(step_phi, step_u, step_w, phi_h);
        let r_h = 1.0 / u_h;
        if r_h < rin || r_h > rout {
            return None; // traversée du plan en dehors du disque
        }
        let position = (init.e1 * phi_h.cos() + init.e2 * phi_h.sin()) * r_h;
        let cos_i = self.cosine_incidence(w_h, u_h, init);
        Some(DiskHit {
            r: r_h,
            phi: phi_h,
            position,
            b_signed: init.b_signed,
            cos_i,
        })
    }

    /// Cas radial : le rayon reste sur la direction fixe e1 (phi constant).
    fn integrate_radial(&self, init: &Initial, rin: f64, rout: f64, r_max: f64) -> RayResult {
        let mut r = init.r0;
        let s = init.radial_sign;
        let mut steps: u64 = 0;
        let step = 0.01 * self.rs.max(1.0);
        loop {
            steps += 1;
            if r <= self.rs {
                return RayResult {
                    fate: RayFate::Captured,
                    hit: None,
                    steps,
                    phi_total: 0.0,
                    escape_direction: None,
                };
            }
            if r >= r_max {
                return RayResult {
                    fate: RayFate::Escaped,
                    hit: None,
                    steps,
                    phi_total: 0.0,
                    escape_direction: Some(init.e1),
                };
            }
            // Traversée du disque (uniquement si le rayon est dans le plan equatorial).
            if init.ez1.abs() < 1e-9 && init.ez2.abs() < 1e-9 {
                let r_next = r + s * step;
                let lo = r.min(r_next);
                let hi = r.max(r_next);
                if hi >= rin && lo <= rout {
                    let r_hit = if r < rin {
                        rin
                    } else if r > rout {
                        rout
                    } else {
                        r
                    };
                    return RayResult {
                        fate: RayFate::DiskHit,
                        hit: Some(DiskHit {
                            r: r_hit,
                            phi: 0.0,
                            position: init.e1 * r_hit,
                            b_signed: 0.0,
                            cos_i: 0.0, // rayon dans le plan du disque : incidence rasante
                        }),
                        steps,
                        phi_total: 0.0,
                        escape_direction: None,
                    };
                }
            }
            r += s * step;
            if steps > 2_000_000 {
                return RayResult {
                    fate: RayFate::Escaped,
                    hit: None,
                    steps,
                    phi_total: 0.0,
                    escape_direction: Some(init.e1),
                };
            }
        }
    }

    /// Intégration principale d'un rayon non radial jusqu'à un événement.
    pub fn integrate(
        &self,
        init: &Initial,
        rin: f64,
        rout: f64,
        r_max: f64,
        phi_max: f64,
    ) -> RayResult {
        if init.radial {
            let result = self.integrate_radial(init, rin, rout, r_max);
            return result;
        }

        let mut phi = init.phi0;
        let mut u = init.u0;
        let mut w = init.w0;
        let scale = (w.abs() + (-u + 3.0 * self.m * u * u).abs()).max(1e-9);
        let mut h = (0.01 / scale).clamp(1e-8, 0.01);
        let mut steps: u64 = 0;

        let mut z_prev = self.z_of(phi, u, init);
        let mut step_phi = phi;
        let mut step_u = u;
        let mut step_w = w;

        let mut fate = RayFate::Escaped;
        let mut hit: Option<DiskHit> = None;
        let mut escape_direction: Option<Vec3> = None;

        while steps < MAX_STEPS {
            steps += 1;
            let ((u2, w2), err) = rk4_richardson(u, w, h, self.m);
            if err > TOL {
                h *= (0.5 * (TOL / err.max(1e-300)).powf(0.25)).clamp(0.25, 0.9);
                if h < 1e-12 {
                    h = 1e-12;
                }
                continue;
            }
            // Garde-fou sur le premier integrale de l'orbite photon
            if init.b_signed != 0.0 {
                let b2 = init.b_signed * init.b_signed;
                let resid = w2.powi(2) + (1.0 - 2.0 * self.m * u2) * u2.powi(2) - 1.0 / b2;
                let allowed = 1e-4 * (1.0 / b2).max(1e-30);
                if resid.abs() > allowed {
                    h *= 0.5;
                    if h < 1e-12 {
                        h = 1e-12;
                    }
                    continue;
                }
            }

            let phi_new = phi + h;
            h = (h * (TOL / err.max(1e-300)).powf(0.25)).clamp(1e-9, 0.05);

            u = u2;
            w = w2;
            phi = phi_new;
            let r = 1.0 / u;
            let z = self.z_of(phi, u, init);

            if r <= self.rs {
                fate = RayFate::Captured;
                break;
            }
            if r >= r_max {
                fate = RayFate::Escaped;
                escape_direction = Some(
                    (init.e1 * phi.cos() + init.e2 * phi.sin()).normalize(),
                );
                break;
            }

            // Traversée du plan du disque (z change de signe) ?
            if z_prev * z < 0.0 || z.abs() < 1e-18 {
                if let Some(hit_h) =
                    self.bisect_disk(step_phi, step_u, step_w, phi, u, w, init, rin, rout)
                {
                    fate = RayFate::DiskHit;
                    hit = Some(hit_h);
                    break;
                }
            }

            step_phi = phi;
            step_u = u;
            step_w = w;
            z_prev = z;

            if phi - init.phi0 > phi_max {
                // Beaucoup de tours autour du trou noir : classement par rayon.
                if r < 4.0 * self.m {
                    fate = RayFate::Captured;
                } else {
                    fate = RayFate::Escaped;
                    escape_direction = Some(
                        (init.e1 * phi.cos() + init.e2 * phi.sin()).normalize(),
                    );
                }
                break;
            }
        }

        RayResult {
            fate,
            hit,
            steps,
            phi_total: phi - init.phi0,
            escape_direction,
        }
    }
}
