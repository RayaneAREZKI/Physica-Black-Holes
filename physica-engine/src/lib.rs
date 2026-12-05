//! # physica-engine
//!
//! Moteur physique relativiste pour la simulation de trous noirs.
//! Conçu comme une bibliothèque autonome (dossier separé) afin de pouvoir
//! être étendu (Kerr complet, MHD, autres solutions) sans toucher à la simulation.
//!
//! Unités : unités geometrisees G = c = 1 en interne ; les masses sont
//! converties en longueurs (M = G M_kg / c^2, exprimés en mètres).

pub mod units;
pub mod math;
pub mod spacetime;
pub mod geodesics;
pub mod optics;
