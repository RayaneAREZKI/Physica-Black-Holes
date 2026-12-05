//! Wrapper disque d'accrétion : paramètres physiques + modèle Novikov-Thorne.

use physica_engine::optics::NovikovThorne;

pub struct Disk {
    pub nt: NovikovThorne,
    pub r_in: f64,
    pub r_out: f64,
}

impl Disk {
    pub fn new(mass_kg: f64, mdot: f64, r_in: f64, r_out: f64) -> Self {
        let nt = NovikovThorne::new(mass_kg, mdot, r_in, r_out);
        Self { nt, r_in, r_out }
    }
}
