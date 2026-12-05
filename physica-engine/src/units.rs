//! Constantes physiques et conversions d'unités (SI <-> geometrisees G = c = 1).

/// Constante de gravitation Newton [m^3 kg^-1 s^-2]
pub const G: f64 = 6.67430e-11;
/// Vitesse de la lumière [m/s]
pub const C: f64 = 299_792_458.0;
/// Masse solaire [kg]
pub const MSUN_KG: f64 = 1.98847e30;
/// Constante de Stefan-Boltzmann [W m^-2 K^-4]
pub const SIGMA_SB: f64 = 5.670374419e-8;
/// Constante de Planck [J s]
pub const H: f64 = 6.62607015e-34;
/// Constante de Boltzmann [J/K]
pub const K_B: f64 = 1.380649e-23;

/// Convertit une masse en kg en longueur geometrisee M = G M / c^2 [mètres].
pub fn mass_to_geometrized_length(mass_kg: f64) -> f64 {
    G * mass_kg / (C * C)
}

/// Rayon de Schwarzschild r_s = 2 G M / c^2 [mètres].
pub fn schwarzschild_radius(mass_kg: f64) -> f64 {
    2.0 * G * mass_kg / (C * C)
}

/// Temps geometrise associe a une longueur [secondes].
pub fn geometrized_time(meters: f64) -> f64 {
    meters / C
}
