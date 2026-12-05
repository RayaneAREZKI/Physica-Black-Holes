# Physica — Relativistic Black Hole Ray Tracer

**Physica** is a general-relativistic ray-tracing renderer that simulates the appearance of a Schwarzschild black hole. For every pixel, a null geodesic is integrated backward from the camera through curved spacetime, determining whether the photon is captured by the horizon, strikes the accretion disk, or escapes to lensed starlight. The shadow, photon ring, disk colors, gravitational redshift, and Doppler beaming all emerge from the integration — no textures are placed by hand.

## Physics implemented

| Component | Equations |
|-----------|-----------|
| Spacetime | Schwarzschild metric, signature `(-,+,+,+)`, geometrized units `G = c = 1` |
| Null geodesics | `d²u/dφ² + u = 3Mu²` with `u = 1/r`, integrated by adaptive RK4 |
| Horizon | `r_s = 2M` |
| Photon sphere | `r = 3M` (unstable circular light orbit) |
| Shadow radius | `b_crit = 3√3 M ≈ 5.2 M` |
| Accretion disk | Novikov–Thorne thin disk, `F(r) = 3GMṀ/(8πr³) · (1 − √(r_in/r))`, `r_in = ISCO = 6M` |
| Redshift / Doppler | `g = ν_obs/ν_emit = √(1 − 3M/r) / (1 − b·Ω)`, `Ω = √(M/r³)`, bolometric intensity `∝ g⁴` |
| Disk color | Blackbody spectrum via Planck's law, `T_obs = g · T_eff` |

See `doc/RECHERCHE.md` for the full equation inventory and sources.

## Repository structure

```
TrouNoir/
├── README.md             # this file
├── doc/RECHERCHE.md      # physics equations and sources
├── physica-engine/       # Rust physics library (metrics, geodesics, optics)
│   ├── src/
│   │   ├── lib.rs
│   │   ├── units.rs      # SI constants, G, c, geometrized conversions
│   │   ├── math.rs       # 3D vectors, colors, Planck blackbody
│   │   ├── spacetime.rs  # Schwarzschild & Kerr metrics
│   │   ├── geodesics.rs  # null-geodesic integrator (RK4, adaptive)
│   │   └── optics.rs     # redshift, Novikov–Thorne disk, shading
│   └── tests/
│       └── geodesics_tests.rs   # capture / escape / shadow unit tests
├── physica/              # Rust rendering binary (ray tracer)
│   ├── src/
│   │   ├── main.rs       # parameters, render passes, PNG output
│   │   ├── camera.rs     # pinhole camera model
│   │   ├── raytrace.rs   # per-pixel rendering + supersampling
│   │   ├── disk.rs       # accretion-disk wrapper
│   │   └── image_out.rs  # Reinhard tonemapping + sRGB + PNG
│   ├── Cargo.toml
│   └── output/           # rendered PNGs (git-ignored)
├── tests/
│   └── validate_physics.py   # independent Python validation
├── .gitignore
└── LICENSE
```

## Build and run

Requirements: Rust stable (`cargo`, `rustc`).

```bash
# Build the engine and renderer in release mode (required for performance)
cargo build --release --manifest-path physica/Cargo.toml

# Render three views of a 10 solar-mass black hole
cargo run --release --manifest-path physica/Cargo.toml

# Images are written to physica/output/black_hole_{1,2,3}.png

# Run the engine unit tests
cargo test --manifest-path physica-engine/Cargo.toml

# Run the independent Python physics validation
python tests/validate_physics.py
```

## Rendering features

- **Backward ray tracing** from camera pixels through Schwarzschild spacetime
- **Adaptive RK4** geodesic integration with Richardson error estimation and first-integral safeguard
- **Supersampling anti-aliasing** (configurable sub-pixel samples)
- **Accretion disk** with Novikov–Thorne temperature profile and relativistic shading (`g⁴`, Doppler)
- **Shadow and photon ring** emerging from capture / escape separation at `b_crit`
- **Lensed starfield** background for escaping photons
- **Reinhard tonemapping** + sRGB encoding for high-dynamic-range output

## Screenshots

<p align="center">
  <img src="https://raw.githubusercontent.com/RayaneAREZKI/Physica-Black-Holes/main/physica/output/black_hole_2.png" width="48%" alt="Medium view: accretion disk and shadow"/>
  <img src="https://raw.githubusercontent.com/RayaneAREZKI/Physica-Black-Holes/main/physica/output/black_hole_3.png" width="48%" alt="Close-up view: shadow and photon ring"/>
</p>

<p align="center">
  <em>Left: medium view showing the accretion disk and black hole shadow. Right: close-up view of the shadow and photon ring.</em>
</p>

## Limitations (intentional)

- **Schwarzschild only**: non-rotating black holes. The Kerr metric is defined in `physica-engine/src/spacetime.rs` but null-geodesic integration for Kerr is not yet wired into the renderer.
- **Thin, static disk**: Novikov–Thorne model, no magnetohydrodynamics (MHD), no coupled radiative transfer.
- **Deterministic starfield**: not a real stellar catalog.
- **Modest default resolution** (`640×360`, 2×2 supersampling) for reasonable render times; increase in `physica/src/main.rs` if desired.

## Validation

- `physica-engine/tests/geodesics_tests.rs`: 5 unit tests verifying radial infall, radial escape, capture for `b < b_crit`, escape for `b > b_crit`, and shadow radius `b_crit = 3√3 M`.
- `tests/validate_physics.py`: independent Python validation of Schwarzschild scales, critical impact parameter, weak-deflection angle, gravitational redshift, shadow radius, and ISCO.

## License

MIT License. See `LICENSE`.

## References

Underlying physics references are listed in `doc/RECHERCHE.md`: Einstein field equations (1915), Schwarzschild solution (1916), Kerr solution (1963), Novikov–Thorne disk model (1973), Bardeen et al. (1972/1973).
