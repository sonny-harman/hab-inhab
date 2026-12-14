# Climate-only test of haze radiative effects (GJ 876, haze network)

**Question.** The coupled mode passes only gases to the climate model, so haze (HCaer1-3) never affects temperature. How big is the effect?

**Method.** For each converged coupled-mode haze atmosphere (the seven from `fuller_climate_haze/` and `coupled093_co2search/*_haze_network/`, plus the two fixed-CO2 states in `hydrocarbon_greenhouse/dip_states/`),
keep the gas profiles fixed and recompute the radiative-convective climate with the Photochem 0.9.3 climate model with the haze particles added:
particle definitions and Titan-tholin Mie optics (`khare1984`, from the mechanism file) in the climate species file, `particle-xs` opacities enabled in the climate settings, and number-density and radius profiles
from the photochemical haze (`set_particle_density_and_radii`). Scenarios: no haze (reproduces the stored T to 0.0-0.2 K), haze x1 (as computed), x0.1, x3, x10. Script: `haze_climate_test.py`; results in `results/*.json`,
`haze_climate_table.csv`, `haze_climate_effect.png`. Radiative effect only; no photochemical feedback (the haze itself, the CO2 needed for 288 K, and temperature-dependent chemistry are not re-solved).

**A first attempt silently did nothing.** Adding particles to the climate species file is not enough: unless the settings list them under `particle-xs`, the climate model ignores them. A first version gave identical
temperatures for any haze amount, up to x1e8. Only after enabling `particle-xs` did the temperature respond; the earlier all-zero outputs were discarded.

**Results (T_surf change with haze, K):**

| State | CO2 (bar) | T no haze (K) | haze x0.1 | haze x1 | haze x3 | haze x10 |
|---|---|---|---|---|---|---|
| 1056.25 W/m2 | 4.8e-4 | 288.04 | -1.8 | **-12.1** | -27.6 | -63.0 |
| 1067.71 | 3.7e-4 | 288.12 | -1.9 | **-12.8** | -28.9 | -64.9 |
| 1079.17 | 2.8e-4 | 288.08 | -2.0 | **-13.4** | -30.2 | -66.5 |
| 1102.08 | 1.7e-4 | 288.34 | -2.1 | **-13.9** | -31.7 | -67.4 |
| 1125.00 | 9.1e-5 | 288.29 | -2.2 | **-14.5** | -32.9 | -68.3 |
| 1193.75 | 1.0e-5 | 289.65 | -2.4 | **-15.7** | -35.6 | -70.0 |
| 1262.50 | 1.0e-5 | 299.83 | -2.7 | **-16.4** | -36.0 | -72.3 |
| 1125 W/m2, dip state | 1.0e-3 | 302.80 | -1.4 | **-9.4** | -20.7 | -50.3 |
| 1125 W/m2, dip state | 3.2e-3 | 298.97 | 0.0 | 0.0 | 0.0 | 0.0 (haze C column 6e13 vs 6e17 atoms/cm2 at 1e-3 bar) |

- **Haze cools the surface by about 12-16 K at the 288 K states (an anti-greenhouse effect), as large as the hydrocarbon warming.** The CO2 and hydrocarbons removed together account for the earlier 12-15 K warming;
  the haze removes about that much again. The two effects have opposite signs and are of similar size, so neither can be dropped without the other.
- **The effect is strongly nonlinear in haze amount** (-2 K at x0.1, -14 K at x1, -33 K at x3, -68 K at x10), so errors of a factor of a few in the haze column matter.
- **Haze switches off with the hydrocarbons** at the CO2 dip (zero effect at 3.2e-3 bar), so the haze effect itself changes sharply with CO2: it would sharpen the dip (the haze cooling is lost where the hydrocarbon warming is lost).

**What this means.** The earlier results at the hot GJ 876 end (CO2 needed for 288 K, the 288 K boundary, CO along the solution) all assume no haze optics.
With haze cooling of this size, a self-consistent 288 K state would need more CO2 than in the fuller-climate runs, and the 288 K boundary would probably move to higher instellation.
I have not re-solved any of that; this test only measures the radiative effect at the saved states.

**Caveats.**
- **Unit conversion: verified.** Atmosphere-file haze abundances are condensed-material molecule equivalents per gas molecule. `verify_haze_units.py` loads the dip-state model and reads Photochem's own
  `wrk.molecules_per_particle` for HCaer1-3: 3.4051e10, 4.5815e10 and 2.5200e10, identical (ratio 1.0000) to my conversion (particle mass 4/3 pi r^3 rho at r = 1 um, rho = 1 g/cm3, divided by the formula-unit mass),
  and the stored state equals gas density times the abundance exactly. So the number densities passed to the climate model are Photochem's own. I did not compare optical depths against Photochem's internal radiative transfer.
- **Haze amount: depends on the rainout treatment.** For the 1e-3 bar dip state, Photochem's budget for HCaer1 gives chemical production 1.09e9 particles-equivalent/cm2/s (6.6e9 C atoms/cm2/s), balanced by *rainout* (1.09e9);
  the lower-boundary (sedimentation) loss is only 6e3. The haze C column is 5.9e17 atoms/cm2, so the residence time is about 9e7 s (a few years), set by rainout, not by falling out. Because the climate response is strongly nonlinear in haze amount, the rainout parameterization is now the main physical uncertainty in the haze effect.
- **An earlier version of this README quoted haze columns 1e5 times too small** (the atmosphere file's altitude column is in km, and I integrated as cm), and drew a "residence time of a few minutes" check from it. That check was wrong and is withdrawn. Only the printed diagnostic column was affected; the temperatures use pressure profiles and number densities and are unchanged. The table values are now corrected.
- Particle radius fixed at the photochemical default (1 um); smaller or larger particles change the optical depth per unit mass, and I did not scan this here.
- Only the GJ 876 haze-network states were tested. Photochemical haze production depends on the chemistry, which changes with T; no feedback is included.
- Tropopause pressure and stellar spectrum are as in the saved runs.
