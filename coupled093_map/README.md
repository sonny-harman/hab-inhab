# GJ 876: T_surf and CO against instellation and CO2 (Photochem 0.9.3 coupled mode)

Fixed-CO2 maps. At each instellation the CO2 surface pressure is held fixed and stepped from 1e-5 to 10 bar in half-decade steps, so the maps show
the surface temperature and composition the coupled model produces at each CO2, rather than forcing a 288 K surface.

- **Notebook:** `../gj876_T_CO_map.ipynb` (executed; builds the figures in `figures/` and the table `gj876_map_points.csv`). The observations are written under the figures.
- **Setup:** haze network; baseline CO boundary condition (deposition velocity 1e-8 cm/s, source 1e9 molecules/cm2/s); 1 bar N2; 270 bar H2O reservoir at 50% relative humidity;
  the tropopause pressure is fixed at the value of the saved sweep run; haze particles have no optical effect in the climate model.
- **Path per instellation** (`map_co2_sweep.py`): start at the sweep's CO2, step up to 10 bar, restart from a fresh climate-consistent state at the start CO2, then step down to 1e-5 bar.
  Each step restarts from the previous converged state. An earlier version of the script also returned upward from 1e-5 bar (only the 1125 W/m2 sweep has that third leg);
  `map_co2_sweep_threeleg.py` is that version. Every evaluation is appended to `results/<sweep>/points.jsonl`, so a sweep resumes after a restart; `state_latest.pkl` is the last solver state.
- **A failed step** is retried once at the geometric mean of the old and new CO2; if that also fails, the point is recorded as failed and the sweep continues.

## Status

Complete (15 to 26 points each): 575, 712.5, 850, 987.5, 1056.25 and 1125 W/m2. These feed the maps and the 288 K solution.
Still in progress or incomplete: 1193.75, 1262.5 and 1331.25 W/m2 (the hot end; slow, and at 1331.25 W/m2 the lowest CO2 values fail or do not converge).
Unconverged points are flagged `converged = False` in the table and left out of the figures.

## Main numbers (details in the notebook)

| Instellation (W/m2) | CO2 for 288 K (bar) | CO at 288 K |
|---|---|---|
| 575 | 1.9 | 1.4e-2 |
| 712.5 | 0.46 | 2.9e-2 |
| 850 | 0.080 | 3.3e-2 |
| 987.5 | 1.0e-2 | 2.4e-2 |
| 1056.25 | 4.7e-4 | 6.0e-3 |
| 1125 | 8.3e-5 | 6.6e-4 |

Against the five-gas 0.9.1 sweep, the 288 K CO2 agrees up to 850 W/m2 (within 15%) and is 24%, 8.7 times and 10.8 times lower at 987.5, 1056.25 and 1125 W/m2; the CO at 288 K is 30%, 5 times and 28 times lower.
Temperature has a small dip (1.3 to 3.7 K) near 1e-3 to 3e-3 bar of CO2; at the three hottest sweeps it coincides with hydrocarbon gases (C2H2, C2H4, C2H6, C3H4, C4H2, C4H4) dropping below 1e-7.
