# Step 3: CO deposition-velocity experiments in Photochem 0.9.3's coupled mode (a subset)

The CO experiments of the main sweep (`../sweep_results_co_*`) used the five-gas climate model. Here a subset is redone in the coupled mode, where the
climate model sees all photochemical gases. At 8 instellations (4 for the Sun, 4 for GJ 876) and 3 CO surface boundary conditions, CO2 is searched for a
288 K surface, starting from a converged coupled state (steps 1 and 2) and with a checkpoint after every evaluation.

| Scenario | CO deposition velocity | CO surface flux |
|---|---|---|
| `baseline` | 1e-8 cm/s | 1e9 molecules/cm2/s |
| `vdep0` | 0 | 0 |
| `vdep1.2e-4` (abiotic maximum) | 1.2e-4 cm/s | 0 |

The baseline is searched too, so every comparison is at 288 K in the same model. Everything else (settings, flux, mechanism) is that of the saved sweep run; GJ 876 at 1056.25 W/m2
uses the haze network. 288 K is judged to within 0.5 K.

## Results (`step3_summary.csv`, `step3_comparison.png`)

Cells show CO2 for 288 K (bar) / surface CO mixing ratio.

| Case (W/m2) | baseline | vdep 0 | vdep 1.2e-4 | CO2 ratio, fast sink / baseline | T of the fast-sink run (K) |
|---|---|---|---|---|---|
| Sun 1125 | 0.0114 / 8.2e-5 | 0.0114 / 8.1e-5 | 0.0123 / 2.4e-5 | 1.07 | 288.14 |
| Sun 850 | 0.288 / 1.8e-2 | 0.285 / 2.1e-2 | 0.351 / 3.0e-5 | 1.22 | 287.98 |
| Sun 643.75 | 1.98 / 1.2e-2 | 1.97 / 1.5e-2 | 2.38 / 1.2e-5 | 1.20 | 287.78 |
| Sun 506.25 | 5.70 / 5.0e-3 | 5.70 / 6.0e-3 | **288 K not reached** (274.3 K at the 10 bar cap) / 3.7e-6 | at least 1.75 | 274.27 |
| GJ 876 1056.25 (haze) | 4.83e-4 / 6.3e-3 | 4.83e-4 / 6.6e-3 | 3.84e-3 / 1.7e-5 | **7.9** | 288.12 |
| GJ 876 918.75 | 0.0299 / 3.0e-2 | 0.0299 / 3.5e-2 | 0.0325 / 2.0e-5 | 1.09 | 288.07 |
| GJ 876 781.25 | 0.199 / 3.3e-2 | 0.197 / 4.0e-2 | 0.203 / 1.8e-5 | 1.02 | 287.98 |
| GJ 876 575 | 1.86 / 1.4e-2 | 1.86 / 1.7e-2 | 1.86 / 8.1e-6 | 1.00 | 288.40 |

## What this shows

- **The fast CO sink (1.2e-4 cm/s) lowers CO to 4e-6 to 3e-5 at every instellation**, from baseline values of 8e-5 to 3e-2: a reduction by a factor of about 3 (Sun 1125) up to about 1800 (GJ 876 781 W/m2). Removing the sink entirely (`vdep0`) changes CO by only
  -1% to +20%, because the baseline sink is already small (1e-8 cm/s).
- **CO2 for 288 K changes little (at most 22%) at the cooler and mid-range points**, and the fast sink always needs somewhat more CO2 than the baseline. The sink hardly matters for `vdep0` (within 1%).
- **Two points respond strongly to the fast sink:**
  - **Sun, 506.25 W/m2:** 288 K is no longer reachable within the 10 bar CO2 cap (274.3 K at 10 bar). With the baseline CO boundary it holds 288 K at 5.7 bar.
  - **GJ 876, 1056.25 W/m2 (haze network):** it needs about 8 times more CO2 (3.8e-3 against 4.8e-4 bar). At the baseline CO2, the fast sink gave 276.5 K, 11.5 K colder. I did not isolate the cause; at that CO2 the baseline run sits near
    the hydrocarbon-greenhouse regime found in step 2 (see `../coupled093_co2search/README.md`), and the fast-sink state has very different CO (1.4e-5 against 6.3e-3), so the two atmospheres differ in more than CO.
- **Agreement with the old method:** for the fast sink the coupled-mode CO is within 0% to 4% of the five-gas result at the seven points that reach 288 K in both (e.g. Sun 850: 2.96e-5 against 2.92e-5); at Sun 506 W/m2, which is not at 288 K in either, the two differ by a factor of 2. The CO2 ratio for the Sun matches too (about 1.2 at 643 and 850 W/m2).
  For `vdep0`, CO differs from the five-gas result by 16% (Sun 850, higher here), 15% (Sun 506, lower), 20% (GJ 918, lower) and 5 times (GJ 1056, where the old run had no steady state and was replaced by the haze network).
  So the earlier CO conclusions hold; what the coupled mode adds is the temperature consequences at the edges (Sun 506, GJ 1056).

## Caveats

- Eight instellations, not the whole sweep; hot GJ 876 points above 1067 W/m2 and the cold cases were not included.
- Tropopause pressure is held at the starting state's value, and haze particles still have no optical effect.
- Each search evaluated 1 to 4 CO2 values; "reached" means within 1 K of 288 K (the search stops within 0.5 K).
- The Sun 506.25 fast-sink result is a lower limit on the CO2 needed, bounded by the 10 bar cap used throughout.

## Files

`results/<scenario>/<star>_S<S>/`: `result.json` (full search history), `photochem_atmosphere.txt`, `climate_profile.txt`, `model_state.pkl` (restart state for `CoupledPhotochemistryClimate.initialize_solver`), `photochem_settings_CO.yaml`
(the settings used, with this scenario's CO boundary condition) and `checkpoint/`. Scripts: `solve_co_experiment.py` (run one case), `run_one.sh` and `jobs.txt` (how the 24 runs were launched),
`summarize3.py` (builds the summary and figure).
