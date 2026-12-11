# Step 2: CO2 for a 288 K surface in Photochem 0.9.3's coupled mode, where the sweep and the new mode differed by more than 2 K

Step 1 (`../coupled093_baseline/`) evaluated all 37 baseline runs once at their saved CO2. Here the CO2 needed for 288 K is searched again, in the
coupled mode (climate sees all photochemical gases), at the points where the step-1 temperature differed from the sweep by more than 2 K.
`step2_summary.csv` combines these results with the haze-network GJ 876 points done earlier in `../fuller_climate_haze/`.

## Results

| Instellation (W/m2) | Network | CO2 in sweep (bar) | CO2 for 288 K, coupled mode (bar) | T there (K) | Notes |
|---|---|---|---|---|---|
| Sun 506.25 | no haze | 5.31 (288 K "not reachable", 268.7 K) | 5.70 | 288.02 | 288 K now reachable |
| Sun 437.5 | no haze | 10 (cap, 222.5 K) | not reachable | 250.5 at 5.0 bar | temperature maximum bracketed: 225.5 K at 10 bar, 250.5 K at 5.0 bar, 239.7 K at 2.5 bar |
| GJ 876 300 | no haze | 10 (cap, 174.7 K) | not reachable | 187.8 | CO2 is saturation-limited: boundary values 5 and 10 bar give the same atmosphere (surface CO2 about 0.58 bar) |
| GJ 876 918.75 | no haze | 3.79e-2 | 2.99e-2 | 287.72 | about 21% less CO2 |
| GJ 876 1056.25 | haze | 4.05e-3 | 4.83e-4 | 288.05 | about 8 times less CO2 |
| GJ 876 1067.71 | haze | 3.20e-3 | 3.69e-4 | 288.13 | about 9 times less CO2 |
| GJ 876 1079.17 | haze | 2.48e-3 | 2.80e-4 | 288.08 | from `../fuller_climate_haze/` |
| GJ 876 1102.08 | haze | 1.54e-3 | 1.67e-4 | 288.12 | from `../fuller_climate_haze/` |
| GJ 876 1125 | haze | 8.94e-4 | 9.08e-5 | 288.18 | from `../fuller_climate_haze/` |
| GJ 876 1193.75 | haze | 1.74e-4 | not reached | 289.57 at the 1e-5 bar floor | from `../fuller_climate_haze/` |
| GJ 876 1262.5 | haze | 2.21e-5 | not reached | 299.83 at the floor | from `../fuller_climate_haze/` |

Not covered by step 2: GJ 876 at 1331.25 W/m2 (no 288 K solution found; see `../fuller_climate_haze/README.md`), 1400 W/m2 (no coupled solution), and 368.75 W/m2 (the
coupled mode's initial climate solve fails there). Points with a step-1 difference under 2 K were not searched.

**What it means:** with the fuller climate, 288 K at GJ 876 above about 1050 W/m2 needs 8 to 10 times less CO2 than the sweep found, and the 288 K boundary
moves from about 1262 W/m2 to between 1125 and 1194 W/m2. The sweep's cold, CO2-capped Sun point at 506.25 W/m2 can hold 288 K.

## Notes on how the searches went

- **The no-haze network stalls below about 2.4e-3 bar CO2 at GJ 876.** The first attempts at 1056.25 and 1067.71 W/m2 used the no-haze network and never finished a step below
  that CO2 (a failure at 2.14e-3 bar at 1056.25 W/m2; an integration that did not finish in 8 hours at 1067.71 W/m2). I think this is the no-haze runaway found in the
  original sweep (hydrocarbons such as C4H4 accumulating with no steady state), but I did not test that directly. Both points were rerun with the haze network, from scratch
  (`solve_co2_search_haze.py`); the no-haze folders `GJ876_S1056.25_CO2-4.052e-03bar/` and `GJ876_S1067.71_CO2-3.204e-03bar/` only hold their incomplete checkpoints and have no result.
- **Temperature is not monotonic in CO2 near 1e-3 bar at GJ 876.** With the haze network at 1067.71 W/m2: 291.2 K at 3.2e-3 bar, 291.4 K at 2.4e-3, 298.6 K at 1.7e-3, 293.0 K at 8.7e-4, 289.4 K at 4.7e-4, 288.1 K at 3.7e-4.
  The warm hump coincides with C2H2, C2H4, C2H6, C3H4 and C4H2 above 1e-7 in the surface atmosphere; I take it to be a hydrocarbon greenhouse effect, but I did not isolate which gas matters. The search finds
  288 K on the far side of the hump; because the response is not monotonic, other solutions could exist at other CO2.
- **Search script history:** `solve_co2_search.py` had a bug in its step rule for a too-cold surface (it stepped the wrong way when temperature rose as CO2 fell). `solve_co2_search2.py` fixed that and
  `solve_co2_search3.py` added checkpointing after every CO2 evaluation, because runs were lost to container restarts. `solve_co2_search_haze.py` is the checkpointed search with the haze network from scratch.
  Results in the table come from the versions that were current when each run finished; the Sun 437.5 and GJ 876 300 W/m2 records were corrected afterwards (see their `stop_reason`).

## Caveats

- Tropopause pressure is fixed at the sweep's value; haze particles have no optical effect in the climate model; 288 K is judged to within 0.5 K (the search tolerance), and "reached" to within 1 K.
- Each search evaluated 2 to 6 CO2 values; this finds a CO2 giving 288 K, not all of them.
- The CO deposition experiments (`../sweep_results_co_*`) still use the old five-gas climate model.

## Files

One folder per run (`result.json` with the full search history, `photochem_atmosphere.txt`, `climate_profile.txt`, `model_state.pkl` for the final state, `checkpoint/` for the evaluated states),
the search scripts, and `step2_summary.csv`.
