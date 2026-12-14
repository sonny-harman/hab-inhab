# Isolating the hydrocarbon greenhouse effect (GJ 876, haze network)

**Method.** Take the converged Photochem 0.9.3 coupled-mode atmospheres (haze network) from `fuller_climate_haze/` (1079.17-1262.5 W/m2) and
`coupled093_co2search/*_haze_network/` (1056.25, 1067.71 W/m2). Recompute only the radiative-convective climate with the 0.9.3 climate model, using the
same photochemical composition and profiles but with chosen gases removed (set to 1e-30 in the dry mix and in the surface partial pressures; H2O and CO2 surface
pressures fixed as in the coupled run). Script: `hydrocarbon_greenhouse.py`; per-state results in `results/*.json`; summary in `hydrocarbon_greenhouse_table.csv`
and `hydrocarbon_greenhouse.png` (`make_summary.py`). 25 scenarios per state: all gases, remove all minor gases, remove CH4 / H2 / CO, and remove-one /
keep-only-one for the ten most abundant minor species.

**Control.** "All gases" reproduces the stored coupled temperature to 0.0-0.2 K in all seven states.

**Results (change in T_surf on removing the gas, radiative only, no photochemical feedback):**

| S (W/m2) | CO2 (bar) | all minor gases | C2H2 | C2H6 | CH4 | CO | H2 |
|---|---|---|---|---|---|---|---|
| 1056.25 | 4.8e-4 | -10.0 K | -7.5 | -2.3 | -3.9 | -0.8 | -0.6 |
| 1067.71 | 3.7e-4 | -9.8 | -7.7 | -2.1 | -3.7 | -0.8 | -0.6 |
| 1079.17 | 2.8e-4 | -9.7 | -7.9 | -1.8 | -3.5 | -0.8 | -0.6 |
| 1102.08 | 1.7e-4 | -9.6 | -8.1 | -1.4 | -3.2 | -0.9 | -0.6 |
| 1125.00 | 9.1e-5 | -9.5 | -8.3 | -1.1 | -2.9 | -0.9 | -0.6 |
| 1193.75 | 1.0e-5 | -10.0 | -8.9 | -1.0 | -2.7 | -0.9 | -0.6 |
| 1262.50 | 1.0e-5 | -12.3 | -10.7 | -1.5 | -3.3 | n/a | -0.6 |

1. **Acetylene (C2H2) is the dominant hydrocarbon greenhouse gas.** Alone it accounts for 7.5-10.7 K, about 80-90% of the whole minor-gas effect. Keeping only C2H2 (all other minor gases removed) restores the same 7.6-10.8 K.
2. **Ethane (C2H6) adds 1.0-2.3 K**, decreasing with instellation. C2H2 + C2H6 together (about 9.3 K at 1125 W/m2) account for essentially all of the minor-gas total (9.5 K).
3. **C3H4, C4H2, C4H4, C2H4, H2CO, H, O, N each change T by < 0.05 K** in this model, but the climate model has no infrared opacity for C3H4, C4H2, C4H4 or C2H4 (see caveats), so this says nothing about their real effect.
4. Non-hydrocarbon terms for comparison: CH4 2.7-3.9 K, CO 0.8-0.9 K, H2 0.6 K.

**Why this matters for the earlier results.** The ~10 K gap between the 0.9.1 five-gas climate and the coupled mode at hot GJ 876 points is almost entirely C2H2
(plus C2H6), which the old five-gas climate model did not include. The ~9 K of C2H2 + C2H6 forcing also explains why the CO2 needed for 288 K is ~10x lower in the fuller climate.

**Temperature dip in the CO2 map: tested directly.** I re-ran the coupled model at 1125 W/m2 with CO2 fixed at 1e-3 and 3.162e-3 bar and saved the full profiles
(`dip_states/`). They reproduce the map: 302.80 K -> 298.98 K (a 3.8 K dip while CO2 triples). Removal test on these states:

| CO2 (bar) | T (K) | C2H2 (surface vmr) | remove all minor gases | remove C2H2 | remove C2H6 | remove CH4 |
|---|---|---|---|---|---|---|
| 1.0e-3 | 302.80 | 7.4e-6 | -12.4 K | -8.3 | -3.9 | -5.5 |
| 3.162e-3 | 298.98 | 5.8e-9 | -0.3 K | -0.2 | ~0 | -8.8 |

Between the two states the hydrocarbon greenhouse (C2H2 + C2H6) falls by about 12 K, CH4 forcing rises by 3 K and the CO2 greenhouse rises, which leaves the net 3.8 K cooling. So the
dip is the hydrocarbons switching off (C2H2 falls by three orders of magnitude between these two CO2 values), as inferred earlier, now shown by the radiative accounting on the dip states themselves.
Why the chemistry switches off there is not investigated here.

**Caveats.**
- **Limited gas opacity in the climate model.** The 0.9.3 climate model has infrared k-distribution data only for H2O, O2, CO, CO2, CH4, SO2, OCS, NH3, C2H2, N2O, O3 and C2H6 (checked with `opacities2yaml`).
  The "< 0.05 K" results for C3H4, C4H2, C4H4, C2H4 and other hydrocarbons therefore reflect missing opacity data, not evidence that these gases do not matter radiatively. Only the C2H2 and C2H6 results are physical statements about those gases within this model.
- Radiative effect only: no photochemical feedback (e.g. CH4 and C2H2 production depends on temperature and CO2). The real sensitivity of a self-consistent atmosphere may differ.
- Removing a gas lowers the total surface pressure slightly (the removed gas's partial pressure is not redistributed); the gases here are all below 1e-3 so this is small.
- 1262.5 W/m2: four removal scenarios (no_CO, no_C4H4, only_C4H4, only_C2H3OH) did not give a converged temperature (spurious +800 to +1300 K) and are excluded (NaN in the table). The converged scenarios there are consistent with the others.
- Haze particles have no optical effect in the climate model; tropopause pressure is held at the sweep value.
- Only GJ 876 haze-network states were tested. The Sun runs were not tested.
