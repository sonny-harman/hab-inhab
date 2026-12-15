# Haze spot check: Sun and cooler GJ 876 (Photochem 0.9.3)

**Question.** Hot GJ 876 states cool by 10-16 K when haze optics are added to the climate model (see `../haze_climate_test/` and `../coupled093_hazeclimate/`). Does haze matter for the Sun and cooler GJ 876?

**Method (`haze_spotcheck.py`).** For each saved sweep run (CO2 fixed at its saved value): stage 1 builds the haze-network atmosphere in the standard coupled mode from scratch (haze in the photochemistry only); stage 2 restarts from that state with
`HazeCoupled` (haze particles with Titan-tholin optics in the climate model) at the same CO2 and re-solves. `dT` = stage 2 - stage 1. Results per case in `results/*/result.json`; table in `haze_spotcheck_table.csv`.

| Case | CO2 (bar) | T, haze network, no optics (K) | change with haze optics | haze C column (atoms/cm2) |
|---|---|---|---|---|
| GJ 876 575 W/m2 | 1.86 | 287.62 | +0.00 K | 2.9e5 |
| GJ 876 781.25 | 0.215 | 289.42 | -0.00 | 1.8e5 |
| GJ 876 918.75 | 3.8e-2 | 290.56 | +0.01 | 2.1e8 |
| GJ 876 987.5 | 1.35e-2 | 290.16 | +0.01 | 1.6e12 |
| Sun 850 | 0.306 | 289.08 | -0.00 | 1.7e7 |
| Sun 1125 | 1.29e-2 | 289.37 | -0.00 | 2.9e9 |
| Sun 1400 | 4.65e-5 | 288.27 | +0.00 | 4.9e9 |

CO changes by less than 1% in every case.

**Conclusion.** In all seven cases haze optics change the surface temperature by 0.01 K or less. The haze column is 1e5-1e12 atoms/cm2, against about 1e18 at the hot GJ 876 states (1056-1262 W/m2) where the effect is 10-16 K.
The haze effect on temperature is a hot-end-GJ 876 issue in these runs; the other cases can be treated without haze optics. This is a seven-case spot check, not a full sweep, and the trend with haze column (not a sharp threshold) was not mapped.

**Not completed.** The Sun at 643.75 W/m2 (2.04 bar CO2) did not finish: its from-scratch first stage was killed by machine restarts three times before completing one coupling iteration. Its expected haze column is as small as the others, but this was not measured.

**Caveats.**
- Haze network and haze optics may change the temperature at fixed CO2 relative to the saved 0.9.1 runs (the "T, haze network, no optics" column differs from the saved 0.9.1 temperatures by 0.4-2.6 K, because the coupled mode and 0.9.1 treat climate differently). These are not 288 K solutions: CO2 was held at the saved value.
- The same haze-amount (rainout) uncertainty applies as at the hot end, but is irrelevant here, since the haze would need to be about 6 orders of magnitude larger to matter.
