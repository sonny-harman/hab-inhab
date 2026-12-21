# GJ 876, 1193.75 W/m2: why the haze-optics CO2 sweep stalls going from 5.6e-4 to 1e-3 bar CO2

Scripts here (`one_iter*.py`) run coupling iterations by hand from a saved converged state; `*.iters.txt` hold the per-iteration lines of each run (the solver's step-by-step output was dropped). `compare_states.py` compares saved states. The state files themselves are in the scratchpad, not in the repo.

* 3.16e-4 -> 5.62e-4 bar: converges in 7 iterations (13 min), T_surf 300.3 K.
* 5.62e-4 -> 1e-3 bar: does not converge. Undamped (relax 0.5 + Anderson 3), relax 0.3 and relax 0.5 without Anderson all cycle between ~299.5 K and ~310 K.
* The two ends of the cycle are different chemical states (surface mixing ratios; haze = column of HCaer1, cm-2):

| | low (299.6 K out) | converged at 5.6e-4 bar | high (309.7 K out) |
|---|---|---|---|
| C2H2 | 7e-13 | 6.4e-6 | 6.6e-6 |
| C2H6 | 4.6e-11 | 1.3e-6 | 2.8e-6 |
| CH4 | 2.0e-5 | 1.8e-5 | 2.8e-5 |
| CO | 5.8e-5 | 1.2e-3 | 3.7e-3 |
| H2O | 2.2e-2 | 1.5e-2 | 1.8e-2 |
| HCaer1 column | 3.6e9 | 7.8e16 | 4.9e16 |

Hydrocarbons and haze are off in the low state and on in the high state. Hydrocarbons warm the climate more than the haze cools it, so the climate output is warmer with them on. This is a hypothesis for why there is no fixed point: warm input temperature switches the chemistry off, which cools the output, which switches it back on.

## Bracketing and chain tests (`bracket.py`, `chain.py`)
`bracket_results.jsonl`: one application of the chemistry->climate map at fixed input T_surf (296-308 K) from a haze-on or a haze-off starting composition. A haze-on start (the 5.6e-4 bar state) always gives the haze-off result (T_out ~299.4-299.6 K); a haze-off start (an oscillation-test state) always gives the haze-on result (T_out ~301.7-302.0 K, mostly step-limited at 7000 steps). Temperature barely matters.
`chain_results.jsonl`: the map re-applied 4 times at a fixed input (T_surf 300 or 302 K), step budget 30000. Each result then reproduces itself: haze-off 299.5 K (CO 8.8e-5, haze column 2.4e9) and haze-on 301.9 K (CO 1.4e-2, haze column 8.8e16) are both self-consistent. At 1e-3 bar CO2 the model has two stable solutions, 2.4 K apart; which one an iteration lands on depends on the composition it starts from.
