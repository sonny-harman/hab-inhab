# Why the 1193.75 W/m2 up leg drifted at 7.5e-4 bar CO2

`diag.py` repeats one evaluation (start state of the up leg, CO2 stepped to 7.4989e-4 bar) and prints, for every coupling iteration, the input and output
surface temperature, haze column, CO, C2H2, H2O and the solver step type. The logs are `A_default` (Anderson memory 3, relaxation 0.5, the sweep's setting),
`B_plain` (no Anderson), `C_m3_r08`, `D_m6_r05` (memory 6), `E_plain_r10` (relaxation 1.0). C and E were stopped early, A, B and D after 7 to 11 iterations.

What the iterations show (all runs start at T_in = 294.03 K, the converged haze-on state at 3.16e-4 bar):

* The first evaluation always lands in the haze-OFF state (haze column 3.6e9 against about 1e17 haze-on, CO 7e-5 against 2e-3 to 7e-3), T_out = 297.5 K.
  The second evaluation goes back to haze-on. The map is therefore not a smooth function of the input temperature: the haze switches on and off.
* On the haze-on side T_out is roughly 1 to 5 K above T_in and the gap does not close: (T_in, T_out) = (297.3, 302.1), (299.7, 304.0), (301.9, 305.8), (303.8, 307.0),
  (305.4, 306.4), (305.6, 306.7), (306.0, 307.0). The input climbs about 1 K per iteration and never meets the output. That is the drift.
* The haze-on state ends at an input of about 305.4 to 306 K. Plain relaxation (B) went to 305.38 K and the haze collapsed (haze 7e9, T_out 297.6 K, output 8 K lower).
  Anderson acceleration (A) extrapolated to T_in = 315.3 K, past that edge, and the haze collapsed in the same way (T_out 297.6 K, largest profile change 35.8 K, solver reset).
  Memory 6 (D) stayed on the haze-on side up to T_in = 306 K but its output was still about 1 K above the input.
* The haze-off output is the same surface temperature (297.5 to 297.6 K) for any input. Feeding it back (E, relaxation 1.0, input 297.50) gave a haze-on state again
  (haze 1.1e17, T_out 297.63 K but with the upper profile changed by 22.8 K), so the haze-off state did not reproduce itself in the one try I made.

Reading: at 7.5e-4 bar the haze-on branch has no fixed point before its edge, and the haze-off result did not come back as a fixed point in the one test, so the loop alternates between two
states instead of converging. This is the same behaviour found at 1e-3 bar earlier (`hotend_oscillation_test`). Things I have NOT shown: that the haze-off state cannot be a fixed point at all
(only one start was tried), or where between 5.6e-4 and 7.5e-4 bar the haze-on branch ends.

Fix in `map_co2_sweep_hazebranch3.py` (used by the two up legs): `branch_abort()` ends the leg and saves the iteration trail when (a) the haze collapses after two haze-on iterations
("haze-edge"), (b) four haze-on iterations in a row have T_out 0.2 to 3 K above a rising T_in that is already more than 6 K above the starting temperature ("creeping"), or (c) the
evaluation passes 24 coupling iterations. The point is written with `abort`, `iteration_trail` and a note, and `done.txt` says why the leg ended. Replayed on logs A, B and D
the rule fires on A and B at the collapse and not on D (D had not yet run long enough); a converging evaluation never triggers it.
