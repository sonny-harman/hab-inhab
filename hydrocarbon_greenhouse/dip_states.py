"""Re-run the coupled model (haze network, GJ 876, 1125 W/m2) at fixed CO2 on either side of the temperature dip and save full profiles.
usage: python dip_states.py <pCO2_bar>   -> dip_states/GJ876_S1125.00_CO2-<p>bar/ (photochem_atmosphere.txt, climate_profile.txt, model_state.pkl, result.json)"""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
from photochem.extensions.coupled import CoupledPhotochemistryClimate
REPO = "/home/user/hab-inhab"; p = float(sys.argv[1]); rid = "GJ876_S1125.00_CO2-8.944e-04bar_haze"
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
out = f"{REPO}/hydrocarbon_greenhouse/dip_states/GJ876_S1125.00_CO2-{p:.3e}bar"; os.makedirs(out, exist_ok=True)
t0 = time.time(); log = lambda s: print(f"[{p:.3g}] {s} ({time.time()-t0:.0f}s)", flush=True)
m = CoupledPhotochemistryClimate(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-18; m.c.verbose = False
kzz = lambda P: np.where(P > 0.1, 1.0e5, np.minimum(1.0e5 * (0.1 / P) ** 0.5, 1.0e7))
m.pc.set_lower_bc("CO2", "press", press=p * 1e6)
sp = {k: v for k, v in meta["climate"]["surface_partial_pressures_dyn_cm2"].items() if k in ("N2", "H2O", "CH4", "H2")}
P = np.logspace(np.log10(2.0e7), 0.0, 80)
guess = m.initial_guess(kzz(P / 1e6), P, target_pressure=1.0, tropopause_pressure=meta["climate"]["P_trop_bar"] * 1e6, surface_partial_pressures=dict(sp, CO2=p * 1e6))
m.initialize_solver(guess, solver_options=dict(max_iterations=30)); m.pc.set_lower_bc("CO2", "press", press=p * 1e6)
while True:
    give_up, conv = m.iterate()
    if give_up or conv: break
c = m.c; a = m.pc.mole_fraction_dict()
m.pc.out2atmosphere_txt(f"{out}/photochem_atmosphere.txt", number_of_decimals=10, overwrite=True)
np.savetxt(f"{out}/climate_profile.txt", np.c_[c.P / 1e6, c.T, c.z / 1e5], fmt="%.10e", header=f"columns: pressure_bar temperature_K altitude_km\nT_surf_K {c.T_surf:.10f}")
pickle.dump(m.model_state(), open(f"{out}/model_state.pkl", "wb"))
res = dict(final=dict(pCO2_bar=p, T_surf_K=float(c.T_surf), P_total_bar=float(m.pc.wrk.surface_pressure), fixed_point_converged=bool(conv)),
           minor_surface_vmr={k: float(a[k][0]) for k in m.pc.dat.species_names[m.pc.dat.np:m.pc.dat.nq] if a[k][0] > 1e-9 and k not in ("N2", "CO2", "H2O")}, wall_s=time.time() - t0)
json.dump(res, open(f"{out}/result.json", "w"), indent=1); log(f"T_surf={c.T_surf:.2f} K converged={conv}; C2H2={a['C2H2'][0]:.2e} C2H6={a['C2H6'][0]:.2e} CH4={a['CH4'][0]:.2e} CO={a['CO'][0]:.2e}")
