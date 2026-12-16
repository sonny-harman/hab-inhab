"""Low-CO2 haze-optics check on a cooler GJ 876 sweep.
usage: python lowco2_point.py <run_id> <sweep_dir> <out_json>
Takes the saved converged state of the no-optics CO2-map sweep at its LOWEST CO2 (state_latest.pkl, the last 'down' point), re-converges it with haze
particles in the climate model (HazeCoupled) at the same CO2, and compares T_surf and CO with the no-optics value. Also reports the haze column."""
import sys, os, json, pickle, time, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
import photochem
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate")
import photochem.extensions.coupled as _cp
from haze_coupled import HazeCoupled
CPC = _cp.CoupledPhotochemistryClimate if os.environ.get("NO_HAZE_OPTICS") == "1" else HazeCoupled   # NO_HAZE_OPTICS=1: control run (same tolerance and state, standard climate model)
REPO = "/home/user/hab-inhab"; rid, sdir, outj = sys.argv[1:4]
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
rs = [json.loads(l) for l in open(f"{sdir}/points.jsonl")]; ref = [r for r in rs if r["leg"] == "down" and r["status"] == "ok"][-1]
m = CPC(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-16; m.c.verbose = False
p = ref["pCO2_bar"]; m.pc.set_lower_bc("CO2", "press", press=p * 1e6)
m.initialize_solver(pickle.load(open(f"{sdir}/state_latest.pkl", "rb")), solver_options=dict(max_iterations=30)); t0 = time.time()
while True:
    give_up, conv = m.iterate(); print(f"iter {m.solver.niterations} {time.time()-t0:.0f}s T={m.c.T_surf:.2f} K conv={conv}", flush=True)
    if give_up or conv: break
a = m.pc.mole_fraction_dict(); dat = m.pc.dat; haze = [n for n in dat.species_names[:dat.np]]
try:   # haze carbon column (atoms/cm2) from the aerosol species' number densities is model-specific; report the particle-species surface mixing ratios instead
    haze_vmr = {n: float(a[n][0]) for n in haze}
except Exception: haze_vmr = {}
res = dict(run_id=rid, pCO2_bar=p, T_no_optics_K=ref["T_surf_K"], T_haze_optics_K=float(m.c.T_surf), haze_optics=(os.environ.get("NO_HAZE_OPTICS") != "1"), dT_K=float(m.c.T_surf) - ref["T_surf_K"],
           CO_no_optics=ref["vmr"]["CO"], CO_haze_optics=float(a["CO"][0]), converged=bool(conv), coupling_iterations=m.solver.niterations, wall_s=time.time() - t0, particle_surface_vmr=haze_vmr)
json.dump(res, open(outj, "w"), indent=1)
print(f"RESULT pCO2={p:.2e} bar: no optics {ref['T_surf_K']:.2f} K -> haze optics {m.c.T_surf:.2f} K (dT={res['dT_K']:+.2f} K); CO {ref['vmr']['CO']:.2e} -> {a['CO'][0]:.2e}; converged={conv}", flush=True)
