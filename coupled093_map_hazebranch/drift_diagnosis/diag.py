"""Instrumented single evaluation: start state of the 1193.75 W/m2 up leg stepped to a target CO2; logs x (input) and gx (output) surface T, haze column, CO, residual, step method per coupling iteration."""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate"); sys.path.insert(0, "/home/user/hab-inhab/coupled093_map")
from chunked_haze import ChunkedHaze
REPO = "/home/user/hab-inhab"; rid = sys.argv[1]; target = float(sys.argv[2]); mem = int(sys.argv[3]); relax = float(sys.argv[4]); tag = sys.argv[5]; maxit = int(sys.argv[6]) if len(sys.argv) > 6 else 30
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
out = f"{REPO}/coupled093_map_hazebranch/results/GJ876_S{meta['S_Wm2']:07.2f}_up"
m = ChunkedHaze(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}")
m.pc.var.atol = 1e-16; m.c.verbose = False; m.pc.var.nsteps_before_giveup = 30000; m.ck_path = f"/tmp/claude-0/s/214443343978/scratchpad/drift/ck_{tag}.pkl"; m.ck_every = 100
names = list(m.pc.dat.species_names)
def hcol(): return float(np.sum(np.array(m.pc.wrk.usol)[names.index("HCaer1")] * np.array(m.pc.var.dz)))
t0 = time.time(); log = lambda s: print(f"{s} ({time.time()-t0:.0f}s)", flush=True)
st = pickle.load(open(f"{out}/start_state.pkl", "rb"))
m.initialize_solver(st, solver_options=dict(max_iterations=maxit, anderson_memory=mem, relaxation=relax)); m.pc.set_lower_bc("CO2", "press", press=target * 1e6)
log(f"tag {tag}: target CO2 {target:.4g} bar, anderson_memory={mem}, relaxation={relax}")
while True:
    m.ck_tag = f"{tag}:{m.solver.niterations}"; ti = time.time(); give_up, conv = m.iterate(); s = m.solver; h = s.solver_history[-1]
    n = m.c.T.size + 1; x, gx = s.fixed_point_x, s.fixed_point_gx; a = m.pc.mole_fraction_dict()
    log(f"it {s.niterations:2d}  T_in={x[1]:7.2f} T_out={gx[1]:7.2f}  dT/T={h['temperature_residual']:.3e} dlogP={h['log10pressure_residual']:.2e}  maxdT_K={np.max(np.abs(gx[1:1+n]-x[1:1+n])):6.2f}  haze={hcol():.2e}  CO={a['CO'][0]:.2e} C2H2={a['C2H2'][0]:.1e} H2O={a['H2O'][0]:.2e} chemconv={h['chemistry_converged']} {h['step_method']}{' RESET' if h['anderson_reset'] else ''}  ({time.time()-ti:.0f}s)")
    if give_up or conv: break
log(f"done converged={conv}")
