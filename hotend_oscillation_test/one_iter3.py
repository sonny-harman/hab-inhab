"""One coupling iteration of the hot-end haze-optics model, from the converged start state, at a chosen CO2. Usage: one_iter.py <run_id> <results_dir> <pCO2_bar>"""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate")
from haze_coupled import HazeCoupled as C
REPO = "/home/user/hab-inhab"; rid, resdir, pbar = sys.argv[1], sys.argv[2], float(sys.argv[3])
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
m = C(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}")
m.pc.var.atol = float(os.environ.get("HZ_ATOL", "1e-16")); m.c.verbose = False
state = pickle.load(open(os.environ.get("START_STATE", f"{resdir}/start_state.pkl"), "rb"))
m.initialize_solver(state, solver_options=dict(max_iterations=30, relaxation=float(os.environ["RELAX"]), anderson_memory=int(os.environ["ANDERSON"]))); m.pc.set_lower_bc("CO2", "press", press=pbar * 1e6)
print(f"start state loaded; T_surf(start)={m.c.T_surf:.2f} K; stepping CO2 to {pbar:.4g} bar", flush=True)
MAXIT = int(os.environ.get("MAXIT", "1"))
for k in range(MAXIT):
    t = time.time(); give_up, conv = m.iterate()
    print(f"ITER {k+1} took {time.time()-t:.0f}s: T_surf={m.c.T_surf:.2f} K converged={conv} give_up={give_up} niter={m.solver.niterations}", flush=True)
    pickle.dump(m.model_state(), open("/tmp/claude-0/s/214443343978/scratchpad/hotend_test/state_after_"+os.environ["TAG"]+".pkl", "wb"))
    if conv or give_up: break
