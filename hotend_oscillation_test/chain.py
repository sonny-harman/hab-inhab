"""Repeated application of the chemistry->climate map at a FIXED input temperature profile, with a larger photochemical step budget, to see whether a haze-on or
haze-off composition reproduces itself (fixed point) or flips every time (no steady state). 1e-3 bar CO2, GJ 876 1193.75 W/m2, haze optics.
usage: chain.py <worker 0-3>   (combos: T_in in (300, 302) x start in (on, off); 4 applications each)"""
import sys, os, json, time, pickle, copy, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate")
from haze_coupled import HazeCoupled as C
REPO = "/home/user/hab-inhab"; H = "/tmp/claude-0/s/214443343978/scratchpad/hotend_test"
w = int(sys.argv[1]); BUDGET = int(os.environ.get("BUDGET", "30000")); NAPP = 4
rid = "GJ876_S1193.75_CO2-1.738e-04bar_haze"; d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
Ptrop = meta["climate"]["P_trop_bar"] * 1e6
m = C(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-16; m.c.verbose = False
m.pc.var.nsteps_before_giveup = BUDGET
names = list(m.pc.dat.species_names)
starts = {"on": f"{H}/conv_5623e-4.pkl", "off": f"{H}/state_after_iter2.pkl"}
combos = [(T, s) for T in (300, 302) for s in ("on", "off")]
T, s = combos[w]; out = f"{H}/bracket/chain_{w}.jsonl"
n_done = sum(1 for _ in open(out)) if os.path.exists(out) else 0
if n_done >= NAPP: sys.exit(0)
if n_done: os.remove(out)          # a killed run restarts its chain from the start state
st = pickle.load(open(starts[s], "rb")); m.initialize_solver(st, solver_options=dict(max_iterations=30)); m.pc.set_lower_bc("CO2", "press", press=1.0e-3 * 1e6)
cp_ = copy.deepcopy(m._coupling_state); P = cp_["pressure"]; Tp = cp_["temperature"]
wgt = np.clip((np.log10(P) - np.log10(Ptrop)) / (np.log10(P[0]) - np.log10(Ptrop)), 0.0, 1.0)
cp_["temperature"] = Tp + wgt * (T - Tp[0])
for k in range(1, NAPP + 1):
    t0 = time.time(); diag = {}
    try:
        res = m._fixed_point_map(copy.deepcopy(cp_), chemistry_diagnostics=diag)
        a = m.pc.mole_fraction_dict(); usol = np.array(m.pc.wrk.usol); dz = np.array(m.pc.var.dz)
        rec = dict(T_in=T, start=s, application=k, T_out=float(res["temperature"][0]), chem_converged=bool(diag.get("converged")), steps=int(diag.get("steps", -1)),
                   CH4=float(a["CH4"][0]), C2H2=float(a["C2H2"][0]), CO=float(a["CO"][0]), H2O=float(a["H2O"][0]), HCaer1_col=float(np.sum(usol[names.index("HCaer1")] * dz)), wall_s=time.time() - t0)
    except Exception as e:
        rec = dict(T_in=T, start=s, application=k, error=f"{type(e).__name__}: {str(e)[:150]}", wall_s=time.time() - t0)
    open(out, "a").write(json.dumps(rec) + "\n"); print(json.dumps(rec), flush=True)
    if "error" in rec: break
