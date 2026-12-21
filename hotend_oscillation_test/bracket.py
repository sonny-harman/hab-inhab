"""Bracket the fixed point of the chemistry->climate map at 1e-3 bar CO2 (GJ 876, 1193.75 W/m2, haze optics).
For each input surface temperature T_in and each starting composition ('on' = haze-on state converged at 5.6e-4 bar, 'off' = haze-off state from the 1e-3 bar run),
restore that state, set CO2 to 1e-3 bar, shift the temperature profile so that T_surf = T_in (shift tapers linearly in log P from full at the surface to zero at the
tropopause), and evaluate the map once: photochemistry steady state at that profile, then the climate with the resulting gases and haze. Record the returned T_surf.
usage: bracket.py <worker 0-3> <nworkers>"""
import sys, os, json, time, pickle, copy, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate")
from haze_coupled import HazeCoupled as C
REPO = "/home/user/hab-inhab"; H = "/tmp/claude-0/s/214443343978/scratchpad/hotend_test"
w, nw = int(sys.argv[1]), int(sys.argv[2])
rid = "GJ876_S1193.75_CO2-1.738e-04bar_haze"; d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
Ptrop = meta["climate"]["P_trop_bar"] * 1e6
m = C(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-16; m.c.verbose = False
names = list(m.pc.dat.species_names)
starts = {"on": f"{H}/conv_5623e-4.pkl", "off": f"{H}/state_after_iter2.pkl"}
Tins = [296, 298, 300, 301, 302, 303, 304, 305, 306, 308]
pairs = [(s, T) for T in Tins for s in ("on", "off")][w::nw]
out = f"{H}/bracket/results_{w}.jsonl"
done = set()
if os.path.exists(out):
    for l in open(out): r = json.loads(l); done.add((r["start"], r["T_in"]))
for s, T in pairs:
    if (s, T) in done: continue
    t0 = time.time(); st = pickle.load(open(starts[s], "rb"))
    m.initialize_solver(st, solver_options=dict(max_iterations=30)); m.pc.set_lower_bc("CO2", "press", press=1.0e-3 * 1e6)
    cp_ = copy.deepcopy(m._coupling_state); P = cp_["pressure"]; Tp = cp_["temperature"]
    wgt = np.clip((np.log10(P) - np.log10(Ptrop)) / (np.log10(P[0]) - np.log10(Ptrop)), 0.0, 1.0)
    cp_["temperature"] = Tp + wgt * (T - Tp[0])
    diag = {}
    try:
        res = m._fixed_point_map(cp_, chemistry_diagnostics=diag)
        a = m.pc.mole_fraction_dict(); usol = np.array(m.pc.wrk.usol); dz = np.array(m.pc.var.dz)
        rec = dict(start=s, T_in=T, T_out=float(res["temperature"][0]), chem_converged=bool(diag.get("converged")), steps=int(diag.get("steps", -1)),
                   CH4=float(a["CH4"][0]), C2H2=float(a["C2H2"][0]), C2H6=float(a["C2H6"][0]), CO=float(a["CO"][0]), H2O=float(a["H2O"][0]), H2=float(a["H2"][0]),
                   HCaer1_col=float(np.sum(usol[names.index("HCaer1")] * dz)), wall_s=time.time() - t0)
    except Exception as e:
        rec = dict(start=s, T_in=T, error=f"{type(e).__name__}: {str(e)[:150]}", wall_s=time.time() - t0)
    open(out, "a").write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)
