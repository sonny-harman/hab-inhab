"""Find the CO2 giving a 288 K surface with Photochem 0.9.3's CoupledPhotochemistryClimate, starting from the map point's saved state.
usage: python solve_co2_search.py <run_id> <output_root>          (Photochem 0.9.3 environment)
Starts from coupled093_baseline/<run_id>/model_state.pkl (the coupled solution at the sweep's CO2), then changes CO2 in steps of at most 0.3 dex
(secant on log CO2, bounds 1e-5 to 10 bar as in the sweep), restarting from the previous converged state each time."""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
import photochem
from photochem.extensions.coupled import CoupledPhotochemistryClimate
REPO = "/home/user/hab-inhab"; rid = sys.argv[1]; root = sys.argv[2]
T_TARGET, TOL_K, PMIN, PMAX, MAXSTEP, MAX_OUTER = 288.0, 0.5, 1e-5, 10.0, 0.3, 10
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
mp = f"{REPO}/coupled093_baseline/{rid}"; mapres = json.load(open(f"{mp}/result.json")); assert mapres["status"] == "converged"
haze = meta.get("haze", {}).get("enabled", False)
mech = f"{REPO}/saved_inputs/shared/{'mechanism_haze.yaml' if haze else 'mechanism.yaml'}"
out = f"{root}/{rid}"; os.makedirs(out, exist_ok=True)
t0 = time.time(); log = lambda s: print(f"[{rid}] {s} ({time.time()-t0:.0f}s)", flush=True)
m = CoupledPhotochemistryClimate(mech, f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-18; m.c.verbose = False
state0 = pickle.load(open(f"{mp}/model_state.pkl", "rb"))
def set_co2(pbar): m.pc.set_lower_bc("CO2", "press", press=pbar * 1e6)
def converge(state, pbar):
    m.initialize_solver(state, solver_options=dict(max_iterations=30)); set_co2(pbar)
    while True:
        give_up, conv = m.iterate()
        if give_up or conv: break
    return conv
def record(pbar, conv):
    a = m.pc.mole_fraction_dict()
    return dict(pCO2_bar=pbar, T_surf_K=float(m.c.T_surf), fixed_point_converged=bool(conv), coupling_iterations=m.solver.niterations,
                P_total_bar=float(m.pc.wrk.surface_pressure), vmr={k: float(a[k][0]) for k in ("CO2", "CO", "O2", "H2O", "CH4", "H2", "N2")},
                minor_gases_gt_1e7={k: float(a[k][0]) for k in m.pc.dat.species_names[m.pc.dat.np:m.pc.dat.nq] if a[k][0] > 1e-7 and k not in ("N2", "CO2", "H2O", "H2", "CO", "CH4", "He")},
                wall_s=time.time() - t0)
RESUME = os.environ.get("RESUME") == "1"
history = [dict(pCO2_bar=mapres["pCO2_bar"], T_surf_K=mapres["T_surf_K"], fixed_point_converged=True, coupling_iterations=mapres["iterations"],
                P_total_bar=mapres["P_total_bar"], vmr=mapres["vmr"], minor_gases_gt_1e7=mapres.get("minor_gases_gt_1e7", {}), from_map=True, wall_s=0.0)]
states = [state0]; x = np.log10(mapres["pCO2_bar"]); nfail = 0; stop_reason = "max outer iterations"
if RESUME:      # continue an earlier search: its evaluated points, with the saved state of the best one as the latest
    prev = json.load(open(f"{out}/result.json")); history = prev["history"]
    best_prev = [i for i, h in enumerate(history) if h["pCO2_bar"] == prev["final"]["pCO2_bar"]][0]
    history = history[:best_prev + 1] if best_prev >= 1 else history      # drop later evaluations: only the best state is saved
    states = [state0] + [pickle.load(open(f"{out}/model_state.pkl", "rb"))] * (len(history) - 1)
    x = np.log10(history[-1]["pCO2_bar"]); log(f"resuming from {len(history)} evaluated points; last pCO2={10**x:.4g} bar, T={history[-1]['T_surf_K']:.2f} K")
# --- checkpointing: history, failed CO2 values and every evaluated solver state are saved after each evaluation, so a relaunch resumes
CK = f"{out}/checkpoint"; os.makedirs(CK, exist_ok=True); failed_x = []
def save_ck():
    for i, st in enumerate(states):
        if not os.path.exists(f"{CK}/state_{i}.pkl"): pickle.dump(st, open(f"{CK}/state_{i}.pkl", "wb"))
    json.dump(dict(history=history, failed_x=failed_x), open(f"{CK}/history.json.tmp", "w"), default=str); os.replace(f"{CK}/history.json.tmp", f"{CK}/history.json")
if os.path.exists(f"{CK}/history.json"):
    ck = json.load(open(f"{CK}/history.json")); history = ck["history"]; failed_x = ck["failed_x"]
    states = [pickle.load(open(f"{CK}/state_{i}.pkl", "rb")) for i in range(len(history))]
    x = np.log10(history[-1]["pCO2_bar"]); log(f"resuming from checkpoint: {len(history)} evaluated points, {len(failed_x)} failed CO2 values; last pCO2={10**x:.4g} bar, T={history[-1]['T_surf_K']:.2f} K")
else: save_ck()
for it in range(MAX_OUTER):
    x = np.log10(history[-1]["pCO2_bar"])
    last = history[-1]; err = last["T_surf_K"] - T_TARGET
    if abs(err) < TOL_K: stop_reason = "within tolerance of 288 K"; break
    xs = [np.log10(h["pCO2_bar"]) for h in history]; Ts = [h["T_surf_K"] for h in history]
    sl = None
    if len(history) >= 2 and abs(xs[-1] - xs[-2]) > 1e-6: sl = (Ts[-1] - Ts[-2]) / (xs[-1] - xs[-2])      # K per dex of CO2
    if err > 0 or (sl is not None and sl > 2.0) or sl is None and x < np.log10(PMAX) - 1e-9:
        slope = sl if (sl is not None and 2.0 < sl < 150.0) else 25.0
        xn = x - err / slope                                    # normal case: T rises with CO2
    elif sl is None:
        xn = x - MAXSTEP                                        # at the CO2 cap and too cold: check whether less CO2 is warmer
    elif Ts[-1] > Ts[-2]:
        xn = x + np.sign(xs[-1] - xs[-2]) * MAXSTEP             # too cold and the last move warmed the surface: keep going the same way
    else:
        stop_reason = "too cold and the last CO2 change cooled the surface: the temperature maximum lies between the last evaluated CO2 values"; break
    xn = float(np.clip(xn, np.log10(PMIN), np.log10(PMAX))); xn = x + float(np.clip(xn - x, -MAXSTEP, MAXSTEP))
    lower = [fx for fx in failed_x if fx < x - 1e-9]; upper = [fx for fx in failed_x if fx > x + 1e-9]
    if xn < x and lower: xn = max(xn, 0.5 * (x + max(lower)))          # do not repeat a CO2 value that failed: go only halfway to it
    if xn > x and upper: xn = min(xn, 0.5 * (x + min(upper)))
    if abs(xn - x) < 1e-3: stop_reason = f"at the CO2 bound ({10**x:.3g} bar), target not reachable"; break
    try:
        conv = converge(states[-1], 10 ** xn)
    except Exception as e:
        nfail += 1; failed_x.append(float(xn)); save_ck(); log(f"coupling failed at pCO2={10**xn:.3g} bar ({type(e).__name__}); will try a CO2 halfway back")
        if nfail > 4: stop_reason = "coupling failures"; break
        continue
    x = xn; rec = record(10 ** x, conv); history.append(rec); states.append(m.model_state()); save_ck()
    log(f"outer {it}: pCO2={rec['pCO2_bar']:.4g} bar -> T_surf={rec['T_surf_K']:.2f} K (converged={conv}, {rec['coupling_iterations']} its), CO={rec['vmr']['CO']:.2e}")
# final = the evaluated point closest to 288 K (within the converged ones)
conv_idx = [i for i, h in enumerate(history) if h["fixed_point_converged"]]
best = min(conv_idx, key=lambda i: abs(history[i]["T_surf_K"] - T_TARGET))
if best != len(history) - 1 or history[best].get("from_map"):
    converge(states[best], history[best]["pCO2_bar"])     # restore the best state for the saved outputs (starts from a converged state)
fin = history[best]; reached = abs(fin["T_surf_K"] - T_TARGET) < 1.0
m.pc.out2atmosphere_txt(f"{out}/photochem_atmosphere.txt", number_of_decimals=10, overwrite=True)
c = m.c
np.savetxt(f"{out}/climate_profile.txt", np.c_[c.P / 1e6, c.T, c.z / 1e5], fmt="%.10e", header=f"columns: pressure_bar temperature_K altitude_km (top of atmosphere last)\nT_surf_K {c.T_surf:.10f}\nP_surf_bar {c.P_surf/1e6:.10e}")
pickle.dump(states[best], open(f"{out}/model_state.pkl", "wb"))
json.dump(dict(run_id=rid, star=meta["star"], S_Wm2=meta["S_Wm2"], haze=haze, photochem_version=photochem.__version__,
               sweep_pCO2_bar=meta["pCO2_bar"], sweep_T_surf_K=meta["T_surf_K"], sweep_vmr=meta["vmr"], sweep_target_status=meta["target_status"],
               stop_reason=stop_reason, reached_288K=bool(reached), final=fin, history=history, wall_s=time.time() - t0,
               settings=dict(T_target=T_TARGET, tol_K=TOL_K, pCO2_bounds_bar=[PMIN, PMAX], max_step_dex=MAXSTEP, start="coupled093_baseline model_state.pkl")),
          open(f"{out}/result.json", "w"), indent=1, default=str)
log(f"DONE: final T_surf={fin['T_surf_K']:.2f} K at pCO2={fin['pCO2_bar']:.4g} bar, reached_288K={reached}; {stop_reason}")
