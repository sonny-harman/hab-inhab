"""CO2 search for 288 K with HAZE OPTICS in the climate model (HazeCoupled), haze network, checkpointed, starting from scratch at the starting CO2 given by argv[3] (bar; default the run's saved CO2).
usage: python solve_co2_search_haze.py <run_id> <output_root>          (Photochem 0.9.3 environment)
<run_id> is a no-haze saved run whose settings, flux and CO2 are used; the model is built with mechanism_haze.yaml, brought to a coupled solution at the
sweep's CO2 (initial_guess), then CO2 is changed in steps of at most 0.3 dex
(secant on log CO2, bounds 1e-5 to 10 bar as in the sweep), restarting from the previous converged state each time."""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
import photochem
import sys as _s; _s.path.insert(0, '/home/user/hab-inhab/coupled093_hazeclimate')
from haze_coupled import HazeCoupled as CoupledPhotochemistryClimate
REPO = "/home/user/hab-inhab"; rid = sys.argv[1]; root = sys.argv[2]
T_TARGET, TOL_K, PMIN, PMAX, MAXSTEP, MAX_OUTER = 288.0, 0.5, 1e-5, 10.0, 0.3, 10
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
haze = True
mech = f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
out = f"{root}/{rid}_hazeclimate"; os.makedirs(out, exist_ok=True)
t0 = time.time(); log = lambda s: print(f"[{rid}] {s} ({time.time()-t0:.0f}s)", flush=True)
m = CoupledPhotochemistryClimate(mech, f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-18; m.c.verbose = False
def kzz(P_bar): return np.where(P_bar > 0.1, 1.0e5, np.minimum(1.0e5*(0.1/P_bar)**0.5, 1.0e7))
def set_co2(pbar): m.pc.set_lower_bc("CO2", "press", press=pbar * 1e6)
def converge(state, pbar):
    m.initialize_solver(state, solver_options=dict(max_iterations=30)); set_co2(pbar)
    while True:
        give_up, conv = m.iterate()
        try:   # save the in-progress state after every coupling iteration, so a relaunch (machine restart) resumes inside a long evaluation
            pickle.dump(dict(pCO2_bar=pbar, state=m.model_state()), open(f"{CK}/iter_state.pkl.tmp", "wb")); os.replace(f"{CK}/iter_state.pkl.tmp", f"{CK}/iter_state.pkl")
        except Exception: pass
        if give_up or conv: break
    return conv
def record(pbar, conv):
    a = m.pc.mole_fraction_dict()
    return dict(pCO2_bar=pbar, T_surf_K=float(m.c.T_surf), fixed_point_converged=bool(conv), coupling_iterations=m.solver.niterations,
                P_total_bar=float(m.pc.wrk.surface_pressure), vmr={k: float(a[k][0]) for k in ("CO2", "CO", "O2", "H2O", "CH4", "H2", "N2")},
                minor_gases_gt_1e7={k: float(a[k][0]) for k in m.pc.dat.species_names[m.pc.dat.np:m.pc.dat.nq] if a[k][0] > 1e-7 and k not in ("N2", "CO2", "H2O", "H2", "CO", "CH4", "He")},
                wall_s=time.time() - t0)
history = []; states = []; P0 = float(sys.argv[3]) if len(sys.argv) > 3 else meta["pCO2_bar"]; x = np.log10(P0); nfail = 0; stop_reason = "max outer iterations"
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
else:
    if os.path.exists(f"{CK}/iter_state.pkl") and abs(pickle.load(open(f"{CK}/iter_state.pkl", "rb"))["pCO2_bar"] / P0 - 1) < 1e-9:
        guess = pickle.load(open(f"{CK}/iter_state.pkl", "rb"))["state"]; log("resuming the first evaluation from its in-progress coupling state")
    elif len(sys.argv) > 4:
        guess = pickle.load(open(sys.argv[4], "rb")); guess = guess["state"] if isinstance(guess, dict) and "state" in guess else guess
        log(f"starting from the converged coupled state {sys.argv[4].replace(REPO + '/', '')} (no haze optics), re-solved here with haze optics at pCO2={P0:.4g} bar")
    else:
        sp = {k: v for k, v in meta["climate"]["surface_partial_pressures_dyn_cm2"].items() if k in ("CO2", "N2", "H2O", "CH4", "H2")}
        set_co2(P0); P = np.logspace(np.log10(2.0e7), 0.0, 80)
        guess = m.initial_guess(kzz(P/1e6), P, target_pressure=1.0, tropopause_pressure=meta["climate"]["P_trop_bar"] * 1e6, surface_partial_pressures=sp)
        log(f"initial guess built, T_surf={m.c.T_surf:.2f} K")

    conv = converge(guess, P0); history = [record(P0, conv)]; states = [m.model_state()]; save_ck()
    log(f"outer 0: pCO2={history[0]['pCO2_bar']:.4g} bar -> T_surf={history[0]['T_surf_K']:.2f} K (converged={conv}, {history[0]['coupling_iterations']} its), CO={history[0]['vmr']['CO']:.2e}")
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
if best != len(history) - 1:
    converge(states[best], history[best]["pCO2_bar"])     # restore the best state for the saved outputs (starts from a converged state)
fin = history[best]; reached = abs(fin["T_surf_K"] - T_TARGET) < 1.0
m.pc.out2atmosphere_txt(f"{out}/photochem_atmosphere.txt", number_of_decimals=10, overwrite=True)
c = m.c
np.savetxt(f"{out}/climate_profile.txt", np.c_[c.P / 1e6, c.T, c.z / 1e5], fmt="%.10e", header=f"columns: pressure_bar temperature_K altitude_km (top of atmosphere last)\nT_surf_K {c.T_surf:.10f}\nP_surf_bar {c.P_surf/1e6:.10e}")
pickle.dump(states[best], open(f"{out}/model_state.pkl", "wb"))
json.dump(dict(run_id=rid, star=meta["star"], S_Wm2=meta["S_Wm2"], haze=haze, photochem_version=photochem.__version__,
               sweep_pCO2_bar=meta["pCO2_bar"], sweep_T_surf_K=meta["T_surf_K"], sweep_vmr=meta["vmr"], sweep_target_status=meta["target_status"],
               stop_reason=stop_reason, reached_288K=bool(reached), final=fin, history=history, wall_s=time.time() - t0,
               settings=dict(T_target=T_TARGET, tol_K=TOL_K, pCO2_bounds_bar=[PMIN, PMAX], max_step_dex=MAXSTEP, start=(f"from converged coupled state {sys.argv[4]}" if len(sys.argv) > 4 else "from scratch (initial_guess)") + f", re-solved with haze climate optics at pCO2={P0:.4g} bar", network="haze", haze_optics_in_climate=True)),
          open(f"{out}/result.json", "w"), indent=1, default=str)
log(f"DONE: final T_surf={fin['T_surf_K']:.2f} K at pCO2={fin['pCO2_bar']:.4g} bar, reached_288K={reached}; {stop_reason}")
