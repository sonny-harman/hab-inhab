"""Step 3: CO deposition-velocity experiment in Photochem 0.9.3's coupled mode.
usage: python solve_co_experiment.py <run_id> <scenario> <output_root>        (Photochem 0.9.3 environment)
env:   STATE_PKL=<coupled model_state.pkl to start from>  START_PCO2=<its CO2 in bar>  HAZE=0|1 (network of that state)
<run_id> is the saved sweep run whose settings and stellar flux are used. Scenario sets the CO surface boundary condition:
  baseline    : deposition velocity 1e-8 cm/s, surface flux 1e9 molecules/cm2/s (the sweep's values)
  vdep0       : 0 and 0
  vdep1.2e-4  : 1.2e-4 cm/s (abiotic maximum) and 0
The model is built with that boundary condition, started from a converged coupled state, and CO2 is searched for a 288 K surface
(secant in log CO2, steps of at most 0.3 dex, bounds 1e-5 to 10 bar), with a checkpoint after every evaluation."""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
import photochem
from photochem.extensions.coupled import CoupledPhotochemistryClimate
REPO = "/home/user/hab-inhab"; rid = sys.argv[1]; scenario = sys.argv[2]; root = sys.argv[3]
import yaml
CO_BC = {"baseline": (1.0e-8, 1.0e9), "vdep0": (0.0, 0.0), "vdep1.2e-4": (1.2e-4, 0.0)}[scenario]
STATE_PKL = os.environ["STATE_PKL"]; START_PCO2 = float(os.environ["START_PCO2"])
T_TARGET, TOL_K, PMIN, PMAX, MAXSTEP, MAX_OUTER = 288.0, 0.5, 1e-5, 10.0, 0.3, 10
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
haze = os.environ.get("HAZE") == "1"
mech = f"{REPO}/saved_inputs/shared/{'mechanism_haze.yaml' if haze else 'mechanism.yaml'}"
out = f"{root}/{scenario}/{meta['star']}_S{meta['S_Wm2']:07.2f}"; os.makedirs(out, exist_ok=True)
t0 = time.time(); log = lambda s: print(f"[{meta['star']}_S{meta['S_Wm2']:.2f}_{scenario}] {s} ({time.time()-t0:.0f}s)", flush=True)
st = yaml.safe_load(open(f"{d}/{f['settings']}"))        # the saved settings, with this scenario's CO boundary condition
for bc in st["boundary-conditions"]:
    if bc["name"] == "CO": bc["lower-boundary"] = {"type": "vdep + dist flux", "vdep": float(CO_BC[0]), "flux": float(CO_BC[1]), "height": -1.0}
settings_file = f"{out}/photochem_settings_CO.yaml"; yaml.safe_dump(st, open(settings_file, "w"), sort_keys=False)
m = CoupledPhotochemistryClimate(mech, settings_file, f"{d}/{f['flux']}"); m.pc.var.atol = 1e-18; m.c.verbose = False
def kzz(P_bar): return np.where(P_bar > 0.1, 1.0e5, np.minimum(1.0e5*(0.1/P_bar)**0.5, 1.0e7))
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
history = []; states = []; x = np.log10(START_PCO2); nfail = 0; stop_reason = "max outer iterations"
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
    start_state = pickle.load(open(STATE_PKL, "rb"))
    conv = converge(start_state, START_PCO2); history = [record(START_PCO2, conv)]; states = [m.model_state()]; save_ck()
    log(f"outer 0 (start state, new CO boundary condition): pCO2={history[0]['pCO2_bar']:.4g} bar -> T_surf={history[0]['T_surf_K']:.2f} K (converged={conv}, {history[0]['coupling_iterations']} its), CO={history[0]['vmr']['CO']:.2e}")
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
json.dump(dict(run_id=rid, scenario=scenario, CO_vdep_cm_s=CO_BC[0], CO_flux_cm2_s=CO_BC[1], star=meta["star"], S_Wm2=meta["S_Wm2"], haze=haze, photochem_version=photochem.__version__,
               sweep_pCO2_bar=meta["pCO2_bar"], sweep_T_surf_K=meta["T_surf_K"], sweep_vmr=meta["vmr"],
               stop_reason=stop_reason, reached_288K=bool(reached), final=fin, history=history, wall_s=time.time() - t0,
               settings=dict(T_target=T_TARGET, tol_K=TOL_K, pCO2_bounds_bar=[PMIN, PMAX], max_step_dex=MAXSTEP, start_state=STATE_PKL, start_pCO2_bar=START_PCO2, network="haze" if haze else "no haze")),
          open(f"{out}/result.json", "w"), indent=1, default=str)
log(f"DONE: final T_surf={fin['T_surf_K']:.2f} K at pCO2={fin['pCO2_bar']:.4g} bar, reached_288K={reached}; {stop_reason}")
