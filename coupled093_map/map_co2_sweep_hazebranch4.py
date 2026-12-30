"""[HAZE-BRANCH VERSION of map_co2_sweep_hazeoptics.py: follows the haze-on branch (GJ 876 hot end has two stable solutions at the same CO2). Larger photochemical step budget (HZ_NSTEPS, default 30000), CO2 sub-steps of at most 0.125 dex, and a guard: if a sub-step collapses the haze column by more than 1e3 (haze-on state lost) the sub-step is retried in two halves (up to 3 levels). Records haze_col, branch and haze_branch_lost.]
[HAZE-OPTICS VERSION of map_co2_sweep.py: climate model includes the haze particles (HazeCoupled). Starts from <out>/init_state.pkl at the CO2 in <out>/init_p.txt if present (a converged coupled state without haze optics, re-solved here with optics); the 'restart' leg re-converges the saved start state instead of building a fresh guess.]
Map T_surf, CO and the rest of the surface composition against CO2 at one instellation, in Photochem 0.9.3's coupled mode.
usage: python map_co2_sweep.py <run_id> <output_root>          (Photochem 0.9.3 environment)
<run_id> is a saved sweep run whose settings (baseline CO boundary condition: 1e-8 cm/s, flux 1e9) and stellar flux are used; the model always uses the HAZE network.
CO2 is held fixed at each point (no search for 288 K). Grid: 1e-5 to 10 bar in 0.5 dex steps. Path (single pass, after a hysteresis test at one instellation showed none): start (the sweep's CO2) -> 'up' to 10 bar -> 'restart' (a fresh
  climate-consistent state at the start CO2, which also checks that it reproduces the start point) -> 'down' to 1e-5 bar. Sweeps that were already on their
  way down (old three-leg plan) simply continue downward.
Each evaluation restarts from the previous converged state; every result is appended to points.jsonl (resumable)."""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
import photochem
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate")
sys.path.insert(0, "/home/user/hab-inhab/coupled093_map")
from chunked_haze import ChunkedHaze as CoupledPhotochemistryClimate   # HAZE OPTICS in the climate model; chemistry step checkpoints itself
REPO = "/home/user/hab-inhab"; rid = sys.argv[1]; root = sys.argv[2]
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
mech = f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
LEGSEL = os.environ.get("HZ_LEG", "")      # "" = one process does everything; "up" / "down" = independent half-sweeps in <run>_up / <run>_down, seeded from the main directory
out = f"{root}/{meta['star']}_S{meta['S_Wm2']:07.2f}"
if LEGSEL == "hi":                         # fresh 1-bar start, stepped down (the haze-off side above the end of the haze-on branch): nothing is seeded from the main directory
    out = f"{out}_hi"; os.makedirs(out, exist_ok=True)
elif LEGSEL:
    import shutil
    base = out; out = f"{base}_{LEGSEL}"; os.makedirs(out, exist_ok=True)
    for fn in ("start_state.pkl", "start_p.txt", "state_latest.pkl", "points.jsonl"):
        if not os.path.exists(f"{out}/{fn}") and os.path.exists(f"{base}/{fn}"):
            if fn == "points.jsonl": open(f"{out}/{fn}", "w").write(open(f"{base}/{fn}").readline())     # the start record only
            else: shutil.copy(f"{base}/{fn}", f"{out}/{fn}")
os.makedirs(out, exist_ok=True)
t0 = time.time(); tag = f"{meta['star']}_S{meta['S_Wm2']:.2f}"; log = lambda s: print(f"[{tag}] {s} ({time.time()-t0:.0f}s)", flush=True)
m = CoupledPhotochemistryClimate(mech, f"{d}/{f['settings']}", f"{d}/{f['flux']}"); ATOL = float(os.environ.get("HZ_ATOL", "1e-16")); m.pc.var.atol = ATOL; m.c.verbose = False; m.pc.var.nsteps_before_giveup = int(os.environ.get("HZ_NSTEPS", "30000"))
m.ck_path = f"{out}/chem_ck.pkl"; m.ck_every = int(os.environ.get("HZ_CKEVERY", "100")); m.ck_log = lambda s_: log(s_)
def kzz(P_bar): return np.where(P_bar > 0.1, 1.0e5, np.minimum(1.0e5*(0.1/P_bar)**0.5, 1.0e7))
def set_co2(pbar): m.pc.set_lower_bc("CO2", "press", press=pbar * 1e6)
MAXSTEP = float(os.environ.get("HZ_MAXSTEP", "0.125")); ITER = f"{out}/iter_state.pkl"
def branch_abort(trail, h_ref, T_ref, ndone):
    """Why this evaluation should stop instead of drifting (None = keep iterating). trail rows: (T_in, T_out, haze_column)."""
    if h_ref is None or h_ref < 1e13 or len(trail) < 3: return None
    on = [r[2] > 1e13 for r in trail]
    if not on[-1] and len(on) >= 3 and on[-2] and on[-3]: return "haze-edge"            # collapsed to the haze-off state after two haze-on iterations: the haze-on iterate was pushed over the edge of its branch
    if len(trail) >= 6 and all(on[-4:]):
        res = [r[1] - r[0] for r in trail[-4:]]; Tin = [r[0] for r in trail[-4:]]
        if all(0.2 < x < 3.0 for x in res) and all(b > a for a, b in zip(Tin, Tin[1:])) and Tin[-1] - T_ref > 6.0: return "creeping"   # output stays a roughly constant ~1 K above the input while the input climbs: no fixed point before the haze edge
    if ndone >= 24: return "iteration-cap"
    return None
def converge(state, pbar, key):
    "key names this evaluation; the in-progress coupling state and iteration trail are saved after every coupling iteration and, if a relaunch finds one for the same key, the evaluation resumes from it. Ends the leg (writes the point and done.txt) if the haze-on iteration drifts instead of converging."
    ndone, trail = 0, []
    try:
        ck = pickle.load(open(ITER, "rb"))
        if ck["key"] == key and abs(ck["pCO2_bar"] / pbar - 1) < 1e-9: state = ck["state"]; ndone = int(ck.get("n", 0)); trail = list(ck.get("trail", [])); log(f"resuming evaluation {key} from its in-progress coupling state ({ndone} iterations done)")
    except Exception: pass
    h_ref = h_of_state(state) if key != "start" else None; T_ref = float(np.asarray(state["coupling"]["temperature"])[0]) if key != "start" else None
    m.initialize_solver(state, solver_options=dict(max_iterations=30)); set_co2(pbar)
    while True:
        m.ck_tag = f"{key}:{ndone}"; ti = time.time(); Tin = float(m.solver._next_x[1]); give_up, conv = m.iterate(); ndone += 1
        trail.append((Tin, float(m.c.T_surf), hcol())); log(f"  {key}: coupling iteration {ndone} (T_in={Tin:.2f} T_out={m.c.T_surf:.2f} K, haze column {trail[-1][2]:.2e}, converged={conv}) took {time.time()-ti:.0f}s")
        try:
            pickle.dump(dict(key=key, pCO2_bar=pbar, n=ndone, trail=trail, state=m.model_state()), open(ITER + ".tmp", "wb")); os.replace(ITER + ".tmp", ITER)
        except Exception: pass
        if give_up or conv: break
        why = branch_abort(trail, h_ref, T_ref, ndone) if key != "start" else None
        if why:
            r = record(next_i, key.split("_")[0], pbar, False); r.update(abort=why, iteration_trail=[[round(x, 3) if k < 2 else float("%.3g" % x) for k, x in enumerate(t)] for t in trail], note="no steady state: the haze-on branch ends at or below this CO2 (see iteration_trail for the haze-on / haze-off states the loop alternates between)")
            open(PJ, "a").write(json.dumps(r) + "\n"); open(f"{out}/done.txt", "w").write(f"ended: {why} at pCO2={pbar:.4g} bar\n"); log(f"BRANCH END ({why}) at pCO2={pbar:.4g} bar after {ndone} coupling iterations; leg stopped, trail saved"); sys.exit(0)
    return conv
names = list(m.pc.dat.species_names); lost = []
def h_of_state(s_): return float(np.sum(np.array(s_["photochem"]["usol"])[names.index("HCaer1")] * np.array(s_["photochem"]["dz"])))
def hcol(): return float(np.sum(np.array(m.pc.wrk.usol)[names.index("HCaer1")] * np.array(m.pc.var.dz)))
def step_guarded(st_from, p_from, h_from, p_to, leg, depth=0):
    "converge one sub-step; if it collapses the haze column (haze-on state lost) retry it as two half-steps (in log CO2), up to 3 levels"
    conv = converge(st_from, p_to, f"{leg}_{p_to:.6e}"); h = hcol()
    if h_from > 1e13 and h < 1e-3 * h_from:
        if depth < 3:
            log(f"  haze column collapsed stepping {p_from:.4g}->{p_to:.4g} bar ({h_from:.2e} -> {h:.2e}); retrying as two half-steps")
            pm = float(np.sqrt(p_from * p_to)); st_m, _, h_m = step_guarded(st_from, p_from, h_from, pm, leg, depth + 1)
            return step_guarded(st_m, pm, h_m, p_to, leg, depth + 1)
        lost.append((p_from, p_to)); log(f"  haze-on branch could not be kept stepping {p_from:.4g}->{p_to:.4g} bar (haze column {h_from:.2e} -> {h:.2e})")
    return m.model_state(), conv, h
def record(i, leg, pbar, conv):
    a = m.pc.mole_fraction_dict(); c = m.c
    hc = hcol(); bl = bool(lost); lost.clear()
    return dict(i=i, leg=leg, pCO2_bar=pbar, status="ok", haze_col=hc, branch="on" if hc > 1e13 else "off", haze_branch_lost=bl, T_surf_K=float(c.T_surf), fixed_point_converged=bool(conv), coupling_iterations=m.solver.niterations,
                P_total_bar=float(m.pc.wrk.surface_pressure), vmr={k: float(a[k][0]) for k in ("CO2", "CO", "O2", "H2O", "CH4", "H2", "N2")},
                minor_gases_gt_1e7={k: float(a[k][0]) for k in m.pc.dat.species_names[m.pc.dat.np:m.pc.dat.nq] if a[k][0] > 1e-7 and k not in ("N2", "CO2", "H2O", "H2", "CO", "CH4", "He")},
                profile_P_bar=[float(x) for x in np.round(c.P / 1e6, 8)], profile_T_K=[float(x) for x in np.round(c.T, 3)], wall_s=time.time() - t0)
PJ, STATE = f"{out}/points.jsonl", f"{out}/state_latest.pkl"
done = {}
if os.path.exists(PJ):
    for line in open(PJ): r = json.loads(line); done[r["i"]] = r
grid = [10 ** (-5 + 0.5 * k) for k in range(13)]
# starting point: the sweep's CO2, or (if the coupled mode's first climate solve fails there) a few dex higher
start_p = meta["pCO2_bar"]
if LEGSEL == "hi": start_p = 1.0
if os.path.exists(f"{out}/start_p.txt"): start_p = float(open(f"{out}/start_p.txt").read())
def fresh_guess(p):
    "climate-consistent starting state at CO2 = p (None if the climate solve fails: raises)"
    sp = {k: v for k, v in meta["climate"]["surface_partial_pressures_dyn_cm2"].items() if k in ("N2", "H2O", "CH4", "H2")}
    P = np.logspace(np.log10(2.0e7), 0.0, 80); set_co2(p)
    return m.initial_guess(kzz(P / 1e6), P, target_pressure=1.0, tropopause_pressure=meta["climate"]["P_trop_bar"] * 1e6, surface_partial_pressures=dict(sp, CO2=p * 1e6))
if 0 not in done:
    guess = None
    if os.path.exists(f"{out}/init_state.pkl"):
        guess = pickle.load(open(f"{out}/init_state.pkl", "rb")); start_p = float(open(f"{out}/init_p.txt").read()); log(f"starting from {out}/init_state.pkl at pCO2={start_p:.4g} bar (no-optics state, re-solved with haze optics)")
    for p in ([] if guess is not None else [start_p * 10 ** k for k in (0, 1, 2, 3)]):
        if p > 10.0: break
        try: guess = fresh_guess(p); start_p = p; break
        except Exception as e: log(f"initial_guess failed at pCO2={p:.3g} bar ({type(e).__name__})")
    if guess is None:
        json.dump(dict(failed="initial_guess failed at all starting CO2 values"), open(f"{out}/failed.json", "w")); sys.exit(0)
    open(f"{out}/start_p.txt", "w").write(repr(start_p))
    conv = converge(guess, start_p, "start"); r = record(0, "start", start_p, conv); done[0] = r
    open(PJ, "a").write(json.dumps(r) + "\n"); pickle.dump(m.model_state(), open(STATE, "wb")); pickle.dump(m.model_state(), open(f"{out}/start_state.pkl", "wb"))
    log(f"start: pCO2={start_p:.4g} bar -> T_surf={r['T_surf_K']:.2f} K (converged={conv}), CO={r['vmr']['CO']:.2e}")
if os.path.exists(f"{out}/done.txt"): sys.exit(0)
recs = [r for _, r in sorted(done.items())]
def have(p, legs): return any(r.get("status") == "ok" and abs(r["pCO2_bar"] / p - 1) < 1e-6 and r["leg"] in legs for r in recs)
last = recs[-1]
if last["leg"] in ("down", "up2"):          # already on the way down: continue downward
    plan = [("down", g) for g in reversed(grid) if g < last["pCO2_bar"] * 0.9999 and (LEGSEL != "hi" or g > 0.99e-4)]
else:                                       # single pass: up to 10 bar, restart from a fresh state at the start CO2, then down
    if LEGSEL == "up":                            # independent half-sweep: only the up legs (to 10 bar)
        plan = [("up", g) for g in grid if g > start_p * 1.0001]
    elif LEGSEL == "hi":                           # from the fresh start at 1 bar straight down to 1e-4 bar (past the CO2 where the haze-on branch ended, to see where the two sides overlap)
        plan = [("down", g) for g in reversed(grid) if g < start_p * 0.9999 and g > 0.99e-4]
    elif LEGSEL == "down":                        # independent half-sweep: straight down from the start state (it is already the haze-optics solution at the start CO2)
        plan = [("down", g) for g in reversed(grid) if g < start_p * 0.9999]
    elif os.environ.get("HZ_SKIP_UP") == "1":      # low-CO2 rerun only: go straight down from the start state (no up leg, no restart leg)
        plan = [("down", g) for g in reversed(grid) if g < start_p * 0.9999]
    else:
        plan = [("up", g) for g in grid if g > start_p * 1.0001] + [("restart", start_p)] + [("down", g) for g in reversed(grid) if g < start_p * 0.9999]
state = pickle.load(open(STATE, "rb")); last_p = last["pCO2_bar"]; next_i = max(done) + 1
for k, (leg, p) in enumerate(plan, start=1):
    if have(p, {"up", "start"} if leg == "up" else {leg}): continue
    r = None
    if leg == "restart":
        try:
            conv = converge(pickle.load(open(f"{out}/start_state.pkl", "rb")), p, f"{leg}_{p:.6e}"); r = record(next_i, leg, p, conv)
        except Exception as e: log(f"{leg}: failed at pCO2={p:.3g} bar ({type(e).__name__})")
    else:
        for trial in (p, float(np.sqrt(last_p * p))):          # a failed step is retried once with half the CO2 change (in log)
            try:
                nsub = max(1, int(np.ceil(abs(np.log10(trial / last_p)) / MAXSTEP - 1e-9))); st_sub = state
                psubs = [last_p * (trial / last_p) ** (j / nsub) if j < nsub else trial for j in range(1, nsub + 1)]
                j0 = 0                                   # resume at the sub-step whose checkpoint a previous (killed) run saved, not at the first one
                try:
                    ck = pickle.load(open(ITER, "rb"))
                    for j, ps in enumerate(psubs):
                        if ck["key"] == f"{leg}_{ps:.6e}" and abs(ck["pCO2_bar"] / ps - 1) < 1e-9: j0 = j
                except Exception: pass
                h_sub = h_of_state(st_sub)
                for j in range(j0 + 1, nsub + 1):
                    psub = psubs[j - 1]; pprev = psubs[j - 2] if j > 1 else last_p
                    if j0 and j == j0 + 1:                     # resuming inside a leg: the haze column of the starting point is that of the checkpoint
                        try: h_sub = h_of_state(pickle.load(open(ITER, "rb"))["state"])
                        except Exception: pass
                    st_new, conv, h_sub = step_guarded(st_sub, pprev, h_sub, psub, leg)
                    if j < nsub: st_sub = st_new
                r = record(next_i, leg, trial, conv); break
            except Exception as e: log(f"{leg}: failed at pCO2={trial:.3g} bar ({type(e).__name__})")
    if r is None:
        r = dict(i=next_i, leg=leg, pCO2_bar=p, status="failed", wall_s=time.time() - t0); open(PJ, "a").write(json.dumps(r) + "\n"); next_i += 1; continue
    state = m.model_state(); last_p = r["pCO2_bar"]; next_i += 1; recs.append(r)
    open(PJ, "a").write(json.dumps(r) + "\n"); pickle.dump(state, open(STATE, "wb"))
    log(f"{leg} {k}/{len(plan)}: pCO2={r['pCO2_bar']:.4g} bar -> T_surf={r['T_surf_K']:.2f} K (converged={conv}, {r['coupling_iterations']} its), CO={r['vmr']['CO']:.2e}")
open(f"{out}/done.txt", "w").write("complete\n"); log("DONE")
