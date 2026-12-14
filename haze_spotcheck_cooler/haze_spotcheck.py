"""Spot check of the haze effect on temperature for Sun and cooler GJ 876 cases (Photochem 0.9.3).
usage: python haze_spotcheck.py <saved_run_id> <output_root>
Stage 1: haze network, standard coupled mode (haze affects the photochemistry only), from scratch (initial_guess) at the saved run's CO2 -> T1, haze column.
Stage 2: HazeCoupled (haze particles with Titan-tholin optics in the climate model), restarted from the stage-1 state at the same CO2 -> T2.
So T2 - T1 is the self-consistent effect of haze optics on the surface temperature at that CO2. Both stages are checkpointed and resumable."""
import sys, os, json, time, pickle, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/hab-inhab/coupled093_hazeclimate")
import photochem
from photochem.extensions.coupled import CoupledPhotochemistryClimate
from haze_coupled import HazeCoupled
REPO = "/home/user/hab-inhab"; rid = sys.argv[1]; root = sys.argv[2]
d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
mech = f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"; P0 = meta["pCO2_bar"]
out = f"{root}/{rid}"; os.makedirs(f"{out}/checkpoint", exist_ok=True); CK = f"{out}/checkpoint"
t0 = time.time(); log = lambda s: print(f"[{rid}] {s} ({time.time()-t0:.0f}s)", flush=True)
kzz = lambda P: np.where(P > 0.1, 1.0e5, np.minimum(1.0e5 * (0.1 / P) ** 0.5, 1.0e7))
def build(cls):
    m = cls(mech, f"{d}/{f['settings']}", f"{d}/{f['flux']}"); m.pc.var.atol = 1e-18; m.c.verbose = False; return m
def converge(m, state, tag):
    m.initialize_solver(state, solver_options=dict(max_iterations=30)); m.pc.set_lower_bc("CO2", "press", press=P0 * 1e6)
    while True:
        give_up, conv = m.iterate()
        try: pickle.dump(m.model_state(), open(f"{CK}/{tag}_iter.pkl.tmp", "wb")); os.replace(f"{CK}/{tag}_iter.pkl.tmp", f"{CK}/{tag}_iter.pkl")
        except Exception: pass
        if give_up or conv: break
    return conv
def haze_column(m):
    a = m.pc.mole_fraction_dict(); z = np.array(a["alt"]); names = list(m.pc.dat.species_names)
    comp = {"HCaer1": 6, "HCaer2": 2, "HCaer3": 7}
    return float(sum(np.trapezoid(np.array(a[n]) * np.array(a["density"]), z) * k for n, k in comp.items() if n in names))
def record(m, conv):
    a = m.pc.mole_fraction_dict()
    return dict(pCO2_bar=P0, T_surf_K=float(m.c.T_surf), fixed_point_converged=bool(conv), coupling_iterations=m.solver.niterations, P_total_bar=float(m.pc.wrk.surface_pressure),
                vmr={k: float(a[k][0]) for k in ("CO2", "CO", "O2", "H2O", "CH4", "H2", "N2")}, haze_C_column_atoms_cm2=haze_column(m),
                minor_gases_gt_1e7={k: float(a[k][0]) for k in m.pc.dat.species_names[m.pc.dat.np:m.pc.dat.nq] if a[k][0] > 1e-7 and k not in ("N2", "CO2", "H2O", "H2", "CO", "CH4", "He")}, wall_s=time.time() - t0)
res = json.load(open(f"{out}/result.json")) if os.path.exists(f"{out}/result.json") else {}
if "stage1" not in res:
    m1 = build(CoupledPhotochemistryClimate)
    if os.path.exists(f"{CK}/s1_iter.pkl"): start = pickle.load(open(f"{CK}/s1_iter.pkl", "rb")); log("stage 1: resuming from in-progress state")
    else:
        sp = {k: v for k, v in meta["climate"]["surface_partial_pressures_dyn_cm2"].items() if k in ("CO2", "N2", "H2O", "CH4", "H2")}
        m1.pc.set_lower_bc("CO2", "press", press=P0 * 1e6); P = np.logspace(np.log10(2.0e7), 0.0, 80)
        start = m1.initial_guess(kzz(P / 1e6), P, target_pressure=1.0, tropopause_pressure=meta["climate"]["P_trop_bar"] * 1e6, surface_partial_pressures=sp)
        log(f"stage 1: initial guess built, T_surf={m1.c.T_surf:.2f} K")
    conv = converge(m1, start, "s1"); res["stage1"] = record(m1, conv); pickle.dump(m1.model_state(), open(f"{out}/stage1_state.pkl", "wb"))
    m1.pc.out2atmosphere_txt(f"{out}/stage1_photochem_atmosphere.txt", number_of_decimals=10, overwrite=True)
    json.dump(dict(run_id=rid, star=meta["star"], S_Wm2=meta["S_Wm2"], saved_run_pCO2_bar=P0, saved_run_T_surf_K=meta["T_surf_K"], **res), open(f"{out}/result.json", "w"), indent=1)
    log(f"stage 1 (haze network, no haze optics): T_surf={res['stage1']['T_surf_K']:.2f} K converged={conv}, haze C column {res['stage1']['haze_C_column_atoms_cm2']:.2e}, CO={res['stage1']['vmr']['CO']:.2e}")
if "stage2" not in res:
    m2 = build(HazeCoupled)
    start = pickle.load(open(f"{CK}/s2_iter.pkl", "rb")) if os.path.exists(f"{CK}/s2_iter.pkl") else pickle.load(open(f"{out}/stage1_state.pkl", "rb"))
    conv = converge(m2, start, "s2"); res["stage2"] = record(m2, conv)
    m2.pc.out2atmosphere_txt(f"{out}/stage2_photochem_atmosphere.txt", number_of_decimals=10, overwrite=True); pickle.dump(m2.model_state(), open(f"{out}/stage2_state.pkl", "wb"))
    json.dump(dict(run_id=rid, star=meta["star"], S_Wm2=meta["S_Wm2"], saved_run_pCO2_bar=P0, saved_run_T_surf_K=meta["T_surf_K"], complete=True, **res), open(f"{out}/result.json", "w"), indent=1)
    s1, s2 = res["stage1"], res["stage2"]
    log(f"stage 2 (with haze optics): T_surf={s2['T_surf_K']:.2f} K converged={conv}; dT = {s2['T_surf_K']-s1['T_surf_K']:+.2f} K; CO {s1['vmr']['CO']:.2e} -> {s2['vmr']['CO']:.2e}")
log("DONE")
