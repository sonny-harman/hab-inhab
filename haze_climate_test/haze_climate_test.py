"""Climate-only test of haze radiative effects (Photochem 0.9.3 climate model with HCaer1-3 particles, Khare-1984 tholin Mie optics).
Take a converged coupled-mode atmosphere (haze network), keep gases and their profiles fixed, and recompute the radiative-convective
climate with the haze particles added at their photochemical profiles (and x0.1, x10 amounts). Radiative effect only: no photochemical feedback.
usage: python haze_climate_test.py <state_key> ..."""
import sys, json, glob, os, time, numpy as np, yaml
import photochem.extensions.coupled as cp
REPO = "/home/user/hab-inhab"; OUT = f"{REPO}/haze_climate_test/results"; os.makedirs(OUT, exist_ok=True)
mech = f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"; FC = f"{REPO}/fuller_climate_haze"; CS = f"{REPO}/coupled093_co2search"; DIP = f"{REPO}/hydrocarbon_greenhouse/dip_states"
STATES = {"S1056.25": (f"{CS}/GJ876_S1056.25_CO2-4.052e-03bar_haze_network", "GJ876_S1056.25_CO2-4.052e-03bar"),
          "S1067.71": (f"{CS}/GJ876_S1067.71_CO2-3.204e-03bar_haze_network", "GJ876_S1067.71_CO2-3.204e-03bar")}
for S in ("1079.17", "1102.08", "1125.00", "1193.75", "1262.50"): STATES[f"S{S}"] = (f"{FC}/GJ876_S{S}_FullClimate093", None)
for p in ("1.000e-03", "3.162e-03"): STATES[f"dip{p}"] = (f"{DIP}/GJ876_S1125.00_CO2-{p}bar", "GJ876_S1125.00_CO2-8.944e-04bar_haze")
dat = yaml.safe_load(open(mech)); hc = [p for p in dat["particles"] if p["name"].startswith("HCaer")]
parts = [{k: p[k] for k in ("name", "composition", "density", "optical-properties", "optical-type") if k in p} for p in hc]
orig = cp.climate.species_file_for_climate; cp.climate.species_file_for_climate = lambda **kw: orig(particles=parts, **kw)
origs = cp.climate.settings_file_for_climate   # enable particle opacities in the climate radiative transfer (default settings omit them)
OPAC = {'k-distributions': True, 'CIA': True, 'rayleigh': True, 'photolysis-xs': True, 'water-continuum': 'MT_CKD',
        'particle-xs': [{'name': p['name'], 'data': p['optical-properties']} for p in parts]}
cp.climate.settings_file_for_climate = lambda **kw: origs(opacities=OPAC, **kw)
AMU = {"C": 12.011, "H": 1.008, "N": 14.007}; M_AMU = 1.66054e-24
def saved_run(key):
    S = float(key[1:]); g = [p for p in glob.glob(f"{REPO}/saved_inputs/GJ876_S{S:07.2f}_*_haze") if "COvdep" not in p and "hazeR" not in p]; return os.path.basename(sorted(g)[0])
for key in sys.argv[1:]:
    outp = f"{OUT}/{key}.json"
    if os.path.exists(outp) and json.load(open(outp)).get("complete") and "haze_x3" in json.load(open(outp))["scenarios"]: print(key, "done already"); continue
    sdir, rid = STATES[key]; rid = rid or saved_run(key)
    d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]; res = json.load(open(f"{sdir}/result.json"))["final"]
    m = cp.CoupledPhotochemistryClimate(mech, f"{d}/{f['settings']}", f"{d}/{f['flux']}"); c = m.c; c.verbose = False; print("opacity yaml mentions particles:", "partic" in c.rad.opacities2yaml().lower(), flush=True); names = list(c.species_names); pn = list(c.particle_names)
    hdr = open(f"{sdir}/photochem_atmosphere.txt").readline().split(); arr = np.loadtxt(f"{sdir}/photochem_atmosphere.txt", skiprows=1); col = {h: arr[:, i] for i, h in enumerate(hdr)}
    press = col["press"] * 1e6; nden = col["den"]
    gas = np.maximum(np.array([col[n] for n in names]), 1e-30); gas /= gas.sum(axis=0)
    Psurf = res["P_total_bar"] * 1e6; fixed = {"H2O": 270e6, "CO2": res["pCO2_bar"] * 1e6}
    dry = np.array([n not in ("H2O", "CO2") for n in names]); P_i = np.array([fixed[n] if n in fixed else gas[i, 0] * Psurf for i, n in enumerate(names)])
    dm = gas[dry] / gas[dry].sum(axis=0); cdm = {"pressure": press.copy()}
    for n, v in zip(np.asarray(names)[dry], dm): cdm[str(n)] = v.copy()
    nd = np.zeros((len(press), len(pn))); rad = np.zeros_like(nd); tau_mass = {}
    for j, (n, p) in enumerate(zip(pn, parts)):
        r = col[n + "_r"]; mform = sum(AMU[a] * k for a, k in p["composition"].items()) * M_AMU; mpart = 4 / 3 * np.pi * r ** 3 * p["density"]
        nd[:, j] = col[n] * nden * mform / mpart; rad[:, j] = r
    # haze carbon column (atoms/cm2) implied by the profiles, for a sanity check against the photochemical haze sink (sink x lifetime)
    ccol = float(sum(np.trapezoid(col[n] * nden * p["composition"].get("C", 0), z) for n, p in zip(pn, parts))) if False else None
    z = col["alt"]; ccol = float(sum(np.trapezoid(col[n] * nden * p["composition"].get("C", 0), z) for n, p in zip(pn, parts)))
    def run(scale):
        c.set_particle_density_and_radii(press, np.maximum(nd * scale, 1e-300) if scale > 0 else np.full_like(nd, 1e-300), rad)
        ok = c.RCE_robust(P_i, cdm); return float(c.T_surf), bool(ok)
    out = {"key": key, "pCO2_bar": res["pCO2_bar"], "T_stored_K": res["T_surf_K"], "haze_carbon_column_atoms_cm2": ccol, "particle_names": pn, "scenarios": {}, "complete": False}
    for name, s in [("no_haze", 0.0), ("haze_x1", 1.0), ("haze_x0.1", 0.1), ("haze_x10", 10.0), ("haze_x3", 3.0)]:
        t0 = time.time(); T, ok = run(s); out["scenarios"][name] = {"T_K": T, "converged": ok, "scale": s, "wall_s": time.time() - t0}
        print(f"[{key}] {name:>9s}: T={T:.2f} K ok={ok} ({time.time()-t0:.0f}s)  (stored {res['T_surf_K']:.2f}, haze C column {ccol:.2e})", flush=True); json.dump(out, open(outp, "w"), indent=1)
    out["complete"] = True; json.dump(out, open(outp, "w"), indent=1)
