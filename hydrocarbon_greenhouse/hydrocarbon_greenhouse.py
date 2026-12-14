"""Climate-only isolation of the hydrocarbon greenhouse effect (Photochem 0.9.3 climate model).

For each saved coupled-mode GJ 876 haze-network atmosphere, recompute the radiative-convective
climate with the SAME photochemical composition, but with chosen gases removed (mixing ratio ->
1e-30 in the dry mix and in the surface partial pressures; H2O and CO2 surface pressures fixed
as in the coupled run).  The temperature change is the purely RADIATIVE effect of the removed
gas: no photochemical feedback, tropopause pressure unchanged.
Usage: python hydrocarbon_greenhouse.py <state_key> [<state_key> ...]
"""
import sys, json, glob, os, time, numpy as np
from photochem.extensions.coupled import CoupledPhotochemistryClimate
REPO = "/home/user/hab-inhab"; OUT = f"{REPO}/hydrocarbon_greenhouse/results"; os.makedirs(OUT, exist_ok=True)
shared = f"{REPO}/saved_inputs/shared"
# key -> (directory holding photochem_atmosphere.txt + result.json, saved run folder for settings/flux)
FC = f"{REPO}/fuller_climate_haze"; CS = f"{REPO}/coupled093_co2search"
STATES = {
 "S1056.25": (f"{CS}/GJ876_S1056.25_CO2-4.052e-03bar_haze_network", "GJ876_S1056.25_CO2-4.052e-03bar"),
 "S1067.71": (f"{CS}/GJ876_S1067.71_CO2-3.204e-03bar_haze_network", "GJ876_S1067.71_CO2-3.204e-03bar"),
 "S1079.17": (f"{FC}/GJ876_S1079.17_FullClimate093", None),
 "S1102.08": (f"{FC}/GJ876_S1102.08_FullClimate093", None),
 "S1125.00": (f"{FC}/GJ876_S1125.00_FullClimate093", None),
 "S1193.75": (f"{FC}/GJ876_S1193.75_FullClimate093", None),
 "S1262.50": (f"{FC}/GJ876_S1262.50_FullClimate093", None),
}
DIP = f"{REPO}/hydrocarbon_greenhouse/dip_states"
for _p in ("1.000e-03", "3.162e-03"):   # fixed-CO2 states either side of the temperature dip (dip_states.py)
    STATES[f"dip{_p}"] = (f"{DIP}/GJ876_S1125.00_CO2-{_p}bar", "GJ876_S1125.00_CO2-8.944e-04bar_haze")
MAJOR = {"N2", "CO2", "H2O", "H2", "CO", "CH4", "He"}

def saved_run(key):
    S = float(key[1:]); g = [p for p in glob.glob(f"{REPO}/saved_inputs/GJ876_S{S:07.2f}_*_haze")
                             if "COvdep" not in p and "hazeR" not in p]
    assert g, key; return os.path.basename(sorted(g)[0])

for key in sys.argv[1:]:
    outp = f"{OUT}/{key}.json"
    if os.path.exists(outp) and json.load(open(outp)).get("complete"): print(key, "already done"); continue
    sdir, rid = STATES[key]; rid = rid or saved_run(key)
    d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
    res = json.load(open(f"{sdir}/result.json"))["final"]
    m = CoupledPhotochemistryClimate(f"{shared}/mechanism_haze.yaml", f"{d}/{f['settings']}", f"{d}/{f['flux']}")
    c = m.c; c.verbose = False; names = list(c.species_names)
    hdr = open(f"{sdir}/photochem_atmosphere.txt").readline().split()
    arr = np.loadtxt(f"{sdir}/photochem_atmosphere.txt", skiprows=1); col = {h: arr[:, i] for i, h in enumerate(hdr)}
    press = col["press"] * 1e6
    gas0 = np.maximum(np.array([col[n] for n in names]), 1e-30); gas0 /= gas0.sum(axis=0)
    Psurf = res["P_total_bar"] * 1e6; pco2 = res["pCO2_bar"]
    fixed = {"H2O": 270e6, "CO2": pco2 * 1e6}
    minor = sorted(((gas0[i].max(), n) for i, n in enumerate(names) if n not in MAJOR), reverse=True)
    top = [n for v, n in minor if n[:2] in ("C2", "C3", "C4") or True][:10]
    log = lambda *a: print(f"[{key}]", *a, flush=True)
    log(f"pCO2={pco2:.3e} bar, stored T={res['T_surf_K']:.2f} K; top minor (max vmr): " + ", ".join(f"{n} {gas0[names.index(n)].max():.1e}" for n in top))

    def run(remove):
        gas = gas0.copy()
        for n in remove: gas[names.index(n)] = 1e-30
        dry = np.array([n not in ("H2O", "CO2") for n in names])
        P_i = np.array([fixed[n] if n in fixed else gas[i, 0] * Psurf for i, n in enumerate(names)])
        dm = gas[dry] / gas[dry].sum(axis=0); cdm = {"pressure": press.copy()}
        for n, v in zip(np.asarray(names)[dry], dm): cdm[str(n)] = v.copy()
        t0 = time.time(); ok = c.RCE_robust(P_i, cdm); return float(c.T_surf), bool(ok), time.time() - t0

    nonmajor = [n for v, n in minor]
    scen = [("all_gases", [])]
    scen += [("no_all_minor", nonmajor)] if nonmajor else []
    scen += [("no_CH4", ["CH4"]), ("no_H2", ["H2"]), ("no_CO", ["CO"])]
    scen += [(f"no_{n}", [n]) for n in top]
    scen += [(f"only_{n}", [x for x in nonmajor if x != n]) for n in top]
    out = {"key": key, "S_Wm2": (float(key[1:]) if key.startswith("S") else 1125.0), "pCO2_bar": pco2, "T_stored_K": res["T_surf_K"], "P_total_bar": res["P_total_bar"],
           "top_minor": {n: float(gas0[names.index(n)].max()) for n in top}, "scenarios": {}, "complete": False}
    for name, rem in scen:
        T, ok, dt = run(rem); out["scenarios"][name] = {"T_K": T, "converged": ok, "removed": rem, "wall_s": dt}
        log(f"{name:>16s}: T={T:.2f} K ok={ok} ({dt:.0f}s)")
        json.dump(out, open(outp, "w"), indent=1)
    out["complete"] = True; json.dump(out, open(outp, "w"), indent=1)
