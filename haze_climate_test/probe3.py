import json, numpy as np, yaml, sys
import photochem.extensions.coupled as cp
REPO="/home/user/hab-inhab"; mech=f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
dat=yaml.safe_load(open(mech)); hc=[p for p in dat["particles"] if p["name"].startswith("HCaer")]
parts=[{k:p[k] for k in ("name","composition","density","optical-properties","optical-type") if k in p} for p in hc]
orig=cp.climate.species_file_for_climate; cp.climate.species_file_for_climate=lambda **kw: orig(particles=parts, **kw)
origs=cp.climate.settings_file_for_climate
rid="GJ876_S1125.00_CO2-8.944e-04bar_haze"; d=f"{REPO}/saved_inputs/{rid}"; meta=json.load(open(f"{d}/{rid}_run.json")); f=meta["saved_inputs"]["files"]
for key in ["particles", "particle-xs", "particle", "aerosols", "particle-optical-properties"]:
    op = {'k-distributions': True, 'CIA': True, 'rayleigh': True, 'photolysis-xs': True, 'water-continuum': 'MT_CKD', key: True}
    cp.climate.settings_file_for_climate = (lambda op: (lambda **kw: origs(opacities=op, **kw)))(op)
    try:
        m=cp.CoupledPhotochemistryClimate(mech,f"{d}/{f['settings']}",f"{d}/{f['flux']}")
        print(key, "ACCEPTED:", [l for l in m.c.rad.opacities2yaml().splitlines() if "partic" in l.lower() or "aer" in l.lower()][:4]); break
    except Exception as e: print(key, "->", str(e)[:200].replace("\n"," "))
