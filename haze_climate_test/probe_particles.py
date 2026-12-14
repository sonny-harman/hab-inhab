import sys, json, numpy as np, yaml
from functools import partial
import photochem.extensions.coupled as cp
REPO = "/home/user/hab-inhab"; mech = f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
dat = yaml.safe_load(open(mech)); hc = [p for p in dat["particles"] if p["name"].startswith("HCaer")]
print([ {k:v for k,v in p.items() if k in ("name","composition","density","optical-properties","optical-type")} for p in hc])
parts = [{k: p[k] for k in ("name","composition","density","optical-properties","optical-type") if k in p} for p in hc]
orig = cp.climate.species_file_for_climate
cp.climate.species_file_for_climate = lambda **kw: orig(particles=parts, **kw)
rid = "GJ876_S1125.00_CO2-8.944e-04bar_haze"; d = f"{REPO}/saved_inputs/{rid}"; meta = json.load(open(f"{d}/{rid}_run.json")); f = meta["saved_inputs"]["files"]
m = cp.CoupledPhotochemistryClimate(mech, f"{d}/{f['settings']}", f"{d}/{f['flux']}")
print("climate particles:", m.c.particle_names)
