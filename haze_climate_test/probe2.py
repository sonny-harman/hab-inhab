import json, re, numpy as np, yaml, inspect
import photochem.extensions.coupled as cp
exec(open("probe_particles.py").read().split("m = cp.Coupled")[0].split("import sys")[1].join(["import sys",""]) if False else "")
REPO="/home/user/hab-inhab"; mech=f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
dat=yaml.safe_load(open(mech)); hc=[p for p in dat["particles"] if p["name"].startswith("HCaer")]
parts=[{k:p[k] for k in ("name","composition","density","optical-properties","optical-type") if k in p} for p in hc]
orig=cp.climate.species_file_for_climate; cp.climate.species_file_for_climate=lambda **kw: orig(particles=parts, **kw)
rid="GJ876_S1125.00_CO2-8.944e-04bar_haze"; d=f"{REPO}/saved_inputs/{rid}"; meta=json.load(open(f"{d}/{rid}_run.json")); f=meta["saved_inputs"]["files"]
m=cp.CoupledPhotochemistryClimate(mech,f"{d}/{f['settings']}",f"{d}/{f['flux']}"); c=m.c
print([n for n in dir(c) if not n.startswith("_") and re.search("(?i)part|aer|cloud|opac|rad|optic|scat", n)])
print([n for n in dir(c.rad) if not n.startswith("_")][:60])
print(open(next(iter([]) ,"/dev/null").name).read() if False else "")
src=inspect.getsource(cp.AdiabatClimateForCoupled.RCE_robust); print(src[:2500])
print("=====")
try: print(c.rad.opacities2yaml()[:1800])
except Exception as e: print("opacities2yaml:", repr(e))
print(" ".join((inspect.getdoc(c.set_particle_density_and_radii) or "").split())[:300])
print(" ".join((inspect.getdoc(c.rad.set_custom_optical_properties) or "").split())[:900])
