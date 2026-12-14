import json, pickle, re, numpy as np
import photochem.extensions.coupled as cp
REPO="/home/user/hab-inhab"; mech=f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
rid="GJ876_S1125.00_CO2-8.944e-04bar_haze"; d=f"{REPO}/saved_inputs/{rid}"; meta=json.load(open(f"{d}/{rid}_run.json")); f=meta["saved_inputs"]["files"]
sd=f"{REPO}/hydrocarbon_greenhouse/dip_states/GJ876_S1125.00_CO2-1.000e-03bar"
m=cp.CoupledPhotochemistryClimate(mech,f"{d}/{f['settings']}",f"{d}/{f['flux']}")
m.initialize_solver(pickle.load(open(f"{sd}/model_state.pkl","rb")), solver_options=dict(max_iterations=1)); pc=m.pc
print("wrk:", [n for n in dir(pc.wrk) if not n.startswith("_") and re.search("(?i)tau|part|opac|ext|fall|wfall|rad|dens|flux|sed", n)])
print("var:", [n for n in dir(pc.var) if not n.startswith("_") and re.search("(?i)part|rad|dens", n)])
print("dat:", [n for n in dir(pc.dat) if not n.startswith("_") and re.search("(?i)part|dens|rad", n)])
names=list(pc.dat.species_names); np_=pc.dat.np; mpp=np.array(pc.wrk.molecules_per_particle); wf=np.array(pc.wrk.wfall); u=np.array(pc.wrk.densities) if False else np.array(pc.wrk.usol)
print("molecules_per_particle shape", mpp.shape, "wfall shape", wf.shape, "usol", u.shape)
AM={"C":12.011,"H":1.008,"N":14.007}; MA=1.66054e-24
comp={"HCaer1":{"C":6,"H":2},"HCaer2":{"C":2,"H":3,"N":2},"HCaer3":{"C":7,"H":2,"N":1}}
mp=4/3*np.pi*(1e-4)**3*1.0
sol=pc.wrk.__dict__ if False else None
z=np.array(pc.mole_fraction_dict()["alt"]); a=pc.mole_fraction_dict()
for n,cm in comp.items():
    j=names.index(n); mform=sum(AM[k]*v for k,v in cm.items())*MA
    mpp_j = mpp[j] if mpp.ndim==1 else mpp[j,0]
    print(f"{n}: molecules_per_particle (Photochem) = {mpp_j:.4e}; mine = mp/mform = {mp/mform:.4e}; ratio {mpp_j/(mp/mform):.4f}")
tot_dep=0; col=0
for n,cm in comp.items():
    j=names.index(n); wfj = wf[j,0] if wf.ndim==2 else wf[0]
    dep=u[j,0]*wfj*cm["C"]; tot_dep+=dep; col+=np.trapezoid(u[j]*cm["C"], z)
    print(f"{n}: surface usol {u[j,0]:.3e}, wfall(surface) {wfj:.3e} cm/s -> deposition {dep:.3e} C atoms/cm2/s")
print(f"total haze C deposition (Photochem usol & wfall) {tot_dep:.3e} C/cm2/s ; haze C column {col:.3e} ; col/dep = {col/max(tot_dep,1e-300):.3e} s")
print("---- production / loss of HCaer1 from Photochem ----")
import inspect
print([n for n in dir(pc) if re.search("(?i)production|loss|flux", n)][:12])
try:
    usol=np.array(pc.wrk.usol); pl=pc.production_and_loss("HCaer1", usol)
    print(type(pl), [x for x in dir(pl) if not x.startswith("_")][:12])
    print("integrated_production", pl.integrated_production, "integrated_loss", pl.integrated_loss, "integrated_net", pl.integrated_net)
    print("integrated_total_production", pl.integrated_total_production, "integrated_total_loss", pl.integrated_total_loss)
except Exception as e: print("production_and_loss failed:", repr(e)[:300])
print("----"); print(" ".join((inspect.getdoc(type(pl)) or "").split())[:1500])
for n in ("production_rx","loss_rx"):
    v=getattr(pl,n); print(n, v if not hasattr(v,"__len__") else list(v)[:6])
print("integrated_production",pl.integrated_production,"integrated_loss",pl.integrated_loss)
print("lower BC type for HCaer1:", pc.var.lowerboundcond[names.index("HCaer1")] if hasattr(pc.var,"lowerboundcond") else None, "upper:", pc.var.upperboundcond[names.index("HCaer1")] if hasattr(pc.var,"upperboundcond") else None)
