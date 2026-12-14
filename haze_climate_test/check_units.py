import json, pickle, numpy as np
import photochem.extensions.coupled as cp
REPO="/home/user/hab-inhab"; mech=f"{REPO}/saved_inputs/shared/mechanism_haze.yaml"
rid="GJ876_S1125.00_CO2-8.944e-04bar_haze"; d=f"{REPO}/saved_inputs/{rid}"; meta=json.load(open(f"{d}/{rid}_run.json")); f=meta["saved_inputs"]["files"]
sd=f"{REPO}/hydrocarbon_greenhouse/dip_states/GJ876_S1125.00_CO2-1.000e-03bar"
m=cp.CoupledPhotochemistryClimate(mech,f"{d}/{f['settings']}",f"{d}/{f['flux']}")
m.initialize_solver(pickle.load(open(f"{sd}/model_state.pkl","rb")), solver_options=dict(max_iterations=1))
pc=m.pc; dat=pc.dat; names=list(dat.species_names)
u=np.array(pc.wrk.usol); print("usol shape", u.shape, "np", dat.np)
a=pc.mole_fraction_dict()
for j,n in enumerate(names[:dat.np]):
    if n.startswith("HCaer"):
        r=1e-4
        print(n, "usol[mid]", u[j,20], "mole_fraction_dict[mid]", a[n][20], "ratio usol/(vmr*den)", u[j,20]/(a[n][20]*a["density"][20]), "radius", r)
        break
mf=sum(AM*k for AM,k in [(12.011,6),(1.008,2)])*1.66054e-24; mp=4/3*np.pi*1e-12*1.0
print("HCaer1: n_particles from usol (col col sum dz) vs from vmr: usol particles/cm3 mid =", u[0,20], "; vmr-based =", a["HCaer1"][20]*a["density"][20]*mf/mp)
print("surface haze deposition flux:", [x for x in dir(pc.wrk) if "flux" in x.lower() or "sed" in x.lower()][:10])
