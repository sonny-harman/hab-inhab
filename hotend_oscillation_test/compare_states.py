import sys, os, json, pickle, numpy as np
os.environ["OMP_NUM_THREADS"]="1"
sys.path.insert(0,"/home/user/hab-inhab/coupled093_hazeclimate")
from haze_coupled import HazeCoupled as C
REPO="/home/user/hab-inhab"; rid="GJ876_S1193.75_CO2-1.738e-04bar_haze"
d=f"{REPO}/saved_inputs/{rid}"; meta=json.load(open(f"{d}/{rid}_run.json")); f=meta["saved_inputs"]["files"]
m=C(f"{REPO}/saved_inputs/shared/mechanism_haze.yaml",f"{d}/{f['settings']}",f"{d}/{f['flux']}")
names=list(m.pc.dat.species_names)
def summ(path):
    s=pickle.load(open(path,"rb")); pcs=m._validate_state(s)[0]; m.pc.initialize_from_state(pcs)
    a=m.pc.mole_fraction_dict(); T=np.array(s["photochem"]["temperature"]); z=np.array(s["photochem"]["z"])
    out=dict(T_surf_profile=T[0], T_100km=T[np.argmin(abs(z-1e7))] if z.max()>1e7 else T[-1])
    for k in ("CO2","CH4","H2","CO","H2O","C2H6","C2H4","C2H2","C3H4","C4H2","C4H4","HCN","HCaer1","HCaer2","HCaer3"):
        if k in a: out[k+"_surf"]=float(a[k][0]); out[k+"_max"]=float(np.max(a[k]))
    # haze particle number density column (cm^-2): usol is number density per cm^3 for each species
    dz=np.array(s["photochem"]["dz"]); usol=np.array(s["photochem"]["usol"])
    for k in ("HCaer1","HCaer2","HCaer3"):
        if k in names: out[k+"_col"]=float(np.sum(usol[names.index(k)]*dz))
    out["particle_radius_mean_um"]=float(np.mean(np.array(s["photochem"]["particle_radius"])[0])*1e4)
    return out
rows={tag:summ(p) for tag,p in [("low_299K","state_after_iter2.pkl"),("conv_5.6e-4","conv_5623e-4.pkl"),("mid_A_305K","state_after_A.pkl"),("high_B_309K","state_after_B.pkl")]}
keys=sorted({k for r in rows.values() for k in r})
print(f"{'':22s}"+"".join(f"{t:>14s}" for t in rows))
for k in keys: print(f"{k:22s}"+"".join(f"{rows[t].get(k,float('nan')):14.4g}" for t in rows))
