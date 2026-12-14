import json, glob, csv, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R=[json.load(open(p)) for p in sorted(glob.glob("results/*.json"))]; rows=[]
for r in R:
    s=r["scenarios"]; T0=s["no_haze"]["T_K"]
    rows.append(dict(state=r["key"], pCO2_bar=f"{r['pCO2_bar']:.3e}", haze_C_column_atoms_cm2=f"{r['haze_carbon_column_atoms_cm2']:.3e}", T_no_haze_K=f"{T0:.2f}",
        **{f"dT_{k}": f"{v['T_K']-T0:+.2f}" for k, v in s.items() if k != "no_haze"}, all_converged=all(v["converged"] for v in s.values())))
with open("haze_climate_table.csv","w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
fig,ax=plt.subplots(figsize=(6,4.2)); sc=[0.1,1,3,10]
for r in R:
    if r["key"]=="dip3.162e-03": continue
    s=r["scenarios"]; T0=s["no_haze"]["T_K"]; ax.plot(sc,[s[f"haze_x{k}"]["T_K"]-T0 for k in ("0.1","1","3","10")],"o-",label=r["key"])
ax.set(xscale="log",xlabel="haze amount / photochemical amount",ylabel="surface T change (K)",title="Haze anti-greenhouse (climate-only)"); ax.grid(alpha=.3); ax.legend(fontsize=7); plt.tight_layout(); plt.savefig("haze_climate_effect.png",dpi=140)
