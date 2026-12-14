import json, glob, csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rows=[]; R=[json.load(open(p)) for p in sorted(glob.glob("results/*.json"))]
for r in R:
    s=r["scenarios"]; T0=s["all_gases"]["T_K"]; Tb=s["no_all_minor"]["T_K"]
    good=lambda k: k in s and s[k]["converged"] and abs(s[k]["T_K"]-T0)<50
    d=lambda k: s[k]["T_K"]-T0 if good(k) else float("nan")
    rows.append(dict(S_Wm2=r["S_Wm2"], pCO2_bar=r["pCO2_bar"], T_stored_K=r["T_stored_K"], T_all_gases_K=T0, T_no_minor_K=Tb if good("no_all_minor") else float("nan"),
      dT_remove_all_minor=d("no_all_minor"), dT_remove_C2H2=d("no_C2H2"), dT_remove_C2H6=d("no_C2H6"), dT_remove_CH4=d("no_CH4"), dT_remove_H2=d("no_H2"), dT_remove_CO=d("no_CO"),
      dT_remove_C3H4=d("no_C3H4"), dT_remove_C4H2=d("no_C4H2"), dT_remove_C4H4=d("no_C4H4"), dT_remove_C2H4=d("no_C2H4"),
      unconverged=";".join(k for k,v in s.items() if not v["converged"] or abs(v["T_K"]-T0)>50)))
with open("hydrocarbon_greenhouse_table.csv","w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); [w.writerow({k:(f"{v:.3f}" if isinstance(v,float) else v) for k,v in r.items()}) for r in rows]
S=[r["S_Wm2"] for r in rows]; fig,ax=plt.subplots(1,2,figsize=(11,4.2))
for k,lab,c in [("dT_remove_all_minor","all minor gases","k"),("dT_remove_C2H2","C2H2","tab:red"),("dT_remove_CH4","CH4","tab:blue"),("dT_remove_C2H6","C2H6","tab:orange"),("dT_remove_CO","CO","tab:green"),("dT_remove_H2","H2","tab:purple"),("dT_remove_C3H4","C3H4","tab:gray")]:
    ax[0].plot(S,[r[k] for r in rows],"o-",color=c,label=lab)
ax[0].set(xlabel="Instellation (W/m$^2$)",ylabel="Surface T change on removing gas (K)",title="Radiative effect of each gas (climate-only)"); ax[0].legend(fontsize=8); ax[0].grid(alpha=.3)
for sub,c,l in [(("1056.25",),"tab:blue","1056.25"),(("1125.00",),"tab:red","1125.00")]:
    rs=[json.loads(x) for x in open(f"../coupled093_map/results/GJ876_S{sub[0]}/points.jsonl")]; rs=sorted([x for x in rs if x["status"]=="ok" and x["leg"] in("down","start")],key=lambda x:x["pCO2_bar"])
    ax[1].semilogx([x["pCO2_bar"] for x in rs],[x["T_surf_K"] for x in rs],"o-",color=c,label=f"{l} W/m$^2$: T")
    ax[1].semilogx([x["pCO2_bar"] for x in rs],[280+3e6*x["minor_gases_gt_1e7"].get("C2H2",0)*1 for x in rs],"--",color=c,alpha=.5,label=f"C2H2 (scaled)")
ax[1].set(xlabel="CO$_2$ (bar)",ylabel="T$_{surf}$ (K); dashed = C2H2 vmr x3e6 + 280",title="Dip coincides with hydrocarbons switching off"); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig("hydrocarbon_greenhouse.png",dpi=140)
