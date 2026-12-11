import json, glob, csv
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "/home/user/hab-inhab"; OUT = f"{R}/coupled093_co_experiment"
SCEN = ["baseline", "vdep0", "vdep1.2e-4"]
new = {}
for p in glob.glob(f"{OUT}/results/*/*/result.json"):
    r = json.load(open(p)); new[(r["star"], round(r["S_Wm2"], 2), r["scenario"])] = r
pts = sorted({(k[0], k[1]) for k in new}, key=lambda t: (t[0], -t[1]))
# the old (Photochem 0.9.1, five-gas climate) CO experiments
old = {}
for sc, d in [("vdep0", "sweep_results_co_vdep0"), ("vdep1.2e-4", "sweep_results_co_vdep1.2e-4")]:
    for p in glob.glob(f"{R}/{d}/*.json"):
        r = json.load(open(p)); old[(r["star"], round(r["S_Wm2"], 2), sc)] = r
rows = []
for (st, S) in pts:
    for sc in SCEN:
        r = new.get((st, S, sc))
        if r is None: continue
        f = r["final"]; o = old.get((st, S, sc))
        rows.append(dict(star=st, S=S, scenario=sc, network="haze" if r["haze"] else "no haze", pCO2_bar=f["pCO2_bar"], T_K=f["T_surf_K"], reached_288K=r["reached_288K"],
                         CO=f["vmr"]["CO"], CH4=f["vmr"]["CH4"], H2O=f["vmr"]["H2O"], H2=f["vmr"]["H2"], P_total_bar=f["P_total_bar"], evaluations=len(r["history"]),
                         old_pCO2_bar=o["pCO2_bar"] if o else "", old_T_K=o["T_surf_K"] if o else "", old_CO=o["vmr"]["CO"] if o else ""))
with open(f"{OUT}/step3_summary.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    for r in rows: w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
col = {"baseline": "#7a7a7a", "vdep0": "#eb6834", "vdep1.2e-4": "#2a78d6"}; mk = {"baseline": "s", "vdep0": "^", "vdep1.2e-4": "o"}
lab = {"baseline": "baseline (1e-8 cm/s, source 1e9)", "vdep0": "vdep 0, source 0", "vdep1.2e-4": "vdep 1.2e-4, source 0"}
fig, axs = plt.subplots(2, 2, figsize=(11.5, 8), constrained_layout=True)
for j, (st, ttl) in enumerate([("Sun", "Sun at 3 Ga"), ("GJ876", "GJ 876")]):
    for sc in SCEN:
        rr = [r for r in rows if r["star"] == st and r["scenario"] == sc]
        axs[0, j].plot([r["S"] for r in rr], [r["CO"] for r in rr], mk[sc] + "-", color=col[sc], label=lab[sc], mfc=col[sc])
        for r in rr:
            if not r["reached_288K"]: axs[0, j].plot(r["S"], r["CO"], "o", mfc="white", mec="k", ms=9, zorder=0)
        base = {r["S"]: r["pCO2_bar"] for r in rows if r["star"] == st and r["scenario"] == "baseline"}
        if sc != "baseline":
            axs[1, j].plot([r["S"] for r in rr if r["S"] in base], [r["pCO2_bar"] / base[r["S"]] for r in rr if r["S"] in base], mk[sc] + "-", color=col[sc], label=lab[sc])
            for r in rr:
                if not r["reached_288K"] and r["S"] in base: axs[1, j].plot(r["S"], r["pCO2_bar"] / base[r["S"]], "o", mfc="white", mec="k", ms=9, zorder=0)
    axs[0, j].set_yscale("log"); axs[0, j].set_title(ttl); axs[0, j].set_ylabel("Surface CO mixing ratio"); axs[1, j].axhline(1, color="gray", lw=.8, ls=":")
    axs[1, j].set_xlabel("Instellation (W/m$^2$)"); axs[1, j].set_ylabel("CO$_2$ for 288 K / baseline CO$_2$\n(ringed: 288 K not reached, lower limit)"); axs[1, j].set_yscale("log"); from matplotlib.ticker import ScalarFormatter, FuncFormatter; axs[1, j].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); axs[1, j].yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if v in (1.2, 1.4, 1.6, 2, 3, 4, 5, 6, 7) else ""))
    for a in axs[:, j]: a.grid(alpha=.2)
axs[0, 0].legend(fontsize=8); axs[0, 1].plot([], [], "o", mfc="white", mec="k", label="288 K not reached"); axs[0, 1].legend(fontsize=8)
fig.savefig(f"{OUT}/step3_comparison.png", dpi=160)
for r in rows: print(f"{r['star']:5s} {r['S']:7.2f} {r['scenario']:11s} {r['network']:8s} pCO2 {r['pCO2_bar']:.3e} T {r['T_K']:.2f} reached={r['reached_288K']} CO {r['CO']:.2e} (old CO {r['old_CO'] if r['old_CO']=='' else format(r['old_CO'],'.2e')}) evals {r['evaluations']}")
