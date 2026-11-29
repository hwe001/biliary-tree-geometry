import os, runpy, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
b = runpy.run_path(os.path.join(HERE, "redistribution_model.py"))
solve = b["solve"]; R = b["R"]; LA = b["LA"]; qend = b["qend"]; eff_r = b["eff_r"]
calib = b["calib"]; redistribute = b["redistribute"]; br = b["br"]; subs = b["subs"]; Qtot = b["Qtot"]
CM = 98.0665
er = eff_r(R)
left, right = br[0], br[1]          # smaller branch (6 endpoints, 45%) = left hepatic duct

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))

# (a) geometric sensitivity: peak pressure vs radius reduction, prescribed flow
red = np.r_[np.linspace(0, 0.9, 46), np.linspace(0.905, 0.99, 18)]
for ei, lab, col in ((0, "Trunk", "#1f5fa8"), (left, "Left hepatic duct", "#c0392b"), (right, "Right hepatic duct", "#2e7d32")):
    pk = []
    for x in red:
        e = er.copy(); e[ei] *= 1 - x
        pk.append(solve(R, LA, qend, edge_r=e)[0].max())
    ax[0].semilogy(red * 100, pk, color=col, lw=2, label=lab)
ax[0].axhline(CM, color="grey", ls=":", lw=1.5)
ax[0].text(2, CM * 1.25, "1 cmH$_2$O", color="grey", fontsize=8)
ax[0].set_xlabel("Radius reduction (%)")
ax[0].set_ylabel("Peak pressure above outlet (Pa, log$_{10}$ scale)")
ax[0].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 0.92))

# (b) physiological response: secretory-pressure model
rs = calib(R)
reds = [0, 0.5, 0.75, 0.9, 0.95, 0.99]
for ei, lab, col in ((left, "Left hepatic duct", "#c0392b"), (right, "Right hepatic duct", "#2e7d32")):
    tot, sh = [], []
    for x in reds:
        e = er.copy(); e[ei] *= 1 - x
        qe = redistribute(R, rs, e); t = sum(qe.values())
        tot.append(100 * t / Qtot); sh.append(100 * sum(qe[k] for k in subs[ei]) / t)
    ax[1].plot(np.array(reds) * 100, tot, "-o", color=col, lw=2, label=f"{lab}: total outflow")
    ax[1].plot(np.array(reds) * 100, sh, "--s", color=col, lw=1.5, alpha=0.6, label=f"{lab}: own share")
ax[1].set_xlabel("Radius reduction of stenosed duct (%)")
ax[1].set_ylabel("% of baseline outflow / share of outflow")
ax[1].legend(frameon=False, fontsize=7, loc="lower left")

# (c) Monte Carlo radius error (same random stream as Table 4)
rng = np.random.default_rng(2026)
cols = {0.1: "#3b75b4", 0.2: "#d0574f", 0.3: "#7b5ea7"}
bins = np.logspace(np.log10(0.2), np.log10(200), 60)
for sd in (0.1, 0.2, 0.3):
    pk = []
    for _ in range(1000):
        Rn = np.maximum(R + rng.normal(0, sd, len(R)), 0.15)
        pk.append(solve(Rn, LA, qend, edge_r=eff_r(Rn))[0].max())
        # keep the random stream identical to the Table 4 run, which drew only these normals
    ax[2].hist(pk, bins=bins, color=cols[sd], alpha=0.55, label=f"radius error SD {sd} mm")
ax[2].set_xscale("log")
ax[2].axvline(solve(R, LA, qend, edge_r=er)[0].max(), color="k", ls=":", lw=1.5)
ax[2].set_xlabel("Peak pressure above outlet (Pa, log$_{10}$ scale)")
ax[2].set_ylabel("Count (1000 samples per level)")
ax[2].legend(frameon=False, fontsize=8)

for a, l in zip(ax, "abc"):
    a.text(-0.12, 1.04, l, transform=a.transAxes, fontweight="bold", fontsize=12)
fig.tight_layout()
os.makedirs(os.path.join(HERE, "output"), exist_ok=True)
out = os.path.join(HERE, "output", "fig3.png")
fig.savefig(out, dpi=300)
print("saved", out)
