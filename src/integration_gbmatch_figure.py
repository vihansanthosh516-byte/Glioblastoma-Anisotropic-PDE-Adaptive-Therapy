"""Figure for the finished GBMatch test. Redraws the one locked run; stops if its numbers do not match result.json."""
import json, os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import integration_gbmatch_test as t

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8, "svg.fonttype": "none"})
P, _, _ = t.load(Path(os.environ["GBMATCH_DIR"]))
saved = json.loads((t.OUT / "result.json").read_text())
x, y = np.array([p["score"] for p in P]), np.array([p["e2"] for p in P])
Z = t.test(P, x, nperm=5000)[1]
r, a, b = t.fit(x, y, Z)
W = np.array([p["win"] for p in P])
rw = np.array([t.fit(W[:, j], y, Z)[0] for j in range(W.shape[1])])
assert abs(r - saved["main"]["partial_r"]) < 1e-9 and abs((rw > r).mean() - saved["share_of_random_places_weaker"]) < 1e-9
fig, ax = plt.subplots(1, 2, figsize=(6.9, 2.9))
ax[0].scatter(a, b, s=16, facecolor="white", edgecolor="black", linewidth=0.8)
s = np.array([a.min(), a.max()])
ax[0].plot(s, s * (a @ b) / (a @ a), color="black", lw=1)
ax[0].set(xlabel="CDKN2A DNA signal, adjusted rank\n(left = more likely lost)", ylabel="Tumor size at second operation,\nadjusted rank")
m = saved["main"]
ax[0].set_title(f"n = {m['n']}, partial r = {r:.2f} (95% CI {m['ci95'][0]:.2f} to {m['ci95'][1]:.2f}), p = {m['p_two_sided']:.2f}", fontsize=7.5)
ax[1].hist(rw, bins=30, color="0.8", edgecolor="0.4", linewidth=0.5)
ax[1].axvline(r, color="black", lw=1.2)
ax[1].axvline(np.percentile(rw, 5), color="black", lw=0.9, ls="--")
top = ax[1].get_ylim()[1]
ax[1].set_ylim(0, top * 1.22)
ax[1].text(r + 0.01, top * 1.12, "CDKN2A", fontsize=7.5)
ax[1].text(np.percentile(rw, 5), top * 1.12, "needed  \nto pass  ", ha="right", va="center", fontsize=7.5)
ax[1].set(xlabel="Partial r with tumor size", ylabel="Places in the genome (of 1,000)")
for i, l in enumerate("ab"):
    ax[i].text(-0.2, 1.07, l, transform=ax[i].transAxes, fontweight="bold", fontsize=10)
fig.tight_layout(w_pad=2)
for e in ("png", "pdf", "svg"):
    fig.savefig(t.OUT / f"integration_gbmatch.{e}", dpi=300)
