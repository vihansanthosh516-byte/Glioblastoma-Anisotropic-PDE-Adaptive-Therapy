"""Track C final figures (journal style, 2027-01-02). SIMULATION. Reads only the saved results of the three locked
tests (231, 234, 236); runs no simulation. Writes output/trackC_figures/fig1-fig4 as 300-dpi PNG plus PDF/SVG.
Captions live in the write-up (paper/trackc_writeup_2026-12-26.md), not in the images.
fig1 lead over each rival and the three locked tests; fig2 spread across worlds; fig3 cost check; fig4 courses vs time."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t as tdist

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/trackC_figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.linewidth": 0.8, "axes.edgecolor": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black", "xtick.direction": "out", "ytick.direction": "out",
                     "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "trackC",
                     "savefig.dpi": 300, "savefig.bbox": "tight"})
MID = "0.45"
NAME = {"robust": "Robust GRU-PPO", "history": "GRU-PPO", "partial": "Partial-cycle PPO", "gallagher": "Gallagher actor-critic",
        "ppo": "PPO", "pomcp": "Tree search (POMCP)", "best_rule": "Best scan rule", "best_fixed": "Best fixed schedule",
        "houy": "Houy algorithm H", "zade": "Zade Q-learning"}
FILES = {"231": "trackc_published_rivals_test_2026-12-22", "234": "trackc_tmz_rivals_test_2026-12-23",
         "236": "trackc_large_rivals_test_2026-12-26"}
D = {k: json.loads((ROOT / "output" / v / "results.json").read_text(encoding="utf-8")) for k, v in FILES.items()}


def leads(test, rival, cost="5"):
    return np.array([w["diff"][cost][rival] for w in D[test]["worlds"]])


def stat(x, n_rivals):
    """Mean, 95% CI half-width, one-sided Bonferroni lower bound (0.025 / rivals), as in the locked rule."""
    se = x.std(ddof=1) / np.sqrt(len(x))
    return x.mean(), tdist.ppf(0.975, len(x) - 1) * se, x.mean() - tdist.ppf(1 - 0.025 / n_rivals, len(x) - 1) * se


# The recount must reproduce every stored verdict before anything is drawn.
for k, d in D.items():
    riv = d["verdicts"]["rivals"]
    for r, v in riv.items():
        m, h, lo = stat(leads(k, r), len(riv))
        assert np.allclose([m, m - h, m + h, lo], [v["mean"], *v["ci95"], v["bonferroni_lo"]], atol=1e-9), (k, r)
        assert (lo > 0) == v["pass"], (k, r)
RIV = sorted(D["236"]["verdicts"]["rivals"], key=lambda r: leads("236", r).mean())
N = len(D["236"]["worlds"])
YLAB = [NAME[r] for r in RIV]


def save(fig, name):
    for e in ("png", "pdf", "svg"):
        meta = {"pdf": {"CreationDate": None}, "svg": {"Date": None}}.get(e)
        fig.savefig(OUT / f"{name}.{e}", metadata=meta)
    plt.close(fig)


def panel(ax, letter, x):
    ax.text(x, 1.03, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right", va="bottom")


# Figure 1: lead over each rival (test 236), and the closest rival in each locked test
fig, (a, b) = plt.subplots(2, 1, figsize=(4.6, 4.9), gridspec_kw={"height_ratios": [10, 3.4], "hspace": 0.42})
for i, r in enumerate(RIV):
    y, x = len(RIV) - 1 - i, leads("236", r)
    m, h, _ = stat(x, len(RIV))
    a.errorbar(m, y, xerr=h, fmt="o", ms=4.5, mfc="black", mec="black", ecolor="black", elinewidth=0.8, capsize=2)
    a.plot(np.median(x), y, "D", ms=3.6, mfc="white", mec="black", mew=0.8, zorder=4)
    a.text(17.0, y, f"{m:.2f}", va="center", ha="right", fontsize=7)
    a.text(19.4, y, f"{(x > 0).sum()}/{N}", va="center", ha="right", fontsize=7)
a.text(17.0, len(RIV) - 0.3, "Mean", fontsize=7, fontweight="bold", ha="right")
a.text(19.4, len(RIV) - 0.3, "Worlds", fontsize=7, fontweight="bold", ha="right")
a.axvline(0, color="black", lw=0.8, ls="--")
a.set_yticks(range(len(RIV))); a.set_yticklabels(YLAB[::-1]); a.set_xlim(-0.5, 15.2); a.set_ylim(-0.6, len(RIV) - 0.4)
a.set_xticks([0, 2, 4, 6, 8, 10, 12, 14])
a.set_xlabel("Lead of our controller (simulated days)")
a.plot([], [], "o", ms=4.5, mfc="black", mec="black", label="Mean (95% CI)")
a.plot([], [], "D", ms=3.6, mfc="white", mec="black", mew=0.8, label="Median world")
a.legend(loc="upper right", fontsize=7, handletextpad=0.3, borderaxespad=0.2)
for i, k in enumerate(D):
    riv = D[k]["verdicts"]["rivals"]
    r = min(riv, key=lambda q: riv[q]["bonferroni_lo"])
    v, y = riv[r], 2 - i
    ok = D[k]["verdicts"]["PRIMARY_pass_all"]
    b.errorbar(v["mean"], y, xerr=[[v["mean"] - v["bonferroni_lo"]], [0]], fmt="o", ms=4.5, mfc="black" if ok else "white",
               mec="black", ecolor="black", elinewidth=0.8, capsize=2)
    b.text(1.06, y, f"{NAME[r]}", va="center", fontsize=7)
    b.text(1.5, y, "pass" if ok else "fail", va="center", fontsize=7)
b.text(1.06, 2.62, "Closest rival", fontsize=7, fontweight="bold"); b.text(1.5, 2.62, "Result", fontsize=7, fontweight="bold")
b.axvline(0, color="black", lw=0.8, ls="--")
b.set_yticks(range(3)); b.set_yticklabels([f"Test {i + 1} ({len(D[k]['worlds'])} worlds)" for i, k in enumerate(D)][::-1])
b.set_xlim(-0.1, 1.0); b.set_ylim(-0.5, 2.5); b.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
b.set_xlabel("Mean lead (simulated days; bar, adjusted lower bound)")
panel(a, "a", -0.3); panel(b, "b", -0.3)
save(fig, "fig1_lead_over_rivals")

# Figure 2: every world, every rival
fig, ax = plt.subplots(figsize=(4.6, 3.6))
rng = np.random.default_rng(0)  # vertical jitter of the dots only
for i, r in enumerate(RIV):
    y, x = len(RIV) - 1 - i, leads("236", r)
    ax.plot(x, y + rng.uniform(-0.24, 0.24, len(x)), "o", ms=1.9, mfc=MID, mec="none", alpha=0.6, zorder=1)
    ax.boxplot(x, positions=[y], orientation="horizontal", widths=0.56, showfliers=False, whis=(5, 95), zorder=3, patch_artist=True,
               boxprops={"lw": 0.8, "facecolor": "none"}, medianprops={"color": "black", "lw": 1.4},
               whiskerprops={"lw": 0.8}, capprops={"lw": 0.8})
ax.axvline(0, color="black", lw=0.8, ls="--")
ax.set_yticks(range(len(RIV))); ax.set_yticklabels(YLAB[::-1]); ax.set_ylim(-0.6, len(RIV) - 0.4)
ax.set_xlabel(f"Lead of our controller in each world (simulated days, n = {N} worlds)")
save(fig, "fig2_spread_across_worlds")

# Figure 3: lead against the assumed cost of a course
COST = ["0", "2", "5", "10"]
fig, axs = plt.subplots(1, 4, figsize=(6.6, 2.1), sharey=True, gridspec_kw={"wspace": 0.15})
for ax, r in zip(axs, ["robust", "history", "gallagher", "pomcp"]):
    s = [stat(leads("236", r, c), len(RIV)) for c in COST]
    xs = [int(c) for c in COST]
    ax.plot(xs, [v[0] for v in s], "-", color="black", lw=0.8)
    for x, (m, _, lo) in zip(xs, s):
        ax.errorbar(x, m, yerr=[[m - lo], [0]], fmt="o", ms=4.5, mfc="black" if lo > 0 else "white", mec="black",
                    ecolor="black", elinewidth=0.8, capsize=2)
    ax.axhline(0, color="black", lw=0.8, ls="--")
    ax.set_xticks(xs); ax.set_xlim(-1, 11); ax.set_title(NAME[r], fontsize=8)
axs[0].set_ylabel("Mean lead (simulated days)")
fig.supxlabel("Assumed cost of one treatment course (days)", fontsize=8, y=-0.1)
save(fig, "fig3_cost_check")

# Figure 4: courses given against time to modelled progression
W = D["236"]["worlds"]
ARMS = ["ours"] + [r for r in RIV if "courses" in W[0]["arms"][r]]
P = {r: (np.mean([w["arms"][r]["courses"] for w in W]), np.mean([w["arms"][r]["rano"] for w in W])) for r in ARMS}
LAB = {"ours": ("Our controller", 0, 8, "center"), "robust": ("", 0, 0, "left"), "history": ("", 0, 0, "left"),
       "partial": ("", 0, 0, "left"), "gallagher": ("", 0, -9, "center"), "ppo": ("", 6, -4, "left"),
       "best_rule": ("", 7, 4, "left"), "best_fixed": ("", 7, 0, "left"), "houy": ("", 7, -2, "left"), "zade": ("", 0, 8, "center")}
LAB["robust"] = ("", -6, 0, "right"); LAB["history"] = ("", -6, -3, "right"); LAB["partial"] = ("", 6, 4, "left")
fig, ax = plt.subplots(figsize=(4.6, 3.3))
for r, (x, y) in P.items():
    txt, dx, dy, ha = LAB[r]
    ax.plot(x, y, "o", ms=6 if r == "ours" else 5, mfc="black" if r == "ours" else "white", mec="black", mew=0.8)
    ax.annotate(txt or NAME[r], (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7, ha=ha, va="center")
ax.set_xlim(3, 7.3); ax.set_ylim(258, 270)
ax.set_xlabel("Mean treatment courses per simulated patient")
ax.set_ylabel("Mean time to modelled progression (days)")
save(fig, "fig4_courses_vs_time")
print("wrote", sorted(p.name for p in OUT.iterdir()))
