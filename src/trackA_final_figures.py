"""Track A final figures (journal style, 2027-01-02). Reads only saved result files; writes
output/trackA_figures/fig1-fig4 as 300-dpi PNG plus PDF/SVG. Captions live in the write-up, not in the images.
fig1 per-site CPTAC recall; fig2 locked tests vs pass marks; fig3 rivals on CPTAC; fig4 room map and MGMT dev."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/trackA_figures"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.linewidth": 0.8, "axes.edgecolor": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black", "xtick.direction": "out", "ytick.direction": "out",
                     "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 300, "savefig.bbox": "tight"})
DARK, MID, LIGHT = "black", "0.45", "0.75"
J = lambda p: json.loads((ROOT / p).read_text())


def lower(k, n):
    return float(beta.ppf(0.05, k, n - k + 1))


def ci95(k, n):
    return (float(beta.ppf(0.025, k, n - k + 1)) if k else 0.0, float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0)


def save(fig, name):
    for e in ("png", "pdf", "svg"):
        fig.savefig(OUT / f"{name}.{e}")
    plt.close(fig)


def panel(ax, letter, x=-0.02):
    ax.text(x, 1.02, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right", va="bottom")


# Figure 1: per-site recall on CPTAC (exact 95% CI)
A = J("output/trackA_pancan_test/aggregate.json")
order = ["lung squamous", "lung adeno", "head and neck", "skin melanoma", "pancreas", "stomach", "kidney"]
fig, ax = plt.subplots(figsize=(4.6, 2.9))
for i, k in enumerate(order):
    v = A["sites"][k]; y = len(order) - 1 - i; r = v["found"] / v["losses"]; lo, hi = ci95(v["found"], v["losses"])
    ax.barh(y, r, height=0.6, color=MID if v["evaluable"] else "white", edgecolor="black", lw=0.6, hatch=None if v["evaluable"] else "////")
    ax.errorbar(r, y, xerr=[[r - lo], [hi - r]], fmt="none", ecolor="black", elinewidth=0.8, capsize=2)
    ax.text(1.04, y, f'{v["found"]}/{v["losses"]}', va="center", fontsize=7)
    ax.text(1.2, y, f'{v["sent"]}/{v["n"]}', va="center", fontsize=7)
ax.text(1.04, len(order) - 0.35, "Found", fontsize=7, fontweight="bold"); ax.text(1.2, len(order) - 0.35, "Sent", fontsize=7, fontweight="bold")
ax.axvline(0.85, color="black", lw=0.8, ls="--")
ax.set_yticks(range(len(order))); ax.set_yticklabels([k.capitalize() for k in reversed(order)])
ax.set_xlim(0, 1.0); ax.set_ylim(-0.6, len(order) - 0.4); ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_xlabel("Recall of whole-gene CDKN2A deletion")
save(fig, "fig1_sites_cptac")

# Figure 2: the three locked tests
R = J("output/trackA_a23_confirmation/aggregate.json")["primary_operating"]
T = J("output/trackA_tcga_transfer/aggregate.json")["primary_operating"]
P = J("output/trackA_pancan_test/aggregate.json")["primary_operating"]
tests = [("A23-R  CPTAC brain tumours\n(GBM-trained model)", R["true_positive"], R["events"], R["referrals"], R["n"], 0.70, "PASS"),
         ("A23-T  TCGA brain tumours\n(same frozen model)", T["true_positive"], T["events"], T["referrals"], T["n"], 0.70, "FAIL"),
         ("A23-P  CPTAC other cancers\n(three-gene rule, TCGA-trained)", P["found"], P["losses"], P["sent"], P["n"], 0.80, "PASS")]
fig, ax = plt.subplots(figsize=(4.6, 2.2))
for i, (name, k, n, s_, N, lbmark, verdict) in enumerate(tests):
    y = len(tests) - 1 - i; r = k / n; lb = lower(k, n)
    ax.errorbar(r, y, xerr=[[r - lb], [0]], fmt="o" if verdict == "PASS" else "o", ms=5, mfc="black" if verdict == "PASS" else "white",
                mec="black", ecolor="black", elinewidth=0.8, capsize=2)
    ax.plot([lbmark] * 2, [y - 0.25, y + 0.25], color="black", lw=0.8, ls=":")
    ax.text(1.005, y, f"{k}/{n}   {s_}/{N}   {verdict.lower()}", va="center", fontsize=7)
ax.text(1.005, 2.55, "Found   Sent   Result", fontsize=7, fontweight="bold")
ax.axvline(0.85, color="black", lw=0.8, ls="--")
ax.set_yticks(range(len(tests))); ax.set_yticklabels(["CPTAC GBM", "TCGA GBM", "CPTAC non-brain"][::-1])
ax.set_xlim(0.6, 1.0); ax.set_ylim(-0.5, 2.5)
ax.set_xlabel("Recall (one-sided 95% lower bound)")
save(fig, "fig2_locked_tests")

# Figure 3: rivals on CPTAC, found vs sent
M = J("output/trackA_pancan_test/aggregate.json")["methods"]
pts = [("Three-gene, TCGA-trained (tested)", M["trio"]["fixed_cutoff"], True),
       ("CDKN2A alone, TCGA-trained", M["cdkn2a_alone"]["fixed_cutoff"], False),
       ("Three-gene, GBM cutoff", M["gbm_trio"]["fixed_cutoff"], False),
       ("CNAPE refit, GBM cutoff", M["gbm_cnape"]["fixed_cutoff"], False),
       ("A23 model, GBM cutoff", M["gbm_constrained"]["fixed_cutoff"], False),
       ("Elastic net, GBM cutoff", M["gbm_genome"]["fixed_cutoff"], False),
       ("Three-gene, label-free cutoff per site", M["trio"]["mix_per_site"], False)]
short = {"Three-gene, TCGA-trained (tested)": "Three-gene rule (tested)", "CDKN2A alone, TCGA-trained": "CDKN2A alone",
         "Three-gene, GBM cutoff": "Three-gene, GBM cutoff", "CNAPE refit, GBM cutoff": "CNAPE refit",
         "A23 model, GBM cutoff": "A23 model", "Elastic net, GBM cutoff": "Elastic net",
         "Three-gene, label-free cutoff per site": "Label-free cutoff"}
off = {"Three-gene rule (tested)": (-6, 0, "right"), "CDKN2A alone": (6, 0, "left"), "Three-gene, GBM cutoff": (6, 3, "left"),
       "CNAPE refit": (6, -5, "left"), "A23 model": (6, 0, "left"), "Elastic net": (6, 0, "left"),
       "Label-free cutoff": (6, 0, "left")}
fig, ax = plt.subplots(figsize=(4.6, 3.3))
ax.axhline(0.85, color="black", lw=0.8, ls="--"); ax.axvline(0.5, color="black", lw=0.8, ls=":")
for name, v, main in pts:
    x, y = v["sent_fraction"], v["recall"]; nm = short[name]
    ax.plot(x, y, "o", ms=6 if main else 5, mfc="black" if main else "white", mec="black", mew=0.8)
    dx, dy, ha = off[nm]
    ax.annotate(nm, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7, ha=ha, va="center")
ax.set_xlim(0, 0.7); ax.set_ylim(0, 1.05)
ax.set_xlabel("Fraction of tumours sent for DNA testing (n = 1,265)")
ax.set_ylabel("Recall (n = 126 deletions)")
save(fig, "fig3_rivals_cptac")

# Figure 4: why no new method
rows = list(csv.DictReader(open(ROOT / "output/trackA_room_map_2027-01-01/room.csv")))
keep = {("amp", "CDK4"), ("amp", "MDM2"), ("amp", "EGFR"), ("amp", "PDGFRA"), ("homdel", "CDKN2A"), ("homdel", "PTEN"),
        ("mut", "TP53"), ("mut_or_homdel", "RB1"), ("mut_or_homdel", "NF1"), ("mut_or_homdel", "PTEN"), ("mut", "PIK3CA")}
lab = {"amp": "amplification", "homdel": "deletion", "mut": "mutation", "mut_or_homdel": "mutation or deletion"}
sel = [(f'{r["gene"]} {lab[r["kind"]]} ({r["pos"]})', max(float(r["auc_cognate_rna"]), 1 - float(r["auc_cognate_rna"])), r["kind"])
       for r in rows if (r["kind"], r["gene"]) in keep]
sel.sort(key=lambda t: t[1])
tc, cg = J("output/trackA_mgmt_tcga_dev.json")["results"], J("output/trackC_mgmt_rna_dev/dev_cv.json")["results"]
meth = [("MGMT RNA alone", "B1_mgmt"), ("Ten-gene signature", "B2_zhang10"), ("Elastic net", "B3_enet"),
        ("MGMT + purity", "B4_mgmt_purity"), ("MGMT + cell markers", "B5_mgmt_compartments"), ("New normal-cell model", "M1_residual")]
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.1, 1], "wspace": 0.9})
for i, (name, v, kind) in enumerate(sel):
    a.barh(i, v - 0.5, left=0.5, height=0.6, color=MID if kind in ("amp", "homdel") else "white", edgecolor="black", lw=0.6)
a.set_yticks(range(len(sel))); a.set_yticklabels([s_[0] for s_ in sel], fontsize=7); a.set_xlim(0.5, 1.0)
a.set_xlabel("AUC, cognate-gene RNA"); panel(a, "a", -0.72)
y = list(range(len(meth)))
b.barh([i + 0.2 for i in y], [tc[k]["mean_auc"] for _, k in meth], height=0.38, color=MID, edgecolor="black", lw=0.6, label="TCGA (n = 156)")
b.barh([i - 0.2 for i in y], [cg[k]["mean_auc"] for _, k in meth], height=0.38, color="white", edgecolor="black", lw=0.6, label="CGGA (n = 199)")
b.set_yticks(y); b.set_yticklabels([m for m, _ in meth], fontsize=7); b.set_xlim(0.4, 1.0)
b.axvline(0.5, color="black", lw=0.8, ls=":")
b.set_xlabel("Cross-validated AUC, MGMT methylation"); panel(b, "b", -0.62)
b.legend(fontsize=7, loc="lower right", bbox_to_anchor=(1.02, 1.0), ncol=2, handlelength=1.2)
save(fig, "fig4_why_no_new_method")
print("ok")

# Figure 5: patient flow for the A23-P test (manifest flow + aggregate counts)
F = J("output/trackA_pancan_manifest.json")["flow"]; G = J("output/trackA_pancan_test/aggregate.json")
s1 = F["same_primary_sample"]; s2 = s1 - F["excluded_brain_spent_family"] - F["excluded_more_than_one_file"]
pts = F["eligible"] + F["excluded_patient_with_several_distinct_pairs"] + F["excluded_file_shared_across_patients"]
assert F["eligible"] == G["listed"]
mixed = G["listed"] - G["evaluable"]
main = [f"{s1:,} CPTAC primary samples\nwith matched RNA and DNA files",
        f"{s2:,} samples from {pts:,} patients",
        f"{F['eligible']:,} patients listed (frozen)",
        f"{G['evaluable']:,} evaluable patients",
        f"{G['losses']:,} whole-gene losses   |   {G['kept']:,} kept"]
side = [f"Excluded: brain, {F['excluded_brain_spent_family']}; more than one file, {F['excluded_more_than_one_file']}",
        f"Excluded: several distinct file pairs, {F['excluded_patient_with_several_distinct_pairs']};\nfile shared across patients, {F['excluded_file_shared_across_patients']}",
        f"Excluded: mixed DNA call, {mixed}", None]
fig, ax = plt.subplots(figsize=(5.2, 4.2)); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
ys = [9.2, 7.0, 4.8, 2.6, 0.8]
for y, t in zip(ys, main):
    ax.text(3.0, y, t, ha="center", va="center", fontsize=7.5, bbox=dict(boxstyle="square,pad=0.45", fc="white", ec="black", lw=0.8))
for i in range(len(ys) - 1):
    ax.annotate("", (3.0, ys[i + 1] + 0.45), (3.0, ys[i] - 0.45), arrowprops=dict(arrowstyle="-|>", lw=0.8, color="black"))
    if side[i]:
        ym = (ys[i] + ys[i + 1]) / 2
        ax.plot([3.0, 5.6], [ym, ym], color="black", lw=0.8)
        ax.text(5.7, ym, side[i], ha="left", va="center", fontsize=7, bbox=dict(boxstyle="square,pad=0.4", fc="white", ec="black", lw=0.8))
save(fig, "fig5_patient_flow")
print("ok5")
