"""Track A final figures (2027-01-02). Reads only saved result files; writes PNGs under output/trackA_figures/.
fig2 locked tests vs pass marks; fig3 rivals on CPTAC; fig4 why no new method (room map, MGMT dev)."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/trackA_figures"; OUT.mkdir(exist_ok=True)
BLUE, ORANGE, INK, INK2, GRID, GREY = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6", "#9c9c9c"
J = lambda p: json.loads((ROOT / p).read_text())


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)


def lower(k, n):
    return float(beta.ppf(0.05, k, n - k + 1))


# Figure 2: the three locked tests
R = J("output/trackA_a23_confirmation/aggregate.json")["primary_operating"]
T = J("output/trackA_tcga_transfer/aggregate.json")["primary_operating"]
P = J("output/trackA_pancan_test/aggregate.json")["primary_operating"]
tests = [("A23-R  CPTAC brain tumours\n(GBM-trained model)", R["true_positive"], R["events"], R["referrals"], R["n"], 0.70, "PASS"),
         ("A23-T  TCGA brain tumours\n(same frozen model)", T["true_positive"], T["events"], T["referrals"], T["n"], 0.70, "FAIL"),
         ("A23-P  CPTAC other cancers\n(three-gene rule, TCGA-trained)", P["found"], P["losses"], P["sent"], P["n"], 0.80, "PASS")]
fig, ax = plt.subplots(figsize=(7.5, 3.6), dpi=200)
for i, (name, k, n, s, N, lbmark, verdict) in enumerate(tests):
    y = len(tests) - 1 - i; r = k / n; lb = lower(k, n)
    ax.plot([lb, r], [y, y], color=BLUE, lw=2, solid_capstyle="round", zorder=2)
    ax.scatter([r], [y], s=60, color=BLUE, zorder=3, edgecolor="white", linewidth=1.5)
    ax.plot([lbmark, lbmark], [y - 0.28, y + 0.28], color=INK2, lw=1, ls=":", zorder=1)
    ax.text(1.005, y, f"{verdict}: {k}/{n} found, {s}/{N} sent ({s/N:.0%})", va="center", fontsize=8, color=INK)
ax.axvline(0.85, color=INK2, lw=1, ls="--", zorder=1)
ax.text(0.853, 2.45, "recall mark 0.85", fontsize=7.5, color=INK2)
ax.set_yticks(range(len(tests))); ax.set_yticklabels([t[0] for t in reversed(tests)], fontsize=8, color=INK)
ax.set_xlim(0.6, 1.0); ax.set_ylim(-0.5, 2.7); style(ax); ax.tick_params(axis="y", length=0)
ax.set_xlabel("Share of whole-gene CDKN2A losses found (dot) and one-sided 95% lower bound (line end)", fontsize=8, color=INK2)
ax.set_title("Three locked one-time tests of RNA triage for CDKN2A loss", fontsize=9.5, color=INK, loc="left")
fig.text(0.01, 0.01, "Dotted tick: lower-bound mark for that test (0.70 for A23-R/T, 0.80 for A23-P). "
         "A23-T failed on recall only.", fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.04, 0.76, 1)); [fig.savefig(OUT / ("fig2_locked_tests." + e), dpi=300) for e in ("png", "pdf", "svg")]; plt.close(fig)

# Figure 3: rivals on CPTAC, found vs sent
M = J("output/trackA_pancan_test/aggregate.json")["methods"]
pts = [("Three-gene, TCGA-trained (tested)", M["trio"]["fixed_cutoff"], True),
       ("CDKN2A alone, TCGA-trained", M["cdkn2a_alone"]["fixed_cutoff"], False),
       ("Three-gene, GBM cutoff", M["gbm_trio"]["fixed_cutoff"], False),
       ("CNAPE refit, GBM cutoff", M["gbm_cnape"]["fixed_cutoff"], False),
       ("A23 model, GBM cutoff", M["gbm_constrained"]["fixed_cutoff"], False),
       ("Elastic net, GBM cutoff", M["gbm_genome"]["fixed_cutoff"], False),
       ("Three-gene, label-free cutoff per site", M["trio"]["mix_per_site"], False)]
off = {"CDKN2A alone, TCGA-trained": (8, -10), "Three-gene, label-free cutoff per site": (-8, 11),
       "A23 model, GBM cutoff": (8, -4), "Three-gene, GBM cutoff": (8, 2), "CNAPE refit, GBM cutoff": (8, -8),
       "Elastic net, GBM cutoff": (8, 0), "Three-gene, TCGA-trained (tested)": (-8, 11)}
fig, ax = plt.subplots(figsize=(7.5, 4.4), dpi=200)
ax.axhline(0.85, color=INK2, lw=1, ls="--", zorder=1); ax.axvline(0.5, color=INK2, lw=1, ls=":", zorder=1)
ax.text(0.505, 0.02, "send at most 50%", fontsize=7.5, color=INK2); ax.text(0.56, 0.865, "find at least 85%", fontsize=7.5, color=INK2)
for name, v, main in pts:
    x, y = v["sent_fraction"], v["recall"]
    ax.scatter([x], [y], s=70 if main else 45, color=BLUE if main else GREY, edgecolor="white", linewidth=1.5, zorder=3)
    dx, dy = off[name]
    ax.annotate(f'{name}: {v["found"]}/{v["losses"]}, sent {v["sent"]}', (x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=7.5, color=INK, ha="right" if dx < 0 else "left", va="center", zorder=4, bbox=dict(fc="white", ec="none", pad=1))
ax.set_xlim(0, 0.75); ax.set_ylim(0, 1.1); style(ax); ax.grid(axis="y", color=GRID, lw=0.6)
ax.set_xlabel("Share of 1,265 CPTAC tumours sent for DNA testing first", fontsize=8.5, color=INK2)
ax.set_ylabel("Share of 126 losses found", fontsize=8.5, color=INK2)
ax.set_title("Same tumours, different rules (descriptive; no superiority test was locked)", fontsize=9.5, color=INK, loc="left")
fig.text(0.01, 0.01, "Top-left is best. RCANE has no fixed cutoff and is not shown (same-site AUC 0.853 vs 0.954 for the tested rule).",
         fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.04, 1, 1)); [fig.savefig(OUT / ("fig3_rivals_cptac." + e), dpi=300) for e in ("png", "pdf", "svg")]; plt.close(fig)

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
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.4), dpi=200, gridspec_kw={"width_ratios": [1.1, 1]})
for i, (name, v, kind) in enumerate(sel):
    a.barh(i, v - 0.5, left=0.5, height=0.6, color=BLUE if kind in ("amp", "homdel") else GREY)
    a.text(v + 0.005, i, f"{v:.2f}", va="center", fontsize=7.5, color=INK)
a.set_yticks(range(len(sel))); a.set_yticklabels([s[0] for s in sel], fontsize=7.5, color=INK); a.set_xlim(0.5, 1.04)
style(a); a.tick_params(axis="y", length=0)
a.set_xlabel("AUC of that gene's own RNA (0.5 = chance)", fontsize=8, color=INK2)
a.set_title("A. TCGA GBM, 172 tumours: copy number is already easy (blue);\nmutations leave little RNA signal (grey)", fontsize=8.5, color=INK, loc="left")
y = range(len(meth))
b.barh([i + 0.2 for i in y], [tc[k]["mean_auc"] for _, k in meth], height=0.38, color=BLUE, label="TCGA, 156 (array labels)")
b.barh([i - 0.2 for i in y], [cg[k]["mean_auc"] for _, k in meth], height=0.38, color=ORANGE, label="CGGA, 199 (pyrosequencing)")
for i, (_, k) in enumerate(meth):
    b.text(tc[k]["mean_auc"] + 0.005, i + 0.2, f'{tc[k]["mean_auc"]:.2f}', va="center", fontsize=7, color=INK)
    b.text(cg[k]["mean_auc"] + 0.005, i - 0.2, f'{cg[k]["mean_auc"]:.2f}', va="center", fontsize=7, color=INK)
b.set_yticks(list(y)); b.set_yticklabels([m for m, _ in meth], fontsize=7.5, color=INK); b.set_xlim(0.4, 1.02)
b.axvline(0.5, color=INK2, lw=1, ls=":"); style(b); b.tick_params(axis="y", length=0)
b.set_xlabel("Cross-validated AUC for MGMT methylation", fontsize=8, color=INK2)
b.set_title("B. MGMT from RNA, development only: the new model\ndid not beat the best simple method by 0.05", fontsize=8.5, color=INK, loc="left")
b.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
fig.text(0.01, 0.01, "Both panels use development data only (TCGA is spent; CGGA 693 batch). Sealed sets (CPTAC GBM for MGMT, CGGA 325) were not opened. "
         "Panel A: AUC shown as the stronger direction.", fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.05, 1, 1)); [fig.savefig(OUT / ("fig4_why_no_new_method." + e), dpi=300) for e in ("png", "pdf", "svg")]; plt.close(fig)
print("ok")
