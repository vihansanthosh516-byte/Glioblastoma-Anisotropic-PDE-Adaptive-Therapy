"""Track A A23-P figure: losses found per CPTAC site by the frozen three-gene rule (counts from aggregate.json)."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
A = json.loads((ROOT / "output/trackA_pancan_test/aggregate.json").read_text())
BLUE, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e6e6e6"
order = ["lung squamous", "lung adeno", "head and neck", "skin melanoma", "pancreas", "stomach", "kidney"]
rows = [(k, A["sites"][k]) for k in order]
p = A["primary_operating"]
fig, ax = plt.subplots(figsize=(7.5, 4.2), dpi=200)
for i, (k, v) in enumerate(rows):
    r = v["found"] / v["losses"]
    y = len(rows) - 1 - i
    ax.add_patch(FancyBboxPatch((0, y - 0.3), r, 0.6, boxstyle="round,pad=0,rounding_size=0.02",
                                fc=BLUE if v["evaluable"] else "none", ec=BLUE, lw=1.5, hatch=None if v["evaluable"] else "////"))
    ax.text(r + 0.015, y, f'{v["found"]}/{v["losses"]} found, {v["sent"]}/{v["n"]} sent', va="center", fontsize=8, color=INK, zorder=3, bbox=dict(fc="white", ec="none", pad=1.5))
ax.axvline(0.85, color=INK2, lw=1, ls="--", zorder=1)
ax.text(0.86, len(rows) - 0.35, "0.85 pass mark", fontsize=7.5, color=INK2, ha="left")
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([k.capitalize() for k, _ in reversed(rows)], fontsize=8.5, color=INK)
ax.set_xlim(0, 1.45); ax.set_ylim(-0.6, len(rows) - 0.1)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.tick_params(axis="x", labelsize=8, colors=INK2)
ax.set_xlabel("Share of whole-gene CDKN2A losses found", fontsize=8.5, color=INK2)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(GRID)
ax.tick_params(axis="y", length=0)
ax.set_title(f'Frozen three-gene RNA rule on CPTAC: {p["found"]}/{p["losses"]} losses found, '
             f'{p["sent"]}/{p["n"]} tumours sent ({p["sent_fraction"]:.0%})', fontsize=9.5, color=INK, loc="left")
fig.text(0.01, 0.01, "Hatched: too few losses for a site reading (set before the run). Uterus: 0 losses, 8/226 sent. "
         "One locked run, 2026-12-31. Not a new method.", fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.04, 1, 1))
out = ROOT / "output/trackA_pancan_test_figure.png"
fig.savefig(out, dpi=300)
d = ROOT / "output/trackA_figures"; d.mkdir(exist_ok=True)
for e in ("png", "pdf", "svg"):
    fig.savefig(d / ("fig1_sites_cptac." + e), dpi=300)
print(out)
