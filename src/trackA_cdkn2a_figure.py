"""Create the A23-R archive and benchmark figure solely from verified counts."""
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle, Rectangle

from trackA_cdkn2a_workload import OUT, build, check


def draw():
    results = json.loads((OUT / "trackA_a23_confirmation/aggregate.json").read_text())
    work = json.loads((OUT / "trackA_a23_workload.json").read_text())
    check(work == build(), "Rebuild workload audit before plotting")
    op = results["primary_operating"]
    n, k, correct = op["n"], op["events"], op["true_positive"]
    top, later = work["priority"], work["deferred"]
    check(results["primary"] == "constrained" and results["primary_pass"] and not results["full_pass"],
          "Figure prose is specific to the registered A23-R result")
    check(op["missed"] == 1 and work["guarded_primary_minus_other"]["genome"]["change_in_hits"] == 0
          and work["guarded_primary_minus_other"]["genome"]["shared_hits"] == correct-1,
          "Misses must be distinct for this caption")
    low, high = op["recall_ci95"]
    ink, muted, line = "#102B42", "#455F72", "#C9D6DE"
    teal, tint, copper = "#00695E", "#E2F3EF", "#A33F10"
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.unicode_minus": True})
    fig = plt.figure(figsize=(12, 8.8), dpi=100, facecolor="white")
    a = fig.add_axes((0, 0, 1, 1), xlim=(0, 1200), ylim=(880, 0))
    a.axis("off")
    def label(x, y, text, size=12.2, color=ink, bold=False, align="left"):
        return a.text(x, y, text, ha=align, va="center", fontsize=size, color=color,
                      fontweight="bold" if bold else "normal")
    def rule(y):
        a.plot([52, 1148], [y, y], lw=.9, c=line, zorder=0)
    def mark(x, y, first):
        a.add_patch(Circle((x, y), 6.4, edgecolor=teal if first else copper,
                           facecolor=teal if first else "white", lw=1.5))
    label(52, 37, "TRACK A    /    CDKN2A     •     CPTAC GLIOBLASTOMA     /     HELD-OUT COHORT", 10.3, teal, True)
    label(52, 85, f"Bulk RNA prioritized {correct} of {k} whole-gene losses", 26.3, ink, True)
    label(52, 129, f"Recall was {op['recall']:.1%} (95% CI {low:.1%}–{high:.1%}). The rule prioritized {top['total']} of "
          f"{work['all_usable']} specimens and deferred {later['total']}, including one loss.", 12.55)
    rule(164)
    label(52, 201, "DNA confirmation", 15.1, ink, True)
    mark(554, 201, True)
    label(571, 201, "Test first", 11.8, teal, True)
    mark(698, 201, False)
    label(715, 201, "Defer", 11.8, copper, True)
    label(980, 201, "Test first", 11.4, muted, True, "center")
    label(1103, 201, "Defer", 11.4, muted, True, "center")
    for i, (key, name) in enumerate([("zero","Zero copies throughout"), ("negative","≥1 copy throughout"),
                                      ("mixed","Mixed across gene")]):
        y = 249 + i*46
        label(52, y, name, 12.2, ink, i == 0)
        for j in range(top[key] + later[key]):
            mark(302 + j*19.4, y, j < top[key])
        label(980, y, str(top[key]), 13.6, teal, True, "center")
        label(1103, y, str(later[key]), 13.6, copper, True, "center")
    label(52, 383, f"Each dot represents one specimen. The {top['mixed']+later['mixed']} mixed calls count toward workload "
          "and are excluded from accuracy estimates.", 11.35, muted)
    rule(413)
    label(52, 451, f"Results on {n} specimens with unambiguous DNA calls", 15.1, ink, True)
    label(52, 487, f"At the same budget of {op['referrals']} tests, random ordering would find "
          f"{op['expected_random_hits']:.1f} losses on average. RNA found {correct}.", 12.15)
    cols = [65, 496, 722, 919, 1079]
    for x, v in zip(cols, ["RNA rule", "Test first", "Losses found", "Missed", "Brier score"]):
        label(x, 536, v, 11.5, muted, True, "left" if x == 65 else "center")
    rows = [(results["primary"], "Frozen flank + context rule"), ("single", "CDKN2A alone"),
            ("cnape", "CNAPE"), ("genome", "Genome-wide elastic net")]
    for i, (key, title) in enumerate(rows):
        y = 579 + 41*i
        row = results["methods"][key]
        data = row["guarded"]
        if not i:
            a.add_patch(Rectangle((52, y-20), 1096, 40, facecolor=tint, edgecolor="none"))
        vs = [title, f"{data['referrals']} / {n}", f"{data['true_positive']} / {k}",
              str(data["missed"]), f"{row['brier']:.3f}"]
        for x, v in zip(cols, vs):
            label(x, y, v, 12, teal if not i else ink, not i, "left" if x == 65 else "center")
    rule(728)
    label(52, 757, "Thresholds came from discovery. Lower Brier scores indicate more accurate probabilities.", 11.6, muted)
    label(52, 792, "The genome-wide model missed a different loss. The benefit of flank and tissue features remains unproven.", 11.45, ink, True)
    label(52, 837, "Archive research only   •   Same-specimen GDC AscatNGS   •   Sources in output/trackA_a23_confirmation/aggregate.json and trackA_a23_workload.json", 9.15, muted)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for text in a.texts:
        b = text.get_window_extent(renderer)
        check(b.x0 >= 36 and b.x1 <= 1164 and b.y0 >= 12 and b.y1 <= 868,
              "Text outside plot margins: " + text.get_text())
    fig.savefig(OUT / "trackA_a23_triage.png", dpi=200, metadata={"Title": "A23-R archive triage"})
    fig.savefig(OUT / "trackA_a23_triage.pdf", metadata={"Title": "A23-R archive triage",
                                                        "CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    draw()
