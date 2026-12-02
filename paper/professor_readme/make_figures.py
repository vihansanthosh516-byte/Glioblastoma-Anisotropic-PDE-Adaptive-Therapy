"""Charts for README. Numbers copied from the Dec 2026 research summary (locked-test records). Nothing recomputed."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = Path(__file__).resolve().parent / "figures"

# Fig 1: locked real-data tests
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
ax[0].bar(["SenMayo\nraw","SenMayo\nadjusted","OXPHOS\nraw","OXPHOS\nadjusted"],[0.0035,0.37,0.0024,0.67],color=["#2b6cb0","#a0aec0"]*2)
ax[0].axhline(0.05,ls="--",c="r"); ax[0].set_ylabel("p-value"); ax[0].set_title("A. Core vs edge (15 patients)")
ax[1].barh(["Gompertz (best)","VIG (mine)","Persistence"],[1.1190,1.1508,1.1538],color=["#38a169","#2b6cb0","#a0aec0"])
ax[1].set_xlim(1.1,1.16); ax[1].set_xlabel("MAE, log volume (lower = better)"); ax[1].set_title("B. Growth forecast (181 patients)")
ax[2].bar(["Training","External test"],[0.61,0.114],color=["#a0aec0","#2b6cb0"])
ax[2].axhline(0.25,ls="--",c="r",label="pass bar 0.25"); ax[2].legend(); ax[2].set_ylabel("Spearman rho"); ax[2].set_title("C. MRI -> biology link")
fig.tight_layout(); fig.savefig(OUT/"fig1_locked_tests.png",dpi=150)

# Fig 4: schedules vs treat-every-cycle
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
names=["Every cycle","Every 4th cycle","Raw-scan on/off","Filtered on/off"]
ax[0].bar(names,[588,181,555,608],color=["#a0aec0","#e53e3e","#dd6b20","#2b6cb0"]); ax[0].set_ylabel("Median days to progression"); ax[0].set_title("200 virtual patients (simulation)")
d=[-265,-59,3]; lo=[-299,-78,-3]; hi=[-231,-40,9]
ax[1].errorbar(names[1:],d,yerr=[[a-b for a,b in zip(d,lo)],[b-a for a,b in zip(d,hi)]],fmt="o",capsize=6)
ax[1].axhline(0,c="k",lw=0.8); ax[1].set_ylabel("Days vs every cycle (95% CI)"); ax[1].set_title("Paired difference")
for a in ax: a.tick_params(axis="x",rotation=15)
fig.tight_layout(); fig.savefig(OUT/"fig4_schedules.png",dpi=150)
