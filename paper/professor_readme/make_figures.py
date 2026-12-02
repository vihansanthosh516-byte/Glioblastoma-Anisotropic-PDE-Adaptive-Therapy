"""Per-track README charts. Numbers copied from the Dec 2026 research summary (locked-test records and Dec 1 runs). Nothing recomputed."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = Path(__file__).resolve().parent / "figures"
G, B, R, GR, O = "#a0aec0", "#2b6cb0", "#e53e3e", "#38a169", "#dd6b20"
def save(fig, name): fig.tight_layout(); fig.savefig(OUT/name, dpi=150); plt.close(fig)

# Track A
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
ax[0].bar(["SenMayo\nraw","SenMayo\nadjusted","OXPHOS\nraw","OXPHOS\nadjusted"],[0.0035,0.37,0.0024,0.67],color=[B,G,B,G])
ax[0].axhline(0.05,ls="--",c=R,label="p = 0.05"); ax[0].legend(); ax[0].set_ylabel("p-value"); ax[0].set_title("A1. Core vs edge (15 patients)")
ax[1].bar(["Needed","Got"],[5,4],color=[G,B]); ax[1].set_ylim(0,6); ax[1].set_ylabel("Donors won (of 6)"); ax[1].set_title("A2. Core-vs-periphery classifier")
ax[2].errorbar([0],[-0.102],yerr=[[0.225],[0.230]],fmt="o",capsize=8,c=B); ax[2].axhline(0,c="k",lw=.8)
ax[2].set_xticks([0]); ax[2].set_xticklabels(["TMZ score vs\nmeasured response"]); ax[2].set_ylabel("Spearman rho (95% CI)"); ax[2].set_title("A3. TMZ score (83 cell lines)")
save(fig, "trackA.png")

# Track B
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
ax[0].barh(["Gompertz (best)","VIG (mine)","Persistence"],[1.1190,1.1508,1.1538],color=[GR,B,G])
ax[0].set_xlim(1.1,1.16); ax[0].set_xlabel("MAE, log volume (lower = better)"); ax[0].set_title("B1. Growth forecast (181 patients)")
x=["Isotropic a","Isotropic b","Aniso r=1","Aniso r=10"]
ax[1].bar(x,[1.03,1.09,3.13,3.79],color=[G,G,B,B]); ax[1].set_ylabel("Elongation"); ax[1].set_title("B2. PDE simulation: shape (volume 5.8-6.4 mL in all)")
save(fig, "trackB.png")

# Track C (now uses Figure 4 from the Google Doc)
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
names=["Every cycle","Every 4th","Raw-scan on/off","Filtered on/off"]
ax[0].bar(names,[588,181,555,608],color=[G,R,O,B]); ax[0].set_ylabel("Median days to progression"); ax[0].set_title("C1. 200 virtual patients (simulation)")
d=[-265,-59,3]; lo=[-299,-78,-3]; hi=[-231,-40,9]
ax[1].errorbar(names[1:],d,yerr=[[a-b for a,b in zip(d,lo)],[b-a for a,b in zip(d,hi)]],fmt="o",capsize=6,c=B)
ax[1].axhline(0,c="k",lw=.8); ax[1].set_ylabel("Days vs every cycle (95% CI)"); ax[1].set_title("C2. Paired difference")
for a in ax: a.tick_params(axis="x",rotation=15)
save(fig, "trackC.png")

# Integration
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].bar(["Training","External test"],[0.61,0.114],color=[G,B]); ax[0].axhline(0.25,ls="--",c=R,label="pass bar 0.25"); ax[0].legend()
ax[0].set_ylabel("Spearman rho"); ax[0].set_title("I1. MRI -> mesenchymal state")
ax[1].bar(["a: genes -> TMZ","b: MRI -> biology"],[0.081+0.279,0.343+0.127],bottom=[-0.279,-0.127],color=[B,O],alpha=.6)
ax[1].scatter([0,1],[-0.102,0.114],c="k",zorder=3,label="measured"); ax[1].axhline(0,c="k",lw=.8); ax[1].legend()
ax[1].set_ylabel("Signal loading"); ax[1].set_title("I2. EARF trust ranges (90% box)")
save(fig, "integration.png")
