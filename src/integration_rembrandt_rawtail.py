"""REMBRANDT: where do the first 62 rows and the last block (155xxxx to 157xxxx) really belong? Uses the 6 raw files only."""
import numpy as np

import integration_rembrandt_rawcheck as W

F, R = W.F, W.R
pm = {}
for l in (R / "layout" / "pm.tsv").read_text().splitlines():
    k, v = l.split("\t")
    pm[k] = np.array(v.split(), int) - 1
z = np.load(F.D / "rna_table.npz", allow_pickle=True)
V, names, cols = z["V"], [str(k) for k in z["ids"]], [str(c) for c in z["cols"]]
raw, T = [], []
for f in sorted((R / "cel").glob("*.CEL.gz")):
    s = np.log2(np.maximum(W.cel(f), 1))
    raw.append({k: s[i].mean() for k, i in pm.items()})
    T.append(V[:, cols.index(f.name.split("_", 1)[1].replace(".CEL.gz", ""))])
T = np.array(T)
z1 = lambda m: (m - m.mean(1, keepdims=True)) / (m.std(1, keepdims=True) + 1e-9)


def find(keys, lo=0, hi=None):
    """best row at which this run of probe sets sits in the table"""
    a = z1(np.array([[r[k] for k in keys] for r in raw]))
    n, best = len(keys), (-1, None)
    for i in range(lo, (hi or T.shape[1]) - n + 1):
        w = T[:, i:i + n]
        c = float((a * z1(w)).mean())
        if c > best[0]:
            best = (c, i)
    return round(best[0], 2), best[1]


new = sorted(k for k in pm if k[:2] == "15" and len(k.split("_")[0]) == 7)
ctl, old13 = sorted(k for k in pm if k.startswith("AFFX")), [k for k in names[:40] if k not in new]
print("newer probes", len(new), "control", len(ctl), "old probes before 200000:", old13[:25])
for s in (0, 100, 500, 1000, 3000, 5000, 7000, 9000, 9700):
    k = new[s:s + 150]
    c, i = find(k, 0)
    print(f"  names {k[0]} to {k[-1]} (place {s} in the block): best at row {i}, correlation {c}, row minus place {i - s}")
print("control probes, best row", find(ctl), "| first 20 old probes", find(old13[:13]))
print("200000_s_at onward", find([k for k in names if k.startswith("2000") and len(k.split('_')[0]) == 6][:80]))
