"""REMBRANDT gene name check against RAW chip files (6 CEL files from GEO, chip layout from Bioconductor). The raw files tie each spot to its probe set, so no sex gene and no order rule is used for the raw side.
For each patient: rank correlation over all probe sets between the raw signal (mean log2 of perfect-match spots) and the GEO table, with the published names and with our repaired names."""
import gzip
import struct

import numpy as np

import integration_rembrandt_fixnames as F

R = F.D / "raw_check"


def cel(path):
    b = gzip.decompress(path.read_bytes())
    magic, version, cols, rows, cells = struct.unpack_from("<5i", b, 0)
    assert (magic, version, cells) == (64, 4, cols * rows)
    p = 20
    for _ in range(3):
        p += 4 + struct.unpack_from("<i", b, p)[0]
    p += 16
    return np.frombuffer(b, np.dtype([("mean", "<f4"), ("sd", "<f4"), ("n", "<i2")]), cells, p)["mean"]


rank = lambda v: np.argsort(np.argsort(v)).astype(float)
rho = lambda a, b: float(np.corrcoef(rank(a), rank(b))[0, 1])

if __name__ == "__main__":
    pm = {}
    for l in (R / "layout" / "pm.tsv").read_text().splitlines():
        k, v = l.split("\t")
        pm[k] = np.array(v.split(), int) - 1
    z = np.load(F.D / "rna_table.npz", allow_pickle=True)
    V, names, cols = z["V"], [str(k) for k in z["ids"]], [str(c) for c in z["cols"]]
    fixed = F.order(names)
    print("probe sets on the chip", len(pm), "of them control (AFFX)", sum(k.startswith("AFFX") for k in pm), "| names in the table", len(names), "all on the chip:", all(k in pm for k in names))
    A, B, raws = [], [], []
    for f in sorted((R / "cel").glob("*.CEL.gz")):
        c = f.name.split("_", 1)[1].replace(".CEL.gz", "")
        if c not in cols:
            print(c, "not in the table")
            continue
        s = np.log2(np.maximum(cel(f), 1))
        raw = {k: s[i].mean() for k, i in pm.items()}
        t = V[:, cols.index(c)]
        a = rho([raw[k] for k in names], t)
        q = [i for i, k in enumerate(fixed) if k in raw]
        b = rho([raw[fixed[i]] for i in q], t[q])
        others = [rho([raw[fixed[i]] for i in q], V[q, j]) for j in range(0, len(cols), 60) if cols[j] != c]
        raws.append((raw, t))
        A.append(a)
        B.append(b)
        print(f"{c:<18} published names {a:+.3f}   repaired names {b:+.3f}   (repaired names, wrong patients: {np.mean(others):.3f})")
    print("mean", np.mean(A).round(3), np.mean(B).round(3))
    # which stretch of the table is right? 300 rows at a time, mean over patients
    full = [k for k in fixed]
    g = lambda order, i: np.mean([np.corrcoef([r[k] for k in order[i:i + 300] if k in r], [t[i + j] for j, k in enumerate(order[i:i + 300]) if k in r])[0, 1] for r, t in raws])
    w = [(i, g(full, i)) for i in range(0, len(full) - 300, 300)]
    low = [(i, full[i], round(float(c), 2)) for i, c in w if not c > .6]
    print("stretches of 300 rows:", len(w), "| repaired names, lowest correlation", round(float(np.nanmin([c for _, c in w[1:]])), 2), "| below 0.6:", low[:10])
    p = [g(names, i) for i in range(0, len(names) - 300, 300)]
    print("published names: highest stretch", round(float(np.nanmax(p)), 2), "stretches above 0.6:", int(np.sum(np.array(p) > .6)))
    # the first rows: control probes?
    ctl = sorted(k for k in pm if k.startswith("AFFX"))
    print("first 62 rows as AFFX in name order, correlation", np.mean([np.corrcoef([r[k] for k in ctl], t[:62])[0, 1] for r, t in raws]).round(3))
    # exact border between the U133A and U133B parts
    near = [i for i, k in enumerate(full) if k[:3] in ("222",) and k[:6].isdigit()]
    print("rows around the border:", full[near[0]], "to", full[near[-1]])
    for cut in (222370, 222375, 222380, 222385, 222390, 222400):
        new = lambda k: F.re.match(r"15[5-7]\d{4}_", k) is not None
        b_ = lambda k: not new(k) and F.re.match(r"2\d{5}_", k) is not None and int(k[:6]) >= cut
        o = [f"AFFX_{q}" for q in range(62)] + [k for k in names if not new(k) and not b_(k)] + [k for k in names if b_(k)] + [k for k in names if new(k)]
        ix = [i for i in range(21700, 23200) if o[i] in pm]
        print("  border at", cut, "error near the border", round(float(np.mean([np.mean(np.abs(rank([r[o[i]] for i in ix]) - rank(t[ix]))) for r, t in raws])), 1))
