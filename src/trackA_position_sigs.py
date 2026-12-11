"""Track A position model, Task 2: benchmark signatures.
Each signature = list of (gene, weight); score = mean over genes of z * weight; HIGH score = predicted INSIDE enhancing tumor.
Directions are fixed from prior biology before any LOCO result (edge/infiltrating cells are OPC/NPC-like; core MES/hypoxic).

Sources:
- hypoxia50: output/trackA_density_adjusted_edge/density_proxy_genes.json (frozen, ours)
- bastola, saadawy: trackA_region_transfer.load_sigs() (weight = -d, same convention as all earlier tests)
- Neftel 2019 meta-modules: data/external/position_sigs/neftel_metamodules.csv
  (third-party copy, github.com/ahd44/scrna_seq_glioblastoma; AC list has 39 genes in this copy)
- ivy_ct_vs_le: derived here from Ivy GAP bulk RNA-seq (independent of all single-cell cohorts): paired CT-reference-histology
  vs LE-reference-histology blocks, top 50 genes each way by mean paired log2(FPKM+1) difference, genes with mean FPKM >= 1.
- Darmanis 2017 infiltration signature: NOT SOURCED (no machine-readable list found) -> reported as missing.
"""
from __future__ import annotations
import csv, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
IVY = ROOT / "data" / "external" / "ivygap" / "matrix"
MISSING = ["darmanis_infiltration"]


def ivy_ct_vs_le(n=50):
    cols = list(csv.DictReader(open(IVY / "columns-samples.csv", encoding="utf-8")))
    genes = {r["gene_id"]: r["gene_symbol"] for r in csv.DictReader(open(IVY / "rows-genes.csv", encoding="utf-8"))}
    with open(IVY / "fpkm_table.csv", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")[1:]
        rows, sym = [], []
        for l in fh:
            f = l.rstrip("\n").split(","); sym.append(genes.get(f[0], "")); rows.append([float(x) for x in f[1:]])
    F = np.array(rows); col = {w: j for j, w in enumerate(hdr)}
    L = np.log2(F + 1)
    by = {}
    for c in cols:
        ab = c["structure_abbreviation"]
        if ab in ("CT-reference-histology", "LE-reference-histology") and c["rna_well_id"] in col:
            by.setdefault(c["tumor_id"], {}).setdefault(ab[:2], []).append(col[c["rna_well_id"]])
    diffs = [L[:, v["CT"]].mean(1) - L[:, v["LE"]].mean(1) for v in by.values() if "CT" in v and "LE" in v]
    d = np.mean(diffs, 0); expressed = F.mean(1) >= 1
    order = np.argsort(d)
    ok = [i for i in order if expressed[i] and sym[i]]
    le_up = [sym[i] for i in ok[:n]]; ct_up = [sym[i] for i in ok[::-1][:n]]
    return [(g, 1) for g in ct_up] + [(g, -1) for g in le_up], len(diffs)


def load_benchmarks() -> dict[str, list[tuple[str, int]]]:
    import trackA_region_transfer as T
    out = {"hypoxia50": [(g, 1) for g in json.loads((ROOT / "output" / "trackA_density_adjusted_edge" / "density_proxy_genes.json").read_text())["genes"]]}
    for k, sg in T.load_sigs().items():
        out[k] = [(g, -d) for g, d in sg]
    mm = {}
    for r in csv.DictReader(open(ROOT / "data" / "external" / "position_sigs" / "neftel_metamodules.csv")):
        mm.setdefault(r["geneset"], []).append(r["genesymbol"])
    direction = {"MES1": 1, "MES2": 1, "AC": 1, "NPC1MM": -1, "NPC2MM": -1, "OPC": -1}
    for k, s in direction.items():
        out[f"neftel_{k}"] = [(g, s) for g in mm[k]]
    out["neftel_MES_minus_NPC_OPC"] = ([(g, 1) for g in mm["MES1"] + mm["MES2"]]
                                       + [(g, -1) for g in mm["NPC1MM"] + mm["NPC2MM"] + mm["OPC"]])
    out["ivy_ct_vs_le"], _ = ivy_ct_vs_le()
    return out


if __name__ == "__main__":
    b = load_benchmarks()
    print({k: len(v) for k, v in b.items()}, "missing:", MISSING)
    print("ivy pairs:", ivy_ct_vs_le()[1], "top CT:", [g for g, w in b["ivy_ct_vs_le"] if w > 0][:10],
          "top LE:", [g for g, w in b["ivy_ct_vs_le"] if w < 0][:10])
