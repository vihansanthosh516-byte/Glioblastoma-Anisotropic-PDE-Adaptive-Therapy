"""CGGA feasibility counts only (no outcome-by-group tables, no models)."""
import csv, collections
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2] / "data" / "external" / "cgga"
for name in ["x_seq693_clinical/CGGA_mRNAseq_693_clinical_20191128.txt",
             "x_seq325_clinical/CGGA_mRNAseq_325_clinical_20191128.txt"]:
    rows = list(csv.DictReader(open(ROOT / name, encoding="utf-8", errors="replace"), delimiter="\t"))
    print("==", name, "rows", len(rows), "cols", list(rows[0].keys()))
    gbm = [r for r in rows if r["Histology"].strip() in ("GBM", "rGBM", "sGBM") or "IV" in r["Grade"]]
    print(" PRS_type:", collections.Counter(r["PRS_type"] for r in gbm))
    pw = [r for r in gbm if r["PRS_type"] == "Primary" and r["IDH_mutation_status"] == "Wildtype"]
    print(" primary IDHwt grade IV:", len(pw))
    print("  Chemo_status:", collections.Counter(r["Chemo_status"] for r in pw))
    print("  Radio_status:", collections.Counter(r["Radio_status"] for r in pw))
    ok = [r for r in pw if r["OS"] not in ("", "NA") and r["Censor"] in ("0", "1") and r["Chemo_status"] in ("0", "1")]
    print("  with OS+censor+chemo known:", len(ok), " total deaths (Censor=1):", sum(r["Censor"] == "1" for r in ok))
