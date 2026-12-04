"""Track A hypermutation-at-recurrence dev pipeline, step 1: build cohort table.

DEVELOPMENT, EXPLORATORY. GLASS (cBioPortal difg_glass + difg_glass_2019) is a spent
development cohort; nothing here is confirmatory.

Cohort: IDH-wildtype patients with a "Tumor Primary" sample in sample list
difg_glass_rna_seq_mrna and a recurrence sample in sample list difg_glass_sequenced.

Label (documented rule): patient-level 2019 HYPERMUTATION_STATUS where present
(Yes -> 1, No -> 0); otherwise the "gap rule": max MUTATION_COUNT over sequenced
recurrence samples >= 361 -> 1 else 0 (361 sits in the empty gap between the
non-hypermutant and hypermutant count distributions seen in glass_pairs.py).
Patients with neither flag nor count are dropped.

Covariates: MGMT_METHYLATION (1 methylated / 0 unmethylated / NaN), TREATMENT_TMZ_CYCLES
(2019 name TMZ_CYCLES also accepted; 0 = no TMZ), primary-sample log2(x+1) expression
(profile difg_glass_rna_seq_mrna), primary CNA for MYC and CDKN2A (profile difg_glass_cna).
Imputation of missing values is NOT done here (it is done inside CV folds in hypermut_models.py).

Raw API JSON is cached under data/external/glass_cbioportal/.
Run:  python scripts/trackA/hypermut_data.py
"""
import collections
import csv
import json
import math
import time
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CACHE_DIR = PROJECT_ROOT / "data" / "external" / "glass_cbioportal"
OUT_DIR = PROJECT_ROOT / "output" / "trackA_hypermut_dev_2026-12-04"
STATUS = "development, exploratory"

B = "https://www.cbioportal.org/api"
STUDIES = ["difg_glass", "difg_glass_2019"]
RNA_LIST = "difg_glass_rna_seq_mrna"
SEQ_LIST = "difg_glass_sequenced"
RNA_PROFILE = "difg_glass_rna_seq_mrna"
CNA_PROFILE = "difg_glass_cna"
MC_THRESHOLD = 361
TMZ_CANDIDATES = ["TREATMENT_TMZ_CYCLES", "TMZ_CYCLES"]
NA_VALUES = {"", "NA", "N/A", "NaN", "Unknown", "[Not Available]", "[Not Applicable]",
             "[Unknown]", "[Discrepancy]", "[Not Evaluated]"}

CORE_GENES = ["MSH6", "MSH2", "MLH1", "PMS2", "RAD18", "MKI67", "MGMT", "MYC", "CDKN2A"]
HALLMARK_URL = ("https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp"
                "?geneSetName=HALLMARK_MYC_TARGETS_V1&fileType=json")
# Fallback only if the MSigDB download fails: 30 well-known MYC targets (named here).
FALLBACK_MYC_TARGETS = [
    "NPM1", "NCL", "NOP56", "NOP16", "FBL", "DKC1", "EIF4E", "EIF4A1", "EIF3B", "PABPC1",
    "HSPD1", "HSPE1", "PPIA", "LDHA", "CDK4", "CAD", "ODC1", "SRM", "PRDX3", "TCP1",
    "CCT2", "CCT3", "CCT5", "RUVBL1", "RUVBL2", "HNRNPA1", "HNRNPA2B1", "SNRPD1", "SNRPD3", "GNL3",
]


# ----------------------------------------------------------------- label rule (tested)
def hypermut_label(flag2019, max_mc, threshold=MC_THRESHOLD):
    """Return (label or None, source). 2019 flag wins; else gap rule on max recurrence count."""
    if flag2019 is not None and str(flag2019).strip() not in NA_VALUES:
        f = str(flag2019).strip().lower()
        if f in ("yes", "true", "1", "hypermutant", "hypermutated"):
            return 1, "2019_flag"
        if f in ("no", "false", "0", "non-hypermutant", "nonhypermutant", "non-hypermutated"):
            return 0, "2019_flag"
    if max_mc is not None and not (isinstance(max_mc, float) and math.isnan(max_mc)):
        return (1 if max_mc >= threshold else 0), "mutation_count_gap_rule"
    return None, "unknown"


def parse_mgmt(v):
    """1 methylated, 0 unmethylated, None unknown."""
    if v is None or str(v).strip() in NA_VALUES:
        return None
    s = str(v).strip().lower()
    if s.startswith("methyl") or s in ("1", "yes", "true"):
        return 1
    if s.startswith("unmeth") or s in ("0", "no", "false"):
        return 0
    return None


# ------------------------------------------------------------------------ API + cache
def _request(url, body=None, tries=4):
    data = None if body is None else json.dumps(body).encode()
    headers = {"Accept": "application/json", "User-Agent": "trackA-dev-pipeline"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.load(r)
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))


def cached(name, path, body=None):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    f = CACHE_DIR / name
    if f.exists() and f.stat().st_size > 0:
        return json.load(open(f))
    d = _request(B + path, body)
    json.dump(d, open(f, "w"))
    return d


def valid(v):
    return v is not None and str(v).strip() not in NA_VALUES


def get_hallmark(report):
    f = CACHE_DIR / "HALLMARK_MYC_TARGETS_V1.json"
    try:
        if f.exists() and f.stat().st_size > 0:
            d = json.load(open(f))
        else:
            req = urllib.request.Request(HALLMARK_URL, headers={"User-Agent": "trackA-dev-pipeline"})
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.load(r)
            CACHE_DIR.mkdir(parents=True, exist_ok=True)
            json.dump(d, open(f, "w"))
        genes = d["HALLMARK_MYC_TARGETS_V1"]["geneSymbols"]
        assert len(genes) > 50
        report["hallmark_source"] = f"MSigDB download ({len(genes)} genes)"
        return genes
    except Exception as e:  # documented fallback
        report["hallmark_source"] = (f"FAILED MSigDB download ({type(e).__name__}: {e}); "
                                     f"used fixed list of {len(FALLBACK_MYC_TARGETS)} genes named in code")
        return list(FALLBACK_MYC_TARGETS)


# ---------------------------------------------------------------------------- cohort
def load_clinical():
    samples = collections.defaultdict(dict)
    sample_pat = {}
    pats = collections.defaultdict(dict)
    p2019 = {}
    for st in STUDIES:
        smp = cached(f"{st}_clin_sample.json",
                     f"/studies/{st}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=100000")
        pat = cached(f"{st}_clin_patient.json",
                     f"/studies/{st}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=100000")
        for r in smp:
            sid = r["sampleId"]
            sample_pat[sid] = r["patientId"]
            if not valid(samples[sid].get(r["clinicalAttributeId"])):
                samples[sid][r["clinicalAttributeId"]] = r["value"]
        for r in pat:
            pid = r["patientId"]
            if st == "difg_glass_2019":
                p2019.setdefault(pid, {})[r["clinicalAttributeId"]] = r["value"]
            if not valid(pats[pid].get(r["clinicalAttributeId"])):
                pats[pid][r["clinicalAttributeId"]] = r["value"]
    return samples, sample_pat, pats, p2019


def build():
    report = {}
    samples, sample_pat, pats, p2019 = load_clinical()
    rna = set(cached(f"{RNA_LIST}_sampleids.json", f"/sample-lists/{RNA_LIST}/sample-ids"))
    seq = set(cached(f"{SEQ_LIST}_sampleids.json", f"/sample-lists/{SEQ_LIST}/sample-ids"))
    by_pat = collections.defaultdict(list)
    for sid, pid in sample_pat.items():
        by_pat[pid].append(sid)

    def getv(pid, attr, sids):
        if valid(pats[pid].get(attr)):
            return pats[pid][attr]
        for s in sids:
            if valid(samples[s].get(attr)):
                return samples[s][attr]
        return None

    rows = []
    n_idh_pair = 0
    for pid, sids in sorted(by_pat.items()):
        prim = sorted(s for s in sids if "rimary" in str(samples[s].get("SAMPLE_TYPE") or ""))
        rec = sorted(s for s in sids if "ecurren" in str(samples[s].get("SAMPLE_TYPE") or ""))
        if not prim or not rec:
            continue
        idh = getv(pid, "IDH_STATUS", sids)
        if not (idh and "wt" in str(idh).lower() or idh and "wildtype" in str(idh).lower()):
            continue
        n_idh_pair += 1
        prim_rna = [s for s in prim if s in rna]
        rec_seq = [s for s in rec if s in seq]
        if not prim_rna or not rec_seq:
            continue
        mcs = []
        for s in rec_seq:
            v = samples[s].get("MUTATION_COUNT")
            if valid(v):
                try:
                    mcs.append(float(v))
                except ValueError:
                    pass
        max_mc = max(mcs) if mcs else None
        label, src = hypermut_label(p2019.get(pid, {}).get("HYPERMUTATION_STATUS"), max_mc)
        if label is None:
            continue
        cyc = None
        for cand in TMZ_CANDIDATES:
            v = getv(pid, cand, prim + rec)
            if valid(v):
                try:
                    cyc = float(v)
                    break
                except ValueError:
                    pass
        rows.append(dict(patient_id=pid, primary_sample=prim_rna[0], label=label, label_source=src,
                         max_rec_mutation_count=max_mc,
                         idh_sample_level_wt=int(any(samples[s].get("IDH_STATUS") == "IDHwt" for s in sids)),
                         mgmt=parse_mgmt(getv(pid, "MGMT_METHYLATION", sids)),
                         mgmt_raw=getv(pid, "MGMT_METHYLATION", sids),
                         tmz_cycles=cyc))
    report["n_idhwt_primary_recurrence"] = n_idh_pair
    report["n_cohort"] = len(rows)
    report["n_events"] = sum(r["label"] for r in rows)
    report["n_cohort_idh_sample_level_wt (glass_pairs.py definition)"] = sum(r["idh_sample_level_wt"] for r in rows)
    report["n_events_idh_sample_level_wt"] = sum(r["label"] for r in rows if r["idh_sample_level_wt"])
    report["label_sources"] = dict(collections.Counter(r["label_source"] for r in rows))
    report["label_source_by_class"] = {f"{k[0]}|{k[1]}": v for k, v in
                                       collections.Counter((r["label_source"], r["label"]) for r in rows).items()}

    # genes
    hallmark = get_hallmark(report)
    all_syms = sorted(set(CORE_GENES) | set(hallmark))
    genes = cached("genes_fetch.json", "/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", all_syms)
    sym2ent = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    report["genes_unresolved"] = sorted(set(all_syms) - set(sym2ent))
    ents = sorted(sym2ent.values())
    sids = [r["primary_sample"] for r in rows]

    expr = cached("rna_primary_fetch.json", f"/molecular-profiles/{RNA_PROFILE}/molecular-data/fetch",
                  {"entrezGeneIds": ents, "sampleIds": sids})
    ent2sym = {v: k for k, v in sym2ent.items()}
    ex = {}
    raw_vals = []
    for r in expr:
        try:
            v = float(r["value"])
        except (TypeError, ValueError):
            continue
        raw_vals.append(v)
        ex[(r["sampleId"], ent2sym[r["entrezGeneId"]])] = v
    report["rna_raw_min"] = min(raw_vals) if raw_vals else None
    report["rna_raw_max"] = max(raw_vals) if raw_vals else None
    report["rna_n_values"] = len(raw_vals)
    expr_genes = sorted({g for (_, g) in ex})
    report["hallmark_genes_in_profile"] = len([g for g in hallmark if g in expr_genes])

    cna = cached("cna_primary_fetch.json", f"/molecular-profiles/{CNA_PROFILE}/molecular-data/fetch",
                 {"entrezGeneIds": [sym2ent["MYC"], sym2ent["CDKN2A"]], "sampleIds": sids})
    cn = {}
    for r in cna:
        try:
            cn[(r["sampleId"], ent2sym[r["entrezGeneId"]])] = float(r["value"])
        except (TypeError, ValueError):
            pass

    for r in rows:
        s = r["primary_sample"]
        for g in expr_genes:
            v = ex.get((s, g))
            r["expr_" + g] = None if v is None else math.log2(v + 1.0)
        for g in ("MYC", "CDKN2A"):
            r["cna_" + g] = cn.get((s, g))
        r["myc_gain"] = None if r["cna_MYC"] is None else int(r["cna_MYC"] >= 1)
        r["cdkn2a_del"] = None if r["cna_CDKN2A"] is None else int(r["cna_CDKN2A"] <= -2)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    base = ["patient_id", "primary_sample", "label", "label_source", "max_rec_mutation_count",
            "idh_sample_level_wt", "mgmt", "mgmt_raw", "tmz_cycles", "cna_MYC", "cna_CDKN2A", "myc_gain", "cdkn2a_del"]
    cols = base + ["expr_" + g for g in expr_genes]
    with open(OUT_DIR / "cohort.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow(["" if r.get(c) is None else r.get(c) for c in cols])
    meta = dict(status=STATUS, hallmark_genes=[g for g in hallmark if g in expr_genes],
                hallmark_genes_requested=hallmark, core_genes=CORE_GENES, mc_threshold=MC_THRESHOLD,
                report=report)
    json.dump(meta, open(OUT_DIR / "cohort_meta.json", "w"), indent=1)

    n = len(rows)
    for k in ("mgmt", "tmz_cycles", "myc_gain", "cdkn2a_del"):
        report["missing_" + k] = sum(1 for r in rows if r[k] is None)
    report["missing_expr_any_core"] = sum(1 for r in rows if any(r.get("expr_" + g) is None for g in CORE_GENES if g in expr_genes))
    report["tmz_cycles_zero"] = sum(1 for r in rows if r["tmz_cycles"] == 0)
    json.dump(meta, open(OUT_DIR / "cohort_meta.json", "w"), indent=1)
    print(json.dumps(report, indent=1))
    print(f"wrote {OUT_DIR / 'cohort.tsv'} ({n} rows, {len(cols)} cols)")
    return rows


if __name__ == "__main__":
    build()
