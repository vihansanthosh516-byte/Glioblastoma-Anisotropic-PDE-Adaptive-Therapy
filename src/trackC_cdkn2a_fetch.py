"""Track C loop 4, pre-lock step: download exposure labels and covariates only (no outcomes).

Writes data/trackC_cdkn2a/ (refuses to overwrite an existing cache file):
  cn_gene_level_{ascat3,ascat2,absolute}.csv  GDC 'Gene Level Copy Number' rows for CDKN2A, CDKN2B, MTAP
  gistic_cdkn2a.csv      GISTIC2 thresholded CDKN2A (Firehose GBM-TP 2016-01-28; cBioPortal fallbacks)
  idh_cbioportal.json    sequenced patients + IDH1/2 non-silent mutation carriers (same rule as F2)
  mgmt_cbioportal.csv    MGMT methylation status attributes only (attribute ids filtered to 'MGMT')
  star_primary_cases.json GDC STAR-Counts primary-tumour case list (availability only, no expression values)
  manifest.json          sources, query bodies, GDC data release, UTC timestamps, SHA-256 of every file

Downloaded content is treated as untrusted data: archives are parsed in memory as text tables,
never extracted to disk or executed. Never touches CPTAC PDC000446.
Usage: python -W ignore src/trackC_cdkn2a_fetch.py [--only ascat3,gistic,...]
"""
from __future__ import annotations

import argparse
import io
import json
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

import trackC_cdkn2a_common as C

GDC = "https://api.gdc.cancer.gov"
CBIO = "https://www.cbioportal.org/api"
PANCAN = "gbm_tcga_pan_can_atlas_2018"
GENES = ("CDKN2A", "CDKN2B", "MTAP")
CDKN2A_ENTREZ = 1029
FIREHOSE_GISTIC = ("https://gdac.broadinstitute.org/runs/analyses__2016_01_28/data/GBM-TP/20160128/"
                   "gdac.broadinstitute.org_GBM-TP.CopyNumber_Gistic2.Level_4.2016012800.0.0.tar.gz")
WORKFLOWS = {"ascat3": "ASCAT3", "ascat2": "ASCAT2", "absolute": "ABSOLUTE LiftOver"}
TIMEOUT = 300
SILENT = ("Silent", "Intron", "3'UTR", "5'UTR", "Splice_Region", "RNA", "IGR")
UA = {"User-Agent": "research-client/1.0"}


def _retry(fn, tries=4, wait=5.0):
    last = None
    for i in range(tries):
        try:
            return fn()
        except (requests.RequestException, ValueError) as e:     # bounded retries, then fail loudly
            last = e
            time.sleep(wait * (i + 1))
    raise RuntimeError(f"request failed after {tries} attempts: {last}") from last


def post_json(url, body):
    def f():
        r = requests.post(url, json=body, timeout=TIMEOUT, headers=UA)
        r.raise_for_status()
        return r.json()
    return _retry(f)


def get_json(url):
    def f():
        r = requests.get(url, headers={"Accept": "application/json", **UA}, timeout=TIMEOUT)
        r.raise_for_status()
        return r.json()
    return _retry(f)


# ---- GDC --------------------------------------------------------------------------------------
def gdc_file_query(data_type: str, workflow: str, extra=None) -> tuple[list, dict]:
    content = [{"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-GBM"}},
               {"op": "=", "content": {"field": "data_type", "value": data_type}},
               {"op": "=", "content": {"field": "analysis.workflow_type", "value": workflow}}]
    if extra:
        content.append(extra)
    body = {"filters": {"op": "and", "content": content},
            "fields": "file_id,file_name,md5sum,cases.submitter_id,cases.samples.sample_type,"
                      "cases.samples.submitter_id,analysis.workflow_type",
            "size": 10000}
    res = post_json(f"{GDC}/files", body)
    hits = res["data"]["hits"]
    if not isinstance(hits, list):
        raise ValueError("unexpected GDC response shape")
    return hits, body


def tumour_sample_barcode(hit: dict) -> tuple[str, str]:
    """(patient, tumour sample barcode) for a gene-level CN file; normals are skipped."""
    cases = hit.get("cases") or []
    if len(cases) != 1:
        raise ValueError(f"file {hit.get('file_id')} maps to {len(cases)} cases")
    case = cases[0]
    tum = [s["submitter_id"] for s in case.get("samples", [])
           if "normal" not in str(s.get("sample_type", "")).lower()]
    if len(tum) != 1:
        raise ValueError(f"file {hit.get('file_id')}: expected 1 tumour sample, got {tum}")
    return case["submitter_id"][:12], tum[0]


def parse_gene_level_tsv(text: str, genes=GENES) -> pd.DataFrame:
    df = pd.read_csv(io.StringIO(text), sep="\t", dtype=str)
    need = {"gene_name", "copy_number", "min_copy_number", "max_copy_number"}
    if not need.issubset(df.columns):
        raise ValueError(f"gene-level file lacks columns {need - set(df.columns)}")
    keep = df[df["gene_name"].isin(genes)][["gene_id", "gene_name", "chromosome", "start", "end",
                                             "copy_number", "min_copy_number", "max_copy_number"]]
    return keep


def parse_tar_members(blob: bytes) -> dict:
    """file name -> text for every regular *.tsv / *.txt member of a (gz) tar, parsed in memory."""
    out = {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:*") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not (m.name.endswith(".tsv") or m.name.endswith(".txt")):
                continue
            f = tf.extractfile(m)
            if f is not None:
                out[m.name] = f.read().decode("utf-8", errors="replace")
    return out


def gdc_download(ids: list) -> dict:
    """file_id -> text. Single id returns the raw file; several return a tar.gz keyed by '<id>/<name>'."""
    def f():
        r = requests.post(f"{GDC}/data", json={"ids": ids}, timeout=TIMEOUT, headers=UA)
        r.raise_for_status()
        return r.content
    blob = _retry(f)
    if len(ids) == 1:
        return {ids[0]: blob.decode("utf-8", errors="replace")}
    members = parse_tar_members(blob)
    out = {}
    for name, text in members.items():
        fid = name.split("/")[0]
        if fid in ids:
            out[fid] = text
    missing = set(ids) - set(out)
    if missing:
        raise RuntimeError(f"GDC archive missing {len(missing)} files")
    return out


def fetch_gene_level(caller: str, batch: int = 40) -> tuple[pd.DataFrame, dict]:
    hits, body = gdc_file_query("Gene Level Copy Number", WORKFLOWS[caller])
    rows, meta = [], {}
    for h in hits:
        pid, sb = tumour_sample_barcode(h)
        meta[h["file_id"]] = (pid, sb, h["file_name"])
    ids = list(meta)
    for i in range(0, len(ids), batch):
        texts = gdc_download(ids[i:i + batch])
        for fid, text in texts.items():
            g = parse_gene_level_tsv(text)
            pid, sb, fname = meta[fid]
            g.insert(0, "file_id", fid)
            g.insert(0, "sample_barcode", sb)
            g.insert(0, "pid", pid)
            rows.append(g)
        print(f"  {caller}: {min(i + batch, len(ids))}/{len(ids)} files")
    df = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    return df, {"query": body, "n_files": len(ids), "workflow": WORKFLOWS[caller]}


def fetch_star_cases() -> tuple[list, dict]:
    hits, body = gdc_file_query("Gene Expression Quantification", "STAR - Counts",
                                {"op": "=", "content": {"field": "cases.samples.sample_type", "value": "Primary Tumor"}})
    cases = sorted({c["submitter_id"][:12] for h in hits for c in h["cases"]
                    if any(s.get("sample_type") == "Primary Tumor" for s in c.get("samples", []))})
    return cases, {"query": body, "n_files": len(hits)}


# ---- GISTIC -----------------------------------------------------------------------------------
def parse_gistic_by_genes(text: str) -> pd.DataFrame:
    df = pd.read_csv(io.StringIO(text), sep="\t", dtype=str)
    key = df.columns[0]
    row = df[df[key] == "CDKN2A"]
    if len(row) != 1:
        raise ValueError("CDKN2A row not unique in all_thresholded.by_genes")
    samples = [c for c in df.columns if c.startswith("TCGA-")]
    vals = row[samples].iloc[0]
    return pd.DataFrame({"pid": [s[:12] for s in samples], "sample_barcode": samples, "value": vals.values})


def fetch_gistic() -> tuple[pd.DataFrame, dict]:
    errors = []
    try:
        def f():
            r = requests.get(FIREHOSE_GISTIC, timeout=TIMEOUT, headers=UA)
            r.raise_for_status()
            return r.content
        members = parse_tar_members(_retry(f, tries=2))
        name = [k for k in members if k.endswith("all_thresholded.by_genes.txt")]
        if len(name) != 1:
            raise ValueError("all_thresholded.by_genes.txt not found in Firehose archive")
        return parse_gistic_by_genes(members[name[0]]), {"source": "Firehose GDAC", "url": FIREHOSE_GISTIC,
                                                         "member": name[0], "run": "analyses__2016_01_28"}
    except Exception as e:          # fall back, but record why
        errors.append(f"firehose: {e}")
    for study in ("gbm_tcga", PANCAN):
        try:
            prof = f"{study}_gistic"
            sl = f"{study}_cna"
            data = post_json(f"{CBIO}/molecular-profiles/{prof}/molecular-data/fetch?projection=SUMMARY",
                             {"sampleListId": sl, "entrezGeneIds": [CDKN2A_ENTREZ]})
            # cBioPortal sample ids are TCGA-XX-YYYY-01, so [13:15] is the sample type as in TCGA barcodes
            df = pd.DataFrame([{"pid": d["patientId"][:12], "sample_barcode": d["sampleId"][:15],
                                "value": d["value"]} for d in data])
            return df, {"source": f"cBioPortal {prof}", "sample_list": sl, "fallback_reasons": errors}
        except Exception as e:
            errors.append(f"{study}: {e}")
    raise RuntimeError(f"GISTIC unavailable: {errors}")


# ---- cBioPortal IDH and MGMT --------------------------------------------------------------------
def fetch_idh() -> tuple[dict, dict]:
    seq = get_json(f"{CBIO}/sample-lists/{PANCAN}_sequenced/sample-ids")
    muts = post_json(f"{CBIO}/molecular-profiles/{PANCAN}_mutations/mutations/fetch?projection=SUMMARY",
                     {"sampleListId": f"{PANCAN}_sequenced", "entrezGeneIds": [3417, 3418]})
    idh = sorted({m["patientId"][:12] for m in muts if m.get("mutationType") not in SILENT})
    return ({"sequenced_patients": sorted({s[:12] for s in seq}), "idh_mutant_patients": idh},
            {"study": PANCAN, "rule": "IDH-wt = sequenced and no non-silent IDH1/IDH2 mutation (F2 rule)",
             "silent_types_excluded": list(SILENT)})


def fetch_mgmt() -> tuple[pd.DataFrame, dict]:
    rows, used = [], []
    for study in ("gbm_tcga_pub2013", "gbm_tcga", "gbm_tcga_pub"):
        try:
            attrs = get_json(f"{CBIO}/studies/{study}/clinical-attributes")
        except RuntimeError:
            continue
        ids = [a for a in attrs if "MGMT" in a["clinicalAttributeId"].upper()]
        for a in ids:
            C.assert_no_outcome_columns([a["clinicalAttributeId"]])
            level = "PATIENT" if a.get("patientAttribute") else "SAMPLE"
            # one attribute at a time, so no other clinical field (outcomes included) is ever requested
            data = get_json(f"{CBIO}/studies/{study}/clinical-data?clinicalDataType={level}"
                            f"&attributeId={a['clinicalAttributeId']}&projection=SUMMARY&pageSize=100000")
            for d in data:
                if d.get("clinicalAttributeId") != a["clinicalAttributeId"]:
                    raise ValueError("cBioPortal returned an attribute that was not requested")
                rows.append({"pid": d["patientId"][:12], "study": study,
                             "attribute": a["clinicalAttributeId"], "mgmt_raw": d.get("value")})
            used.append(f"{study}:{a['clinicalAttributeId']}")
    if not rows:
        raise RuntimeError("no MGMT attribute found in gbm_tcga_pub2013 / gbm_tcga / gbm_tcga_pub")
    return pd.DataFrame(rows), {"attributes": used, "mapping": "METHYLATED->1, UNMETHYLATED->0, other->missing; "
                                                               "conflicting sources -> missing"}


# ---- main -------------------------------------------------------------------------------------
def _write_csv(df: pd.DataFrame, path: Path):
    if path.exists():
        raise C.OverwriteRefusedError(f"refusing to overwrite cache {path}")
    df.to_csv(path, index=False)


def _write_text(text: str, path: Path):
    if path.exists():
        raise C.OverwriteRefusedError(f"refusing to overwrite cache {path}")
    path.write_text(text, encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="idh,star,ascat3,ascat2,absolute,gistic,mgmt")
    a = ap.parse_args(argv)
    todo = [x.strip() for x in a.only.split(",") if x.strip()]
    C.CACHE.mkdir(parents=True, exist_ok=True)
    paths = {
        "idh": C.CACHE / "idh_cbioportal.json", "star": C.CACHE / "star_primary_cases.json",
        "gistic": C.CACHE / "gistic_cdkn2a.csv", "mgmt": C.CACHE / "mgmt_cbioportal.csv",
        **{k: C.CACHE / f"cn_gene_level_{k}.csv" for k in WORKFLOWS},
    }
    for k in todo:
        if k not in paths:
            raise SystemExit(f"unknown item {k}")
        if paths[k].exists():
            raise SystemExit(f"cache exists, refusing to overwrite: {paths[k]}")
    mpath = C.CACHE / "manifest.json"
    manifest = json.loads(mpath.read_text()) if mpath.exists() else {"items": {}}
    status = get_json(f"{GDC}/status")
    manifest["gdc_status"] = {"data_release": status.get("data_release"), "version": status.get("version")}
    for k in todo:
        print(f"fetching {k}")
        if k == "idh":
            obj, meta = fetch_idh()
            _write_text(json.dumps(obj, indent=1), paths[k])
        elif k == "star":
            cases, meta = fetch_star_cases()
            _write_text(json.dumps({"cases": cases}, indent=1), paths[k])
        elif k in WORKFLOWS:
            df, meta = fetch_gene_level(k)
            _write_csv(df, paths[k])
        elif k == "gistic":
            df, meta = fetch_gistic()
            _write_csv(df, paths[k])
        elif k == "mgmt":
            df, meta = fetch_mgmt()
            _write_csv(df, paths[k])
        meta.update({"file": str(paths[k].relative_to(C.ROOT)), "sha256": C.sha256_file(paths[k]),
                     "fetched_utc": datetime.now(timezone.utc).isoformat()})
        manifest["items"][k] = meta
        mpath.write_text(json.dumps(manifest, indent=2), encoding="utf-8")   # manifest is updated per item
    print(f"done; manifest {mpath}")


if __name__ == "__main__":
    main()
