"""Metadata-only CGGA overlap audit; never read assay payloads or outcomes."""
from __future__ import annotations

from html.parser import HTMLParser
from urllib.parse import urljoin
from zipfile import ZipFile
from io import BytesIO
import hashlib
import json
from pathlib import Path
import requests

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / "trackA_finish_cgga.json"
DATASETS = {
    "WEseq_286": "WEseq_286_clinical",
    "mRNAseq_693": "mRNAseq_693_clinical",
    "mRNAseq_325": "mRNAseq_325_clinical",
}
ALLOWED = {
    "CGGA_ID", "Subtype", "PRS_type", "Histology", "Grade", "Age",
    "Radio_status (treated=1;un-treated=0)",
    "Chemo_status (TMZ treated=1;un-treated=0)",
    "IDH_mut_status", "IDH_mutation_status",
}


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.items = []
        self.href = None
        self.text = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.href = dict(attrs).get("href")
            self.text = []

    def handle_data(self, data):
        if self.href is not None:
            self.text.append(data)

    def handle_endtag(self, tag):
        if tag == "a" and self.href is not None:
            label = " ".join("".join(self.text).split())
            self.items.append((label, self.href))
            self.href = None
            self.text = []


if __name__ == "__main__":
    url = "https://cgga.org.cn/download.jsp"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    parser = Links()
    parser.feed(response.text)
    print("status", response.status_code, "url", response.url, "bytes", len(response.content))
    result = {
        "scope": "metadata-only; no outcomes, expression, mutation, or copy-number data read",
        "official_sources": [
            "https://cgga.org.cn/download.jsp",
            "https://cgga.org.cn/help.jsp",
            "https://doi.org/10.1016/j.gpb.2020.10.005",
        ],
        "listing": {"url": response.url, "status": response.status_code, "bytes": len(response.content), "sha256": hashlib.sha256(response.content).hexdigest()},
        "access_note": "Official page offers clinical files for download and requests citation; no separate license was visible in the reviewed page.",
        "datasets": {},
    }
    hrefs = {key: href for label, href in parser.items for key in DATASETS.values() if key in href}
    tables = {}
    for name, link_key in DATASETS.items():
        href = hrefs.get(link_key)
        if not href:
            raise RuntimeError(f"Official listing did not expose {link_key}")
        file_url = urljoin(response.url, href)
        data = requests.get(file_url, timeout=60)
        data.raise_for_status()
        archive = ZipFile(BytesIO(data.content))
        members = [m for m in archive.infolist() if m.filename.endswith(".txt") and not m.filename.startswith("__MACOSX/")]
        if len(members) != 1:
            raise RuntimeError(f"Expected one clinical TXT member in {name}")
        payload = archive.read(members[0])
        first_line = payload.splitlines()[0].decode("utf-8-sig")
        header = first_line.split("\t")
        usecols = [column for column in header if column in ALLOWED]
        required = {"CGGA_ID", "Histology", "Age"}
        if not required.issubset(usecols):
            raise RuntimeError(f"Required metadata fields missing in {name}: {sorted(required - set(usecols))}")
        # usecols is fixed from the reviewed header before pandas sees any row.
        frame = pd.read_csv(BytesIO(payload), sep="\t", usecols=usecols, dtype=str, keep_default_na=False)
        tables[name] = frame
        frame['CGGA_ID'] = frame['CGGA_ID'].str.strip()
        missing = {col: int(frame[col].str.strip().isin(["", "NA"]).sum()) for col in usecols}
        if missing["CGGA_ID"] or frame["CGGA_ID"].duplicated().any():
            raise ValueError("Missing or duplicated sample identifier")
        id_counts = frame["CGGA_ID"].value_counts()
        rec = {
            "url": file_url,
            "http_status": data.status_code,
            "archive_sha256": hashlib.sha256(data.content).hexdigest(),
            "archive_bytes": len(data.content),
            "archive_member": members[0].filename,
            "member_bytes": members[0].file_size,
            "header_columns_seen_but_not_read": [c for c in header if c not in ALLOWED],
            "selected_columns": usecols,
            "rows": int(len(frame)),
            "unique_nonempty_CGGA_ID": int(frame.loc[frame.CGGA_ID.str.strip() != "", "CGGA_ID"].nunique()),
            "duplicate_CGGA_ID_rows": int(id_counts[id_counts > 1].sum() - (id_counts > 1).sum()),
            "missing_or_blank_by_selected_column": missing,
            "value_counts": {col: {str(k): int(v) for k, v in frame[col].value_counts(dropna=False).items()} for col in usecols if col in {"Subtype", "PRS_type", "Histology", "Grade", "IDH_mut_status", "IDH_mutation_status", "Radio_status (treated=1;un-treated=0)", "Chemo_status (TMZ treated=1;un-treated=0)"}},
        }
        result["datasets"][name] = rec
    rna_names = ["mRNAseq_693", "mRNAseq_325"]
    wes = tables["WEseq_286"]
    def strata(frame):
        subtype_col = "Subtype" if "Subtype" in frame.columns else "PRS_type"
        idh_col = "IDH_mut_status" if "IDH_mut_status" in frame.columns else "IDH_mutation_status"
        radio = "Radio_status (treated=1;un-treated=0)"
        chemo = "Chemo_status (TMZ treated=1;un-treated=0)"
        is_primary = frame[subtype_col].str.strip().isin(["Primary GBM", "Primary"])
        is_gbm = frame["Histology"].str.strip().eq("GBM")
        is_wt = frame[idh_col].str.strip().eq("Wildtype")
        both_zero = frame[radio].str.strip().eq("0") & frame[chemo].str.strip().eq("0")
        adult = pd.to_numeric(frame["Age"], errors="coerce").ge(18)
        masks = {"primary_gbm": is_primary & is_gbm,
                 "primary_gbm_wt": is_primary & is_gbm & is_wt,
                 "adult_primary_gbm_wt": is_primary & is_gbm & is_wt & adult,
                 "adult_primary_gbm_wt_both_therapy_flags_zero": is_primary & is_gbm & is_wt & adult & both_zero}
        return {name:set(frame.loc[mask,"CGGA_ID"]) for name,mask in masks.items()}

    wes_ids_all = set(wes.CGGA_ID)
    wes_groups = strata(wes)
    overlap = {}
    for name in rna_names:
        rna = tables[name]
        rna_ids_all = set(rna.CGGA_ID)
        rna_groups = strata(rna)
        overlap[name] = {
            "shared_CGGA_ID_all_rows": len(wes_ids_all & rna_ids_all),
            "both_tables": {k:len(v & rna_groups[k]) for k,v in wes_groups.items()},
            "WES_only_criteria_among_shared": {k:len(v & rna_ids_all) for k,v in wes_groups.items()},
            "RNA_only_criteria_among_shared": {k:len(v & wes_ids_all) for k,v in rna_groups.items()},
            "WES_counts": {k:len(v) for k,v in wes_groups.items()},
            "RNA_counts": {k:len(v) for k,v in rna_groups.items()},
            "shared_ids_but_specimen_identity_not_independently_proven": True,
        }
    result["eligibility_rule"] = {
        "primary": "WES Subtype exactly 'Primary GBM'; RNA PRS_type exactly 'Primary'",
        "histology": "Histology exactly 'GBM'",
        "idh_wildtype": "IDH status exactly 'Wildtype'",
        "adult": "recorded age at least 18 on each table",
        "therapy_flags": "Radio_status and Chemo_status both 0 as a descriptive subset only. Treatment timing relative to sampling is unknown. Do not infer pretreatment from these flags.",
        "missingness": "blank strings and literal NA are not imputed; rows with any required eligibility field missing or nonmatching are excluded",
    }
    result["overlap"] = overlap
    assert not set(tables["mRNAseq_693"].CGGA_ID) & set(tables["mRNAseq_325"].CGGA_ID)
    result["pooled_counts"] = {k:sum(x["both_tables"][k] for x in overlap.values()) for k in wes_groups}
    result["pooled_counts"]["all_shared"] = sum(x['shared_CGGA_ID_all_rows'] for x in overlap.values())
    result["rna_cross_overlap"] = {
        "shared_CGGA_ID_mRNAseq_693_and_325": len(set(tables["mRNAseq_693"].CGGA_ID) & set(tables["mRNAseq_325"].CGGA_ID)),
        "warning": "Metadata IDs establish identifier overlap only; they do not establish independent specimens, nor do the cohort clinical tables provide explicit assay availability columns.",
    }
    result["limitations"] = [
        "CGGA_ID overlap is an official metadata key match, but the metadata alone does not prove that the WES and RNA aliquots are the same physical specimen.",
        "Clinical metadata have no explicit assay availability indicator; inclusion in each cohort's clinical table is used as the corresponding assay-availability indicator.",
        "The official current listing says 286 WESeq cases; WES and RNA clinical archives retrieved are dated 2020-05-06, so their alignment with current portal versions is not guaranteed.",
        "This audit did not access or inspect WES reads, RNA expression, mutation calls, copy number, or outcome columns.",
    ]
    result["search_log"] = [
        {"exact_queries": ["site:cgga.org.cn download CGGA clinical information excel WES RNA sequence clinical file terms", "site:cgga.org.cn CGGA download clinical information IDH treatment sample 286 WES", "CGGA download page clinical information data use citation terms"], "returned_entries_merged": 18, "count_note": "Search tool returned one merged list; per-query counts unavailable. Exact official listing and clinical links were then retrieved directly with HTTP 200."},
    ]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(result["pooled_counts"])
