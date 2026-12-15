"""Track C loop 4 (CDKN2A caller disagreement in TCGA-GBM): shared constants, label rules,
agreement metrics, input loaders and the guards that keep outcomes sealed until lock.

Plan: paper/trackC_plan_loop4_2026-12-13.md. Nothing in this module reads an outcome column.
The clinical loader reads only ALLOWED_CLINICAL_COLUMNS and refuses any denylisted name.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
OUTPUT = ROOT / "output"
PAPER = ROOT / "paper"
CACHE = ROOT / "data" / "trackC_cdkn2a"          # pre-lock exposure/covariate caches (no outcomes)
CLINICAL_CSV = ROOT / "data" / "tcga_gbm_clinical.csv"
PLAN = PAPER / "trackC_plan_loop4_2026-12-13.md"
LOCK_FILE = PAPER / "trackC_lock_2026-12-13.md"
LOCK_TAG = "trackC-prereg-loop4"
POSTLOCK_OUTDIR = OUTPUT / "trackC_postlock_loop4"

# ---- frozen analysis constants (plan sections 5-8) -------------------------------------------
SEED = 20261213
B_BOOT = 2000
M_IMPUTE = 5
MICE_CYCLES = 10
LANDMARK_DAYS = 91                 # "3 months" = 91 days (implementation choice, frozen at lock)
DIAG_YEAR_MIN = 2005
MARGIN = 0.223                     # log(1.25); 0.80-1.25 equivalence range (a judgement, plan s7)
MARGIN_SENS = 0.105                # log(1.11); sensitivity margin
ALPHA = 0.05
PUBLISHED_HR = 1.57                # Ma 2020 OS, TCGA-free, CDKN2A-only (plan s3)
GATE_HALF_WIDTH = 0.223            # precision gate (i)
GATE_MIN_DISCORDANT_EVENTS = 10    # precision gate (ii)
GATE_N_SIM = 2000
GATE_TRUE_HR = 1.5
FEASIBILITY_MIN_SA = 100           # feasibility stop: |S_a| < 100 for both labels -> C1 dropped
MIN_TSS_CLUSTER = 3                # merge sites with < 3 patients
MIN_TSS_CLUSTERS_FOR_CLUSTER_BOOT = 20
KPS_MAX_MISSING = 0.40
KPS_CUT = 80
TIPPING_DELTAS = tuple(np.round(np.arange(-3.0, 3.0001, 0.5), 2))
AGREEMENT_DRAWS = 2000
AGREEMENT_ESS_FACTOR = 0.5         # 2x2 counts halved (shared segmentation; a judgement, plan s6)

CALLERS = ("ascat3", "absolute", "gistic")       # plan labels; ascat3 is the reference
ALT_CALLERS = ("absolute", "gistic")
EXTRA_CALLERS = ("ascat2",)                       # descriptive only; not a plan label
ENDPOINTS = ("OS", "PFI")
COVARIATES = ("age", "mgmt", "kps80")

# ---- outcome sealing -------------------------------------------------------------------------
ALLOWED_CLINICAL_COLUMNS = (
    "bcr_patient_barcode", "year_of_diagnosis", "radiation_any", "chemo_tmz", "CIMP",
    "age_at_diagnosis", "karnofsky_performance_status", "tissue_source_site", "gender",
)
# Any column whose name matches this is an outcome or outcome-adjacent field and is never read pre-lock.
OUTCOME_COLUMN_PATTERN = re.compile(
    r"(surviv|^os$|^os[._]|pfi|pfs|dfi|dss|death|vital|followup|follow_up|last_contact|"
    r"progression|recurrence|new_tumor|new_neoplasm|tumor_status|cancer_status|outcome|"
    r"treatment_success|lost_to_follow)", re.IGNORECASE)
POSTLOCK_OUTCOME_COLUMNS = {           # TCGA-CDR-derived columns in data/tcga_gbm_clinical.csv
    "OS": ("overall_survival", "overall_survival_time"),
    "PFI": ("PFI", "PFI_time"),
}


class SealedOutcomeError(RuntimeError):
    """Raised when code tries to touch outcomes before the lock gate passes."""


class OverwriteRefusedError(RuntimeError):
    """Raised when a script would overwrite an existing output."""


def assert_no_outcome_columns(columns) -> None:
    bad = [c for c in columns if OUTCOME_COLUMN_PATTERN.search(str(c))]
    if bad:
        raise SealedOutcomeError(f"outcome-like columns requested before lock: {bad}")


def load_clinical_covariates(path: Path = CLINICAL_CSV) -> pd.DataFrame:
    """One row per patient; only allowlisted, non-outcome columns are ever parsed."""
    assert_no_outcome_columns(ALLOWED_CLINICAL_COLUMNS)
    header = pd.read_csv(path, nrows=0).columns
    cols = [c for c in ALLOWED_CLINICAL_COLUMNS if c in header]
    missing = sorted(set(ALLOWED_CLINICAL_COLUMNS) - set(cols))
    d = pd.read_csv(path, dtype=str, usecols=cols)
    assert_no_outcome_columns(d.columns)
    d["pid"] = d["bcr_patient_barcode"].str.strip().str[:12]
    d = d.dropna(subset=["pid"])
    # several sample rows per patient: patient-level fields must agree; first non-null wins.
    first = d.groupby("pid", sort=True).first().reset_index()
    first.attrs["missing_allowed_columns"] = missing
    first.attrs["n_rows_raw"] = int(len(d))
    return first


def parse_covariates(clin: pd.DataFrame) -> pd.DataFrame:
    out = pd.DataFrame({"pid": clin["pid"]})
    out["year"] = pd.to_numeric(clin.get("year_of_diagnosis"), errors="coerce")
    out["age"] = pd.to_numeric(clin.get("age_at_diagnosis"), errors="coerce")
    kps = pd.to_numeric(clin.get("karnofsky_performance_status"), errors="coerce")
    out["kps80"] = np.where(kps.isna(), np.nan, (kps >= KPS_CUT).astype(float))
    out["rt"] = clin.get("radiation_any", pd.Series(index=clin.index, dtype=str)).str.upper().eq("TRUE")
    out["tmz"] = clin.get("chemo_tmz", pd.Series(index=clin.index, dtype=str)).str.upper().eq("TRUE")
    out["cimp"] = clin.get("CIMP", pd.Series(index=clin.index, dtype=str)).fillna("").str.strip()
    out["tss"] = out["pid"].map(tss_from_barcode)
    return out


def tss_from_barcode(pid: str) -> str:
    """TCGA-XX-YYYY -> XX (tissue source site code)."""
    parts = str(pid).split("-")
    if len(parts) < 3 or len(parts[1]) != 2:
        raise ValueError(f"not a TCGA patient barcode: {pid!r}")
    return parts[1]


# ---- label rules (plan section 4) ------------------------------------------------------------
def label_gene_level_cn(min_copy_number) -> float:
    """ASCAT3 / ASCAT2 / ABSOLUTE gene-level rule: deleted iff the gene-level minimum copy number is 0.

    Plan s4: 'deleted = copy number 0 ... (whole-gene minimum). Partial-gene deletions count as deleted
    only if the gene-level minimum is 0.' Missing / non-numeric -> NaN (label unavailable)."""
    try:
        v = float(min_copy_number)
    except (TypeError, ValueError):
        return math.nan
    if math.isnan(v):
        return math.nan
    if v < 0:
        raise ValueError(f"negative copy number {v}")
    return 1.0 if v == 0 else 0.0


def label_gistic(thresholded) -> float:
    """GISTIC2 all_thresholded.by_genes: deleted iff value == -2. Valid values are -2..2."""
    try:
        v = float(thresholded)
    except (TypeError, ValueError):
        return math.nan
    if math.isnan(v):
        return math.nan
    if v not in (-2.0, -1.0, 0.0, 1.0, 2.0):
        raise ValueError(f"GISTIC thresholded value outside -2..2: {v}")
    return 1.0 if v == -2.0 else 0.0


def choose_primary_aliquot(rows: pd.DataFrame, barcode_col: str = "sample_barcode") -> pd.DataFrame:
    """Several files per case: keep Primary Tumor ('-01' sample type); tie-break on smallest barcode."""
    r = rows.copy()
    r["_st"] = r[barcode_col].str[13:15]
    r = r[r["_st"] == "01"]
    return r.sort_values(barcode_col).groupby("pid", sort=True).head(1).drop(columns="_st")


# ---- agreement metrics (C0) ------------------------------------------------------------------
@dataclass(frozen=True)
class Table2x2:
    """Rows: reference caller (ASCAT3) deleted yes/no. Columns: other caller deleted yes/no.
    n11 both deleted, n10 ref-only, n01 other-only, n00 neither."""
    n11: int
    n10: int
    n01: int
    n00: int

    @property
    def n(self) -> int:
        return self.n11 + self.n10 + self.n01 + self.n00

    @property
    def discordant(self) -> int:
        return self.n10 + self.n01


def table_from_labels(ref, other) -> Table2x2:
    ref = np.asarray(ref, float)
    other = np.asarray(other, float)
    ok = ~np.isnan(ref) & ~np.isnan(other)
    r, o = ref[ok].astype(int), other[ok].astype(int)
    return Table2x2(int(((r == 1) & (o == 1)).sum()), int(((r == 1) & (o == 0)).sum()),
                    int(((r == 0) & (o == 1)).sum()), int(((r == 0) & (o == 0)).sum()))


def agreement_metrics(t: Table2x2) -> dict:
    """Cohen's kappa (with Fleiss-Cohen-Everitt large-sample SE), positive/negative agreement,
    PABAK, discordant counts and exact McNemar p. All values derive from the 2x2 counts only."""
    n = t.n
    if n == 0:
        return {"n": 0, "note": "no paired labels", "discordant": 0,
                "table": {"both_deleted": 0, "ref_only": 0, "other_only": 0, "neither": 0}}
    a, b, c, d = t.n11, t.n10, t.n01, t.n00
    po = (a + d) / n
    p1r, p1o = (a + b) / n, (a + c) / n
    pe = p1r * p1o + (1 - p1r) * (1 - p1o)
    kappa = (po - pe) / (1 - pe) if pe < 1 else math.nan
    se = math.nan
    if pe < 1:
        # Fleiss, Cohen & Everitt (1969) SE of kappa (non-null)
        p = np.array([[a, b], [c, d]], float) / n
        row, col = p.sum(1), p.sum(0)
        term1 = sum(p[i, i] * (1 - (row[i] + col[i]) * (1 - kappa)) ** 2 for i in range(2))
        term2 = (1 - kappa) ** 2 * sum(p[i, j] * (col[i] + row[j]) ** 2
                                       for i in range(2) for j in range(2) if i != j)
        term3 = (kappa - pe * (1 - kappa)) ** 2
        var = (term1 + term2 - term3) / (n * (1 - pe) ** 2)
        se = math.sqrt(max(var, 0.0))
    from scipy.stats import binomtest
    mcnemar_p = binomtest(b, b + c, 0.5).pvalue if (b + c) > 0 else 1.0
    pa = 2 * a / (2 * a + b + c) if (2 * a + b + c) else math.nan
    na = 2 * d / (2 * d + b + c) if (2 * d + b + c) else math.nan
    return {
        "n": n, "table": {"both_deleted": a, "ref_only": b, "other_only": c, "neither": d},
        "discordant": b + c, "flippers_ref_del_to_other_not": b, "flippers_ref_not_to_other_del": c,
        "observed_agreement": po, "kappa": kappa, "kappa_se": se,
        "kappa_ci95": [kappa - 1.96 * se, kappa + 1.96 * se] if not math.isnan(se) else None,
        "positive_agreement": pa, "negative_agreement": na, "pabak": 2 * po - 1,
        "prevalence_ref": p1r, "prevalence_other": p1o, "mcnemar_exact_p": float(mcnemar_p),
    }


# ---- TSS clustering --------------------------------------------------------------------------
def merge_small_sites(tss: pd.Series, min_size: int = MIN_TSS_CLUSTER) -> pd.Series:
    """Sites with < min_size patients are pooled into one 'merged_small' cluster."""
    counts = tss.value_counts()
    small = set(counts[counts < min_size].index)
    return tss.where(~tss.isin(small), "merged_small")


def cluster_summary(tss: pd.Series) -> dict:
    merged = merge_small_sites(tss)
    sizes = merged.value_counts().sort_values(ascending=False)
    return {"n_raw_sites": int(tss.nunique()), "n_clusters_after_merge": int(merged.nunique()),
            "cluster_sizes": {str(k): int(v) for k, v in sizes.items()},
            "bootstrap_unit": ("cluster" if merged.nunique() >= MIN_TSS_CLUSTERS_FOR_CLUSTER_BOOT
                               else "patient")}


# ---- file and lock guards --------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


FROZEN_CODE_FILES = ("trackC_cdkn2a_common.py", "trackC_cdkn2a_stats.py", "trackC_cdkn2a_cohort.py",
                     "trackC_cdkn2a_precision_gate.py", "trackC_cdkn2a_analysis.py")


def frozen_code_hash(src: Path = SRC) -> str:
    """SHA-256 over the analysis code, in a fixed order, with LF-normalised line endings."""
    h = hashlib.sha256()
    for name in FROZEN_CODE_FILES:
        h.update(name.encode())
        h.update((src / name).read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def write_json_new(path: Path, obj) -> Path:
    """Write JSON; refuse to overwrite. Values must be finite or None."""
    path = Path(path)
    if path.exists():
        raise OverwriteRefusedError(f"refusing to overwrite existing output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, default=_json_default, allow_nan=False)
    with open(path, "x", encoding="utf-8") as f:     # 'x' = fail if it appeared meanwhile
        f.write(text + "\n")
    return path


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return [_json_default(x) if isinstance(x, np.generic) else x for x in o.tolist()]
    if isinstance(o, Path):
        return str(o)
    if isinstance(o, (set, tuple)):
        return list(o)
    raise TypeError(f"not JSON serialisable: {type(o)}")


def clean_for_json(obj):
    """Replace NaN/inf floats with None recursively so allow_nan=False never trips."""
    if isinstance(obj, dict):
        return {str(k): clean_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_for_json(v) for v in obj]
    if isinstance(obj, (float, np.floating)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


REQUIRED_LOCK_FIELDS = ("REGISTRATION_URL", "REGISTRATION_TIMESTAMP", "PREREG_TYPE", "ANALYSIS_CODE_SHA256",
                        "PRELOCK_COUNTS_JSON", "PRELOCK_COUNTS_SHA256", "PRECISION_GATE_JSON",
                        "PRECISION_GATE_SHA256", "GATE_MODE", "EXPOSURE_CHECK", "GIT_TAG")
# External registry, or (light pre-registration, user decision 2026-12-15) a public GitHub release tag.
REGISTRY_URL = re.compile(r"^https://(www\.)?(osf\.io|aspredicted\.org|clinicaltrials\.gov)/\S+$")
GITHUB_TAG_URL = re.compile(r"^https://github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+/releases/tag/([A-Za-z0-9_.-]+)$")
PLACEHOLDER = re.compile(r"(TBD|TODO|PENDING|<|>|\?\?|XXX)", re.IGNORECASE)


def parse_lock_file(path: Path) -> dict:
    fields = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = re.match(r"^\s*([A-Z0-9_]+):\s*(.+?)\s*$", line)
        if m:
            fields[m.group(1)] = m.group(2).strip("` ")
    return fields


def git_tag_exists(tag: str, repo: Path = ROOT) -> bool:
    try:
        r = subprocess.run(["git", "tag", "-l", tag], cwd=repo, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return False
    return r.returncode == 0 and r.stdout.strip() == tag


def check_lock(lock_path: Path = LOCK_FILE, src: Path = SRC, root: Path = ROOT,
               check_tag: bool = True) -> dict:
    """Hard gate before any outcome value is read (plan s11, s13). Raises SealedOutcomeError."""
    lock_path = Path(lock_path)
    if not lock_path.exists():
        raise SealedOutcomeError(f"lock file missing: {lock_path}. Outcomes stay sealed.")
    f = parse_lock_file(lock_path)
    missing = [k for k in REQUIRED_LOCK_FIELDS if k not in f]
    if missing:
        raise SealedOutcomeError(f"lock file lacks fields {missing}")
    for k in REQUIRED_LOCK_FIELDS:
        if PLACEHOLDER.search(f[k]):
            raise SealedOutcomeError(f"lock field {k} still a placeholder: {f[k]!r}")
    gh = GITHUB_TAG_URL.match(f["REGISTRATION_URL"])
    if not (REGISTRY_URL.match(f["REGISTRATION_URL"]) or gh):
        raise SealedOutcomeError(f"REGISTRATION_URL is not an OSF/AsPredicted URL or a GitHub release-tag URL: "
                                 f"{f['REGISTRATION_URL']!r}")
    if f["GATE_MODE"] not in ("gate", "planning"):
        raise SealedOutcomeError("GATE_MODE must be 'gate' or 'planning'")
    try:
        datetime.fromisoformat(f["REGISTRATION_TIMESTAMP"].replace("Z", "+00:00"))
    except ValueError as e:
        raise SealedOutcomeError(f"REGISTRATION_TIMESTAMP not ISO 8601: {f['REGISTRATION_TIMESTAMP']!r}") from e
    if f["EXPOSURE_CHECK"] not in ("unexposed", "confirmatory-unblinded"):
        raise SealedOutcomeError("EXPOSURE_CHECK must be 'unexposed' or 'confirmatory-unblinded'")
    code = frozen_code_hash(src)
    if f["ANALYSIS_CODE_SHA256"].lower() != code:
        raise SealedOutcomeError(f"analysis code changed since lock: lock {f['ANALYSIS_CODE_SHA256']} != now {code}")
    for jk, hk in (("PRELOCK_COUNTS_JSON", "PRELOCK_COUNTS_SHA256"), ("PRECISION_GATE_JSON", "PRECISION_GATE_SHA256")):
        p = (root / f[jk]) if not Path(f[jk]).is_absolute() else Path(f[jk])
        if not p.exists():
            raise SealedOutcomeError(f"{jk} not found: {p}")
        if sha256_file(p) != f[hk].lower():
            raise SealedOutcomeError(f"{jk} hash mismatch for {p}")
    gp = (root / f["PRECISION_GATE_JSON"]) if not Path(f["PRECISION_GATE_JSON"]).is_absolute() else Path(f["PRECISION_GATE_JSON"])
    gate_mode = json.loads(gp.read_text(encoding="utf-8")).get("mode")
    if gate_mode != f["GATE_MODE"]:
        raise SealedOutcomeError(f"GATE_MODE {f['GATE_MODE']!r} does not match the gate JSON mode {gate_mode!r}")
    if f["GIT_TAG"] != LOCK_TAG:
        raise SealedOutcomeError(f"GIT_TAG must be {LOCK_TAG}")
    tags = [LOCK_TAG] + ([gh.group(1)] if gh else [])
    if check_tag:
        for tag in tags:
            if not git_tag_exists(tag, root):
                raise SealedOutcomeError(f"git tag {tag} not found; freeze step incomplete")
    f["_tags_required"] = tags
    return f
