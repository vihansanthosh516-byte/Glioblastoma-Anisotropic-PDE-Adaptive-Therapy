"""Inputs, track interfaces and refusal guards for the loop-4 integration.

Plan: paper/integration_plan_loop5_2026-12-14.md (loop 4 + section 0b).

* LITERATURE holds the literature inputs exactly as the plan states them, with source tags.
* Track B and Track C enter only through two named files written by those tracks:
      output/trackB_integration_inputs.json
      output/trackC_integration_inputs.json
  Their schema ("integration-io/1") is defined and validated here. Pre-lock files such as
  output/trackB_dates_only_prelock_2026-12-13.json do not satisfy the interface.
* Track A enters only through its locked handoff JSON (Codex worktree a23), counts only.
* `require_real_inputs` refuses to run the real analysis until both track files, the
  integration lock file paper/integration_lock_2026-12-13.md with a REGISTRATION_URL, and a
  matching SHA-256 manifest exist.

This module never opens raw clinical tables. The Track C validator rejects any key that names
an outcome, so outcome-derived numbers cannot reach the integration by this route.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SCHEMA = "integration-io/1"
TRACKB_REL = Path("output") / "trackB_integration_inputs.json"
TRACKC_REL = Path("output") / "trackC_integration_inputs.json"
LOCK_REL = Path("paper") / "integration_lock_2026-12-13.md"
TRACKA_HANDOFF = Path(r"C:\Users\vihan\.codex\worktrees\a23\science\output\trackA_handoff_2026-12-13.json")


class IntegrationLockError(RuntimeError):
    """The real analysis is not allowed to run yet."""


class IntegrationInputError(ValueError):
    """A track input file exists but violates the interface."""


# --------------------------------------------------------------------------- literature

LITERATURE: dict = {
    "prevalence": {"base": 0.57, "sensitivity": [0.40, 0.65],
                   "source": "Noack 2024 abstract [S2-1]; TCGA overlap unknown; design input only"},
    "q3_hr_pairs": [[1.0, 1.5], [1.5, 2.0]],
    "q3_accuracy_grid": [0.80, 0.90, 0.95, 0.99],
    "enrolment_assays": [
        {"assay": "MTAP IHC (trial assay), IDH-wt glioma", "se": 0.941, "sp": 0.983,
         "source": "Pichardo-Rojas 2025, Neurology, doi 10.1212/WNL.0000000000212425 (snippet [S4-1])"},
        {"assay": "MTAP IHC, gliomas", "se": 0.923, "sp": 0.975,
         "source": "Dono 2025, PMC12199257 (snippet [S4-1])"},
    ],
    "dna_accuracy_grid": [0.90, 0.95, 0.99],
    "transport_psp": [
        {"study": "Radbruch 2015", "events": 9, "total": 79, "tag": "[C]", "primary_verified": True},
        {"study": "Kong 2011", "events": 23, "total": 73, "tag": "[R]", "primary_verified": False},
        {"study": "Linhares", "events": 10, "total": 42, "tag": "[R]", "primary_verified": False},
    ],
    "transport_tau_fixed": [0.0, 0.58, 1.0],
    "transport_tau_halfnormal_scale": 1.0,
    "tcga_pfi_false_event_share": [0.0, 0.10, 0.20, 0.30],
    "brandes_mgmt_psp": {"methylated": [21, 23], "unmethylated": [11, 27], "tag": "[C]",
                         "use": "TMZ-unknown scenario only (different denominator)"},
    "published_rows": [
        {"study": "Ma 2020", "endpoint": "OS", "hr": 1.57, "ci": [1.003, 2.46], "events": None,
         "adjustment_set": None, "contains_tcga": False, "tag": "[C]"},
        {"study": "Ma 2020", "endpoint": "PFS", "hr": 1.57, "ci": [1.04, 2.36], "events": None,
         "adjustment_set": None, "contains_tcga": False, "tag": "[C]", "role": "primary",
         "rano_type": None, "tmz_chemoradiation": None, "progression_from_first_post_rt_scan": None},
        {"study": "Ma 2020 RT+TMZ", "endpoint": "PFS", "hr": 2.02, "ci": [1.20, 3.41], "events": None,
         "adjustment_set": None, "contains_tcga": False, "tag": "[C]", "role": "sensitivity",
         "rano_type": None, "tmz_chemoradiation": True, "progression_from_first_post_rt_scan": None},
        {"study": "Hsu 2022 composite", "endpoint": "OS", "hr": 2.192, "ci": [1.343, 3.578],
         "events": None, "adjustment_set": None, "contains_tcga": False, "tag": "[C]",
         "role": "definition-mismatch scenario only"},
        {"study": "Kim 2026 Asan", "endpoint": "PFS", "hr": 1.40, "ci": [1.05, 1.85], "events": None,
         "adjustment_set": None, "contains_tcga": False, "tag": "[C]",
         "role": "used only if n, events, covariates extracted at lock",
         "rano_type": None, "tmz_chemoradiation": None, "progression_from_first_post_rt_scan": None},
    ],
    # Plan [H] counts as quoted in integration_plan_loop3 section 4 and plan v11 section 3.
    "track_a_locked": {"tp": 29, "fn": 1, "tn": 24, "fp": 8, "mixed_unresolved": 13, "n_calls": 75},
}


# --------------------------------------------------------------------------- helpers

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_lf(path: Path) -> str:
    """SHA-256 after CRLF -> LF, so a git checkout with autocrlf does not change the hash."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def clopper_pearson(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    if not 0 <= k <= n or n <= 0:
        raise IntegrationInputError(f"invalid binomial counts k={k}, n={n}")
    a = (1 - level) / 2
    lo = 0.0 if k == 0 else float(stats.beta.ppf(a, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1 - a, k + 1, n - k))
    return lo, hi


def _nonneg_int(v, where: str) -> int:
    if isinstance(v, bool) or not isinstance(v, int) or v < 0:
        raise IntegrationInputError(f"{where} must be a non-negative integer, got {v!r}")
    return v


def _load_json(path: Path) -> dict:
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except json.JSONDecodeError as exc:
        raise IntegrationInputError(f"{path}: not valid JSON ({exc})") from exc
    if not isinstance(data, dict):
        raise IntegrationInputError(f"{path}: top level must be an object")
    return data


_URL = re.compile(r"^https?://[^\s<>]+\.[^\s<>]+$")


def _check_common(data: dict, track: str, path: Path) -> None:
    if data.get("schema") != SCHEMA:
        raise IntegrationInputError(f"{path}: schema must be {SCHEMA!r}")
    if data.get("track") != track:
        raise IntegrationInputError(f"{path}: track must be {track!r}")
    for key in ("plan_file", "prereg_tag"):
        if not isinstance(data.get(key), str) or not data[key].strip():
            raise IntegrationInputError(f"{path}: missing {key}")
    url = data.get("registration_url")
    if not isinstance(url, str) or not _URL.match(url.strip()):
        raise IntegrationInputError(f"{path}: registration_url must be an http(s) URL")
    gen = data.get("generated_by")
    if not isinstance(gen, dict) or not re.fullmatch(r"[0-9a-f]{64}", str(gen.get("sha256", ""))):
        raise IntegrationInputError(f"{path}: generated_by.sha256 must be a 64-hex SHA-256")


# --------------------------------------------------------------------------- Track B
# Plan loop 5, 0b-D3: B2 follows Track B's exhaustive section 9 (rows a-f in
# paper/trackB_plan_loop5_2026-12-14.md). Only row (a), CI lower bound > 0.40, is excluded
# from transport; the integration needs no other row distinction.

B2_EXCLUDE_LOWER_BOUND = 0.40
B2_RULE = "trackB_loop5_section9"


@dataclass(frozen=True)
class TrackBInputs:
    b2_numerator: int
    b2_denominator: int
    b2_ci: tuple[float, float]
    b2_row: str
    b2_by_mgmt: dict | None
    exposure_status: str
    sha256: str


def validate_track_b(path: Path) -> TrackBInputs:
    data = _load_json(path)
    _check_common(data, "B", path)
    status = data.get("exposure_status")
    if status not in ("unexposed", "possibly_exposed", "exposed"):
        raise IntegrationInputError(f"{path}: exposure_status must be unexposed|possibly_exposed|exposed")
    b2 = data.get("b2")
    if not isinstance(b2, dict):
        raise IntegrationInputError(f"{path}: missing b2 block")
    k = _nonneg_int(b2.get("numerator"), "b2.numerator")
    n = _nonneg_int(b2.get("denominator"), "b2.denominator")
    if n == 0 or k > n:
        raise IntegrationInputError(f"{path}: b2 needs 0 <= numerator <= denominator, denominator > 0")
    lo, hi = clopper_pearson(k, n)
    ci = b2.get("ci95")
    if not (isinstance(ci, list) and len(ci) == 2 and all(isinstance(c, (int, float)) for c in ci)):
        raise IntegrationInputError(f"{path}: b2.ci95 must be [lo, hi]")
    if abs(ci[0] - lo) > 1e-4 or abs(ci[1] - hi) > 1e-4:
        raise IntegrationInputError(
            f"{path}: b2.ci95 {ci} disagrees with Clopper-Pearson {lo:.4f}-{hi:.4f} for {k}/{n}")
    row = data.get("b2_decision_row")
    if row not in ("a", "b", "c", "d", "e", "f"):
        raise IntegrationInputError(f"{path}: b2_decision_row must be one of a-f (Track B loop 5 section 9)")
    if (row == "a") != (lo > B2_EXCLUDE_LOWER_BOUND):
        raise IntegrationInputError(
            f"{path}: b2_decision_row {row!r} inconsistent with CI lower bound {lo:.4f} (row a iff lower bound > 0.40)")
    by_mgmt = data.get("b2_by_mgmt")
    if by_mgmt is not None:
        if not isinstance(by_mgmt, dict) or not {"methylated", "unmethylated"} <= set(by_mgmt):
            raise IntegrationInputError(f"{path}: b2_by_mgmt needs methylated and unmethylated")
        for grp, cell in by_mgmt.items():
            kk = _nonneg_int(cell.get("numerator"), f"b2_by_mgmt.{grp}.numerator")
            nn = _nonneg_int(cell.get("denominator"), f"b2_by_mgmt.{grp}.denominator")
            if kk > nn:
                raise IntegrationInputError(f"{path}: b2_by_mgmt.{grp} numerator > denominator")
    return TrackBInputs(k, n, (lo, hi), row, by_mgmt, status, sha256_file(path))


def b2_joins_transport(ci_lower: float, rule: str) -> bool:
    """Plan loop 5 0b-D3: B2 is the 4th transport row unless its CI lower bound exceeds 0.40."""
    if rule != B2_RULE:
        raise IntegrationLockError(f"B2_TRANSPORT_RULE must be {B2_RULE!r}, got {rule!r}")
    return ci_lower <= B2_EXCLUDE_LOWER_BOUND


# --------------------------------------------------------------------------- Track C

FORBIDDEN_KEYS = {
    "pfi", "pfi.time", "os", "os.time", "dss", "dss.time", "dfi", "dfi.time", "hr", "log_hr",
    "hazard_ratio", "delta", "c1", "c2", "survival", "death", "vital_status", "response",
    "anonymdeath", "events", "event", "time_to_event",
}
FORBIDDEN_PREFIXES = ("response_", "pfi_", "os_", "dss_", "dfi_", "hr_", "surv")


def _scan_forbidden(obj, path: str = "") -> list[str]:
    hits = []
    if isinstance(obj, dict):
        for key, val in obj.items():
            k = str(key).lower()
            if k in FORBIDDEN_KEYS or k.startswith(FORBIDDEN_PREFIXES):
                hits.append(f"{path}/{key}")
            hits += _scan_forbidden(val, f"{path}/{key}")
    elif isinstance(obj, list):
        for i, val in enumerate(obj):
            hits += _scan_forbidden(val, f"{path}[{i}]")
    return hits


@dataclass(frozen=True)
class TrackCInputs:
    c0_tables: dict
    c0_lower_bounds: dict
    covariates: dict
    sha256: str


C0_CELLS = ("both_del", "ref_only", "alt_only", "neither")


def c0_lower_bound(table: dict) -> float:
    """Plan section 4 C0 rule: disagreement d implies at least one caller has error >= d/2.

    Returned as a lower bound on label error on the discordant set; never an accuracy.
    """
    cells = [_nonneg_int(table.get(c), f"c0.{c}") for c in C0_CELLS]
    n = sum(cells)
    if n == 0:
        raise IntegrationInputError("empty C0 table")
    return (cells[1] + cells[2]) / n / 2.0


def validate_track_c(path: Path) -> TrackCInputs:
    data = _load_json(path)
    _check_common(data, "C", path)
    hits = _scan_forbidden(data)
    if hits:
        raise IntegrationInputError(f"{path}: outcome-named keys are not allowed: {hits}")
    if data.get("contains_outcomes") is not False:
        raise IntegrationInputError(f"{path}: contains_outcomes must be false")
    c0 = data.get("c0")
    if not isinstance(c0, dict) or not isinstance(c0.get("tables"), dict) or not c0["tables"]:
        raise IntegrationInputError(f"{path}: missing c0.tables")
    bounds = {name: c0_lower_bound(tab) for name, tab in c0["tables"].items()}
    cov = data.get("covariates")
    if not isinstance(cov, dict):
        raise IntegrationInputError(f"{path}: missing covariates block")
    prev = cov.get("cdkn2a_hd_prevalence")
    if not isinstance(prev, (int, float)) or not 0 < prev < 1:
        raise IntegrationInputError(f"{path}: covariates.cdkn2a_hd_prevalence must be in (0, 1)")
    mg = cov.get("mgmt_methylated_by_cdkn2a")
    if not isinstance(mg, dict) or not {"hd", "no_hd"} <= set(mg):
        raise IntegrationInputError(f"{path}: covariates.mgmt_methylated_by_cdkn2a needs hd and no_hd")
    for grp in ("hd", "no_hd"):
        m = _nonneg_int(mg[grp].get("methylated"), f"mgmt.{grp}.methylated")
        k = _nonneg_int(mg[grp].get("known"), f"mgmt.{grp}.known")
        if k == 0 or m > k or m == 0 or m == k:
            raise IntegrationInputError(f"{path}: mgmt.{grp} needs 0 < methylated < known")
    age = cov.get("age_mean_sd_by_cdkn2a")
    if not isinstance(age, dict) or not {"hd", "no_hd"} <= set(age):
        raise IntegrationInputError(f"{path}: covariates.age_mean_sd_by_cdkn2a needs hd and no_hd")
    for grp in ("hd", "no_hd"):
        vals = age[grp]
        if not (isinstance(vals, list) and len(vals) == 2 and vals[1] > 0):
            raise IntegrationInputError(f"{path}: age_mean_sd_by_cdkn2a.{grp} must be [mean, sd>0]")
    return TrackCInputs(c0["tables"], bounds, cov, sha256_file(path))


def scenario_overrides_from_track_c(c: TrackCInputs) -> dict:
    """Covariate structure for the simulator from Track C's covariate-only export."""
    mg = c.covariates["mgmt_methylated_by_cdkn2a"]
    p1 = mg["hd"]["methylated"] / mg["hd"]["known"]
    p0 = mg["no_hd"]["methylated"] / mg["no_hd"]["known"]
    age = c.covariates["age_mean_sd_by_cdkn2a"]
    pooled_sd = math.sqrt((age["hd"][1] ** 2 + age["no_hd"][1] ** 2) / 2.0)
    out = {
        "prevalence_tcga": float(c.covariates["cdkn2a_hd_prevalence"]),
        "mgmt_prev_x0": p0,
        "mgmt_logor_x": math.log(p1 / (1 - p1)) - math.log(p0 / (1 - p0)),
        "age_shift_x": (age["hd"][0] - age["no_hd"][0]) / pooled_sd,
    }
    kps = c.covariates.get("kps_shift_sd_by_cdkn2a")
    if isinstance(kps, (int, float)):
        out["kps_shift_x"] = float(kps)
    return out


# --------------------------------------------------------------------------- Track A
# Plan loop 5, 0b-D8: exact schema and hash of the locked handoff (Codex worktree a23).
TRACKA_SHA256 = "a98a39a1ae5e3a826e98122bbaf1253723f23808043f32ce62828f375f637f74"


def load_track_a(path: Path = TRACKA_HANDOFF, expected_sha256: str = TRACKA_SHA256) -> dict:
    """Locked Track A RNA-label 2 x 2 (counts only).

    Reads `confusion.{tp, fp, tn, fn}`, checks them against the plan-locked counts and against
    `operating.sensitivity` / `operating.specificity` (numerator, denominator), and refuses if
    the file hash differs from `expected_sha256`.
    """
    if not path.exists():
        raise IntegrationInputError(f"Track A handoff not found: {path}")
    digest = sha256_file(path)
    if digest != expected_sha256:
        raise IntegrationInputError(f"{path}: SHA-256 {digest} differs from locked {expected_sha256}")
    data = _load_json(path)
    conf = data.get("confusion")
    if not isinstance(conf, dict):
        raise IntegrationInputError(f"{path}: missing confusion block")
    got = {k: _nonneg_int(conf.get(k), f"confusion.{k}") for k in ("tp", "fn", "tn", "fp")}
    want = {k: LITERATURE["track_a_locked"][k] for k in ("tp", "fn", "tn", "fp")}
    if got != want:
        raise IntegrationInputError(f"{path}: confusion {got} differs from plan-locked {want}")
    op = data.get("operating")
    if not isinstance(op, dict):
        raise IntegrationInputError(f"{path}: missing operating block")
    for name, num, den in (("sensitivity", got["tp"], got["tp"] + got["fn"]),
                           ("specificity", got["tn"], got["tn"] + got["fp"])):
        blk = op.get(name)
        if not isinstance(blk, dict) or blk.get("numerator") != num or blk.get("denominator") != den:
            raise IntegrationInputError(f"{path}: operating.{name} must be {num}/{den}")
    return {**got, "sha256": digest}


def jeffreys_priors(counts: dict) -> dict:
    """Plan loop 5 0b-D11: Beta(tp + 0.5, fn + 0.5) for Se and Beta(tn + 0.5, fp + 0.5) for Sp."""
    return {"se": (counts["tp"] + 0.5, counts["fn"] + 0.5), "sp": (counts["tn"] + 0.5, counts["fp"] + 0.5)}


PBA_DRAWS = 200  # plan loop 5 0b-D11


# --------------------------------------------------------------------------- lock + guard

@dataclass(frozen=True)
class LockInfo:
    registration_url: str
    b2_transport_rule: str
    manifest: dict
    git_tag: str


# "sha256:" hashes raw bytes (JSON exports, Track A handoff); "sha256lf:" hashes LF-normalised text.
_MANIFEST_LINE = re.compile(r"^\s*-?\s*(sha256|sha256lf):\s*([0-9a-f]{64})\s+(.+?)\s*$", re.IGNORECASE)


def check_git_tag(tag: str, lock_path: Path, root: Path) -> None:
    """The tag named in the lock must exist locally and contain this exact lock file."""
    def git(*args: str) -> subprocess.CompletedProcess:
        return subprocess.run(["git", "-C", str(root), *args], capture_output=True, timeout=60)

    if git("rev-parse", "-q", "--verify", f"refs/tags/{tag}^{{commit}}").returncode != 0:
        raise IntegrationLockError(f"git tag {tag!r} does not exist; commit the lock, then create and push the tag")
    shown = git("show", f"refs/tags/{tag}:{lock_path.relative_to(root).as_posix()}")
    if shown.returncode != 0:
        raise IntegrationLockError(f"git tag {tag!r} does not contain {lock_path.name}")
    if shown.stdout.replace(b"\r\n", b"\n") != lock_path.read_bytes().replace(b"\r\n", b"\n"):
        raise IntegrationLockError(f"{lock_path.name} differs from the version in git tag {tag!r}")


def parse_lock(path: Path, root: Path) -> LockInfo:
    text = path.read_text(encoding="utf-8")
    url = None
    rule = None
    tag = None
    manifest = {}
    kinds = {}
    for line in text.splitlines():
        m = re.match(r"^\s*REGISTRATION_URL:\s*(\S.*?)\s*$", line)
        if m:
            url = m.group(1)
        m = re.match(r"^\s*B2_TRANSPORT_RULE:\s*(\S+)\s*$", line)
        if m:
            rule = m.group(1)
        m = _MANIFEST_LINE.match(line)
        if m:
            manifest[m.group(3).strip("`")] = m.group(2).lower()
            kinds[m.group(3).strip("`")] = m.group(1).lower()
        m = re.match(r"^\s*GIT_TAG:\s*([A-Za-z0-9._/-]+)\s*$", line)
        if m:
            tag = m.group(1)
    if url is None or not _URL.match(url):
        raise IntegrationLockError(f"{path}: REGISTRATION_URL missing or not an http(s) URL")
    if rule != B2_RULE:
        raise IntegrationLockError(f"{path}: B2_TRANSPORT_RULE must be {B2_RULE}")
    if tag is None or not url.endswith(f"/{tag}"):
        raise IntegrationLockError(f"{path}: GIT_TAG missing or not the tag in REGISTRATION_URL")
    if not manifest:
        raise IntegrationLockError(f"{path}: SHA-256 manifest is empty")
    for rel, digest in manifest.items():
        p = Path(rel)
        p = p if p.is_absolute() else root / p
        if not p.exists():
            raise IntegrationLockError(f"locked file missing: {rel}")
        if (sha256_lf(p) if kinds[rel] == "sha256lf" else sha256_file(p)) != digest:
            raise IntegrationLockError(f"locked file changed since lock: {rel}")
    return LockInfo(url, rule, manifest, tag)


@dataclass(frozen=True)
class RealInputs:
    lock: LockInfo
    track_b: TrackBInputs
    track_c: TrackCInputs


def require_real_inputs(root: Path = PROJECT_ROOT) -> RealInputs:
    """Refuse the real analysis unless lock file, Track B and Track C exports all pass."""
    missing = [str(rel) for rel in (LOCK_REL, TRACKB_REL, TRACKC_REL) if not (root / rel).exists()]
    if missing:
        raise IntegrationLockError(
            "real integration refused; missing: " + ", ".join(missing)
            + ". Track B/C results and the registered lock must exist first.")
    # Two-stage lock: the plan is registered first (REGISTRATION_URL); the lock file is completed
    # once the Track B/C exports exist, and its manifest must hash them along with plan and code.
    lock = parse_lock(root / LOCK_REL, root)
    for rel in (TRACKB_REL, TRACKC_REL):
        if str(rel).replace("\\", "/") not in {k.replace("\\", "/") for k in lock.manifest}:
            raise IntegrationLockError(f"lock manifest must hash {rel}")
    check_git_tag(lock.git_tag, root / LOCK_REL, root)
    return RealInputs(lock, validate_track_b(root / TRACKB_REL), validate_track_c(root / TRACKC_REL))
