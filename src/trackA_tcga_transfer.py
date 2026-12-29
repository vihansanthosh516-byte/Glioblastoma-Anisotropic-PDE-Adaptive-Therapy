"""A23-T single-use runner: frozen A23-R CDKN2A rule on TCGA-GBM (STAR counts + ASCAT3).

Rules: paper/trackA_tcga_transfer_prereg_LOCKED_2026-12-28.md. Nothing is refit.
Run from a clean, pushed checkout with the same CACHE and RSCRIPT used for A23-R:

    python src/trackA_tcga_transfer.py CACHE RSCRIPT preflight  # format check on TCGA-LGG files (outside cohort)
    python src/trackA_tcga_transfer.py CACHE RSCRIPT lock       # writes output/trackA_tcga_transfer/lock.json
    python src/trackA_tcga_transfer.py CACHE RSCRIPT verify
    python src/trackA_tcga_transfer.py CACHE RSCRIPT fetch      # downloads and checks md5 only, decodes nothing
    python src/trackA_tcga_transfer.py CACHE RSCRIPT once       # the one run; refuses to repeat
"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
import traceback
import urllib.request

import numpy as np
import pandas as pd

from trackA_a23_rna import ROOT, require, download, verified, parse_star
from trackA_a23_labels import HEADER, COORD, TARGET, MTAP

RECORD = ROOT / "output/trackA_tcga_transfer"
LOCKFILE = RECORD / "lock.json"
OPENED = RECORD / "opened.json"
RESULT = RECORD / "aggregate.json"
PREFLIGHT = RECORD / "preflight.json"
MANIFEST = ROOT / "output/trackA_tcga_manifest.json"
PROTOCOL = ROOT / "paper/trackA_tcga_transfer_prereg_LOCKED_2026-12-28.md"
A23_LOCK = ROOT / "output/trackA_a23_release/lock.json"
A23_LOCK_SHA = "9a739cf886c418a83123ca9e68a5b723ffad292d327d927377baf8665e761ee1"
# Amendment 1 in PROTOCOL: CRAN rebuilt this binary; the A23 build is no longer obtainable.
AMENDED = {"mixtools/libs/x64/mixtools.dll": "bae8360d9a4d476780dc85e10f15aa4868159f7bd8d5bd9fcdfd52abd3083076"}
ENDPOINT = "GDC ASCAT3 (SNP6) GRCh38 CDKN2A gene row. Whole gene min=copy_number=max=0. Mixed excluded."


def now():
    return datetime.now(timezone.utc).isoformat()


def rel(p):
    return p.relative_to(ROOT).as_posix()


def write_once(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(value, indent=2, allow_nan=False) + "\n"
    with path.open("x", encoding="utf-8") as f:
        f.write(text)
    require(json.loads(path.read_text()) == value, "Failed read-back")


def rows():
    return json.loads(MANIFEST.read_text())["cohorts"]["transfer"]["files"]


# ---------- preflight: format only, on files from a different project (TCGA-LGG) ----------

def lgg_file(data_type, workflow):
    body = {"size": 1, "fields": "file_id,file_size,md5sum", "filters": {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-LGG"}},
        {"op": "=", "content": {"field": "data_type", "value": data_type}},
        {"op": "=", "content": {"field": "analysis.workflow_type", "value": workflow}}]}}
    req = urllib.request.Request("https://api.gdc.cancer.gov/files", data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"})
    h = json.load(urllib.request.urlopen(req, timeout=120))["data"]["hits"][0]
    return {"uuid": h["file_id"], "bytes": h["file_size"], "md5": h["md5sum"]}


def dna_format(path):
    """Header and gene coordinates only. Copy-number columns are dropped unread."""
    seen = {}
    with path.open("rt", encoding="utf-8") as s:
        header = s.readline().strip().split("\t")
        for line in s:
            if line.startswith((TARGET, MTAP)):
                f = line.rstrip("\r\n").split("\t")
                seen[f[0].split(".")[0]] = tuple(f[1:5])
    return dict(header_ok=header == HEADER, cdkn2a_coords_ok=seen.get(TARGET) == COORD[TARGET],
                mtap_coords_ok=seen.get(MTAP) == COORD[MTAP])


def rna_format(path):
    genes = pd.read_csv(ROOT / "output/trackA_a23_release/genes.tsv", sep="\t", index_col=0)
    frame, tag = parse_star(path)
    ok_genes = not len(genes.index.difference(frame.index))
    same = ok_genes and genes.equals(frame.reindex(genes.index)[["gene_name", "gene_type"]])
    return dict(gencode_v36_tag=tag == "# gene-model: GENCODE v36", all_model_genes=ok_genes, annotation_equal=bool(same))


def preflight(cache):
    folder = cache / "tcga-preflight-lgg"
    folder.mkdir(exist_ok=True)
    out = {"project": "TCGA-LGG (not in the test cohort)", "time_utc": now()}
    for key, (dt, wf), fn in (("rna", ("Gene Expression Quantification", "STAR - Counts"), rna_format),
                              ("dna", ("Gene Level Copy Number", "ASCAT3"), dna_format)):
        spec = lgg_file(dt, wf)
        path = folder / spec["uuid"]
        if not verified(path, spec):
            download(path, spec)
        out[key] = dict(fn(path), uuid=spec["uuid"])
    out["pass"] = all(v for k in ("rna", "dna") for n, v in out[k].items() if n != "uuid")
    write_once(PREFLIGHT, out)
    print(json.dumps(out, indent=1))


# ---------- lock / verify ----------

def lockdata(cache, rscript):
    from trackA_a23_confirm import digest, environment
    require(digest(A23_LOCK) == A23_LOCK_SHA, "A23-R release changed")
    a23 = json.loads(A23_LOCK.read_text())
    for path, h in a23["sha256"].items():
        if path.startswith("output/trackA_a23_release/"):
            require(digest(ROOT / path) == h, "Frozen model file changed: " + path)
    require(PROTOCOL.exists(), "Rename the draft to _LOCKED first")
    require(json.loads(PREFLIGHT.read_text())["pass"], "Format preflight failed")
    for name, h in a23["cache_sha256"].items():
        h = AMENDED.get(name, h)
        require((cache / name).is_file() and digest(cache / name) == h, "Rival tool file differs from A23: " + name)
    sources = sorted((ROOT / "src").glob("trackA_a23_*.py")) + sorted((ROOT / "src").glob("trackA_a23_*.R"))
    sources += [ROOT / "src/trackA_tcga_transfer.py", ROOT / "src/trackA_tcga_manifest.py"]
    files = [MANIFEST, PROTOCOL, PREFLIGHT, A23_LOCK, *sources]
    return dict(protocol=rel(PROTOCOL), a23_release_lock_sha256=A23_LOCK_SHA,
                manifest_sha256=json.loads(MANIFEST.read_text())["manifest_sha256"], pairs=len(rows()),
                rule="Frozen A23-R primary rule, unchanged. No refit, recalibration or new cutoff. One run.",
                endpoint=ENDPOINT, runtime=environment(cache, rscript),
                sha256={rel(p): digest(p) for p in files}, a23_cache_sha256={**a23["cache_sha256"], **AMENDED})


def check(cache, rscript):
    from trackA_a23_confirm import git
    require(not OPENED.exists() and not RESULT.exists(), "Transfer test already opened")
    locked = json.loads(LOCKFILE.read_text())
    live = lockdata(cache, rscript)
    for k, v in locked.items():
        require(v == live[k], "Locked component changed: " + k)
    commit = git("log", "-1", "--format=%H", "--", rel(LOCKFILE))
    require(len(commit) == 40, "Uncommitted lock")
    branch = git("rev-parse", "--abbrev-ref", "HEAD")
    git("fetch", "origin", branch)
    git("merge-base", "--is-ancestor", commit, "origin/" + branch)
    require(not git("status", "--porcelain"), "Use a clean checkout")
    return commit, branch


def get_files(cache, fetch):
    folder = cache / "sealed-tcga"
    folder.mkdir(exist_ok=True)
    rs = rows()
    def one(spec):
        path = folder / spec["uuid"]
        if fetch and not verified(path, spec):
            download(path, spec)
        require(verified(path, spec), "Missing or corrupt sealed file")
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, [r[k] for r in rs for k in ("rna", "dna")]))
    return rs, folder


# ---------- the one run ----------

def once(cache, rscript, commit, branch, rs, folder):
    from trackA_a23_apply import SCHEME, predict, read_rna, score_digest
    from trackA_a23_confirm import git
    from trackA_a23_labels import assay
    from trackA_a23_metrics import assess
    write_once(OPENED, dict(started_utc=now(), lock_commit=commit, scope="A23-T once only. TCGA-GBM is spent for this rule from here."))
    git("add", "--", rel(OPENED))
    git("commit", "-m", "Track A: mark the one TCGA transfer run before decoding any value", "--", rel(OPENED))
    git("push", "origin", "HEAD:" + branch)
    work = cache / "tcga-once"
    work.mkdir(exist_ok=False)
    try:
        policy = json.loads(SCHEME.read_text())
        genes, tpm, counts, rna_ix, reasons = read_rna(folder, rs)
        scores, details = predict(cache, rscript, genes, tpm, counts, work)
        with (work / "probabilities.npz").open("xb") as f:
            np.savez(f, **scores, rna_ix=rna_ix)
        write_once(RECORD / "predicted.json", dict(predicted_utc=now(), prediction_digest=score_digest(scores),
                                                   rna_exclusions=reasons, details=details))
        good = np.zeros(len(rs), dtype=bool)
        good[rna_ix] = True
        ix, y, groups, disp = assay([folder / r["dna"]["uuid"] for r in rs], good)
        disp["endpoint"] = ENDPOINT
        pos = np.searchsorted(rna_ix, ix)
        require(np.array_equal(rna_ix[pos], ix), "Case ordering drift")
        data = dict(lock_commit=commit, finished_utc=now(), dispositions=disp,
                    scores_sha256=score_digest(scores), prespecified_policy=policy["winner"],
                    unfair_rivals={"rcane": "checkpoint trained on TCGA"})
        if len(y) < 50 or min(np.bincount(y, minlength=2)) < 15:
            data.update(primary_pass=False, stop="Not evaluable: fewer than 50 cases or 15 per class")
        else:
            data.update(assess(y, {k: p[pos] for k, p in scores.items()}, groups, [{k: {"workflow_version": rs[i][k]["workflow_version"] or "none"} for k in ("rna", "dna")} for i in ix], policy))
            referred = scores[policy["winner"]] >= policy["primary_cut"]
            extra = np.setdiff1d(np.arange(len(rna_ix)), pos)
            data["all_rna_workload"] = dict(usable=len(rna_ix), referred=int(referred.sum()),
                deferred=int((~referred).sum()), outside_endpoint=len(extra),
                outside_endpoint_referred=int(referred[extra].sum()), unscorable=len(rs) - len(rna_ix))
        write_once(RESULT, data)
        print(data["dispositions"], data.get("primary_operating"), data["primary_pass"], flush=True)
    except BaseException as exc:
        write_once(RECORD / "failure.json", dict(time_utc=now(), error=type(exc).__name__,
                   where=[Path(t.filename).name + "#" + str(t.lineno) for t in traceback.extract_tb(sys.exc_info()[2])]))
        raise


def main(cache, rscript, op):
    if op == "preflight":
        return preflight(cache)
    if op == "lock":
        require(not OPENED.exists(), "Already opened")
        write_once(LOCKFILE, lockdata(cache, rscript))
        return print("Lock written")
    commit, branch = check(cache, rscript)
    print("Verified lock", commit)
    if op == "verify":
        return
    require(op in ("fetch", "once"), "Use preflight, lock, verify, fetch or once")
    rs, folder = get_files(cache, op == "fetch")
    if op == "once":
        once(cache, rscript, commit, branch, rs, folder)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
