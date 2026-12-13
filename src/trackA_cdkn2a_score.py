"""Frozen A23-R research scorer. One uncompressed GDC STAR Counts TSV per call."""
import json
from hashlib import sha256
from pathlib import Path
import sys
import tempfile

import numpy as np
import pandas as pd

from trackA_a23_rna import parse_star, require
from trackA_a23_models import designs, probability

ROOT = Path(__file__).resolve().parents[1]
RELEASE = ROOT / "output/trackA_a23_release"
LOCK = "9a739cf886c418a83123ca9e68a5b723ffad292d327d927377baf8665e761ee1"


def assets():
    raw = (RELEASE / "lock.json").read_bytes()
    require(sha256(raw).hexdigest() == LOCK, "Different release")
    hashes = json.loads(raw)["sha256"]
    for name in ("additional.json", "policy.json", "genes.tsv"):
        p = RELEASE / name
        data = p.read_bytes()
        if name.endswith(".tsv"):
            data = data.replace(b"\r\n", b"\n")
        require(sha256(data).hexdigest() == hashes[p.relative_to(ROOT).as_posix()], "Artifact drift")
    return (pd.read_csv(RELEASE/"genes.tsv", sep="\t", index_col=0),
            json.loads((RELEASE/"additional.json").read_text()),
            json.loads((RELEASE/"policy.json").read_text()))


def score(path):
    genes, fit, policy = assets()
    frame, tag = parse_star(Path(path))
    require(tag == "# gene-model: GENCODE v36", "Need GENCODE v36")
    require(not len(genes.index.difference(frame.index)), "Missing or duplicated STAR genes")
    frame = frame.reindex(genes.index)
    require(genes.equals(frame[["gene_name", "gene_type"]]), "Annotation mismatch")
    t = frame.tpm_unstranded.to_numpy(float)
    c = frame.unstranded.to_numpy(float)
    require(np.isfinite(t).all() and (t >= 0).all() and abs(t.sum()-1e6) < 1e4, "Invalid TPM")
    require(np.isfinite(c).all() and (c >= 0).all() and c.sum() > 0 and
            (c == np.floor(c)).all(), "Invalid counts")
    key = policy["winner"]
    x = designs(fit["reference"], genes, np.log2(1+t[None, :]), (key,))[key]
    value = float(probability(fit[key], x)[0])
    require(np.isfinite(value), "Invalid score")
    return dict(raw_score=value, threshold=policy["primary_cut"],
                prioritize_for_research_DNA=value >= policy["primary_cut"])


def fixture():
    from trackA_a23_apply import panel
    genes, fit, policy = assets()
    rng = np.random.default_rng(23)
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"synthetic.tsv"
        for abundance in (0, 500):
            df = genes.copy()
            df["unstranded"] = rng.integers(1, 500, len(df))
            df.loc[fit["reference"]["ids"][:3], "unstranded"] = abundance
            df["tpm_unstranded"] = 1e6 * df.unstranded / df.unstranded.sum()
            def write(table):
                with path.open("w", encoding="utf-8", newline="") as f:
                    f.write("# gene-model: GENCODE v36\n")
                    table.to_csv(f, sep="\t")
            write(df.iloc[::-1])
            actual = score(path)
            expected = panel(genes, np.log2(1+df.tpm_unstranded.to_numpy()[None,:]))[policy["winner"]][0]
            require(abs(actual["raw_score"] - expected) < 1e-12, "Projection mismatch")
            results.append(actual)
        write(df.drop(fit["reference"]["ids"][0]))
        try:
            score(path)
        except ValueError as e:
            require("Missing" in str(e), "Unexpected failure")
        else:
            raise AssertionError("Incomplete panel accepted")
    require(len({r["prioritize_for_research_DNA"] for r in results}) == 2, "Need both actions")
    report = dict(synthetic_only=True, matches_locked_panel=True, missing_gene_rejected=True, examples=results)
    (ROOT/"output/trackA_scorer_fixture.json").write_text(json.dumps(report, indent=2)+"\n")
    return report


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Pass one GDC STAR Counts TSV or --fixture")
    print(json.dumps(fixture() if sys.argv[1] == "--fixture" else score(sys.argv[1])))
