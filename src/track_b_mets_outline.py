"""Track B: outline metastases on the Spanish set and Yale with one frozen tool.

Protocol, pushed first: paper/trackB_mets_hpc_protocol_2026-12-28.md
  python src/track_b_mets_outline.py index  --spain DIR --yale DIR
  python src/track_b_mets_outline.py run    --shard I --shards N
  python src/track_b_mets_outline.py finish
"""
import argparse
import csv
import hashlib
import json
import os
import re
import sys
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(os.environ.get("METS_OUT", ROOT / "output" / "track_b_mets_20261228"))
WEIGHT_MD5 = "5cbb214b74196c985bde38401e0474df"
MED_MAX, MEAN_MAX, MIN_DONE, DEV_SHARE, SMALL = 0.20, 0.50, 0.95, 0.40, 500.0
EXPECT = {"spain_patients": (75, 75), "spain_scans": (593, 593), "yale_patients": (1000, 1430)}
T1C = re.compile(r"(^|[-_ ])(t1w?[-_ ]?(ce|c|gd|post|contrast)|post|ce)([-_ ]|$)", re.I)
YALE = re.compile(r"^(.+?)_(\d{4}-?\d{2}-?\d{2}[-_T:.\d]*?)_([A-Za-z].*)$")
NII = re.compile(r"\.nii(\.gz)?$", re.I)


def split_of(pid):
    h = hashlib.sha256(f"yale-split-v1|{pid}".encode()).hexdigest()[:8]
    return "dev" if int(h, 16) / 2 ** 32 < DEV_SHARE else "test"


def spain_patient(stems):
    """Patient key from file names only: the first rule that gives the expected patient count."""
    rules = [r"^(\d+)", r"^([A-Za-z]+[-_ ]?\d+)", r"^([^_]+)", r"^([^_]+_[^_]+)", r"^([^-]+)"]
    for rule in rules:
        keys = [m.group(1) if (m := re.match(rule, s)) else None for s in stems]
        if None not in keys and EXPECT["spain_patients"][0] <= len(set(keys)) <= EXPECT["spain_patients"][1]:
            return keys
    sys.exit(f"STOP: no name rule gives the expected Spanish patient count. Example names: {stems[:5]}")


def index(a):
    rows = []
    files = {p.name: p for p in sorted(Path(a.spain).rglob("*")) if NII.search(p.name) and not p.name.startswith("._")}
    imgs = [n for n in files if re.search(r"_img\.nii(\.gz)?$", n)]
    pairs = [(n, files.get(n.replace("_img.nii", "_msk.nii"))) for n in imgs]
    pairs = [(n, m) for n, m in pairs if m]
    stems = [re.sub(r"_img\.nii(\.gz)?$", "", n) for n, _ in pairs]
    for s, pid, (n, m) in zip(stems, spain_patient(stems), pairs):
        rows.append(["spain", pid, s, str(files[n].resolve()), str(m.resolve()), ""])
    n_pat = len({r[1] for r in rows})
    check("spain_patients", n_pat), check("spain_scans", len(rows))
    visits, seen = {}, set()
    for p in sorted(Path(a.yale).rglob("*")):
        m = YALE.match(NII.sub("", p.name))
        if not NII.search(p.name) or p.name.startswith("._") or not m:
            continue
        pid, when, seq = m.groups()
        seen.add(seq)
        if T1C.search(seq):
            visits.setdefault((pid, when), p)
    for (pid, when), p in sorted(visits.items()):
        rows.append(["yale", pid, f"{pid}_{when}", str(p.resolve()), "", split_of(pid)])
    print("Yale sequence names:", sorted(seen)[:40])
    check("yale_patients", len({k[0] for k in visits}))
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "index.csv", "w", newline="") as f:
        csv.writer(f).writerows([["cohort", "patient", "scan", "image", "mask", "split"]] + rows)
    print(f"index: spain {len(pairs)} scans / {n_pat} patients; yale {len(visits)} scans / {len({k[0] for k in visits})} patients")


def check(name, n):
    lo, hi = EXPECT[name]
    if not lo <= n <= hi:
        sys.exit(f"STOP: {name} is {n}, expected {lo} to {hi}. Nothing was processed.")


def load_index():
    with open(OUT / "index.csv", newline="") as f:
        return list(csv.DictReader(f))


class Tool:
    def __init__(self, tta=True):
        import brainles_aurora.inferer.model as model
        import torch
        folder = Path(model.__file__).parent.parent / "weights_v1.0.0"
        if hashlib.md5((folder / "t1c-o_best.tar").read_bytes()).hexdigest() != WEIGHT_MD5:
            sys.exit("STOP: AURORA weights do not match the locked MD5.")
        model.check_model_weights = lambda: folder
        from brainles_aurora.inferer import AuroraInferer, AuroraInfererConfig
        from brainles_preprocessing import registration
        import ants
        self.torch, self.ants, self.bet = torch, ants, None
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        self.aurora = AuroraInferer(AuroraInfererConfig(tta=tta, device=self.device.type, log_level=40,
                                                        cuda_devices=os.environ.get("CUDA_VISIBLE_DEVICES", "0")))
        atlas = next(Path(registration.__file__).parent.glob("atlases/*/brats_sri24_skullstripped.nii"))
        self.atlas = ants.image_read(str(atlas))

    def strip(self, path):
        import SimpleITK as sitk
        if self.bet is None:
            from HD_BET.hd_bet_prediction import get_hdbet_predictor
            self.bet = get_hdbet_predictor(False, self.device)
        im = sitk.ReadImage(str(path))
        arr = sitk.GetArrayFromImage(im).astype("float32")
        m = self.bet.predict_single_npy_array(arr[None], {"spacing": list(im.GetSpacing())[::-1]}, None, None, False)
        img = self.ants.image_read(str(path))
        return img.new_image_like(np.where(np.transpose(m, (2, 1, 0)) > 0, img.numpy(), 0).astype("float32"))

    def __call__(self, row, work):
        ants = self.ants
        img = self.strip(row["image"]) if row["cohort"] == "spain" else ants.image_read(row["image"])
        if img.dimension != 3:
            raise ValueError(f"image has {img.dimension} dimensions")
        if not (img.numpy() > 0).any():
            raise ValueError("empty image")
        reg = ants.registration(self.atlas, img, type_of_transform="Rigid", random_seed=1, outprefix=str(work / "reg_"))
        warped = ants.apply_transforms(self.atlas, img, reg["fwdtransforms"], interpolator="linear")
        t1c = work / "t1c.nii.gz"
        ants.image_write(warped, str(t1c))
        self.torch.manual_seed(1), np.random.seed(1)
        seg = self.aurora.infer(t1c=str(t1c), log_file=str(work / "aurora.log"))["segmentation"]
        human, native = None, None
        if row["mask"]:
            m = ants.image_read(row["mask"])
            b = m.new_image_like((m.numpy() > 0).astype("float32"))
            native = float(b.numpy().sum() * np.prod(m.spacing))
            human = ants.apply_transforms(self.atlas, b, reg["fwdtransforms"], interpolator="linear").numpy() >= 0.5
        overlap = float(np.corrcoef(warped.numpy().ravel(), self.atlas.numpy().ravel())[0, 1])
        return np.asarray(seg).astype("uint8"), human, native, overlap


def measure(seg, human, native):
    from scipy.ndimage import label
    core = seg == 2
    lab, n = label(core, np.ones((3, 3, 3)))
    sizes = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    r = {"tool_mm3": float(core.sum()), "lesions": [int(s) for s in sizes]}
    if human is not None:
        keep = np.unique(lab[human & core])
        r |= {"human_mm3": native, "matched_mm3": float(sizes[keep[keep > 0] - 1].sum()),
              "dice": float(2 * (core & human).sum() / max(1, core.sum() + human.sum()))}
    return r


def run(a):
    import tempfile
    import nibabel as nib
    rows = load_index()[a.shard::a.shards]
    done = OUT / "scans"
    done.mkdir(parents=True, exist_ok=True)
    todo = [r for r in rows if not (done / f"{r['cohort']}__{r['scan']}.json").exists()][:a.limit]
    print(f"shard {a.shard}/{a.shards}: {len(todo)} of {len(rows)} scans to do", flush=True)
    tool, bad = Tool(tta=not a.no_tta), 0
    for r in todo:
        stem = done / f"{r['cohort']}__{r['scan']}"
        try:
            with tempfile.TemporaryDirectory() as t:
                seg, human, native, overlap = tool(r, Path(t))
            nib.save(nib.Nifti1Image(seg, np.eye(4)), f"{stem}.nii.gz")
            rec = {k: r[k] for k in ("cohort", "patient", "scan", "split")} | measure(seg, human, native) | {"atlas_corr": overlap}
            tmp = Path(f"{stem}.tmp")
            tmp.write_text(json.dumps(rec))
            tmp.rename(f"{stem}.json")
            Path(f"{stem}.err").unlink(missing_ok=True)
        except Exception:
            bad += 1
            Path(f"{stem}.err").write_text(traceback.format_exc())
    print(f"shard {a.shard}: finished, {bad} failed", flush=True)


def gate(rows, n_expected):
    g = lambda k: np.array([r[k] for r in rows], float)
    lt, lh, lm = np.log(g("tool_mm3") + 1), np.log(g("human_mm3") + 1), np.log(g("matched_mm3") + 1)
    d, dm = np.abs(lt - lh), np.abs(lm - lh)
    ok = lambda x: bool(np.median(x) <= MED_MAX and x.mean() <= MEAN_MAX)
    complete = len(rows) >= MIN_DONE * n_expected
    verdict = "PASS" if ok(d) and complete else "INCONCLUSIVE" if ok(dm) and complete else "FAIL"
    s = lambda x: {"n": int(len(x)), "median": float(np.median(x)), "mean": float(np.mean(x))} if len(x) else {"n": 0}
    by, first = {}, np.zeros(len(rows), bool)
    for i in sorted(range(len(rows)), key=lambda i: natural(rows[i]["scan"])):
        first[i] = rows[i]["patient"] not in by
        by.setdefault(rows[i]["patient"], []).append(i)
    change = np.array([abs((lt[j] - lt[i]) - (lh[j] - lh[i])) for v in by.values() for i, j in zip(v, v[1:])])
    small = g("human_mm3") < SMALL
    return {"verdict": verdict, "processed": len(rows), "expected": n_expected, "main": s(d), "matched": s(dm),
            "dice": s(g("dice")), "patient_averaged": s(np.array([d[v].mean() for v in by.values()])),
            "under_500_mm3": s(d[small]), "at_least_500_mm3": s(d[~small]),
            "first_scan_by_name": s(d[first]), "later_scans": s(d[~first]), "change_error": s(change)}


def natural(s):
    return [(0, int(x), "") if x.isdigit() else (1, 0, x) for x in re.split(r"(\d+)", s)]


def finish(a):
    res = OUT / "gate_result.json"
    if res.exists():
        sys.exit("STOP: the gate was already scored. It runs once.")
    idx = load_index()
    recs = [json.loads((OUT / "scans" / f"{r['cohort']}__{r['scan']}.json").read_text()) for r in idx
            if (OUT / "scans" / f"{r['cohort']}__{r['scan']}.json").exists()]
    pending = [r for r in idx if not any((OUT / "scans" / f"{r['cohort']}__{r['scan']}{e}").exists() for e in (".json", ".err"))]
    if pending:
        sys.exit(f"STOP: {len(pending)} scans were never tried. Resubmit the run job, then finish.")
    sp = [r for r in recs if r["cohort"] == "spain"]
    result = gate(sp, sum(r["cohort"] == "spain" for r in idx))
    table(OUT / "spain.csv", sp)
    test = [r for r in recs if r["split"] == "test"]
    dev = [r for r in recs if r["split"] == "dev"]
    table(OUT / "yale_test_SEALED.csv", test)
    result["yale_test_sha256"] = hashlib.sha256((OUT / "yale_test_SEALED.csv").read_bytes()).hexdigest()
    table(OUT / ("yale_dev.csv" if result["verdict"] == "PASS" else "yale_dev_SEALED.csv"), dev)
    result["yale_counts"] = {n: {"scans": len(v), "patients": len({r["patient"] for r in v})} for n, v in (("dev", dev), ("test", test))}
    result["failed_scans"] = {c: sum(r["cohort"] == c for r in idx) - sum(r["cohort"] == c for r in recs) for c in ("spain", "yale")}
    res.write_text(json.dumps(result, indent=1))
    (OUT / "gate_result_copy.txt").write_text(json.dumps(result, indent=1))
    print(json.dumps(result, indent=1))


def table(path, recs):
    cols = ["cohort", "patient", "scan", "split", "tool_mm3", "human_mm3", "matched_mm3", "dice", "atlas_corr", "lesions"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        w.writerows([[" ".join(map(str, r[c])) if c == "lesions" else r.get(c, "") for c in cols] for r in recs])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    s = p.add_subparsers(dest="cmd", required=True)
    x = s.add_parser("index")
    x.add_argument("--spain", required=True), x.add_argument("--yale", required=True)
    x = s.add_parser("run")
    x.add_argument("--shard", type=int, default=0), x.add_argument("--shards", type=int, default=1)
    x.add_argument("--limit", type=int), x.add_argument("--no-tta", action="store_true", help="smoke test only")
    s.add_parser("finish")
    a = p.parse_args()
    {"index": index, "run": run, "finish": finish}[a.cmd](a)
