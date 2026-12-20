"""Fixed test of the learned design. SYNTHETIC data, new seeds. Rules: see the lock note."""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from integration_qba_blend import GRIDS
from integration_qba_learn import (OUTPUT, baselines, fine_curves, interval, job, point, settings, summary)

VERSION = "v3"
SEED = 1_530_000_001
REPS, N_RANDOM = 250, 54


def main():
    path = OUTPUT / f"integration_learn_test_{VERSION}.json"
    if path.exists():
        raise SystemExit("this test was already used; a new version needs a new VERSION and SEED")
    des = json.loads((OUTPUT / "integration_learn_design.json").read_text())
    old = [s for s in GRIDS["confirm"] if s.hr == 2.5]
    ss = settings("test3", N_RANDOM) + old
    with ProcessPoolExecutor(max_workers=7) as ex:
        arr = np.array(list(ex.map(job, [(s, SEED + i, REPS) for i, s in enumerate(ss)])))
    np.savez_compressed(OUTPUT / f"integration_learn_test_{VERSION}_curves.npz", arr=arr,
                        meta=np.array([[s.beta, s.se, s.sp, s.events, s.n, s.p_fp, s.prevalence] for s in ss]))
    import integration_qba_learn_rescore  # noqa: F401  scores the saved curves (handles failed curves)
    return


if __name__ == "__main__":
    main()
