"""PRACTICE ONLY (spent labs, SIMULATED survival): `doubt` = our rule, but each label guess w is pulled toward 50% by a share eps before its test value is computed,
so patients where the RNA is confidently wrong can still be picked. Usage: seed_base worlds_per_cell [ways, comma separated]"""
import json
import sys

import integration_rna_choice_test as Q


doubt = Q.doubt


EPS = {f"doubt{int(100 * e):02d}": e for e in (.05, .1, .2, .4, .7)}
Q.WAVE.update({k: doubt(e) for k, e in EPS.items()})
Q.RIVALS = ("residual", "residual_waves", "influence_waves")
Q.WAYS = Q.RIVALS + ("fixed_waves",) + (tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else tuple(EPS)) + ("ours",)

if __name__ == "__main__":
    Q.run(True, int(sys.argv[1]), int(sys.argv[2]))
