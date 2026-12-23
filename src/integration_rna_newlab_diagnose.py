"""After the FAILED third test (labs now spent): why was the robust joint fit so bad in GLASS? Uses true DNA calls. No survival is used."""
import numpy as np

import integration_rna_newlab_test as T

H = T.H
auc = lambda u, y: float(np.mean([(a < u[~y]).mean() + .5 * (a == u[~y]).mean() for a in u[y]]))
for k, (u, y, z, _) in {"TCGA": (*H.load()[:3], {}), **T.labs()}.items():
    g = (z[:, 2] == 1) & (z[:, 3] == 1)
    for nm, s in (("all", np.ones(len(u), bool)), ("grade4 IDHwt", g)):
        a, b = u[s & y], u[s & ~y]
        print(f"{k:<16}{nm:<13} loss {len(a):>3} of {s.sum():>3}  AUC {auc(u[s], y[s]):.3f}  loss mean {a.mean():.2f} sd {a.std():.2f}  no-loss mean {b.mean():.2f} sd {b.std():.2f}  gap in SDs {(b.mean() - a.mean()) / u[s].std():.2f}")
