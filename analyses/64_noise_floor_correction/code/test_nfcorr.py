import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent))
import numpy as np, nfcorr as C
rng = np.random.default_rng(0)
worst = {}
for L in (1, 4):
    for a in (0.0, 0.5, 1, 2, 3, 5, 10, 30):
        n = 400000
        z = rng.standard_normal((n, 2 * L)); z[:, 0] += a
        M = np.sqrt((z ** 2).sum(1))
        mc = M.mean(); an = float(C.mean_ratio(np.array([a]), L)[0])
        worst[(L, a)] = abs(mc - an) / max(an, 1)
        # inversion of the mean returns a
        inv = float(C.koay_basser(np.array([an]), 1.0, L)[0])
        assert abs(inv - a) < 2e-2 * max(1, a) or a == 0 and inv < 1e-3, (L, a, inv, an)
print({k: round(v, 4) for k, v in worst.items()})
assert max(worst.values()) < 5e-3, "mean formula disagrees with Monte Carlo"
print("ok")
