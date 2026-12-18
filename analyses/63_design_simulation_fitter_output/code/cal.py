"""cal — fraction-scale calibration of the noise-free fitter (reference environment). How far logit NDI moves when only the fraction is shifted by θ, with no relaxation (TE = 0).
Output out/cal.json — per scenario θ_nominal · θ_cal (= ROI mean of [logit NDI(ν_r e^θ) − logit NDI(ν_r)]) · values per gradient scheme. Empirical slope = θ_cal / θ.
"""
import json, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as K
from fitter import Fitter
from design_sim import model as M

out = sys.argv[1]
res = {}
lg = lambda p: np.log(p / (1 - p))
for scheme in ("P2a", "P2b"):
    lib = K.Library(scheme)
    fit = Fitter(lib, f"/dev/shm/dmrisim_cal")
    for scen in ("S1b", "S1e"):
        th = M.theta_of(scen)
        lognu = np.stack([K.LOGIT_NU, K.LOGIT_NU + th])                       # (2, 27)
        d = dict(lognu=lognu, r2in=np.zeros(2), r2en=np.zeros(2), site=np.zeros(2, int), pv_site=np.zeros(8),
                 pv_common=np.zeros((2, 27)), pv_ser=np.zeros((K.NSER, 2, 27)),
                 fdir=np.broadcast_to(np.arange(8), (2, 27, 8)).copy())
        K.V_VOX_SAVE = K.V_VOX
        X = K.voxel_signals(lib, d, np.arange(2), np.zeros(2), 0, np.inf, None, True)
        r = fit.fit(X)[:, 0].reshape(2, 27, 8).mean(-1)
        res.setdefault(scen, {"theta_nominal": th})[scheme] = float((lg(r[1]) - lg(r[0])).mean())
for scen, v in res.items():
    v["theta_cal"] = float(np.mean([v["P2a"], v["P2b"]]))
    v["slope"] = v["theta_cal"] / v["theta_nominal"]
res["S0"] = dict(theta_nominal=0.0, theta_cal=0.0, slope=1.0)
for s in ("S2b", "S2e"):
    res[s] = dict(theta_nominal=0.0, theta_cal=0.0, slope=1.0)
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
