"""Synthetic reconciliation (PLAN.md). No participant file is opened."""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import json, math, pathlib, sys
import numpy as np
D = pathlib.Path(__file__).resolve().parent
R = D.parent
sys.path[:0] = [str(R / "calib_2026-12-11/code/e2"), str(R.parent / "rev_v18/bias_compare/code")]
import e2_lib as L, e2_expect as X, e2_phase1_unit as U, bias_lib as B
T2 = (82.5, 52.0, 1000.0)
NUS = [round(0.30 + 0.05 * i, 2) for i in range(10)]
ODIS, FS, FD = (0.10, 0.20, 0.30), (0.0, 0.08), (0, 3)
KEYS = ("P1", "P2", "P4", "P5", "P6")
cfg = L.load_module("config", L.MODULE_PATHS["config.py"])
lg = lambda p: np.log(p / (1 - p))


def sig(comp, nu, odi, f, fd, te, mode, ai=1.0, ae=1.0, t2=T2):
    wi, we, wz = (math.exp(-te / t) for t in t2)
    k, d = cfg.odi_to_kappa(odi), cfg.FIBRE_DIRS[fd]
    app = nu * wi / (nu * wi + (1 - nu) * we)
    if mode == "TRUE": tie = nu
    elif mode == "FITTED": tie = app
    else: tie = nu * wi * ai / (nu * wi * ai + (1 - nu) * we * ae)
    return 1000.0 * ((1 - f) * (nu * wi * ai * comp.e_in(k, d) + (1 - nu) * we * ae * comp.e_en(tie, k, d)) + f * wz * comp.e_iso), app


def fit(comp, rows, tag):
    return X.fit_rows(D / "work" / tag, comp.bvals, comp.bvecs, np.array(rows))[0]


def grid(comp, tag):
    st = [(n, o, f, d) for n in NUS for o in ODIS for f in FS for d in FD]
    rows, ix, app = [], {}, {}
    for s, x in enumerate(st):
        for te in (72.0, 102.0):
            for m in ("TRUE", "FITTED"):
                v, a = sig(comp, *x, te, m); app[(s, te)] = a
                ix[(s, te, m, "base")] = len(rows); rows.append(v)
            for g in KEYS:
                ai, ae, _ = L.amps(g, te)
                for m in ("TRUE", "FITTED", "FOLLOW"):
                    ix[(s, te, m, g)] = len(rows); rows.append(sig(comp, *x, te, m, ai, ae)[0])
    nd = np.clip(fit(comp, rows, tag), 1e-6, 1 - 1e-6)
    dl = lambda s, te, m, g: lg(nd[ix[(s, te, m, g)]]) - lg(nd[ix[(s, te, "FITTED" if m == "FOLLOW" else m, "base")]])
    out = {}
    for g in KEYS:
        p72, p102 = L.amps(g, 72.0)[2], L.amps(g, 102.0)[2]
        for m in ("TRUE", "FITTED", "FOLLOW"):
            for n in NUS:
                S = [i for i, x in enumerate(st) if x[0] == n]
                a, b = np.array([dl(s, 72.0, m, g) for s in S]), np.array([dl(s, 102.0, m, g) for s in S])
                out[f"{g}|{m}|nu{n:.2f}"] = dict(app72=float(np.mean([app[(s, 72.0)] for s in S])), app102=float(np.mean([app[(s, 102.0)] for s in S])),
                    within72=float((a / p72).mean()), within102=float((b / p102).mean()), between=float(((b - a) / (p102 - p72)).mean()),
                    within72_f0=float((a / p72)[[k for k, s in enumerate(S) if st[s][2] == 0.0]].mean()))
    return out


def c3(comp, mode):
    res = {}
    for nm, g in (("T2_both", "P2"), ("T2_en", "P1")):
        for nu in (0.46, 0.60):
            types = [(o, d) for o in (0.10, 0.20, 0.30) for d in (0, 3)]
            l = {}
            for te in (70.0, 100.0):
                ci, ce = 1.0984 if nm == "T2_both" else 1.0, 1.0984
                ai, ae = math.exp(-te * (1 / (T2[0] * ci) - 1 / T2[0])), math.exp(-te * (1 / (T2[1] * ce) - 1 / T2[1]))
                r0 = [sig(comp, nu, o, 0.08, d, te, mode)[0] for o, d in types]; r1 = [sig(comp, nu, o, 0.08, d, te, mode, ai, ae)[0] for o, d in types]
                nd = fit(comp, r0 + r1, "c3"); l[te] = lg(nd[6:].mean()) - lg(nd[:6].mean())
            den = 30.0 * B.eq5(B.base(), B.base(t2in=T2[0] * (1.0984 if nm == "T2_both" else 1), t2en=T2[1] * 1.0984))
            res[f"{nm}|{nu}"] = float((l[100.0] - l[70.0]) / den)
    return res


if __name__ == "__main__":
    pr = B.Library("P2b")
    P2b, W = L.Comp(pr.bvals, pr.bvecs), L.Comp(*U.reviewer_scheme())
    P2b.bvecs, W.bvecs = np.asarray(pr.bvecs, float), np.asarray(U.reviewer_scheme()[1], float)
    C3 = {"T2_both|0.46": 1.2729804, "T2_both|0.6": 0.9189, "T2_en|0.46": 1.1435, "T2_en|0.6": 0.6719637}
    k1 = c3(P2b, "TRUE"); k1f = c3(P2b, "FITTED")
    ok1 = all(abs(k1[k] - v) <= 0.02 for k, v in C3.items()); ctl = not all(abs(k1f[k] - v) <= 0.02 for k, v in C3.items())
    eq = (70.0, 70.0, 1000.0)
    ra = [sig(W, n, 0.2, 0.08, 0, 72.0, "TRUE", t2=eq)[0] for n in NUS]; rb = [sig(W, n, 0.2, 0.08, 0, 72.0, "FITTED", t2=eq)[0] for n in NUS]
    k3 = float(np.abs(fit(W, ra, "k3a") - fit(W, rb, "k3b")).max())
    res = dict(K1=dict(expected=C3, TRUE=k1, FITTED=k1f, passed=ok1, control_fails=ctl), K3=dict(max_abs=k3, passed=k3 < 1e-6), W=grid(W, "W"), P2b=grid(P2b, "P2b"))
    v = {s: {g: float(np.mean([res[s][f"{g}|FOLLOW|nu{n:.2f}"]["within72_f0"] for n in NUS])) for g in ("P1", "P4")} for s in ("W", "P2b")}
    res["K2"] = dict(values=v, passed=all(0.95 <= x <= 1.05 for d in v.values() for x in d.values()))
    json.dump(res, open(D / "out/recon.json", "w"), indent=1)
    for k in ("K1", "K2", "K3"): print(k, json.dumps(res[k]))
    if not (ok1 and ctl and res["K2"]["passed"] and res["K3"]["passed"]):
        print("STOP: a check failed"); sys.exit(1)
    for s in ("W", "P2b"):
        for g in KEYS:
            for q in ("within72", "within102", "between"):
                print(s, g, q, " | ".join(f"{m}: " + " ".join(f"{res[s][f'{g}|{m}|nu{n:.2f}'][q]:.2f}" for n in NUS) for m in ("TRUE", "FITTED")))
