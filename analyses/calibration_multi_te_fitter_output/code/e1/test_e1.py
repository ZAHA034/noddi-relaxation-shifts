"""Phase-1 code tests of E1 (no participant data). Run: python -I -B test_e1.py  (reference environment)."""
from __future__ import annotations

import math
import sys

import pathlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import e1lib as L  # noqa: E402

FAILS = []


def check(name, cond, info=""):
    print(("PASS " if cond else "FAIL ") + name + (f"  {info}" if info else ""), flush=True)
    if not cond:
        FAILS.append(name)


def standin_scheme(seed=0):
    """Stand-in scheme (no participant file): 2 b0, 30 x b700, 30 x b2000, 2 b0."""
    C = L.cfg()
    d = C.fibonacci(60)
    d = d[d[:, 2] >= 0][:30] if (d[:, 2] >= 0).sum() >= 30 else d[:30]
    rng = np.random.default_rng(seed)
    Rm = np.linalg.qr(rng.standard_normal((3, 3)))[0]
    d700 = d @ Rm.T
    Rm2 = np.linalg.qr(rng.standard_normal((3, 3)))[0]
    d2000 = d @ Rm2.T
    bvecs = np.r_[np.zeros((2, 3)), d700, d2000, np.zeros((2, 3))]
    bvals = np.r_[[0, 0], [700] * 30, [2000] * 30, [0, 0]].astype(float)
    return bvals, bvecs


def test_classify():
    vals = (-0.10, 0.00, 0.7999, 0.80, 1.00, 1.25, 1.2501)
    want = ("opposite", "below", "below", "within", "within", "within", "above")
    got = tuple(L.classify_R(v) for v in vals)
    check("classify_R on fixed inputs", got == want, str(got))
    r = L.reading_E1(0.5)
    check("reading below gives factor 1/R", "by a factor 2.000" in r["sentence"] and r["category"] == "below")
    r = L.reading_E1(1.3)
    check("reading above gives factor R", "overstated" in r["sentence"] and "1.300" in r["sentence"])
    check("reading within", L.reading_E1(1.0)["sentence"].endswith("within the 0.80–1.25 convention."))
    check("reading opposite", "opposite in sign" in L.reading_E1(-0.2)["sentence"])


def test_shells():
    b, g = standin_scheme()
    idx = L.shells(b)
    check("shell counts 4/30/30", tuple(int(i.sum()) for i in idx) == (4, 30, 30))
    try:
        L.shells(np.r_[b[:-1], 700.0])
        check("wrong shell counts raise", False)
    except L.SchemeError:
        check("wrong shell counts raise", True)


def test_jacobian():
    b, g = standin_scheme()
    sy = L.Synth(b, g)
    _, ebi, een = sy.voxel(L.odi_to_kappa(0.2), np.array([0.3, 0.4, 0.866]) / np.linalg.norm([0.3, 0.4, 0.866]))
    rng = np.random.default_rng(1)
    for name, var in L.VARIANTS.items():
        m = L.Joint(L.TES, ebi, sy.ebar_iso, een, var["t2iso_free"], var["gains_free"])
        y = rng.uniform(50, 300, (8, 3))
        x = m.start(y, 0.537, 0.05, 85.0, 55.0)
        x[1] = 0.5371  # off-grid nu
        J = m.jac(x, y)
        Jn = np.zeros_like(J)
        for i in range(len(x)):
            h = 1e-6 * max(1.0, abs(x[i]))
            xp, xm = x.copy(), x.copy()
            xp[i] += h
            xm[i] -= h
            Jn[:, i] = (m.fun(xp, y) - m.fun(xm, y)) / (2 * h)
        err = np.abs(J - Jn).max() / np.abs(Jn).max()
        check(f"analytic Jacobian = finite differences ({name})", err < 1e-6, f"rel err {err:.2e}")


def test_noise_free_recovery():
    """Noise-free shell means with the true kappa and direction: the joint fit returns the true parameters."""
    b, g = standin_scheme()
    sy = L.Synth(b, g)
    C = L.cfg()
    worst = 0.0
    for (nu, odi, f, (ti, te), d) in ((0.45, 0.10, 0.02, (82.5, 52.0), 0), (0.75, 0.25, 0.10, (90.0, 50.0), 3),
                                      (0.60, 0.25, 0.02, (70.0, 70.0), 5)):
        kap = L.odi_to_kappa(odi)
        n = C.FIBRE_DIRS[d]
        _, ebi, een = sy.voxel(kap, n)
        Y = np.stack([sy.shell(sy.signal(400.0, nu, f, ti, te, L.T2ISO, TE, kap, n)) for TE in L.TES])
        m = L.Joint(L.TES, ebi, sy.ebar_iso, een)
        r = L.fit_joint(m, Y, 0.5, 0.05)
        xi = 1 / r["x"][4] - 1 / r["x"][3]
        worst = max(worst, abs(xi - (1 / te - 1 / ti)), abs(r["x"][1] - nu), abs(r["x"][2] - f))
    check("noise-free joint fit recovers nu, f, xi", worst < 1e-5, f"max abs err {worst:.2e}")


def test_bound_flag():
    b, g = standin_scheme()
    sy = L.Synth(b, g)
    _, ebi, een = sy.voxel(L.odi_to_kappa(0.2), np.array([0, 0, 1.0]))
    m = L.Joint(L.TES, ebi, sy.ebar_iso, een)
    x0 = np.array([400, 0.5, 0.05, 80, 55.0])
    check("interior point not at bound", not m.at_bound(np.array([400, 0.5, 0.05, 80, 55.0]), x0))
    check("f = 0 at bound", m.at_bound(np.array([400, 0.5, 1e-6, 80, 55.0]), x0))
    check("T2en = 300 at bound", m.at_bound(np.array([400, 0.5, 0.05, 80, 299.99]), x0))


def test_nu_pred_slope():
    """One voxel per unit and no ROI averaging: the OLS slope of logit nu_pred over TE equals xi exactly."""
    nu, xi = 0.6, 0.0071
    v = [L.logit_clip(np.array([L.nu_pred(nu, xi, TE)]))[0] for TE in L.TES]
    check("slope of logit nu_pred = xi", abs(L.ols_slope(v) - xi) < 1e-12, f"{L.ols_slope(v):.6g}")


def test_ratio_drop():
    o = {("a", 1): 1.0, ("a", 2): float("nan"), ("b", 1): 2.0}
    p = {("a", 1): 2.0, ("a", 2): 5.0, ("b", 1): 2.0, ("b", 2): 3.0}
    Rv, keys = L.ratio(o, p)
    check("R drops units missing on either side", abs(Rv - 0.75) < 1e-15 and len(keys) == 2)


if __name__ == "__main__":
    for t in (test_classify, test_shells, test_jacobian, test_noise_free_recovery, test_bound_flag, test_nu_pred_slope, test_ratio_drop):
        t()
    print("FAILED:", FAILS if FAILS else "none")
    sys.exit(1 if FAILS else 0)
