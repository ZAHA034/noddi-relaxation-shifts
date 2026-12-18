"""Phase-1 tests without any participant file: M1 and K (clean and planted), the decomposition on a synthetic voxel
(must fail for a wrong compartment assignment), and the Section 1 synthetic expectation on the reviewer's synthetic scheme.
Output: code/e2/test_results/phase1_unit.json
"""
from __future__ import annotations

import math
import pathlib
import sys
import time

import numpy as np

import e2_expect as X
import e2_lib as L

RES = L.HERE / "test_results"


def fib(n):
    k = np.arange(n) + 0.5
    z = 1 - 2 * k / n
    r = np.sqrt(1 - z * z)
    ph = math.pi * (1 + 5 ** 0.5) * k
    return np.c_[r * np.cos(ph), r * np.sin(ph), z]


def rot(axis, ang):
    a = np.asarray(axis, float); a /= np.linalg.norm(a)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


def reviewer_scheme():
    p = fib(60)
    d1 = p[p[:, 2] >= 0][:30]
    d2 = d1 @ rot([1, 2, 3], 0.4).T
    bvals = np.r_[np.zeros(4), np.full(30, 700.0), np.full(30, 2000.0)]
    bvecs = np.r_[np.zeros((4, 3)), d1, d2]
    return bvals, bvecs


# reviewer's appendix A (BT and AT medians, p05, p95), copied from REVIEW_plan.md lines 239-242
REVIEWER = {
    "BT|TE72": {"P1": (0.895, 0.69, 1.03), "P2": (0.892, 0.70, 1.01), "P3": (0.897, 0.73, 1.03), "P4": (0.910, 0.69, 1.00), "P5": (0.791, 0.66, 0.96), "P6": (0.708, 0.61, 0.91)},
    "BT|TE102": {"P1": (0.893, 0.70, 1.07), "P2": (0.889, 0.70, 1.01), "P3": (0.894, 0.74, 1.01), "P4": (0.844, 0.68, 0.99), "P5": (0.737, 0.64, 0.93), "P6": (0.703, 0.57, 0.82)},
    "AT|TE72": {"P1": (1.002, 0.97, 1.33), "P2": (1.003, 0.94, 1.21), "P3": (1.010, 0.97, 1.21), "P4": (1.000, 0.99, 1.19), "P5": (1.000, 0.94, 1.20), "P6": (1.000, 0.99, 1.13)},
    "AT|TE102": {"P1": (1.002, 0.97, 1.25), "P2": (1.008, 0.95, 1.22), "P3": (1.008, 0.97, 1.21), "P4": (1.000, 0.99, 1.24), "P5": (1.000, 0.99, 1.16), "P6": (0.999, 0.77, 1.09)},
}


def main():
    out = {}
    # M1 clean and planted (boundary 0.80 made exclusive)
    out["M1_clean"] = L.control_M1()

    def bad_classify(r):
        c = "within" if L.BAND_LO < r <= L.BAND_HI else ("above" if r > L.BAND_HI else "below")
        return {"class": c, "opposite": bool(r < 0)}

    def bad_fmt(v, role):  # planted: plain two-decimal rounding, no three-decimal clause
        return f"{v:.2f}"
    out["M1_planted_classifier"] = L.control_M1(classify_fn=bad_classify)
    out["M1_planted_rounding"] = L.control_M1(fmt_fn=bad_fmt)
    out["M1_planted_category"] = L.control_M1(category_fn=lambda cl: "C" if any(c["class"] == "above" for c in cl) else "A")
    # K clean and planted (control T2,en 50 ms instead of 52)
    out["K_clean"] = L.control_K()
    keep = L.T2_EN
    L.T2_EN = 50.0
    out["K_planted_T2en50"] = L.control_K()
    L.T2_EN = keep

    # decomposition on a synthetic voxel: exact NODDI signal, true parameters → residual 0 and compartments recovered;
    # a wrong compartment assignment (e_in and e_en exchanged) must fail.
    bvals, bvecs = reviewer_scheme()
    comp = L.Comp(bvals, bvecs)
    nu, odi, f, d, s0 = 0.62, 0.18, 0.07, L.unit_dirs(np.array([[0.3, -0.5, 0.81]]))[0], 873.0
    k = L.odi_to_kappa(odi)
    ein, een = comp.e_in(k, d), comp.e_en(nu, k, d)
    y = s0 * ((1 - f) * (nu * ein + (1 - nu) * een) + f * comp.e_iso)
    true_in = s0 * (1 - f) * nu * ein

    def check(swap: bool):
        E_in, E_en, S0 = L.split(comp, y[None, :], np.array([nu]), np.array([odi]), np.array([f]), d[None, :])
        if swap:
            E_in, E_en = E_en, E_in
            s = L.shat(E_in, E_en, comp.e_iso, np.array([nu]), np.array([f]))
            S0 = np.einsum("ij,ij->i", s, y[None, :]) / np.einsum("ij,ij->i", s, s)
        Sin, Sen, Siso = L.parts(S0, E_in, E_en, comp.e_iso, np.array([nu]), np.array([f]))
        r = y - (Sin + Sen + Siso)[0]
        e_in_rel = float(np.linalg.norm(Sin[0] - true_in) / np.linalg.norm(true_in))
        ok = abs(S0[0] - s0) < 1e-6 * s0 and np.linalg.norm(r) < 1e-9 * np.linalg.norm(y) and e_in_rel < 1e-9
        return dict(S0=float(S0[0]), rel_resid=float(np.linalg.norm(r) / np.linalg.norm(y)), in_part_rel_err=e_in_rel, pass_=bool(ok))
    out["decomp_voxel_clean"] = check(False)
    out["decomp_voxel_planted_swap"] = check(True)
    # κ conversion and the 90° rotation helper
    out["odi_to_kappa_matches_config"] = bool(abs(L.odi_to_kappa(0.3) - L.load_module("config", L.MODULE_PATHS["config.py"]).odi_to_kappa(0.3)) < 1e-15)
    v = L.unit_dirs(np.array([[0.2, 0.9, -0.4], [0, 0, 1.0]]))
    vr = L.rotate90_perp(v)
    out["rotate90_dots"] = [float(abs(a @ b)) for a, b in zip(v, vr)]

    # Section 1 synthetic expectation on the reviewer's synthetic scheme
    t0 = time.time()
    exp = {}
    for te in (72, 102):
        exp[f"TE{te}"] = X.expectation(bvals, bvecs, te, L.WORK / "synth" / f"expect_TE{te}")
    out["expectation_synthetic"] = exp
    out["expectation_wall_s"] = time.time() - t0
    cmp, worst = {}, 0.0
    for key, rows in REVIEWER.items():
        tie, te = key.split("|")
        lab = "baseline_tie" if tie == "BT" else "apparent_tie"
        for g, (md, p5, p95) in rows.items():
            e = exp[te][g][lab]
            dd = dict(median=(round(e["median"], 3), md), p05=(round(e["p05"], 2), p5), p95=(round(e["p95"], 2), p95))
            worst = max(worst, abs(e["median"] - md), abs(e["p05"] - p5) - 0.005, abs(e["p95"] - p95) - 0.005)
            cmp[f"{key}|{g}"] = dd
    out["expectation_vs_reviewer"] = cmp
    out["expectation_vs_reviewer_worst_abs"] = worst
    out["expectation_reproduced"] = bool(worst <= 0.0005 + 1e-9)
    RES.mkdir(exist_ok=True)
    L.jdump(out, RES / "phase1_unit.json")
    print({k: (v.get("pass", v.get("pass_")) if isinstance(v, dict) and ("pass" in v or "pass_" in v) else None) for k, v in out.items() if k.startswith(("M1", "K", "decomp"))})
    print("expectation reproduced:", out["expectation_reproduced"], "worst", worst, "wall", round(out["expectation_wall_s"], 1))


if __name__ == "__main__":
    sys.exit(main())
