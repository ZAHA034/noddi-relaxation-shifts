"""PLAN_B B2: analytic sample size of a within-person two/three-TE lesion study (noncentral t) with a Monte Carlo check.
NumPy/SciPy only; no participant data; one process. Means come from out/B1_results.json (fitted, arm R primary) or from the signal model.

  b2.py cells                       write out/B2_cells.json (enumeration; never overwritten)
  b2.py run --means b1|signal [--b1 PATH] [--out PATH] [--synthetic-rho]   analytic + Monte Carlo + controls
Run: unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 ... <envs/reference>/.venv/bin/python -I -B b2.py <mode>
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time

import numpy as np
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
F = HERE.parents[1]
E2CODE = F.parent / "calib_2026-12-11" / "code" / "e2"
if str(E2CODE) not in sys.path:
    sys.path.insert(0, str(E2CODE))
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

PLAN_SHA256 = "3dfa0eeeb6e86fb5a7757f094e690fdfd6b46cca6798f03298f221025a347c8b"
ALPHA = 0.05
DESIGNS = {"72_102": (72, 102), "72_132": (72, 132), "72_102_132": (72, 102, 132)}
NS = (10, 20, 30, 50, 100, 200, 400)
SCENS = ("H0-P7", "H1", "HH")                      # primary Monte Carlo scenarios; H0-P6 is descriptive (analytic only)
SIG_TOT, Q_SHARE, TAU_G_MULT, R_E = (0.15, 0.25, 0.40), (0.015, 0.25, 0.5, 0.75), (0.0, 0.3), (0.0, 0.5)
PRIMARY = dict(sigma_tot=0.25, q=0.5, tau_g_mult=0.0, r_e=0.0)
N_MC = 20000
SEED_MC = [20261215, 4]
T2_WM = 80.0                                        # assumed white-matter T2 (ms) for the growth of the measurement SD
OUT = F / "out"


# ── model ─────────────────────────────────────────────────────────────────────
def ols_weights(ts) -> tuple[np.ndarray, np.ndarray]:
    t = np.asarray(ts, float)
    tb = t.mean()
    sxx = ((t - tb) ** 2).sum()
    return 1.0 / len(t) - tb * (t - tb) / sxx, (t - tb) / sxx


def sigma_m(ts, sigma_m72: float) -> np.ndarray:
    return sigma_m72 * np.exp((np.asarray(ts, float) - 72.0) / T2_WM)


def variances(ts, sigma_tot: float, q: float, tau_g: float, r_e: float, swap: bool = False) -> dict:
    """Variance of the per-person intercept and slope estimates. swap=True is the mutation MC-m (squared weights of the first and
    last TE exchanged in the measurement term)."""
    ts = np.asarray(ts, float)
    w, u = ols_weights(ts)
    sm72 = math.sqrt(q) * sigma_tot
    tau_b2 = (1.0 - q) * sigma_tot ** 2
    D = np.diag(sigma_m(ts, sm72))
    R = (1 - r_e) * np.eye(len(ts)) + r_e * np.ones((len(ts), len(ts)))
    Se = D @ R @ D
    ws = w[::-1] if swap else w
    v_int = tau_b2 * w.sum() ** 2 + (w @ ts) ** 2 * tau_g ** 2 + ws @ Se @ ws
    v_sl = tau_b2 * u.sum() ** 2 + (u @ ts) ** 2 * tau_g ** 2 + u @ Se @ u
    return dict(var_int=float(v_int), var_slope=float(v_sl), tau_b2=tau_b2, sigma_m72=sm72, Sigma_e=Se, w=w, u=u)


def power_t(mean: float, sd: float, n, alpha: float = ALPHA):
    """Two-sided one-sample t test power (noncentral t); mean = 0 gives alpha."""
    n = np.asarray(n, int)
    df = n - 1
    tc = stats.t.ppf(1 - alpha / 2, df)
    ncp = mean * np.sqrt(n) / sd
    p = stats.nct.sf(tc, df, ncp) + stats.nct.cdf(-tc, df, ncp)
    return np.clip(np.asarray(p, float), 0.0, 1.0)


def n_exact(mean: float, sd: float, target: float = 0.80, nmax: int = 10 ** 6):
    """Smallest integer n ≥ 2 with power ≥ target (power is increasing in n for mean ≠ 0); None if mean = 0 or not reached."""
    if abs(mean) < 1e-15:
        return None
    lo, hi = 2, 4
    while hi <= nmax and power_t(mean, sd, hi) < target:
        lo, hi = hi, hi * 2
    if hi > nmax:
        return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if power_t(mean, sd, mid) >= target:
            hi = mid
        else:
            lo = mid
    return int(hi) if power_t(mean, sd, lo) < target else int(lo)


def first_n_exceeding(mean: float, sd: float, level: float, nmax: int = 10 ** 6):
    """Smallest integer n >= 2 (the start of the search range) with power > level; if n = 2 already exceeds, returns 2. None if nmax does not."""
    if power_t(mean, sd, nmax) <= level:
        return None
    if power_t(mean, sd, 2) > level:
        return 2
    lo, hi = 2, 4                                          # invariant: power(lo) <= level < power(hi)
    while power_t(mean, sd, hi) <= level:
        lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if power_t(mean, sd, mid) > level:
            hi = mid
        else:
            lo = mid
    return int(hi)


def separation_n(delta_mu: float, sd: float, nmax: int = 10 ** 6):
    """Smallest n at which the expected 95 % interval of the mean intercept (half-width t_{0.975,n-1} sd/√n) excludes the other mean."""
    hw = lambda n: stats.t.ppf(0.975, n - 1) * sd / math.sqrt(n)  # noqa: E731
    if abs(delta_mu) < 1e-15:
        return None, None
    n = 2
    while n <= nmax and hw(n) >= abs(delta_mu):
        n = max(n + 1, int(n * 1.05))
    if n > nmax:
        return None, None
    lo = max(2, int(n / 1.05) - 1)
    for k in range(lo, n + 1):
        if hw(k) < abs(delta_mu):
            return int(k), float(hw(k))
    return int(n), float(hw(n))


# ── Monte Carlo (independent of the analytic variance formula: the full model is simulated and the OLS estimator applied) ───────────
def mc_rate(mu: np.ndarray, ts, params: dict, n: int, cell_index, n_studies: int = N_MC, test: str = "intercept") -> float:
    ts = np.asarray(ts, float)
    K = len(ts)
    sigma_tot, q, tau_g, r_e = params["sigma_tot"], params["q"], params["tau_g"], params["r_e"]
    sm = sigma_m(ts, math.sqrt(q) * sigma_tot)
    R = (1 - r_e) * np.eye(K) + r_e * np.ones((K, K))
    Lc = np.linalg.cholesky(np.diag(sm) @ R @ np.diag(sm))
    tau_b = math.sqrt((1 - q)) * sigma_tot
    rng = np.random.default_rng(SEED_MC + [int(cell_index)])
    A = np.c_[np.ones(K), ts]
    pinv = np.linalg.pinv(A)                         # (2, K): row 0 intercept, row 1 slope
    row = 0 if test == "intercept" else 1
    chunk = max(1, int(2.0e7 // (n * K)))
    tc = stats.t.ppf(1 - ALPHA / 2, n - 1)
    rej, done = 0, 0
    while done < n_studies:
        s = min(chunk, n_studies - done)
        b = rng.standard_normal((s, n, 1)) * tau_b
        g = rng.standard_normal((s, n, 1)) * tau_g
        e = rng.standard_normal((s, n, K)) @ Lc.T
        c = mu[None, None, :] + b + g * ts[None, None, :] + e
        est = c @ pinv[row]                           # (s, n)
        m = est.mean(1)
        sd = est.std(1, ddof=1)
        tstat = m / (sd / math.sqrt(n))
        rej += int((np.abs(tstat) > tc).sum())
        done += s
    return rej / n_studies


def mc_tol(p: float, K: int) -> float:
    z = stats.norm.isf(0.025 / K)
    return float(z * math.sqrt(max(p * (1 - p), 0.0) / N_MC) + 0.002)


# ── cells ─────────────────────────────────────────────────────────────────────
def enumerate_cells() -> dict:
    cells, h0 = [], []
    for dn in DESIGNS:
        for sc in SCENS:
            for n in NS:
                cells.append(dict(index=len(cells), design=dn, tes=list(DESIGNS[dn]), scenario=sc, n=n, **PRIMARY,
                                  mean_source=f"fitted arm R: B1_results.json cells['{sc}|R|TE<te>'].dx.mean (NDI-first); control cells use the signal model"))
    for dn in DESIGNS:
        for n in NS:
            h0.append(dict(index=len(cells) + len(h0), design=dn, tes=list(DESIGNS[dn]), scenario="H0-P7", n=n, **PRIMARY, mean_source="signal model"))
    return dict(plan_sha256=PLAN_SHA256, order="design (72_102, 72_132, 72_102_132) > scenario (H0-P7, H1, HH) > n (10..400); H0-size cells follow: design > n",
                seed="[20261215, 4, cell index]", n_studies=N_MC, n_primary_cells=len(cells), n_h0size_cells=len(h0), primary_cells=cells, h0size_cells=h0)


def write_cells(path: pathlib.Path | None = None) -> pathlib.Path:
    path = path or (OUT / "B2_cells.json")
    c = enumerate_cells()
    if path.exists():
        old = json.loads(path.read_text())
        assert old == json.loads(json.dumps(c)), "B2_cells.json exists and differs; it is never overwritten"
        return path
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(c, indent=1) + "\n")
    tmp.replace(path)
    return path


# ── means ─────────────────────────────────────────────────────────────────────
def means_signal() -> dict:
    import b_lib as B
    out = {}
    for sc in ("H0-P7", "H0-P6", "H1", "HH"):
        s = B.SCEN[sc]
        out[sc] = {te: s["delta0"] + te * s["xi"] for te in B.TES}
    return out


def means_b1(path: pathlib.Path, summary: str = "dx", arm: str = "R") -> dict:
    """Fitted pooled Δx per scenario and TE from B1_results.json cells (summary dx = NDI-first, dxL = logit-first)."""
    r = json.loads(pathlib.Path(path).read_text())
    out = {}
    for sc in ("H0-P7", "H0-P6", "H1", "HH"):
        out[sc] = {te: r["cells"][f"{sc}|{arm}|TE{te}"][summary]["mean"] for te in (72, 102, 132)}
    return out


def means_synthetic_rho() -> dict:
    """Code test only: signal-model means times a made-up ρ(t) = 0.95 − 0.002 (t − 72)."""
    sm = means_signal()
    return {sc: {te: v * (0.95 - 0.002 * (te - 72)) for te, v in d.items()} for sc, d in sm.items()}


# ── analytic grid ─────────────────────────────────────────────────────────────
def analytic_block(mu_by_te: dict, ts) -> dict:
    """All analytic outcomes of one (mean set, scenario, design) over the parameter grid."""
    import b_lib as B
    ts = tuple(ts)
    w, u = ols_weights(ts)
    mu = np.array([mu_by_te[t] for t in ts])
    mu_int, mu_sl = float(w @ mu), float(u @ mu)
    out = dict(mu=mu.tolist(), mean_intercept=mu_int, mean_slope=mu_sl, combos={})
    xi7 = abs(B.XI7)
    for st in SIG_TOT:
        for q in Q_SHARE:
            for tgm in TAU_G_MULT:
                for re in R_E:
                    v = variances(ts, st, q, tgm * xi7, re)
                    sd_i, sd_s = math.sqrt(v["var_int"]), math.sqrt(v["var_slope"])
                    key = f"sigma_tot={st}|q={q}|tau_g_mult={tgm}|r_e={re}"
                    rec = dict(sd_intercept=sd_i, sd_slope=sd_s, power_intercept=power_t(mu_int, sd_i, NS).tolist(),
                               power_slope=power_t(mu_sl, sd_s, NS).tolist(),
                               n80_intercept_exact=n_exact(mu_int, sd_i), n80_slope_exact=n_exact(mu_sl, sd_s))
                    for nm, pw, nx in (("intercept", rec["power_intercept"], rec["n80_intercept_exact"]), ("slope", rec["power_slope"], rec["n80_slope_exact"])):
                        rec[f"n80_{nm}_grid"] = next((n for n, p in zip(NS, pw) if p >= 0.8), None)
                    rec["n_first_exceeding_0.10_intercept"] = first_n_exceeding(mu_int, sd_i, 0.10)
                    rec["n_first_exceeding_0.50_intercept"] = first_n_exceeding(mu_int, sd_i, 0.50)
                    out["combos"][key] = rec
    return out


def analytic_grid(means: dict, label: str, scens=("H0-P7", "H0-P6", "H1", "HH")) -> dict:
    return {sc: {dn: analytic_block(means[sc], ts) for dn, ts in DESIGNS.items()} for sc in scens if sc in means}


def separation_table(grid: dict) -> dict:
    out = {}
    for dn in DESIGNS:
        for key, rec in grid["H1"][dn]["combos"].items():
            sd = rec["sd_intercept"]
            dmu = grid["H1"][dn]["mean_intercept"] - grid["H0-P7"][dn]["mean_intercept"]
            n, hw = separation_n(dmu, sd)
            out[f"{dn}|{key}"] = dict(delta_mean_intercept=dmu, n_separation=n, half_width_at_n=hw)
    return out


# ── controls ──────────────────────────────────────────────────────────────────
def pri_params() -> dict:
    return dict(sigma_tot=PRIMARY["sigma_tot"], q=PRIMARY["q"], tau_g=PRIMARY["tau_g_mult"], r_e=PRIMARY["r_e"])


def analytic_rate(mu_by_te: dict, ts, n: int, swap: bool = False) -> float:
    w, _ = ols_weights(ts)
    mu = np.array([mu_by_te[t] for t in ts])
    v = variances(ts, PRIMARY["sigma_tot"], PRIMARY["q"], 0.0, PRIMARY["r_e"], swap=swap)
    return float(power_t(float(w @ mu), math.sqrt(v["var_int"]), n))


def run_controls(means_fit: dict, cells: dict, n_studies: int = N_MC, progress=None) -> dict:
    sig = means_signal()
    primary, mc_rows, mism_swap = [], [], []
    K = len(cells["primary_cells"])
    ok_mc, max_excess = True, -1.0
    for c in cells["primary_cells"]:
        ts = tuple(c["tes"])
        mu = np.array([means_fit[c["scenario"]][t] for t in ts])
        mc = mc_rate(mu, ts, pri_params(), c["n"], c["index"], n_studies)
        pa = analytic_rate(means_fit[c["scenario"]], ts, c["n"])
        pm = analytic_rate(means_fit[c["scenario"]], ts, c["n"], swap=True)
        tol = mc_tol(pa, K)
        row = dict(index=c["index"], design=c["design"], scenario=c["scenario"], n=c["n"], analytic=pa, mc=mc, absdiff=abs(pa - mc), tol=tol,
                   analytic_swapped=pm, absdiff_swapped=abs(pm - mc), tol_swapped=mc_tol(pm, K))
        ok_mc &= row["absdiff"] <= tol
        mc_rows.append(row)
        if progress:
            progress(c["index"])
    mc_ctl = dict(rows=mc_rows, K=K, n_studies=n_studies, max_absdiff=max(r["absdiff"] for r in mc_rows),
                  n_exceeding=int(sum(r["absdiff"] > r["tol"] for r in mc_rows)), **{"pass": bool(ok_mc)})
    mm = [r for r in mc_rows if r["absdiff_swapped"] > r["tol_swapped"]]
    mcm = dict(n_cells_failing=len(mm), caught=bool(len(mm) >= 1), max_absdiff_swapped=max(r["absdiff_swapped"] for r in mc_rows), **{"pass": bool(len(mm) >= 1)})
    # SM: signal-model means give E[d̂0] = δ0 exactly
    import b_lib as B
    sm_rows, sm_ok = [], True
    for sc in ("H0-P7", "H0-P6", "H1", "HH"):
        for dn, ts in DESIGNS.items():
            w, _ = ols_weights(ts)
            e = float(w @ np.array([sig[sc][t] for t in ts])) - B.SCEN[sc]["delta0"]
            sm_rows.append(dict(scenario=sc, design=dn, diff=e))
            sm_ok &= abs(e) <= 1e-12
    sm = dict(rows=sm_rows, tol=1e-12, **{"pass": bool(sm_ok)})
    # H0-size: signal-model means, H0-P7, 21 cells
    h0_rows, h0_ok = [], True
    for c in cells["h0size_cells"]:
        ts = tuple(c["tes"])
        mu = np.array([sig["H0-P7"][t] for t in ts])
        mc = mc_rate(mu, ts, pri_params(), c["n"], c["index"], n_studies)
        tol = float(stats.norm.isf(0.025 / len(cells["h0size_cells"])) * math.sqrt(0.05 * 0.95 / n_studies) + 0.002)
        h0_rows.append(dict(index=c["index"], design=c["design"], n=c["n"], rate=mc, absdiff_from_alpha=abs(mc - ALPHA), tol=tol))
        h0_ok &= abs(mc - ALPHA) <= tol
    h0 = dict(rows=h0_rows, **{"pass": bool(h0_ok)})
    return {"MC": mc_ctl, "MC-m": mcm, "SM": sm, "H0-size": h0}


# ── readings (PLAN_B 3.4) ─────────────────────────────────────────────────────
def readings(grid: dict, controls: dict) -> dict:
    failed = [k for k, v in controls.items() if not v.get("pass", False)]
    if failed:
        return dict(all=f"The controls failed ({', '.join(failed)}); no reading.")
    key = "sigma_tot=0.25|q=0.5|tau_g_mult=0.0|r_e=0.0"
    h1 = grid["H1"]["72_102"]["combos"][key]
    h0 = grid["H0-P7"]["72_102"]["combos"][key]
    n80 = h1["n80_intercept_exact"]
    rate = float(power_t(grid["H0-P7"]["72_102"]["mean_intercept"], h0["sd_intercept"], n80)) if n80 else None
    rng = lambda v: ((min(v), max(v)) if v else None)  # noqa: E731
    combos_h1, combos_h0 = grid["H1"]["72_102"]["combos"], grid["H0-P7"]["72_102"]["combos"]
    mu0 = grid["H0-P7"]["72_102"]["mean_intercept"]
    # the 12 sigma_tot x q combinations with tau_g = 0 and r_e = 0 (PLAN_B 3.4: "the ranges over sigma_tot and q")
    sub = [k for k in combos_h1 if k.endswith("|tau_g_mult=0.0|r_e=0.0")]
    n80_h1 = [combos_h1[k]["n80_intercept_exact"] for k in sub if combos_h1[k]["n80_intercept_exact"] is not None]
    n80_sl = [combos_h0[k]["n80_slope_exact"] for k in sub if combos_h0[k]["n80_slope_exact"] is not None]
    rates = [float(power_t(mu0, combos_h0[k]["sd_intercept"], combos_h1[k]["n80_intercept_exact"])) for k in sub if combos_h1[k]["n80_intercept_exact"]]
    all_h1 = [r["n80_intercept_exact"] for r in combos_h1.values() if r["n80_intercept_exact"] is not None]
    all_sl = [r["n80_slope_exact"] for r in combos_h0.values() if r["n80_slope_exact"] is not None]
    ranges = dict(n_combinations=len(sub), tau_g_mult=0.0, r_e=0.0,
                  n80_H1_intercept_over_sigma_tot_q=rng(n80_h1), n80_H0_slope_over_sigma_tot_q=rng(n80_sl),
                  H0_intercept_rejection_rate_at_n80_H1_over_sigma_tot_q=rng(rates))
    ranges["sentence"] = (f"Over sigma_tot in {{0.15, 0.25, 0.40}} and q in {{0.015, 0.25, 0.5, 0.75}} (tau_g 0, r_e 0): participants for the fraction-only deficit "
                          f"{ranges['n80_H1_intercept_over_sigma_tot_q'][0]}-{ranges['n80_H1_intercept_over_sigma_tot_q'][1]}, for the TE slope of the relaxation-only one "
                          f"{ranges['n80_H0_slope_over_sigma_tot_q'][0]}-{ranges['n80_H0_slope_over_sigma_tot_q'][1]}, and the rate at n80(H1) "
                          f"{ranges['H0_intercept_rejection_rate_at_n80_H1_over_sigma_tot_q'][0]:.3f}-{ranges['H0_intercept_rejection_rate_at_n80_H1_over_sigma_tot_q'][1]:.3f}.")
    return dict(
        main=(f"With assumed between-person SD 0.25 at the first TE, half of it measurement noise, and fitted means from healthy voxel states (AMICO, the participants' scheme, "
              f"NDI-first ROI summary), a within-person lesion study at 72 and 102 ms needed {n80} participants to detect a fraction-only deficit at 80 % power and "
              f"{h0['n80_slope_exact']} to detect the TE slope of a relaxation-only one; under these conditions the intercept test rejected zero under relaxation alone in "
              f"{rate:.3f} of studies of that size; reading the interval against zero assumes no fitter or averaging bias."),
        qualifier="Lesion NDI (0.30 in Table 1) is lower than the healthy states (about 0.6) from which the fitted means come.",
        ranges=ranges,
        ranges_all_48_combinations_including_tau_g_and_r_e=dict(n_combinations=len(combos_h1), n80_H1_intercept=rng(all_h1), n80_H0_slope=rng(all_sl)))


def run(means_fit: dict, means_label: str, out_path: pathlib.Path, n_studies: int = N_MC, extra_sets: dict | None = None) -> dict:
    t0 = time.time()
    cells_path = write_cells()
    cells = json.loads(cells_path.read_text())
    sig = means_signal()
    res = dict(plan_sha256=PLAN_SHA256, means_label=means_label, cells_file=str(cells_path), cells_sha256=hashlib.sha256(cells_path.read_bytes()).hexdigest(),
               grid=dict(designs={k: list(v) for k, v in DESIGNS.items()}, n=list(NS), sigma_tot=list(SIG_TOT), q=list(Q_SHARE), tau_g_mult=list(TAU_G_MULT),
                         r_e=list(R_E), alpha=ALPHA, n_studies=n_studies))
    res["controls"] = run_controls(means_fit, cells, n_studies)
    res["analytic"] = dict(signal_model=analytic_grid(sig, "signal"), fitted_R=analytic_grid(means_fit, "fitted"))
    for lab, m in (extra_sets or {}).items():
        res["analytic"][lab] = analytic_grid(m, lab)
    res["separation"] = dict(fitted_R=separation_table(res["analytic"]["fitted_R"]), signal_model=separation_table(res["analytic"]["signal_model"]))
    res["readings"] = readings(res["analytic"]["fitted_R"], {k: v for k, v in res["controls"].items()})
    res["wall_s"] = time.time() - t0
    tmp = out_path.with_suffix(".json.tmp")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp.write_text(json.dumps(res, indent=1, default=float) + "\n")
    tmp.replace(out_path)
    return res


def main():
    mode = sys.argv[1]
    if mode == "cells":
        print(write_cells())
        return
    a = sys.argv[2:]
    opt = lambda k, d=None: (a[a.index(k) + 1] if k in a else d)  # noqa: E731
    which = opt("--means", "b1")
    out = pathlib.Path(opt("--out", str(OUT / "B2_results.json")))
    if which == "signal":
        m, lab = means_signal(), "signal model (code test)"
    elif which == "synthetic-rho":
        m, lab = means_synthetic_rho(), "SYNTHETIC: signal model x made-up rho(t) (code test)"
    else:
        b1 = pathlib.Path(opt("--b1", str(OUT / "B1_results.json")))
        m, lab = means_b1(b1), f"fitted arm R from {b1.name}"
    extra = {}
    if which == "b1":
        extra = {"fitted_R_logit_first": means_b1(b1, "dxL", "R"), "fitted_N": means_b1(b1, "dx", "N"), "fitted_Q-d": means_b1(b1, "dx", "Q-d")}
    r = run(m, lab, out, extra_sets=extra)
    print(json.dumps({k: v.get("pass", v.get("caught")) for k, v in r["controls"].items()}), f"wall {r['wall_s']:.0f} s", flush=True)


if __name__ == "__main__":
    main()
