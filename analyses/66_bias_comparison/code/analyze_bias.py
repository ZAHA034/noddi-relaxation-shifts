"""analyze_bias — algebra, contrasts, checks, ratios, paragraph selection -> out/results.json (PLAN.md sections 5-7)."""
from __future__ import annotations

import json
import math
import os
import pathlib
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import bias_lib as B  # noqa: E402
from run_bias import scenarios  # noqa: E402

out = pathlib.Path(sys.argv[1])
V = np.load(out / "voxel_ndi.npz")
meta = json.load(open(out / "run_meta.json"))
sc = scenarios()
R = dict(meta=meta["meta"], run=dict(wall_s=meta["wall_s"], peak_rss_mb=meta["peak_rss_mb"]), algebra={}, fitted={}, null={}, ratios={}, checks={})
rng = np.random.default_rng(B.SEED + 1)


def get(kind, te, k):
    return V[f"{kind}__{te:g}__{k}"]


def lg(x):
    return float(B.logit(x))


# ---- algebra ----------------------------------------------------------------------------------
for k, (p, pair) in sc.items():
    if pair is None:
        continue
    pA = sc[pair][0]
    for te in B.TES:
        for nu in B.NU_LEVELS:
            a, b = B.nu_app(nu, pA, te), B.nu_app(nu, p, te)
            # C2b: Eq.(3) from weights vs Eq.(4)
            c2b = max(abs(a - B.expit(B.logit_eq4(nu, pA, te))), abs(b - B.expit(B.logit_eq4(nu, p, te))))
            R["algebra"][f"{k}|TE{te:g}|nu{nu}"] = dict(dndi=b - a, dlogit=B.logit(b) - B.logit(a), eq4_consistency=c2b,
                                                       dlogit_eq4=B.logit_eq4(nu, p, te) - B.logit_eq4(nu, pA, te))
# T1 algebra at the alternative tissue T1 (850 ms), not fitted
for TR in B.TRS:
    for r in B.RATIOS:
        t1in, t1en = B.t1_pair(r, 850.0)
        for tag, (i2, e2) in (("both", (B.LEN_T1, B.LEN_T1)), ("en", (1.0, B.LEN_T1))):
            pA = B.base(TR=TR, t1in=t1in, t1en=t1en)
            pB = B.base(TR=TR, t1in=t1in * i2, t1en=t1en * e2)
            for nu in B.NU_LEVELS:
                a, b = B.nu_app(nu, pA, 70.0), B.nu_app(nu, pB, 70.0)
                R["algebra"][f"T1_{tag}_TR{int(TR)}_r{r:.3f}_gm850|TE-any|nu{nu}"] = dict(dndi=b - a, dlogit=B.logit(b) - B.logit(a))

# ---- fitted contrasts ----------------------------------------------------------------------------
for k, (p, pair) in sc.items():
    if pair is None:
        continue
    for te in B.TES:
        for nu in B.NU_LEVELS:
            nf = B.contrast(get("nf", te, pair)[:, None], get("nf", te, k)[:, None], nu)
            n20 = B.contrast(get("n20", te, pair), get("n20", te, k), nu, paired=True, rng=rng)
            R["fitted"][f"{k}|TE{te:g}|nu{nu}"] = dict(noisefree=dict(dndi=nf["dndi"], dlogit=nf["dlogit"]),
                                                       snr20=dict(dndi=n20["dndi"], mcse_dndi=n20["mcse"], dlogit=n20["dlogit"],
                                                                  mcse_dlogit=n20["mcse_logit"], n_per_type=n20["n_per_type"]))

# ---- null ------------------------------------------------------------------------------------
for te in B.TES:
    for nu in B.NU_LEVELS:
        nf = B.contrast(get("nf", te, "A0")[:, None], get("nf", te, "A0")[:, None], nu)
        nz = B.contrast(V[f"null0__{te:g}"], V[f"null1__{te:g}"], nu, paired=False, rng=rng)
        R["null"][f"TE{te:g}|nu{nu}"] = dict(noisefree_dndi=nf["dndi"], snr20_dndi=nz["dndi"], mcse=nz["mcse"], z=nz["dndi"] / nz["mcse"],
                                              n_per_type=nz["n_per_type"])

# ---- ratios to T2 reference ------------------------------------------------------------------------
def fit(k, te, nu, which, field="dndi"):
    return R["fitted"][f"{k}|TE{te:g}|nu{nu}"][which][field]


for k in sc:
    if sc[k][1] is None or k in ("T2_both",):
        continue
    for te in B.TES:
        for nu in B.NU_LEVELS:
            d = {}
            for ref in ("T2_both", "T2_en"):
                a_nf, a_20 = fit(ref, te, nu, "noisefree"), fit(ref, te, nu, "snr20")
                x_nf, x_20 = fit(k, te, nu, "noisefree"), fit(k, te, nu, "snr20")
                se_x, se_a = fit(k, te, nu, "snr20", "mcse_dndi"), fit(ref, te, nu, "snr20", "mcse_dndi")
                r20 = x_20 / a_20
                se_r = math.sqrt((se_x / a_20) ** 2 + (x_20 * se_a / a_20 ** 2) ** 2)
                d[f"ratio_to_{ref}"] = dict(noisefree=x_nf / a_nf, snr20=r20, snr20_mcse_approx=se_r)
            R["ratios"][f"{k}|TE{te:g}|nu{nu}"] = d

# ---- checks ------------------------------------------------------------------------------------------
ck = R["checks"]
# C1
c1_nf = max(abs(v["noisefree_dndi"]) for v in R["null"].values())
c1_z = max(abs(v["z"]) for v in R["null"].values())
ck["C1_null"] = dict(max_abs_noisefree=c1_nf, max_abs_z=c1_z, threshold_z=3.5, passed=bool(c1_nf < 1e-9 and c1_z <= 3.5))
# C2
exp = {("T2_both", 70.0): -0.011, ("T2_both", 100.0): -0.015, ("T2_en", 70.0): -0.030, ("T2_en", 100.0): -0.041}
c2 = {f"{k}|TE{te:g}": dict(algebra=R["algebra"][f"{k}|TE{te:g}|nu0.46"]["dndi"], manuscript=v,
                          ok=bool(abs(R["algebra"][f"{k}|TE{te:g}|nu0.46"]["dndi"] - v) <= 0.0006)) for (k, te), v in exp.items()}
ck["C2_manuscript_numbers"] = dict(items=c2, passed=all(v["ok"] for v in c2.values()))
c2b = max(v["eq4_consistency"] for v in R["algebra"].values() if "eq4_consistency" in v)
ck["C2b_eq3_eq4"] = dict(max_abs_diff=c2b, passed=bool(c2b < 1e-12))


# C3
def factor(k, nu):
    pA, pB = sc["A0"][0], sc[k][0]
    num = (lg_mean(k, 100.0, nu, True) - lg_mean(k, 70.0, nu, True))
    return num / (30.0 * B.eq5(pA, pB))


def lg_mean(k, te, nu, nf):
    return R["fitted"][f"{k}|TE{te:g}|nu{nu}"]["noisefree"]["dlogit"]


c3 = {}
for k in ("T2_both", "T2_en"):
    for nu in B.NU_LEVELS:
        f = factor(k, nu)
        c3[f"{k}|nu{nu}"] = dict(factor=f, ok=bool(1.00 - 0.005 <= f <= 1.30))
# failing control: the null contrast has no relaxation difference -> factor undefined (0/0); use A0 vs A0 with the T2_en eq5 as denominator
c3_null = 0.0 / (30.0 * B.eq5(sc["A0"][0], sc["T2_en"][0]))
ck["C3_factor_range"] = dict(items=c3, passed=all(v["ok"] for v in c3.values()), control_null_factor=c3_null,
                             control_null_detected_as_fail=bool(not (1.0 - 0.005 <= c3_null <= 1.30)))


# C4 planted wrong sign
def sign_check(expected_sign, observed):
    return bool(np.sign(observed) == expected_sign)


obs = R["fitted"]["T2_en|TE100|nu0.46"]["noisefree"]["dndi"]
ck["C4_sign"] = dict(observed=obs, correct_expectation_passes=sign_check(-1, obs), planted_wrong_expectation_fails=bool(not sign_check(+1, obs)),
                     passed=bool(sign_check(-1, obs) and not sign_check(+1, obs)))
# C5
mx = max(v["snr20"]["mcse_dndi"] for v in R["fitted"].values())
ck["C5_mcse"] = dict(max_mcse_dndi=mx, threshold=0.002, passed=bool(mx < 0.002))
# fitted/algebra for T2 and PD and T1 (informative)
inf = {}
for k in ("T2_both", "T2_en", "T2_in", "PD_5", "PD_10"):
    for te in B.TES:
        inf[f"{k}|TE{te:g}"] = dict(fitted_over_algebra_dndi=R["fitted"][f"{k}|TE{te:g}|nu0.46"]["noisefree"]["dndi"] / R["algebra"][f"{k}|TE{te:g}|nu0.46"]["dndi"],
                                    fitted_over_algebra_dlogit=R["fitted"][f"{k}|TE{te:g}|nu0.46"]["noisefree"]["dlogit"] / R["algebra"][f"{k}|TE{te:g}|nu0.46"]["dlogit"])
ck["info_fitted_over_algebra"] = inf
ck["all_core_checks_passed"] = bool(all(ck[c]["passed"] for c in ("C1_null", "C2_manuscript_numbers", "C2b_eq3_eq4", "C3_factor_range", "C4_sign", "C5_mcse"))
                                    and ck["C3_factor_range"]["control_null_detected_as_fail"])

# ---- paragraph selection (PLAN section 7) -----------------------------------------------------------
T = {(te, w): abs(fit("T2_both", te, 0.46, w)) for te in B.TES for w in ("noisefree", "snr20")}
Dd = {(te, w): abs(fit("DPAR_m10", te, 0.46, w)) for te in B.TES for w in ("noisefree", "snr20")}
smaller = all(T[x] < Dd[x] for x in T)
others = {}
for k in sc:
    if sc[k][1] is None or k in ("T2_both", "T2_en", "T2_in"):
        continue
    others[k] = all(abs(fit(k, te, 0.46, w)) > 3 * T[(te, w)] for te in B.TES for w in ("noisefree", "snr20"))
exceed = [k for k, v in others.items() if v]
R["selection"] = dict(T2_both_abs_dndi={f"TE{te:g}|{w}": v for (te, w), v in T.items()},
                      DPAR_m10_abs_dndi={f"TE{te:g}|{w}": v for (te, w), v in Dd.items()},
                      rule_B_T2_smaller_than_dpar_m10=bool(smaller),
                      scenarios_exceeding_3x_T2=exceed,
                      selected=("B" if smaller else ("A_mixed" if exceed else "A")))
json.dump(R, open(out / "results.json", "w"), indent=1)
print(json.dumps(dict(checks={k: (v.get("passed") if isinstance(v, dict) else v) for k, v in ck.items() if k != "info_fitted_over_algebra"}, selection=R["selection"]), indent=1))
