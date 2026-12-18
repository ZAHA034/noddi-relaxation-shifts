"""Relaxation-only prediction of the WMH - NAWM difference in apparent NDI / FISO.
Signal model of the manuscript Eqs. (2)-(4); T1 and proton density equal in both tissues.
Inputs: compartment T2 read from the full text of Lampinen et al. 2019 / 2020 (see values.csv).
numpy only."""
import json, sys
import numpy as np

# ---- source values (ms); location in values.csv ---------------------------------
PAPER_CTRL = (82.5, 52.0)            # (T2_in, T2_en) manuscript Sec. 2.4 (Gong et al.)
L20_ADULT_ACR = ((69.0, 3.0), (60.0, 4.0))      # 2020 Table 3, ACR, adults n=5: (stick mean, SD), (zeppelin mean, SD)
L20_ADULT_CS  = ((82.0, 3.0), (62.0, 3.0))      # centrum semiovale (alternative reference)
L20_LESION = ((71.0, 30.0), (149.0, 29.0))      # 2020 Table 3, ACR lesion, n=5
L19_LESIONS = [(63.0, 173.0), (67.0, 137.0), (70.0, 123.0), (84.0, 110.0), (83.0, 169.0)]  # (T2_S, T2_B), 2019 Table 4
L19_VALLEY_F05 = (69.0, 56.0)   # 2019 Table 5, healthy ACR, f_S=0.5 (T2_S, T2_B): data-compatible, NOT a point estimate
T2_ISO = 1000.0                 # free-water T2 as in the manuscript simulations
TE_MAIN = 71.0
PV_FACTORS = (0.65, 0.80)       # dry-run attenuation (synthetic phantom assumption)

def expit(x): return 1.0 / (1.0 + np.exp(-x))
def logit(p): return np.log(p / (1.0 - p))

def w(te, t2): return np.exp(-te / t2)

def app_ndi(nu, te, t2in, t2en):
    a = nu * w(te, t2in); b = (1 - nu) * w(te, t2en)
    return a / (a + b)

def app_fiso(f, nu, te, t2in, t2en, t2iso=T2_ISO):
    tissue = nu * w(te, t2in) + (1 - nu) * w(te, t2en)
    return f * w(te, t2iso) / (f * w(te, t2iso) + (1 - f) * tissue)

def b0_ratio(f, nu, te, les, ref, t2iso=T2_ISO):
    """S(b=0) lesion / reference, equal true fractions (defined at TE=0), equal rho and T1."""
    def s(t):
        return (1 - f) * (nu * w(te, t[0]) + (1 - nu) * w(te, t[1])) + f * w(te, t2iso)
    return s(les) / s(ref)

def delta_logit(te, les, ref):
    """Exact in the model: TE * [(R2en - R2in)_les - (R2en - R2in)_ref], R in 1/ms. les, ref = (T2in, T2en)."""
    r = lambda t: 1.0 / t[1] - 1.0 / t[0]
    return te * (r(les) - r(ref))

def delta_ndi_raw(nu, te, les, ref):
    return app_ndi(nu, te, *les) - app_ndi(nu, te, *ref)

def raw_from_observed_nawm(ndi_app_nawm, dlogit):
    """Raw NDI difference given the observed apparent NDI of NAWM (nuisance eliminated; exact in the model)."""
    return expit(logit(ndi_app_nawm) + dlogit) - ndi_app_nawm

def delta_fiso(f_true, nu, te, les, ref, t2iso=T2_ISO):
    return app_fiso(f_true, nu, te, *les, t2iso) - app_fiso(f_true, nu, te, *ref, t2iso)

def delta_logit_fiso(f_true, nu, te, les, ref, t2iso=T2_ISO):
    return logit(app_fiso(f_true, nu, te, *les, t2iso)) - logit(app_fiso(f_true, nu, te, *ref, t2iso))

def lengthening_for_deficit(deficit, nu, te, t2in, t2en):
    """Extra-neurite T2 lengthening (fraction) that lowers apparent NDI by `deficit` (intra unchanged)."""
    from_ = app_ndi(nu, te, t2in, t2en)
    target = from_ - deficit
    # app = nu*win/(nu*win+(1-nu)*wen) -> wen = nu*win*(1-app)/((1-nu)*app)
    wen = nu * w(te, t2in) * (1 - target) / ((1 - nu) * target)
    t2en_new = -te / np.log(wen)
    return t2en_new / t2en - 1.0

def mc(te, les_ms, les_sd, ref_ms, ref_sd, n=200000, seed=8141, n_les=5, n_ref=5, floor=25.0, mean_unc=False):
    """Monte Carlo of delta logit NDI. mean_unc False: draw from the between-subject SD (population spread);
    True: draw the MEANS from SD/sqrt(n) (uncertainty of the reported means). Independence of the two
    compartments assumed (correlation not reported). Truncation at `floor` ms."""
    rng = np.random.default_rng(seed)
    def draw(m, s, k):
        sd = s / np.sqrt(k) if mean_unc else s
        x = rng.normal(m, sd, n)
        bad = x < floor
        while bad.any():
            x[bad] = rng.normal(m, sd, bad.sum()); bad = x < floor
        return x
    li, le = draw(les_ms[0], les_sd[0], n_les), draw(les_ms[1], les_sd[1], n_les)
    ri, re = draw(ref_ms[0], ref_sd[0], n_ref), draw(ref_ms[1], ref_sd[1], n_ref)
    d = te * ((1 / le - 1 / li) - (1 / re - 1 / ri))
    return np.percentile(d, [2.5, 50, 97.5])

def build():
    out = {"te_main": TE_MAIN, "pv_factors": PV_FACTORS}
    refs = {"own_L20_adult_ACR": tuple(m for m, _ in L20_ADULT_ACR),
            "paper_control": PAPER_CTRL,
            "own_L19_valley_f05": L19_VALLEY_F05[::1]}
    refs["own_L19_valley_f05"] = (L19_VALLEY_F05[0], L19_VALLEY_F05[1])
    les = {"L20_mean": (L20_LESION[0][0], L20_LESION[1][0])}
    for i, (s, b) in enumerate(L19_LESIONS, 1): les[f"L19_roi{i}"] = (s, b)
    pts = {}
    for rn, r in refs.items():
        pts[rn] = {}
        for ln, l in les.items():
            dl = delta_logit(TE_MAIN, l, r)
            pts[rn][ln] = {"dlogit": dl,
                           "raw_at_nawm_app_0.60": raw_from_observed_nawm(0.60, dl),
                           "raw_at_nawm_app_0.70": raw_from_observed_nawm(0.70, dl),
                           "raw_nu046": delta_ndi_raw(0.46, TE_MAIN, l, r)}
    out["points"] = pts
    # envelope across lesions per reference
    env = {}
    for rn in refs:
        v = [pts[rn][k]["dlogit"] for k in les]
        env[rn] = {"min": min(v), "max": max(v)}
        env[rn]["pv"] = {str(p): [max(v) * p, min(v) * p] for p in PV_FACTORS}
        for nm in ("0.60", "0.70"):
            vr = [pts[rn][k][f"raw_at_nawm_app_{nm}"] for k in les]
            env[rn][f"raw_nawm_{nm}"] = [min(vr), max(vr)]
            env[rn][f"raw_nawm_{nm}_pv"] = {str(p): [max(vr) * p, min(vr) * p] for p in PV_FACTORS}
    out["envelope"] = env
    # Monte Carlo (2020 lesion vs 2020 adult ACR, and vs paper control with ref SD = 0)
    mcr = {}
    for te in (60, 71, 80, 90, 100):
        mcr[str(te)] = {
            "L20_vs_own_pop": mc(te, (71, 149), (30, 29), (69, 60), (3, 4)).tolist(),
            "L20_vs_own_mean": mc(te, (71, 149), (30, 29), (69, 60), (3, 4), mean_unc=True).tolist(),
            "L20_vs_paper_pop": mc(te, (71, 149), (30, 29), PAPER_CTRL, (0, 0)).tolist(),
        }
    out["mc_dlogit_[2.5,50,97.5]"] = mcr
    # TE grid, deterministic
    grid = {}
    for te in range(60, 101, 10):
        grid[str(te)] = {rn: {ln: delta_logit(te, l, r) for ln, l in les.items()} for rn, r in refs.items()}
    out["te_grid_dlogit"] = grid
    # raw NDI difference at true NDI grid, TE 71, lesion mean 2020 and extremes of 2019
    nugrid = {}
    for nu in (0.40, 0.46, 0.50, 0.55, 0.60, 0.65):
        nugrid[str(nu)] = {rn: {ln: delta_ndi_raw(nu, TE_MAIN, l, r) for ln, l in les.items()} for rn, r in refs.items()}
    out["raw_ndi_true_nu_grid"] = nugrid
    # secondary: FISO and b0 ratio
    sec = {}
    for f in (0.03, 0.08, 0.15):
        sec[str(f)] = {}
        for rn, r in refs.items():
            sec[str(f)][rn] = {}
            for ln, l in les.items():
                sec[str(f)][rn][ln] = {"dFISO_nu0.46": delta_fiso(f, 0.46, TE_MAIN, l, r),
                                       "dlogitFISO_nu0.46": delta_logit_fiso(f, 0.46, TE_MAIN, l, r),
                                       "b0_ratio_nu0.46": b0_ratio(f, 0.46, TE_MAIN, l, r)}
    out["secondary_fiso_b0"] = sec
    # registered band (primary reference = own healthy ACR of Lampinen 2020; all six lesion entries)
    v = [pts["own_L20_adult_ACR"][k]["dlogit"] for k in les]
    band = {"pure_min_mag": min(v, key=abs), "pure_max_mag": max(v, key=abs)}
    band["lower_end_PV"] = band["pure_min_mag"] * min(PV_FACTORS)      # least magnitude: weakest lesion, strongest attenuation
    band["outer_upper_end"] = band["pure_max_mag"]                      # no attenuation credit (conservative for 'beyond')
    band["raw_translation"] = {str(a): {"lower": raw_from_observed_nawm(a, band["lower_end_PV"]),
                                        "upper": raw_from_observed_nawm(a, band["outer_upper_end"])} for a in (0.55, 0.60, 0.65, 0.70, 0.75)}
    sens = [pts["paper_control"][k]["dlogit"] for k in les]
    band["sensitivity_paper_ref"] = {"lower_PV": min(sens, key=abs) * min(PV_FACTORS), "upper": max(sens, key=abs)}
    out["registered_band"] = band
    # T1 / PD omitted: cancel on the logit-NDI scale only if equal in both tissues (stated, not computed)
    return out

if __name__ == "__main__":
    res = build()
    json.dump(res, open("prediction.json", "w"), indent=1, default=float)
    print(json.dumps(res["envelope"], indent=1))
