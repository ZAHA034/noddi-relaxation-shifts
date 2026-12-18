"""Statistics of the ADNI analysis plan (ANALYSIS_PLAN.md sections 9, 10 and 11), numpy and scipy only.

Pure functions on arrays; no file is read or written here, no participant is named. Stages that call it (adni_analysis.py) decide
what goes into a table.

  9-1  within-person contrast D = value(WMH) - value(NAWM): intercept-only OLS, standard error clustered by centre (CR1),
       t distribution with G - 1 degrees of freedom; centre-level bootstrap (BOOT draws, SEED) as an auxiliary interval.
  9-2  group contrasts of the NAWM value: OLS with MCI and Dementia indicators (reference CN), age centred, sex and centre
       fixed effects; CR1 clustered by centre, degrees of freedom G - 1.
  10-3 direction reading from a family interval.
  10-1/10-4 relaxation sensitivity value s = d / TE (per second), the lengthening it implies for the extra-neurite compartment
       alone and for both compartments in the same proportion, their bulk-T2 equivalents, and the size reading.
  11   interval levels CI_PRIMARY / CI_SECONDARY / CI_OTHER.

CR1 here is the Stata form: V = c (X'X)^-1 [sum_g X_g' u_g u_g' X_g] (X'X)^-1 with c = G/(G-1) * (N-1)/(N-K).
"""
from __future__ import annotations

import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_constants as K  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats as sps  # noqa: E402

# ----------------------------------------------------------------------------- OLS and cluster-robust CR1


def ols(X, y):
    """beta, residuals, (X'X)^-1 by the pseudo-inverse (rank-deficient designs are allowed; the extra directions get 0)."""
    X, y = np.asarray(X, float), np.asarray(y, float)
    xtx_inv = np.linalg.pinv(X.T @ X)
    beta = xtx_inv @ X.T @ y
    return beta, y - X @ beta, xtx_inv


def cr1(X, y, clusters) -> dict:
    """OLS with CR1 cluster-robust covariance. Returns beta, se (per coefficient), cov, n, G, df = G - 1, rank."""
    X, y = np.asarray(X, float), np.asarray(y, float)
    cl = np.asarray(clusters)
    n, k = X.shape
    beta, u, xtx_inv = ols(X, y)
    ids = np.unique(cl)
    g = len(ids)
    meat = np.zeros((k, k))
    for c in ids:
        m = cl == c
        s = X[m].T @ u[m]
        meat += np.outer(s, s)
    rank = int(np.linalg.matrix_rank(X))
    adj = (g / (g - 1.0) if g > 1 else float("nan")) * ((n - 1.0) / (n - rank) if n > rank else float("nan"))
    cov = adj * xtx_inv @ meat @ xtx_inv
    return dict(beta=beta, se=np.sqrt(np.clip(np.diag(cov), 0, None)), cov=cov, n=n, G=g, df=g - 1, rank=rank)


def t_interval(est: float, se: float, df: int, level: float):
    if not (math.isfinite(est) and math.isfinite(se)) or df < 1:
        return float("nan"), float("nan")
    q = float(sps.t.ppf(0.5 + level / 2.0, df))
    return est - q * se, est + q * se


def p_value(est: float, se: float, df: int) -> float:
    if not (math.isfinite(est) and math.isfinite(se)) or se <= 0 or df < 1:
        return float("nan")
    return float(2 * sps.t.sf(abs(est / se), df))


def mean_with_cr1(d, centres, level: float) -> dict:
    """9-1: intercept-only OLS of the within-person contrast, CR1 by centre."""
    d = np.asarray(d, float)
    r = cr1(np.ones((len(d), 1)), d, centres)
    est, se = float(r["beta"][0]), float(r["se"][0])
    lo, hi = t_interval(est, se, r["df"], level)
    return dict(est=est, se=se, lo=lo, hi=hi, p=p_value(est, se, r["df"]), n=r["n"], G=r["G"], df=r["df"],
                median=float(np.median(d)), q1=float(np.percentile(d, 25)), q3=float(np.percentile(d, 75)),
                frac_neg=float((d < 0).mean()))


def bootstrap_mean(d, centres, level: float, boot: int = None, seed: int = None):
    """Centre-level bootstrap of the mean contrast: centres are drawn with replacement, the mean is over the drawn
    participants. Percentile interval. Returns (lo, hi)."""
    boot = K.BOOT if boot is None else boot
    seed = K.SEED if seed is None else seed
    d, cl = np.asarray(d, float), np.asarray(centres)
    ids, inv = np.unique(cl, return_inverse=True)
    g = len(ids)
    s = np.bincount(inv, weights=d, minlength=g)
    n = np.bincount(inv, minlength=g).astype(float)
    rng = np.random.default_rng(seed)
    out = np.empty(boot)
    step = 2000
    for a in range(0, boot, step):
        b = min(step, boot - a)
        idx = rng.integers(0, g, size=(b, g))
        out[a:a + b] = s[idx].sum(1) / n[idx].sum(1)
    a2 = (1 - level) / 2
    return float(np.quantile(out, a2)), float(np.quantile(out, 1 - a2))


# ----------------------------------------------------------------------------- 9-2 group model


def group_design(dx, age_c, sex, centres):
    """Columns: intercept, MCI, Dementia, age (centred), sex (0/1), centre dummies (the first centre is the reference).
    dx: 1 CN, 2 MCI, 3 Dementia. Returns X and the column names of the first five."""
    dx = np.asarray(dx, int)
    ids = list(np.unique(np.asarray(centres)))
    cl = np.asarray(centres)
    cols = [np.ones(len(dx)), (dx == 2).astype(float), (dx == 3).astype(float), np.asarray(age_c, float),
            np.asarray(sex, float)]
    cols += [(cl == c).astype(float) for c in ids[1:]]
    return np.column_stack(cols)


GROUP_COEF = {"MCI": 1, "Dementia": 2}


def group_contrasts(v, dx, age_c, sex, centres, extra=None, level: float = None, centre_fe: bool = True) -> dict:
    """OLS of the NAWM value on the group model (9-2), CR1 by centre. extra: optional columns (n x m) added (sensitivities
    S6/S8). centre_fe False leaves the centre dummies out (S8 variant). Returns {contrast: dict(est, se, lo, hi, p, n, G)}."""
    level = K.CI_OTHER if level is None else level
    X = group_design(dx, age_c, sex, centres)
    if not centre_fe:
        X = X[:, :5]
    if extra is not None:
        X = np.column_stack([X, np.asarray(extra, float)])
    r = cr1(X, np.asarray(v, float), centres)
    out = {}
    for name, j in GROUP_COEF.items():
        est, se = float(r["beta"][j]), float(r["se"][j])
        lo, hi = t_interval(est, se, r["df"], level)
        out[name] = dict(est=est, se=se, lo=lo, hi=hi, p=p_value(est, se, r["df"]), n=r["n"], G=r["G"], df=r["df"])
    return out


def bootstrap_group(v, dx, age_c, sex, centres, level: float, boot: int = None, seed: int = None) -> dict:
    """Centre bootstrap of the group contrasts with centre fixed effects, without refitting dummy columns: the
    within-centre transformed regression (Frisch-Waugh) gives the same slopes; the within-centre sums of squares and cross
    products of every centre are computed once and added up over the drawn centres (a centre drawn twice counts twice).
    A drawn centre is a new cluster, so its fixed effect is its own."""
    boot = K.BOOT if boot is None else boot
    seed = K.SEED if seed is None else seed
    dx, cl = np.asarray(dx, int), np.asarray(centres)
    Z = np.column_stack([(dx == 2).astype(float), (dx == 3).astype(float), np.asarray(age_c, float), np.asarray(sex, float)])
    v = np.asarray(v, float)
    ids, inv = np.unique(cl, return_inverse=True)
    g = len(ids)
    A = np.zeros((g, 4, 4))
    b = np.zeros((g, 4))
    for i in range(g):
        m = inv == i
        zc, vc = Z[m] - Z[m].mean(0), v[m] - v[m].mean()
        A[i], b[i] = zc.T @ zc, zc.T @ vc
    rng = np.random.default_rng(seed)
    est = np.full((boot, 2), np.nan)
    for a in range(0, boot, 1000):
        nb = min(1000, boot - a)
        cnt = np.zeros((nb, g))
        idx = rng.integers(0, g, size=(nb, g))
        for r in range(nb):
            cnt[r] = np.bincount(idx[r], minlength=g)
        Sa, Sb = np.einsum("bg,gij->bij", cnt, A), np.einsum("bg,gi->bi", cnt, b)
        est[a:a + nb] = (np.linalg.pinv(Sa) @ Sb[..., None])[:, :2, 0]
    a2 = (1 - level) / 2
    return {name: (float(np.nanquantile(est[:, j], a2)), float(np.nanquantile(est[:, j], 1 - a2)))
            for name, j in (("MCI", 0), ("Dementia", 1))}


# ----------------------------------------------------------------------------- 10-3 direction reading
AGREE, DISAGREE, UNDECIDED = "direction agrees", "direction disagrees", "cannot be decided"


def direction_reading(lo: float, hi: float, predicted_sign: int) -> str:
    """The family interval [lo, hi] against the predicted sign (+1 / -1): the whole interval on the predicted side, the whole
    interval on the other side, or an interval that spans zero (or is not a number)."""
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return UNDECIDED
    if lo > 0 and hi > 0:
        return AGREE if predicted_sign > 0 else DISAGREE
    if lo < 0 and hi < 0:
        return AGREE if predicted_sign < 0 else DISAGREE
    return UNDECIDED


FWF_NOTE = {AGREE: "this increase does not follow from a lengthening of tissue-compartment T2 alone in the signal model; "
                   "it needs a larger free-water fraction or a different free-water T2",
            DISAGREE: "this direction fits a lengthening of tissue-compartment T2 but cannot be told from a decrease of free water",
            UNDECIDED: ""}
FWF_CAVEAT = "reading at the level of the signal model (the fitted FISO and y did not follow the signal model in the manuscript)"

# ----------------------------------------------------------------------------- 10-1 / 10-4 relaxation sensitivity value


def r2(t2_ms: float) -> float:
    """Relaxation rate in s^-1 from T2 in ms."""
    return 1000.0 / t2_ms


def d_for_scaling(te_ms: float, a_en: float, a_in: float, t2_in: float = None, t2_en: float = None) -> float:
    """Change of logit NDI (equation 4, exact) when T2,en is multiplied by a_en and T2,in by a_in:
    d = TE * [Delta R2,en - Delta R2,in]."""
    t2_in = K.T2_IN_MS if t2_in is None else t2_in
    t2_en = K.T2_EN_MS if t2_en is None else t2_en
    return te_ms / 1000.0 * (r2(t2_en) * (1.0 / a_en - 1.0) - r2(t2_in) * (1.0 / a_in - 1.0))


DIFFUSE = 1.0984                      # plan 10-1, T2 + 9.84 %
SCENARIOS = {"diffuse_outer": (DIFFUSE, 1.0), "diffuse_both": (DIFFUSE, DIFFUSE),
             "lesion_small": (2.1, 1.02), "lesion_large": (3.4, 0.77)}


def d_ref_table(te_ms: float, t2_in: float = None, t2_en: float = None) -> dict:
    out = {k: d_for_scaling(te_ms, a, b, t2_in, t2_en) for k, (a, b) in SCENARIOS.items()}
    t2_in = K.T2_IN_MS if t2_in is None else t2_in
    t2_en = K.T2_EN_MS if t2_en is None else t2_en
    out["limit_both"] = -te_ms / 1000.0 * (r2(t2_en) - r2(t2_in))      # both compartments lengthened without bound
    out["limit_outer"] = -te_ms / 1000.0 * r2(t2_en)                    # extra-neurite compartment alone, without bound
    return out


def bulk_t2(nu: float, t2_in: float, t2_en: float, lo: float, hi: float) -> float:
    """Mono-exponential bulk T2 (ms) fitted to the two-compartment signal over TE lo..hi ms in steps of 1 ms (the manuscript's
    Table S11 notes fit TE 10-100, 10-120 and 70-100 ms; the step of its grid is not stated here, so this reproduces its bulk
    changes only to the accuracy that the tests state)."""
    te = np.arange(lo, hi + 1.0)
    s = nu * np.exp(-te / t2_in) + (1 - nu) * np.exp(-te / t2_en)
    return float(-1.0 / np.polyfit(te, np.log(s), 1)[0])


def bulk_change_pct(a_en: float, a_in: float, window, t2_in: float = None, t2_en: float = None, nu: float = None) -> float:
    t2_in = K.T2_IN_MS if t2_in is None else t2_in
    t2_en = K.T2_EN_MS if t2_en is None else t2_en
    nu = K.NU_TRUE if nu is None else nu
    b0 = bulk_t2(nu, t2_in, t2_en, *window)
    b1 = bulk_t2(nu, t2_in * a_in, t2_en * a_en, *window)
    return (b1 / b0 - 1.0) * 100.0


def sensitivity_value(d: float, te_ms: float, t2_in: float = None, t2_en: float = None) -> dict:
    """s = d / TE and what it asks of T2 (plan 10-4). For d < 0 (lower NDI) the extra-neurite compartment is lengthened
    (1/T2,en' = 1/T2,en + s) or both compartments in one proportion (1/k = 1 + s/(1/T2,en - 1/T2,in)); for d > 0 the first
    can only shorten it; the intra-neurite lengthening that gives d is 1/T2,in' = 1/T2,in - s. A right side that is zero or
    negative means that no lengthening is enough (the entry is None)."""
    t2_in = K.T2_IN_MS if t2_in is None else t2_in
    t2_en = K.T2_EN_MS if t2_en is None else t2_en
    s = d / (te_ms / 1000.0)
    out = dict(s=s, d=d)
    a = r2(t2_en) + s
    out["outer_t2"] = 1000.0 / a if a > 0 else None
    out["outer_pct"] = (r2(t2_en) / a - 1.0) * 100.0 if a > 0 else None
    inv_k = 1.0 + s / (r2(t2_en) - r2(t2_in))
    out["both_k"] = 1.0 / inv_k if inv_k > 0 else None
    out["both_pct"] = (1.0 / inv_k - 1.0) * 100.0 if inv_k > 0 else None
    c = r2(t2_in) - s
    out["inner_t2"] = 1000.0 / c if c > 0 else None
    out["inner_pct"] = (r2(t2_in) / c - 1.0) * 100.0 if c > 0 else None
    if out["outer_t2"] is not None and out["outer_pct"] is not None:
        a_en = out["outer_t2"] / t2_en
        vals = [bulk_change_pct(a_en, 1.0, w, t2_in, t2_en) for w in K.TE_RANGE_FOR_BULK]
        out["outer_bulk_pct"] = (min(vals), max(vals))
    else:
        out["outer_bulk_pct"] = None
    out["both_bulk_pct"] = out["both_pct"]            # equal proportions lengthen the bulk T2 in nearly that proportion
    return out


def alt_assumptions(d: float, te_ms: float) -> dict:
    """The sensitivity value under the ends of the manuscript's range of control T2 (T2,in 70 and 95 ms, ratio 1.6; plan 10-4)."""
    return {f"T2in={ti:g}": sensitivity_value(d, te_ms, ti, ti / 1.6) for ti in (70.0, 95.0)}


def bulk_to_outer_scaling(bulk_pct: float, window, t2_in: float = None, t2_en: float = None) -> float:
    """The factor a_en on T2,en (T2,in unchanged) whose bulk change in the signal model over this window is bulk_pct (bisection;
    the bulk change grows with a_en)."""
    lo, hi = 1.0, 50.0
    if bulk_pct <= 0:
        return 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if bulk_change_pct(mid, 1.0, window, t2_in, t2_en) < bulk_pct:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def size_reading(lo: float, hi: float, d_small: float, d_large: float = None) -> str:
    """Plan 10-4 reading for one assignment. [lo, hi]: the family interval of the observed d with lo the end farther from zero.
    d_small .. d_large: the reference d (a range when the reference is a range; for a single reference leave d_large None).
    Only for an interval wholly on one side of zero (the caller does not call this for other readings)."""
    if not all(math.isfinite(x) for x in (lo, hi, d_small)):
        return "cannot be decided at this precision"
    far, near = (lo, hi) if abs(lo) >= abs(hi) else (hi, lo)
    dl = d_small if d_large is None else d_large
    if abs(d_small) >= abs(far):
        return "could be explained by relaxation alone"
    if abs(dl) < abs(near):
        return "needs a larger relaxation difference than reported"
    return "cannot be decided at this precision"


def reading_for_contrast(lo: float, hi: float, predicted_sign: int, refs: dict) -> dict:
    """refs: {label: (d_small, d_large or None)}. Magnitude readings only when the direction agrees; a disagreeing x contrast
    gets only the intra-neurite value (the caller reports sensitivity_value()['inner_t2'])."""
    dr = direction_reading(lo, hi, predicted_sign)
    out = dict(direction=dr, size={})
    if dr == AGREE:
        for lab, (a, b) in refs.items():
            out["size"][lab] = size_reading(lo, hi, a, b)
    return out


# ----------------------------------------------------------------------------- agreement with an external volume (plan 4-2)


def lin_ccc(x, y) -> float:
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxy = np.cov(x, y, bias=True)[0, 1]
    return float(2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2))


def spearman(x, y) -> float:
    return float(sps.spearmanr(x, y)[0])


def ucd_agreement(tool_ml, ref_ml) -> dict:
    """Spearman rho, Lin's CCC of log volume (volumes > 0 only for the log), median and quartiles of tool/reference."""
    t, r = np.asarray(tool_ml, float), np.asarray(ref_ml, float)
    ok = np.isfinite(t) & np.isfinite(r)
    t, r = t[ok], r[ok]
    out = dict(n=int(len(t)))
    if len(t) < 3:
        return out
    out["rho"] = spearman(t, r)
    pos = (t > 0) & (r > 0)
    out["ccc_log"] = lin_ccc(np.log(t[pos]), np.log(r[pos])) if pos.sum() >= 3 else float("nan")
    ratio = t[r > 0] / r[r > 0]
    out["ratio_median"], out["ratio_q1"], out["ratio_q3"] = (float(np.median(ratio)), float(np.percentile(ratio, 25)),
                                                             float(np.percentile(ratio, 75)))
    return out


def logit(p, clip: float = None):
    clip = K.CLIP if clip is None else clip
    p = np.clip(np.asarray(p, float), clip, 1 - clip)
    return np.log(p / (1 - p))


# ----------------------------------------------------------------------------- 10-5 (draft 2): relaxation-only band from lesion compartment T2
LESIONS_2019 = ((63, 173), (67, 137), (70, 123), (84, 110), (83, 169))     # T2 stick / ball in ms, Lampinen 2019 Table 4 (five lesions)


def lesion_dx(te_ms: float, les_in: float, les_en: float, ref_in: float, ref_en: float) -> float:
    """Pure-lesion shift of logit NDI (equation 4): TE * [(R2,en - R2,in)lesion - (R2,en - R2,in)reference]."""
    return te_ms / 1000.0 * ((r2(les_en) - r2(les_in)) - (r2(ref_en) - r2(ref_in)))


def lesion_band(te_ms: float = None) -> dict:
    """The band of plan 10-5 at a TE (default PRED_TE_MS): six lesions (the 2020 mean and the five of 2019) against the 2020 adult
    reference. H = the strongest pure-lesion shift without attenuation; L = the weakest one times the strong partial-volume factor PRED_PV_LO;
    ref_b = the strongest pure-lesion shift against the manuscript's control T2 (T2_IN_MS, T2_EN_MS). x values only; there is no FWF band."""
    te = float(K.PRED_TE_MS if te_ms is None else te_ms)
    les = [(K.PRED_LES_T2_IN_MS, K.PRED_LES_T2_EN_MS)] + list(LESIONS_2019)
    pure = [lesion_dx(te, a, b, K.PRED_REF_T2_IN_MS, K.PRED_REF_T2_EN_MS) for a, b in les]
    pure_b = [lesion_dx(te, a, b, K.T2_IN_MS, K.T2_EN_MS) for a, b in les]
    return dict(te=te, H=min(pure), L=max(pure) * K.PRED_PV_LO, ref_b=min(pure_b), pure_min=min(pure), pure_max=max(pure),
                pv=(K.PRED_PV_LO, K.PRED_PV_HI), pure=pure)


BAND_TEXT = {
    "not applied": "band reading not applied: the direction reading of plan 10-3 comes first and it is not agreement",
    "i": "the deficit is smaller than the deficit that the reported lesion compartment T2 values give in the signal model",
    "ii": ("the deficit is of the size that the signal model gives from the reported lesion compartment T2 values alone; this is the expected "
           "and weakly informative outcome because the band is a range for single lesions compared with an interval for a cohort mean, and it "
           "neither supports nor excludes relaxation or a change of fractions"),
    "iii_beyond": ("a deficit beyond the reported lesion relaxation remains (within the signal model and subject to the stated limits), "
                   "because the interval lies entirely below the more extreme reference value"),
    "iii_below": ("the deficit is below the band under the young-adult reference; with the control T2 values of Section 2.4 relaxation alone "
                  "can reach the more extreme reference value, so a deficit beyond relaxation is not shown"),
    "undecided": "not decidable at this precision (the interval crosses an edge of the band)",
}


def band_reading(lo: float, hi: float, band: dict = None) -> dict:
    """Plan 10-5 reading of the H1 interval [lo, hi] (CI_PRIMARY) against the band. The direction reading of 10-3 comes first: only an
    interval wholly below zero is read against the band. Outcomes: i (a > L), ii (H <= a and b <= L), iii_beyond (b < ref_b),
    iii_below (b < H but not below ref_b), undecided (anything else)."""
    band = lesion_band() if band is None else band
    dr = direction_reading(lo, hi, -1)
    if dr != AGREE:
        return dict(outcome="not applied", direction=dr, text=BAND_TEXT["not applied"])
    if lo > band["L"]:
        o = "i"
    elif lo >= band["H"] and hi <= band["L"]:
        o = "ii"
    elif hi < band["ref_b"]:
        o = "iii_beyond"
    elif hi < band["H"]:
        o = "iii_below"
    else:
        o = "undecided"
    return dict(outcome=o, direction=dr, text=BAND_TEXT[o])
