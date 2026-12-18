"""(a) per-participant shares · (b) hierarchical bootstrap — post hoc · exploratory. Seed 20261128."""
import sys, json, itertools, math; sys.dont_write_bytecode=True
sys.path.insert(0, __file__.rsplit('/',1)[0])
import numpy as np, loaders as L
from scipy.stats import t as tdist
rng = np.random.default_rng(20261128)
OUT = "analyses/61_participant_level_statistics/out/ab_results.json"
COORDS = ("x", "y", "ODI")

# ---------------- negative control ----------------
units, V, REP = L.load_tong()
PAIRS = list(itertools.combinations(range(10), 2))
PA, PB = np.array([a for a, b in PAIRS]), np.array([b for a, b in PAIRS])
DEL = np.abs(V[:, PB] - V[:, PA])               # (3, 45, 27, 3)
FIN = np.isfinite(DEL)
var_p = np.nanvar(REP, axis=1, ddof=1)          # (3, 27, 3)  per-participant repeat variance

def s_of(draw):
    """draw = list of participant indices (repeats allowed). s = sqrt(mean variance over participants) ; df = 2 × number of distinct participants."""
    v = var_p[list(draw)]
    s = np.sqrt(np.nanmean(v, axis=0))           # (27, 3)
    df = 2 * len(set(draw))
    return s, df

def hits(p, s, df):
    c = tdist.ppf(0.975, df)
    return (DEL[p] <= c * math.sqrt(2) * s[None]) & FIN[p], FIN[p]     # (45,27,3)

def share_plain(draw, s_draw=None):
    """All pairs · ROIs of the participants in draw. Returns the share per coordinate."""
    s, df = s_of(s_draw if s_draw is not None else draw)
    H = np.zeros(3); N = np.zeros(3)
    for p in draw:
        h, f = hits(p, s, df)
        H += h.sum((0, 1)); N += f.sum((0, 1))
    return H / N

res = {}
full = share_plain([0, 1, 2])
res["tong_pooled_full"] = dict(zip(COORDS, full.round(5).tolist()))
# (a) per participant (pooled s)
s_all, df_all = s_of([0, 1, 2])
per = {}
for p in range(3):
    h, f = hits(p, s_all, df_all)
    per[f"sub-{p+1}"] = {co: dict(share=float(h[..., k].sum() / f[..., k].sum()), n=int(f[..., k].sum()), hit=int(h[..., k].sum())) for k, co in enumerate(COORDS)}
res["tong_per_participant_pooled_s"] = per
res["tong_per_participant_range"] = {co: [min(per[s][co]["share"] for s in per), max(per[s][co]["share"] for s in per)] for co in COORDS}
# pooling with one participant left out (s recomputed from the remaining two)
loo = {}
for out in range(3):
    keep = [p for p in range(3) if p != out]
    loo[f"without_sub-{out+1}"] = dict(zip(COORDS, share_plain(keep).round(5).tolist()))
res["tong_leave_one_participant_out"] = loo
# each participant with its own retest SD only (df 2) (sensitivity)
own = {}
for p in range(3):
    s_p, df_p = s_of([p]); h, f = hits(p, s_p, df_p)
    own[f"sub-{p+1}"] = {co: float(h[..., k].sum() / f[..., k].sum()) for k, co in enumerate(COORDS)}
res["tong_per_participant_own_s_df2"] = own
# B3: participant-level summary
vals = np.array([[per[f"sub-{p+1}"][co]["share"] for co in COORDS] for p in range(3)])
m, sd = vals.mean(0), vals.std(0, ddof=1); tq = tdist.ppf(0.975, 2)
res["tong_B3_participant_level"] = {co: dict(mean=float(m[k]), sd=float(sd[k]), lo=float(m[k] - tq * sd[k] / math.sqrt(3)), hi=float(m[k] + tq * sd[k] / math.sqrt(3)), t_crit_df2=float(tq)) for k, co in enumerate(COORDS)}
# B1: participants only, all 27 draws exactly
draws = list(itertools.product(range(3), repeat=3))
b1 = np.array([share_plain(list(d)) for d in draws])
res["tong_B1_exact_participants_only"] = {co: dict(lo=float(np.quantile(b1[:, k], .025)), hi=float(np.quantile(b1[:, k], .975)), min=float(b1[:, k].min()), max=float(b1[:, k].max()),
                                                   n_distinct_values=int(len(set(b1[:, k].round(8)))), frac_ge_0_90=float((b1[:, k] >= 0.90).mean())) for k, co in enumerate(COORDS)}
# B2: participant → center → ROI (2000 draws)
def b2_once():
    d = rng.integers(0, 3, 3)
    s, df = s_of(list(d))
    c = tdist.ppf(0.975, df)
    H = np.zeros(3); N = np.zeros(3)
    for p in d:
        cen = rng.integers(0, 10, 10)
        m = np.bincount(cen, minlength=10)
        wpair = np.array([m[a] * m[b] for a, b in PAIRS], float)           # pairs of a center with itself are never in (a<b) to begin with
        roi = rng.integers(0, 27, 27); wroi = np.bincount(roi, minlength=27).astype(float)
        h = (DEL[p] <= c * math.sqrt(2) * s[None]) & FIN[p]
        W = wpair[:, None] * wroi[None, :]
        H += (h * W[..., None]).sum((0, 1)); N += (FIN[p] * W[..., None]).sum((0, 1))
    return H / N
B = 2000
b2 = np.array([b2_once() for _ in range(B)])
res["tong_B2_participant_center_roi"] = {co: dict(lo=float(np.quantile(b2[:, k], .025)), hi=float(np.quantile(b2[:, k], .975)), median=float(np.median(b2[:, k])),
                                                   frac_ge_0_90=float((b2[:, k] >= 0.90).mean())) for k, co in enumerate(COORDS)}
res["tong_B2_n_boot"] = B
# for reference: resample centers · ROIs only, participants fixed (only the uncertainty of the original method)
def b2_fixed_part():
    s, df = s_of([0, 1, 2]); c = tdist.ppf(0.975, df); H = np.zeros(3); N = np.zeros(3)
    for p in range(3):
        cen = rng.integers(0, 10, 10); m = np.bincount(cen, minlength=10)
        wpair = np.array([m[a] * m[b] for a, b in PAIRS], float)
        roi = rng.integers(0, 27, 27); wroi = np.bincount(roi, minlength=27).astype(float)
        h = (DEL[p] <= c * math.sqrt(2) * s[None]) & FIN[p]; W = wpair[:, None] * wroi[None, :]
        H += (h * W[..., None]).sum((0, 1)); N += (FIN[p] * W[..., None]).sum((0, 1))
    return H / N
bf = np.array([b2_fixed_part() for _ in range(B)])
res["tong_boot_centers_rois_participants_fixed"] = {co: dict(lo=float(np.quantile(bf[:, k], .025)), hi=float(np.quantile(bf[:, k], .975))) for k, co in enumerate(COORDS)}

# ---------------- multi-TE ----------------
allu, X, RP, data, own_reg = L.wong_arrays()
TEC = np.array(L.TES, float) - 97.0
def curv(Y):                      # Y (8,) or (8,n) → quadratic coefficient
    A = np.stack([TEC ** 2, TEC, np.ones(8)], 1)
    return np.linalg.lstsq(A, Y, rcond=None)[0][0]
CURV = np.zeros((3, 27, 2))
for p in range(3):
    for k in range(2):
        CURV[p, :, k] = curv(X[p, :, :, k]) * 35 ** 2
CURV = np.abs(CURV)
D = np.stack([RP[:, 0] - X[:, 0], RP[:, 1] - X[:, 7]], 1)   # (3, 2, 27, 3)  repeat − original
def lin_share(p, roi_idx, k):
    d = D[p][:, roi_idx, k].ravel(); d = d[np.isfinite(d)]
    s = math.sqrt((d ** 2).sum() / (2 * len(d)))
    return float((CURV[p, roi_idx, k] <= 2 * math.sqrt(2) * s).mean()), s
wres = {"per_participant": {}}
for p in range(3):
    wres["per_participant"][f"sub-0{p+1}"] = {co: dict(zip(("share", "s_rt"), lin_share(p, np.arange(27), k))) | dict(n=27, n_linear=int(round(lin_share(p, np.arange(27), k)[0] * 27))) for k, co in enumerate(("x", "y"))}
wres["per_participant_range"] = {co: [min(wres["per_participant"][s][co]["share"] for s in wres["per_participant"]), max(wres["per_participant"][s][co]["share"] for s in wres["per_participant"])] for co in ("x", "y")}
wres["pooled_81"] = {co: float(np.mean([lin_share(p, np.arange(27), k)[0] for p in range(3)])) for k, co in enumerate(("x", "y"))}
vals = np.array([[wres["per_participant"][f"sub-0{p+1}"][co]["share"] for co in ("x", "y")] for p in range(3)])
m, sd = vals.mean(0), vals.std(0, ddof=1)
wres["B3_participant_level"] = {co: dict(mean=float(m[k]), sd=float(sd[k]), lo=float(m[k] - tq * sd[k] / math.sqrt(3)), hi=float(m[k] + tq * sd[k] / math.sqrt(3))) for k, co in enumerate(("x", "y"))}
def w_once(rois=True):
    d = rng.integers(0, 3, 3); out = np.zeros(2)
    for p in d:
        idx = rng.integers(0, 27, 27) if rois else np.arange(27)
        out += [lin_share(p, idx, k)[0] for k in range(2)]
    return out / 3
w1 = np.array([[np.mean([lin_share(p, np.arange(27), k)[0] for p in d]) for k in range(2)] for d in draws])
wres["B1_exact_participants_only"] = {co: dict(lo=float(np.quantile(w1[:, k], .025)), hi=float(np.quantile(w1[:, k], .975)), min=float(w1[:, k].min()), max=float(w1[:, k].max()),
                                              frac_ge_0_80=float((w1[:, k] >= 0.8).mean())) for k, co in enumerate(("x", "y"))}
w2 = np.array([w_once() for _ in range(B)])
wres["B2_participant_roi"] = {co: dict(lo=float(np.quantile(w2[:, k], .025)), hi=float(np.quantile(w2[:, k], .975)), median=float(np.median(w2[:, k])), frac_ge_0_80=float((w2[:, k] >= 0.8).mean())) for k, co in enumerate(("x", "y"))}
wres["n_boot"] = B
wres["boot_rois_only_participants_fixed"] = {}
wr = np.array([[np.mean([lin_share(p, rng.integers(0, 27, 27), k)[0] for p in range(3)]) for k in range(2)] for _ in range(B)])
wres["boot_rois_only_participants_fixed"] = {co: dict(lo=float(np.quantile(wr[:, k], .025)), hi=float(np.quantile(wr[:, k], .975))) for k, co in enumerate(("x", "y"))}
res["wong"] = wres
json.dump(res, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps(res, ensure_ascii=False, indent=1))
