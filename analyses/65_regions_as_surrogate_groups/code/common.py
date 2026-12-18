"""rg — shared functions: read logging · loaders · slopes · pair design · statistics. Post hoc. CPU, threads <= 4.
Run: PYTHONDONTWRITEBYTECODE=1 nice -n 10 ../stats/.venv/bin/python -B <script>
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "2")
import sys, json, math, hashlib, pathlib, datetime, itertools
sys.dont_write_bytecode = True
import numpy as np
from scipy import stats as sps

RG = pathlib.Path(__file__).resolve().parents[1]
X15 = RG.parent
sys.path.insert(0, str(X15 / "stats" / "code"))
import loaders as L0                     # read-only import (repository judge code · paths)  # noqa: E402
JT, JW, R, AN = L0.JT, L0.JW, L0.R, L0.AN
WORK = L0.WORK
OUT = RG / "out"
READ_LOG = RG / "read_log.jsonl"
SEED = 20261128
TES_W = np.array(JW.TES, float)
_seen = set()


def logread(path, why=""):
    p = pathlib.Path(path)
    if str(p) in _seen:
        return p
    _seen.add(str(p))
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    with open(READ_LOG, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), path=str(p), sha256=h, why=why), ensure_ascii=False) + "\n")
    return p


def read_json(path, why=""):
    return json.loads(logread(path, why).read_text(encoding="utf-8"))


def roi_vals(roi):
    """roi.json -> {unit: (x, rawNDI, ODI)} (only ROI units with finite NDI, FWF and ODI — same rule as judge_tong.unit_coords)."""
    xy = JT.unit_coords(roi)
    return {u: (float(v[0]), float(roi["주"][u]["NDI"]), float(v[2])) for u, v in xy.items()}


# ── ROI unit list ──────────────────────────────────────────────────────────────
def unit_list():
    d = {}
    for sb in L0.SUBS_T:
        p = WORK / "tong" / f"{sb}_ses-c01r1" / "roi.json"
        return sorted(read_json(p, "unit list (Tong c01r1)")["주"].keys())


UNITS = None


def units():
    global UNITS
    if UNITS is None:
        UNITS = unit_list()
        assert len(UNITS) == 27
    return UNITS


def vec(d, k):
    """{unit:(x,ndi,odi)} -> vector of 27 (k = 0 x · 1 raw NDI · 2 ODI)."""
    return np.array([d[u][k] if u in d else np.nan for u in units()])


# ── multi-TE (Wongkornchaovalit) ─────────────────────────────────────────────
def load_wong(variant):
    """-> {sb: {TE: {unit:(x,ndi,odi)}}} the 8 TEs only. COMMON = mte/out/roi_COMMON/<sb>/roi_TE*.json ; ORIGINAL = stored roi (series with their own registration are under own_)."""
    out = {}
    for sb in R.WONG_SUBJECTS:
        out[sb] = {}
        if variant == "ORIGINAL":
            wd = WORK / "wong" / sb
            own = set(read_json(wd / "DONE.json", "wong DONE")["따로_정합"])
        for t in JW.TES:
            s = f"TE{t}"
            if variant == "COMMON":
                p = X15 / "mte" / "out" / "roi_COMMON" / sb / f"roi_{s}.json"
            else:
                p = (wd / f"own_{s}" if s in own else wd) / f"roi_{s}.json"
            out[sb][t] = roi_vals(read_json(p, f"wong {variant} {sb} {s}"))
    return out


def wong_slopes(variant, k=0, subs=None):
    """TE slope per participant × ROI unit (OLS, 8 TEs) [per ms] -> (nsub, 27) ; NaN if any of the 8 TEs is missing."""
    W = load_wong(variant)
    S = np.full((len(R.WONG_SUBJECTS), 27), np.nan)
    for i, sb in enumerate(R.WONG_SUBJECTS):
        for j, u in enumerate(units()):
            v = np.array([W[sb][t][u][k] if u in W[sb][t] else np.nan for t in JW.TES])
            if np.isfinite(v).all():
                S[i, j] = np.polyfit(TES_W - 97.0, v, 1)[0]
    return S, W


# ── ON-Harmony ─────────────────────────────────────────────────────────────
ACQ_TE = {"OXF1PRI": 92.0, "OXF2PRI": 92.0, "OXF3TRI": 96.4, "NOT2ING-89": 89.0, "NOT2ING-98": 98.0,
          "NOT4GEP": 68.0, "OXF4GEP": 69.65, "NOT1ACH": 70.6}          # midpoint of the sidecar TE range (analyze2.SCANNERS)
ACQ_VENDOR = {"OXF1PRI": "Siemens", "OXF2PRI": "Siemens", "OXF3TRI": "Siemens", "NOT2ING-89": "Philips", "NOT2ING-98": "Philips",
              "NOT4GEP": "GE", "OXF4GEP": "GE", "NOT1ACH": "Philips"}   # supplement S-M6 text
ACQS = tuple(ACQ_TE)


def acq_of(sub, ses):
    d = R.device_of(ses)
    return R.not2ing_protocol(sub) if d == "NOT2ING" else d


def onh_session_list():
    """Main-analysis session list, the same as in d_onh.py (reads metadata only)."""
    ref = read_json(WORK / "onharmony/pairs/onh_pairs.json", "onh dropped/excluded list")
    dropped = set(ref["sessions"]["dropped"]); excl = {f"{a}_{b}" for a, b in R.MAIN_EXCLUDE_ONH}
    return [(a, b) for a, b in R.onh_sessions() if f"{a}_{b}" not in dropped and f"{a}_{b}" not in excl]


def onh_design():
    """-> acq -> set of participants (metadata only)."""
    by = {a: set() for a in ACQS}
    for sub, ses in onh_session_list():
        by[acq_of(sub, ses)].add(sub)
    return by


def pair_table(by=None, min_common=3):
    """List of acquisition pairs (long TE, short TE) · ΔTE ≥ 0 · shared participants ≥ min_common."""
    by = by or onh_design()
    rows = []
    for a, b in itertools.combinations(ACQS, 2):
        c = sorted(by[a] & by[b])
        if len(c) < min_common:
            continue
        lo, hi = (a, b) if ACQ_TE[a] <= ACQ_TE[b] else (b, a)
        rows.append(dict(long=hi, short=lo, dTE=round(ACQ_TE[hi] - ACQ_TE[lo], 3), same_vendor=ACQ_VENDOR[hi] == ACQ_VENDOR[lo], n_common=len(c)))
    return rows


def load_onh(k_list=(0, 1)):
    """-> subs(list), A[k][acq] = (nsub, 27) NaN-filled (participant order = subs). The sessions with values are those of the main-analysis session list."""
    sess = onh_session_list()
    subs = sorted({s for s, _ in sess})
    A = {k: {a: np.full((len(subs), 27), np.nan) for a in ACQS} for k in k_list}
    for sub, ses in sess:
        wd = WORK / "onharmony" / f"{sub}_{ses}"
        assert (wd / "DONE.json").exists(), wd
        roi = read_json(wd / "roi.json", f"onh {sub} {ses}")
        v = roi_vals(roi)
        a = acq_of(sub, ses)
        for k in k_list:
            A[k][a][subs.index(sub)] = vec(v, k)
    return subs, A


# ── Tong ───────────────────────────────────────────────────────────────────
def load_tong(k_list=(0, 1)):
    """-> T[k] = (3 participants, 10 centers, 27) (c10 = c10r1) ; REP[k] = (3, 3 repeats, 27)."""
    T = {k: np.full((3, 10, 27), np.nan) for k in k_list}; REP = {k: np.full((3, 3, 27), np.nan) for k in k_list}
    for i, sb in enumerate(L0.SUBS_T):
        for c, cen in enumerate(L0.CENT):
            v = roi_vals(read_json(WORK / "tong" / f"{sb}_ses-{cen}r1" / "roi.json", f"tong {sb} {cen}r1"))
            for k in k_list:
                T[k][i, c] = vec(v, k)
        for r, ses in enumerate(JT.REPEATS):
            v = roi_vals(read_json(WORK / "tong" / f"{sb}_{ses}" / "roi.json", f"tong {sb} {ses}"))
            for k in k_list:
                REP[k][i, r] = vec(v, k)
    return T, REP


# ── statistics ────────────────────────────────────────────────────────────────────
def wmean(M, w):
    """M (nsub, 27) with NaN, weights w (nsub,) -> weighted mean per ROI unit (NaN left out for that unit)."""
    m = np.isfinite(M)
    ww = w[:, None] * m
    s = ww.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s > 0, np.nansum(np.where(m, M, 0) * ww, 0) / s, np.nan)


def pair_delta(Xl, Xs, w):
    """(nsub, 27) arrays of two acquisitions · weights w -> mean difference per ROI unit (long − short) ; only participants with values in both acquisitions."""
    both = np.isfinite(Xl) & np.isfinite(Xs)
    D = np.where(both, Xl - Xs, np.nan)
    return wmean(D, w)


def common_subjects(Xl, Xs):
    return np.isfinite(Xl).any(1) & np.isfinite(Xs).any(1)


def stat_parts(Delta, dTE, beta):
    """Delta (K,27) with NaN · dTE (K,) · beta (27,) -> numerator · denominator (pair-defined regression = unit-centered regression, n_k-weighted).
    b = Σ_k n_k dTE_k Sxy_k / Σ_k n_k dTE_k² Sxx_k ; Sxy = Σ_valid (Δ−Δ̄)(β−β̄)  (= ΣD·P / n over all ROI pairs r<r')."""
    num = den = 0.0
    for d, t in zip(Delta, dTE):
        m = np.isfinite(d) & np.isfinite(beta)
        n = m.sum()
        if n < 3:
            continue
        dc = d[m] - d[m].mean(); bc = beta[m] - beta[m].mean()
        num += n * t * float((dc * bc).sum()); den += n * t * t * float((bc * bc).sum())
    return num, den


def slope_b(Delta, dTE, beta):
    num, den = stat_parts(Delta, dTE, beta)
    return num / den if den > 0 else np.nan


def slope_b_pairs(Delta, dTE, beta):
    """Definition that lists the ROI pairs explicitly (for cross-checking): over all r<r' and all acquisition pairs, D = Δ_r − Δ_r', P = dTE (β_r − β_r')."""
    num = den = 0.0
    for d, t in zip(Delta, dTE):
        for r, s in itertools.combinations(range(len(beta)), 2):
            if np.isfinite(d[r]) and np.isfinite(d[s]) and np.isfinite(beta[r]) and np.isfinite(beta[s]):
                D = d[r] - d[s]; P = t * (beta[r] - beta[s])
                num += D * P; den += P * P
    return num / den


def perm_betas(beta, nperm, rng):
    """Label permutations within the valid ROI units of beta (nperm, 27)."""
    idx = np.where(np.isfinite(beta))[0]
    out = np.tile(beta, (nperm, 1))
    for i in range(nperm):
        out[i, idx] = beta[rng.permutation(idx)]
    return out


def perm_slopes(Delta, dTE, betaP):
    """b for each permuted β (nperm, 27) -> (nperm,). Vectorized, since the mask is shared within each pair."""
    nperm = betaP.shape[0]
    num = np.zeros(nperm); den = np.zeros(nperm)
    for d, t in zip(Delta, dTE):
        m = np.isfinite(d)
        n = m.sum()
        if n < 3:
            continue
        dc = np.where(m, d - d[m].mean(), 0.0)
        Bm = betaP[:, m]
        Bc = Bm - Bm.mean(1, keepdims=True)
        num += n * t * (Bc @ dc[m]); den += n * t * t * (Bc ** 2).sum(1)
    return num / den


def spearman_mean(Delta, beta):
    """Mean over acquisition pairs of Spearman(Δ_r, β_r) (Δ = long − short TE, order fixed)."""
    rs = []
    for d in Delta:
        m = np.isfinite(d) & np.isfinite(beta)
        if m.sum() >= 5:
            rs.append(sps.spearmanr(d[m], beta[m])[0])
    return float(np.mean(rs)) if rs else np.nan


def perm_spearman(Delta, betaP):
    """Mean Spearman for each permuted β (vectorized) -> (nperm,)."""
    acc = np.zeros(betaP.shape[0]); n_ok = 0
    for d in Delta:
        m = np.isfinite(d) & np.isfinite(betaP[0])
        if m.sum() < 5:
            continue
        rd = sps.rankdata(d[m]); rd = rd - rd.mean()
        B = betaP[:, m]
        rb = np.argsort(np.argsort(B, 1), 1).astype(float); rb -= rb.mean(1, keepdims=True)
        acc += (rb @ rd) / (np.sqrt((rb ** 2).sum(1)) * np.sqrt((rd ** 2).sum()))
        n_ok += 1
    return acc / max(n_ok, 1)


def pooled_DP(Delta, dTE, beta):
    """(D, P) vectors over all ROI pairs × acquisition pairs (for Kendall τ)."""
    Ds, Ps = [], []
    iu = np.triu_indices(len(beta), 1)
    for d, t in zip(Delta, dTE):
        D = (d[:, None] - d[None, :])[iu]; P = t * (beta[:, None] - beta[None, :])[iu]
        ok = np.isfinite(D) & np.isfinite(P)
        Ds.append(D[ok]); Ps.append(P[ok])
    return np.concatenate(Ds), np.concatenate(Ps)


def kendall_pooled(Delta, dTE, beta):
    D, P = pooled_DP(Delta, dTE, beta)
    return float(sps.kendalltau(D, P)[0])


def pvalue_upper(obs, null):
    null = np.asarray(null); null = null[np.isfinite(null)]
    return float((1 + (null >= obs).sum()) / (1 + len(null)))


def pvalue_two(obs, null):
    null = np.asarray(null); null = null[np.isfinite(null)]
    return float((1 + (np.abs(null) >= abs(obs)).sum()) / (1 + len(null)))


def pct_ci(x, lo=2.5, hi=97.5):
    x = np.asarray(x); x = x[np.isfinite(x)]
    if len(x) == 0:
        return [float('nan'), float('nan')]
    return [float(np.percentile(x, lo)), float(np.percentile(x, hi))]
