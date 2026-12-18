"""rg — analysis pipeline (ON-H · Tong · planted effects all pass through the same functions). PLAN.md §4."""
import common as C, numpy as np, itertools

def deltas(A, pairs, w):
    return np.array([C.pair_delta(A[p[0]], A[p[1]], w) for p in pairs])

def n_distinct_common(A, p, w):
    m = np.isfinite(A[p[0]]).any(1) & np.isfinite(A[p[1]]).any(1) & (w > 0)
    return int(m.sum())

def sxy_sxx(Delta, beta):
    """n_k, Sxy_k, Sxx_k for each pair (unit-centered)."""
    n = []; sxy = []; sxx = []
    for d in Delta:
        m = np.isfinite(d) & np.isfinite(beta)
        if m.sum() < 3:
            n.append(0); sxy.append(0.0); sxx.append(0.0); continue
        dc = d[m] - d[m].mean(); bc = beta[m] - beta[m].mean()
        n.append(int(m.sum())); sxy.append(float((dc * bc).sum())); sxx.append(float((bc * bc).sum()))
    return np.array(n), np.array(sxy), np.array(sxx)

def b_from(n, sxy, sxx, t):
    den = (n * t * t * sxx).sum()
    return float((n * t * sxy).sum() / den) if den > 0 else np.nan

def D_entries(Delta):
    iu = np.triu_indices(Delta.shape[1], 1)
    out = []
    for d in Delta:
        D = (d[:, None] - d[None, :])[iu]; out.append(D[np.isfinite(D)])
    return out

def single_participant_D(A, pairs):
    """D of each single participant (all pairs · participants · ROI pairs) in one vector."""
    iu = np.triu_indices(27, 1); out = []
    for p in pairs:
        d = A[p[0]] - A[p[1]]
        for row in d:
            D = (row[:, None] - row[None, :])[iu]; out.append(D[np.isfinite(D)])
    return np.concatenate(out) if out else np.array([])

def run(A, pairs, beta, rng, nsub, nboot=4000, nperm=20000, nperm_k=2000, nboot_k=1000, S_wong=None, level=None, full=True):
    """pairs = [(long, short, dTE, n_common)] ; A[acq] = (nsub, 27). Returns a dict."""
    dTE = np.array([p[2] for p in pairs], float)
    w1 = np.ones(nsub)
    Delta = deltas(A, pairs, w1)
    b = C.slope_b(Delta, dTE, beta)
    res = dict(n_pairs=len(pairs), b=b, b_pairs_check=C.slope_b_pairs(Delta, dTE, beta))
    res["rho_spearman_mean"] = C.spearman_mean(Delta, beta)
    res["kendall_pooled"] = C.kendall_pooled(Delta, dTE, beta)
    if not full:
        return res
    bp = C.perm_betas(beta, nperm, rng)
    nb = C.perm_slopes(Delta, dTE, bp)
    res["perm_p_b_onesided"] = C.pvalue_upper(b, nb); res["perm_p_b_twosided"] = C.pvalue_two(b, nb)
    res["perm_null_b_sd"] = float(np.nanstd(nb)); res["perm_null_b_q"] = [float(np.percentile(nb, 2.5)), float(np.percentile(nb, 97.5))]
    ns = C.perm_spearman(Delta, bp)
    res["perm_p_spearman_onesided"] = C.pvalue_upper(res["rho_spearman_mean"], ns)
    # Kendall: 2000 permutations
    kn = []
    for i in range(nperm_k):
        kn.append(C.kendall_pooled(Delta, dTE, bp[i]))
    res["perm_p_kendall_onesided"] = C.pvalue_upper(res["kendall_pooled"], kn)
    # participant bootstrap
    bs = []; sp = []; ke = []; kept = []
    for i in range(nboot):
        w = np.bincount(rng.integers(0, nsub, nsub), minlength=nsub).astype(float)
        keep = [j for j, p in enumerate(pairs) if n_distinct_common(A, p, w) >= 3]
        kept.append(len(keep))
        if not keep:
            bs.append(np.nan); sp.append(np.nan); ke.append(np.nan); continue
        pp = [pairs[j] for j in keep]
        Db = deltas(A, pp, w); tb = dTE[keep]
        bs.append(C.slope_b(Db, tb, beta)); sp.append(C.spearman_mean(Db, beta))
        if i < nboot_k:
            ke.append(C.kendall_pooled(Db, tb, beta))
    res["boot_b_ci95"] = C.pct_ci(bs); res["boot_b_sd"] = float(np.nanstd(bs)); res["boot_n_nan"] = int(np.isnan(bs).sum())
    res["boot_mean_pairs_kept"] = float(np.mean(kept))
    res["boot_spearman_ci95"] = C.pct_ci(sp); res["boot_kendall_ci95"] = C.pct_ci(ke)
    # joint bootstrap (also resamples the multi-TE participants)
    if S_wong is not None:
        bj = []
        for i in range(min(nboot, 2000)):
            w = np.bincount(rng.integers(0, nsub, nsub), minlength=nsub).astype(float)
            keep = [j for j, p in enumerate(pairs) if n_distinct_common(A, p, w) >= 3]
            if not keep:
                bj.append(np.nan); continue
            bstar = np.nanmean(S_wong[rng.integers(0, S_wong.shape[0], S_wong.shape[0])], 0)
            bj.append(C.slope_b(deltas(A, [pairs[j] for j in keep], w), dTE[keep], bstar))
        res["joint_boot_b_ci95"] = C.pct_ci(bj)
    # level control (E3)
    if level is not None:
        res["level_controlled"] = level_controlled(Delta, dTE, beta, level, bp)
    return res

def level_controlled(Delta, dTE, beta, level, bp):
    """Regress D on the two terms ΔTE·β and ΔTE·ℓ (through the origin, unit-centered, n_k-weighted). Permutation p of the β coefficient."""
    def coef(bvec_mat):
        out = []
        for bv in bvec_mat:
            S11 = S12 = S22 = S1y = S2y = 0.0
            for d, t in zip(Delta, dTE):
                m = np.isfinite(d) & np.isfinite(bv) & np.isfinite(level)
                n = m.sum()
                if n < 4: continue
                dc = d[m] - d[m].mean(); x1 = bv[m] - bv[m].mean(); x2 = level[m] - level[m].mean()
                S11 += n * t * t * (x1 @ x1); S12 += n * t * t * (x1 @ x2); S22 += n * t * t * (x2 @ x2)
                S1y += n * t * (x1 @ dc); S2y += n * t * (x2 @ dc)
            det = S11 * S22 - S12 ** 2
            out.append((S1y * S22 - S2y * S12) / det if det > 0 else np.nan)
        return np.array(out)
    b1 = float(coef([beta])[0]); nul = coef(bp[:1000])
    return dict(b_beta=b1, perm_p_onesided=C.pvalue_upper(b1, nul))

def te_label_perm(Delta, te_vec, pairs, beta):
    """E4: distribution of b over all 8! reassignments of the TEs of the 8 acquisitions. The (long · short) order of each pair and Δ are fixed; dTE is signed."""
    n, sxy, sxx = sxy_sxx(Delta, beta)
    acqs = list(C.ACQS); out = []
    idx_l = np.array([acqs.index(p[0]) for p in pairs]); idx_s = np.array([acqs.index(p[1]) for p in pairs])
    te0 = np.array([te_vec[a] for a in acqs])
    obs = b_from(n, sxy, sxx, te0[idx_l] - te0[idx_s])
    for perm in itertools.permutations(range(len(acqs))):
        te = te0[list(perm)]
        out.append(b_from(n, sxy, sxx, te[idx_l] - te[idx_s]))
    return obs, np.array(out)
