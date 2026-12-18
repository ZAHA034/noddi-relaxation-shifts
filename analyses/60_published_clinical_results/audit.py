"""Build the audit table from data/rows_*.json, compute per-row values, run the exploratory analyses where eligible.
Run: PYTHONDONTWRITEBYTECODE=1 python3 -B audit.py   (numpy only; no scipy)"""
import json, glob, csv, math, sys
import numpy as np
import relax

MANUSCRIPT_REF = [  # Table 3 / S14 of the manuscript (not re-extracted here; shown for orientation only)
 ("Collorone 2020 (manuscript Table 3)", "MS", "NAWM", 91, 0.60, 0.57),
 ("Wang 2026 (manuscript Table 3)", "MS", "NAWM", 88, 0.58, 0.54),
 ("Takahashi 2026 (manuscript Table 3)", "MDD", "WM-global", 89, 0.6277, 0.6223)]

def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None

def load():
    rows = []
    for f in sorted(glob.glob('data/rows_*.json')):
        tag = f.split('_')[-1][:-5]
        for r in json.load(open(f)):
            r['disease_detail'] = r.get('disease'); r['disease'] = tag; rows.append(r)
    return rows

def build(rows):
    out = []
    for r in rows:
        c, p, te = num(r.get('ndi_ctrl')), num(r.get('ndi_pat')), num(r.get('TE_ms'))
        st = str(r.get('status', ''))
        rec = dict(study_id=r['study_id'], disease=r['disease'], tissue_class=r['tissue_class'], status=st,
                   region=str(r.get('region'))[:60], field_T=r.get('field_T'), TE_ms=te, ndi_ctrl=c, ndi_pat=p,
                   journal=r.get('journal'), access=r.get('access'), sd_type=str(r.get('sd_type'))[:40])
        medians = 'IQR' in str(r.get('sd_type')) or 'median' in str(r.get('sd_type')).lower()
        rec['flag'] = 'median_not_mean' if medians else ''
        if c and p and te and 0 < c < 1 and 0 < p < 1:
            rec.update(relax.row(c, p, te))
            # sampling variance of logit difference (delta method) where SDs and ns exist
            sc, sp, nc, npat = num(r.get('ndi_ctrl_sd')), num(r.get('ndi_pat_sd')), num(r.get('n_ctrl')), num(r.get('n_pat'))
            if sc and sp and nc and npat and not medians and 'SE' not in str(r.get('sd_type')):
                v = (sc / (c * (1 - c))) ** 2 / nc + (sp / (p * (1 - p))) ** 2 / npat
                rec['var_d'] = v
        out.append(rec)
    return out

def main_set(rec):
    return rec['status'] == 'included' and rec.get('access') == 'full text' and rec.get('d') is not None \
        and rec['flag'] == '' and str(rec.get('field_T')).startswith('3')

# ---------------- exploratory statistics (numpy only)
def rank(a):
    a = np.asarray(a, float); o = a.argsort(); r = np.empty(len(a)); r[o] = np.arange(len(a))
    for v in np.unique(a):
        m = a == v; r[m] = r[m].mean()
    return r
def spearman(x, y):
    rx, ry = rank(x), rank(y)
    return float(np.corrcoef(rx, ry)[0, 1])
def wls(te, d, w, origin=False):
    X = np.c_[np.ones_like(te), te] if not origin else te[:, None]
    W = np.diag(w); XtWX = X.T @ W @ X
    b = np.linalg.solve(XtWX, X.T @ W @ d)
    res = d - X @ b; dof = len(d) - X.shape[1]
    s2 = float(res @ W @ res) / dof if dof > 0 else float('nan')
    se = np.sqrt(np.diag(np.linalg.inv(XtWX)) * s2)
    return b, se, dof
def boot_ci(te, d, w, B=4000, seed=1):
    rng = np.random.default_rng(seed); n = len(d); s = []
    for _ in range(B):
        i = rng.integers(0, n, n)
        if np.ptp(te[i]) == 0: continue
        s.append(wls(te[i], d[i], w[i])[0][1])
    return np.percentile(s, [2.5, 97.5])
def analyse(group, label, rep):
    """group: list of records (one per distinct cohort). Requires >= 5."""
    te = np.array([g['TE_ms'] for g in group]); d = np.array([g['d'] for g in group])
    rep.append(f"### {label} (k = {len(group)} distinct cohorts) — EXPLORATORY")
    rep.append(f"required extra-neurite lengthening, %: median {np.median([g['ext_pct'] for g in group]):.1f}, range {min(g['ext_pct'] for g in group):.1f} to {max(g['ext_pct'] for g in group):.1f}")
    rep.append(f"Spearman rho(d, TE) = {spearman(te, d):.2f}")
    w = np.array([1 / g['var_d'] if g.get('var_d') else np.nan for g in group])
    if np.isfinite(w).all():
        b, se, dof = wls(te, d, w)
        rep.append(f"WLS slope of d on TE: {b[1]*1000:.3f} logit/s (per 1000 ms of TE) ± se {se[1]*1000:.3f}, dof {dof}; bootstrap CI {boot_ci(te, d, w)*1000}")
    else:
        rep.append("weighted analysis not run: SDs missing for some rows")
    if len(group) >= 4:
        loo = [spearman(np.delete(te, i), np.delete(d, i)) for i in range(len(group))]
        rep.append(f"leave-one-out Spearman range {min(loo):.2f} to {max(loo):.2f}")

def selftest():
    # known slope recovered from synthetic data; the check fails if wls is wrong
    rng = np.random.default_rng(0); te = np.linspace(60, 120, 40)
    d = -0.0015 * te + rng.normal(0, 0.01, 40)
    b, se, dof = wls(te, d, np.ones(40))
    assert abs(b[1] + 0.0015) < 5 * se[1], (b, se)
    assert abs(spearman([1, 2, 3, 4], [2, 4, 6, 8]) - 1) < 1e-12
    assert abs(spearman([1, 2, 3, 4], [8, 6, 4, 2]) + 1) < 1e-12
    b0, se0, _ = wls(te, d, np.ones(40), origin=True)
    assert b0[0] < 0

if __name__ == '__main__':
    selftest()
    recs = build(load())
    keys = ['study_id', 'disease', 'tissue_class', 'status', 'access', 'flag', 'region', 'field_T', 'TE_ms', 'ndi_ctrl', 'ndi_pat', 'd', 'd_per_TE', 'ext_pct', 'both_pct', 'var_d', 'journal', 'sd_type']
    with open('audit_table.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, keys, extrasaction='ignore'); w.writeheader()
        for r in recs:
            w.writerow({k: ('' if r.get(k) is None else (round(r[k], 4) if isinstance(r.get(k), float) else r[k])) for k in keys})
    main = [r for r in recs if main_set(r)]
    rep = ["# Exploratory output (audit.py)", f"rows loaded: {len(recs)}; main-set rows (included, full text, means, 3 T): {len(main)}"]
    # distinct cohort per disease x tissue class: median over a study's regions (rule: no cherry-picking)
    groups = {}
    for r in main:
        groups.setdefault((r['disease'], r['tissue_class']), {}).setdefault(r['study_id'], []).append(r)
    for (dis, tc), studies in sorted(groups.items()):
        pts = []
        for sid, rs in studies.items():
            pts.append(dict(study_id=sid, TE_ms=rs[0]['TE_ms'], d=float(np.median([x['d'] for x in rs])),
                            ext_pct=float(np.median([x['ext_pct'] for x in rs])),
                            var_d=(float(np.median([x['var_d'] for x in rs if x.get('var_d')])) if all(x.get('var_d') for x in rs) else None)))
        if len(pts) >= 5: analyse(pts, f"{dis} / {tc}", rep)
        else: rep.append(f"{dis} / {tc}: {len(pts)} distinct studies with full-text means ({', '.join(p['study_id'] for p in pts)}) — below the protocol threshold of 5; no analysis run")
    open('exploratory.txt', 'w').write('\n'.join(rep) + '\n'); print('\n'.join(rep))
