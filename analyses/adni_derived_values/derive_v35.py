"""Values that v35 adds (post hoc, exploratory; group values and literature only).   python -I -B derive_v35.py [--mutate]

1. Reference counts (Section 4.3): of the reported lesion entries of each reference, how many give a logit-NDI shift at or beyond the
   H1 deficit on both scanner models. Input: the lesion prediction computed on 2026-11-28, before the ADNI values
   (rev_v17q/lesion_pred/prediction.json, points.paper_control = reference B, points.own_L20_adult_ACR = reference A; one entry per
   reported lesion value) and adni_results/results.md T6 (H1 of G1 and G2).
2. Joint reading under the rule of Supplementary Table S7 (e) (plan section 18-5): relaxation alone, at any control setting of the prior
   (intra-neurite T2 70-95 ms, intra- to extra-neurite T2 ratio 1.0-1.8, searched to 2.4; T1 850-1100 ms), at the most favorable
   lesion values (T1 x 1.56, proton-density ratio 1.00; lesion T2 as multiples intra x 0.77, extra x 3.4, or absolute intra 63 ms,
   extra 3.4 x 52 ms, whichever reaches more easily), must reach the 95 % upper ends of Delta and of log R_in at once; for the
   contrasts against the whole normal-appearing white matter (main, core) the |mean log R_in| of the lesion-free contrast is added to
   the upper end of log R_in first. Input: adni_results/posthoc_checks.md (bootstrap upper ends, published readings D2).
   VALIDATION: the published reading of every contrast decided in both groups must be reproduced, or the script stops.
3. The same reading with the lesion intra-neurite T2 paired within one study: 71 ms in lesions against 69 ms in adults, same region
   (Lampinen et al. 2020, Table 3; lit_v20/LAMPINEN2020_T3_2026-12-08.md), multiples only (the absolute convention pairs a lesion value
   of one study with control values of others); extra-neurite T2, T1 and proton density stay at their most favorable values. Also the
   largest lesion intra-neurite factor at which all hyperintensities (main) are still reached within the prior range.
Writes ms/derived_v35.json and ms/ledger_additions_v35.csv. --mutate drops the T1 term and must break the validation (exit 1).
"""
import csv, hashlib, io, json, math, os, re, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); X15 = os.path.dirname(ROOT)
P = lambda *a: os.path.join(ROOT, *a)
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
rd = lambda p: open(p, encoding='utf-8').read()

T2IN_PRIOR, RATIO_PRIOR, RATIO_SEARCH = (70.0, 95.0), 1.8, 2.4
T1C = (850.0, 1100.0); T1F, PDR = 1.56, 1.00
MULT_IN, MULT_EN = 0.77, 3.4
ABS_IN, CON_EN = 63.0, 52.0
LES_SAME, AD_SAME = 71.0, 69.0          # Lampinen 2020 Table 3, anterior corona radiata stick T2: lesions, adults
NEG_ADDED = ('main', 'core')
MUTATE = '--mutate' in sys.argv


def one(pat, text, what):
    m = re.findall(pat, text, re.M)
    if len(m) != 1:
        raise SystemExit(f'STOP: {what}: {len(m)} matches')
    return m[0]


def groups(t):
    out = {}
    for g in ('G1', 'G2'):
        a = t.index(f'## Group {g}'); b = t.find('## Group', a + 5); blk = t[a:b if b > 0 else len(t)]
        te = float(one(r'median TE (\d+) ms', blk, f'{g} TE')); tr = float(one(r'median TR (\d+) ms', blk, f'{g} TR'))
        up, read = {}, {}
        for c in ('core_pv', 'core_deep', 'main', 'core', 'pv', 'deep', 'negctrl'):
            d = one(rf'^\| {c} \| \d+ \| \d+ \| Delta \(logit NDI\) \| (-?[\d.]+) \| \[(-?[\d.]+), (-?[\d.]+)\]', blk, f'{g} {c} Delta')
            r = one(rf'^\| {c} \| \d+ \| \d+ \| log R_in \(intra-neurite\) \| (-?[\d.]+) \| \[(-?[\d.]+), (-?[\d.]+)\]', blk, f'{g} {c} R_in')
            up[c] = dict(d_mean=float(d[0]), d_hi=float(d[2]), r_mean=float(r[0]), r_hi=float(r[2]))
        for c, rdg in re.findall(r'^\| (core_pv|core_deep|main|core|pv|deep) \| (within prior|outside prior only|not reached|undecided[^|]*) \|$', blk, re.M):
            read[c] = rdg.strip()
        out[g] = dict(TE=te, TR=tr, up=up, read=read)
    return out


def reach(TE, TR, d_hi, r_hi, mode, f_in=MULT_IN):
    """smallest control T2 ratio (with its control intra-neurite T2 and T1) at which relaxation alone reaches both upper ends, or None"""
    sat = lambda t1: 1 - np.exp(-TR / t1)
    tin = np.linspace(T2IN_PRIOR[0], T2IN_PRIOR[1], 251)[:, None]
    ratio = np.linspace(1.0, RATIO_SEARCH, 1401)[None, :]
    ten = tin / ratio
    if mode == 'mult':
        tin_l, ten_l = f_in * tin, MULT_EN * ten
    else:
        tin_l, ten_l = np.full_like(tin, ABS_IN), np.full_like(ten, MULT_EN * CON_EN)
    d = TE * ((1 / ten_l - 1 / tin_l) - (1 / ten - 1 / tin))
    best = None
    for t1c in T1C:
        lnc = 0.0 if MUTATE else float(np.log(PDR * sat(T1F * t1c) / sat(t1c)))
        lr = lnc - TE * (1 / tin_l - 1 / tin)
        ok = (d <= d_hi) & (lr <= r_hi)
        if ok.any():
            i, j = np.unravel_index(np.argmin(np.where(ok, ratio, np.inf)), ok.shape)
            cand = (float(ratio[0, j]), float(tin[i, 0]), t1c)
            if best is None or cand[0] < best[0]:
                best = cand
    return best


def label(best):
    if best is None:
        return 'not reached'
    return 'within prior' if best[0] <= RATIO_PRIOR + 1e-9 else 'outside prior only'


def reading(G, c, mult_only=False, f_in=MULT_IN):
    u = G['up'][c]; r_hi = u['r_hi'] + (abs(G['up']['negctrl']['r_mean']) if c in NEG_ADDED else 0.0)
    a = reach(G['TE'], G['TR'], u['d_hi'], r_hi, 'mult', f_in)
    if mult_only:
        return label(a), a
    b = reach(G['TE'], G['TR'], u['d_hi'], r_hi, 'abs')
    order = {'within prior': 0, 'outside prior only': 1, 'not reached': 2}
    return min(((label(a), a), (label(b), b)), key=lambda x: order[x[0]])


def main():
    inp = {}
    PR = os.path.join(X15, 'rev_v17q', 'lesion_pred', 'prediction.json'); inp['rev_v17q/lesion_pred/prediction.json'] = sha(PR)
    pts = json.load(open(PR))['points']
    R = P('adni_results', 'results.md'); t = rd(R); inp['rev_v19/adni_results/results.md'] = sha(R)
    t6 = t[t.index('## T6.'):t.index('## T7.')]
    h1 = {}
    for g, a, b in (('G1', 'Group G1', 'Group G2'), ('G2', 'Group G2', None)):
        blk = t6[t6.index(a):t6.index(b)] if b else t6[t6.index(a):]
        h1[g] = float(one(r'^\| H1 \| (-?[\d.]+) \| 97\.5 % \|', blk, f'T6 {g} H1'))
    counts = {}
    for nm, key in (('A', 'own_L20_adult_ACR'), ('B', 'paper_control')):
        sh = {k: v['dlogit'] for k, v in pts[key].items()}
        counts[nm] = dict(entries=len(sh), reach_both=sum(all(s <= h1[g] for g in h1) for s in sh.values()),
                          reach_any=sum(any(s <= h1[g] for g in h1) for s in sh.values()), shifts=sh)
    if counts['A']['entries'] != counts['B']['entries']:
        raise SystemExit('STOP: references A and B do not have the same lesion entries')
    if counts['B']['reach_both'] != counts['B']['reach_any'] or counts['A']['reach_any'] != 0:
        raise SystemExit(f'STOP: counts differ between models or reference A reaches the deficit: {counts}')
    PC = P('adni_results', 'posthoc_checks.md'); inp['rev_v19/adni_results/posthoc_checks.md'] = sha(PC)
    Gs = groups(rd(PC))
    # 2. validation against the published readings
    val, bad = {}, []
    for g, G in Gs.items():
        for c, pub in G['read'].items():
            got, best = reading(G, c)
            val[f'{g} {c}'] = dict(published=pub, reproduced=got, best=best)
            if not pub.startswith('undecided') and got != pub:
                bad.append(f'{g} {c}: published {pub}, reproduced {got}')
    if bad:
        print('VALIDATION FAILED:', *bad, sep='\n  ')
        sys.exit(1)
    if MUTATE:
        print('MUTATION NOT CAUGHT: the published readings were reproduced without the T1 term'); sys.exit(2)
    # 3. within-study pairing
    f_same = LES_SAME / AD_SAME
    same = {f'{g} {c}': reading(G, c, mult_only=True, f_in=f_same)[0] for g, G in Gs.items() for c in G['read']}
    fmax = {}
    for g, G in Gs.items():
        lo, hi = 0.5, 1.2
        if label(reading(G, 'main', True, lo)[1]) != 'within prior':
            raise SystemExit(f'STOP: {g} main not reached even at x {lo}')
        for _ in range(40):
            mid = (lo + hi) / 2
            if reading(G, 'main', True, mid)[0] == 'within prior':
                lo = mid
            else:
                hi = mid
        fmax[g] = lo
    v = dict(h1=h1, counts={k: {kk: vv for kk, vv in c.items()} for k, c in counts.items()}, validation=val,
             f_same=f_same, within_study_readings=same, fmax_main=fmax, fmax_main_min=min(fmax.values()),
             n_reached_within_study=sum(r != 'not reached' for r in same.values()))
    J = P('ms', 'derived_v35.json')
    json.dump({'inputs_sha256': inp, 'values': v}, open(J, 'w'), indent=1, sort_keys=True, default=str)
    h = sha(J)
    L = P('lit_v20', 'LAMPINEN2020_T3_2026-12-08.md'); hl = sha(L)
    rows = [
        ('N-1686', str(counts['B']['reach_both']), counts['B']['reach_both'], 'rev_v19/ms/derived_v35.json', 'json:values.counts.B.reach_both', h,
         'post hoc', 'reported lesion entries of reference B whose logit-NDI shift reaches the H1 deficit on both models'),
        ('N-1687', str(counts['B']['entries']), counts['B']['entries'], 'rev_v19/ms/derived_v35.json', 'json:values.counts.B.entries', h,
         'post hoc', 'reported lesion entries per reference (five lesion ROIs of Lampinen 2019 Table 4 and the lesion mean of Lampinen 2020 Table 3, 71/149 ms; the two cohorts overlap)'),
        ('N-1689', '71', LES_SAME, 'rev_v19/lit_v20/LAMPINEN2020_T3_2026-12-08.md', 'md:Anterior corona radiata, Le | T_2;S', hl,
         'literature', 'Lampinen et al. 2020 Table 3: lesion stick T2, anterior corona radiata, mean of five elderly subjects (ms)'),
        ('N-1690', '69', AD_SAME, 'rev_v19/lit_v20/LAMPINEN2020_T3_2026-12-08.md', 'md:Anterior corona radiata, Ad | T_2;S', hl,
         'literature', 'Lampinen et al. 2020 Table 3: adult stick T2, anterior corona radiata, mean of five adults (ms)'),
        ('N-1691', f'{math.floor(100 * min(fmax.values())) / 100:.2f}', min(fmax.values()), 'rev_v19/ms/derived_v35.json',
         'json:values.fmax_main_min', h, 'post hoc',
         'largest lesion intra-neurite T2 factor (x control) at which relaxation alone still reaches both equations for all hyperintensities '
         'within the prior range, smaller of the two models, rounded down'),
    ]
    buf = io.StringIO(); w = csv.writer(buf, lineterminator='\n')
    w.writerow(['ID', 'value as shown', 'raw value', 'source file', 'field path', 'sha256 of source file', 'status', 'note'])
    for r in rows:
        w.writerow(r)
    open(P('ms', 'ledger_additions_v35.csv'), 'w', encoding='utf-8').write(buf.getvalue())
    print(f'counts: A {counts["A"]["reach_both"]} of {counts["A"]["entries"]}; B {counts["B"]["reach_both"]} of {counts["B"]["entries"]}')
    print('validation: ' + '; '.join(f'{k} {x["reproduced"]}' + (f' (ratio {x["best"][0]:.2f})' if x['best'] else '') for k, x in val.items()))
    print(f'within-study factor {f_same:.3f}: ' + '; '.join(f'{k} {r}' for k, r in same.items()))
    print('largest factor reaching main within prior: ' + ', '.join(f'{g} {f:.4f}' for g, f in fmax.items()))
    print(f'wrote ms/derived_v35.json ({h[:12]}) and ms/ledger_additions_v35.csv ({len(rows)} rows)')


if __name__ == '__main__':
    main()
