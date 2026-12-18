"""v61 new values (2026-12-16), after revision v60 (author decision 12-16). Writes ms/derived_v61.json. Run with the reference environment (numpy, scipy):
    unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 nice -n 15 <dmri_cov>/envs/reference/.venv/bin/python -I -B tools/derive_v61.py
Values:
 ms_*      multiple sclerosis (Table S4 rows C and W): signal model of Supplementary Section S7.1 (true NDI 0.46, control T2
           82.5/52 ms, single-exponential bulk fits over TE 10-100, 10-120, 70-100 ms, 10 ms steps). On the line
           R2,en' - R2,in' = R2,en - R2,in + d/TE, the allocation at which bulk T2 is unchanged (bisection), per fit.
           Control: the extra-neurite-only rows must reproduce Table S4 (7.6 %, 2.6-3.4 %; 10.6 %, 3.6-4.7 %), else exit 1.
 pv_*      partial-volume factor of the original plan, read from adni_results/results.md (band, factor range, reference-B
           value) against H1 (T6 G1/G2).
 margin    1 / the largest fitted-to-model ratio of the calibration (e2_results.json, manuscript.s2_7_opening.Q-d[1]).
 power_*   two-TE design (fitresp B2, 72/102 ms, primary combination sigma_tot 0.25, q 0.5): noncentral-t power of the
           fraction-only intercept tested against the fitted relaxation-only intercept, with b2.power_t's formula.
 ratio_g2  exp(G2 main log R_t,pred) of adni_results/posthoc_b0.md (as N-1495 for G1)."""
import hashlib, json, math, os, re, sys
import numpy as np
from scipy import stats
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(HERE)
P = lambda *a: os.path.join(R, *a)
rd = lambda p: open(p, encoding='utf-8').read()
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
SRC = {'results': P('adni_results', 'results.md'), 'posthoc_b0': P('adni_results', 'posthoc_b0.md'),
       'e2': P('calib_2026-12-11', 'out', 'e2_results.json'), 'b2': P('fitresp_2026-12-15', 'out', 'B2_results.json')}
lg = lambda p: math.log(p / (1 - p))
NU, TIN, TEN = 0.46, 82.5, 52.0
GRIDS = {'10-100': np.arange(10, 101, 10.0), '10-120': np.arange(10, 121, 10.0), '70-100': np.arange(70, 101, 10.0)}
ROWS = {'C': (0.60, 0.57, 91.0), 'W': (0.58, 0.54, 88.0)}          # Table S4: control NDI, patient NDI, TE (ms)


def bulk(tin, ten, g):
    s = NU * np.exp(-g / tin) + (1 - NU) * np.exp(-g / ten)
    return -1.0 / np.polyfit(g, np.log(s), 1)[0]


def ms_values():
    out, ctrl = {}, {}
    for row, (c, p, te) in ROWS.items():
        xi = (lg(p) - lg(c)) / te                                   # per ms; R2,en - R2,in changes by xi
        ten_x = 1 / (1 / TEN + xi)
        ctrl[row] = {'ext_pct': 100 * (ten_x / TEN - 1),
                     'bulk_pct': [100 * (bulk(TIN, ten_x, g) / bulk(TIN, TEN, g) - 1) for g in GRIDS.values()]}
        intra, extra = [], []
        for g in GRIDS.values():
            b0 = bulk(TIN, TEN, g)
            f = lambda a: bulk(1 / (1 / TIN + a), 1 / (1 / TEN + xi + a), g) - b0   # a = rise in R2,in (per ms)
            lo, hi = 0.0, abs(xi)
            if not (f(lo) > 0 > f(hi)):
                raise SystemExit(f'ms {row}: no sign change on [0, |xi|]')
            for _ in range(200):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
            a = (lo + hi) / 2
            intra.append(100 * (1 - (1 / (1 / TIN + a)) / TIN))
            extra.append(100 * ((1 / (1 / TEN + xi + a)) / TEN - 1))
        out[row] = {'intra_short_pct': intra, 'extra_long_pct': extra}
    # failure control: the extra-only rows must reproduce Table S4 as printed
    want = {'C': (7.6, 2.6, 3.4), 'W': (10.6, 3.6, 4.7)}
    for row, (e, blo, bhi) in want.items():
        got = ctrl[row]
        if (round(got['ext_pct'], 1), round(min(got['bulk_pct']), 1), round(max(got['bulk_pct']), 1)) != (e, blo, bhi):
            raise SystemExit(f'control failed: row {row} gives {got}, Table S4 prints {e} ({blo}-{bhi})')
    return out, ctrl


def pv_values():
    t = rd(SRC['results'])
    rows =re.findall(r'(?m)^\| H1 \| (-?[0-9.]+) \| 97\.5 % \|', t)
    if len(rows) != 2:
        raise SystemExit('results.md: expected two H1 rows')
    h1 = {'G1': float(rows[0]), 'G2': float(rows[1])}
    m = re.search(r'Group G1, exploratory band .*? is \[(-?[0-9.]+), (-?[0-9.]+)\] \(pure lesions (-?[0-9.]+) to (-?[0-9.]+), '
                  r'times a partial-volume factor of ([0-9.]+) to ([0-9.]+) .*?more extreme reference value (-?[0-9.]+)\.', t)
    if not m:
        raise SystemExit('results.md: band line not found')
    band_hi, band_lo, pure_hi, pure_lo, f_lo, f_hi, ref_b = map(float, m.groups())
    if abs(band_lo - round(pure_lo * f_lo, 4)) > 1e-4 or abs(band_hi - pure_hi) > 1e-9:
        raise SystemExit('results.md: band is not (pure largest, factor_lo x pure smallest)')
    return {'h1': h1, 'band': [band_hi, band_lo], 'pure': [pure_hi, pure_lo], 'factor': [f_lo, f_hi], 'ref_b': ref_b,
            'lower_planned_pct': {g: 100 * band_lo / v for g, v in h1.items()},
            'lower_pure_pct': {g: 100 * pure_lo / v for g, v in h1.items()},
            'factor_threshold_b': {g: v / ref_b for g, v in h1.items()}}


def margin_value():
    d = json.load(open(SRC['e2'], encoding='utf-8'))
    q = d['manuscript']['s2_7_opening']['Q-d']
    return {'ratio_max': q[1], 'margin': 1 / q[1]}


def power_values():
    d = json.load(open(SRC['b2'], encoding='utf-8'))
    fr = d['analytic']['fitted_R']
    h1, h0 = fr['H1']['72_102'], fr['H0-P7']['72_102']
    key = 'sigma_tot=0.25|q=0.5|tau_g_mult=0.0|r_e=0.0'
    sd = h1['combos'][key]['sd_intercept']
    if h1['combos'][key]['n80_intercept_exact'] != 8:
        raise SystemExit('B2: primary combination does not give n80 = 8 against zero')

    def power_t(mean, n):                                         # fitresp code/B/b2.py power_t, alpha 0.05
        df = n - 1; tc = stats.t.ppf(0.975, df); ncp = mean / (sd / math.sqrt(n))
        return float(stats.nct.sf(tc, df, ncp) + stats.nct.cdf(-tc, df, ncp))
    diff = h1['mean_intercept'] - h0['mean_intercept']
    n80 = next(n for n in range(2, 1000) if power_t(diff, n) >= 0.80)
    return {'mean_fraction_only': h1['mean_intercept'], 'mean_relaxation_only': h0['mean_intercept'], 'sd_intercept': sd,
            'power_at_8_vs_ref': power_t(diff, 8), 'n80_vs_ref': n80, 'power_at_8_vs_zero': power_t(h1['mean_intercept'], 8)}


def ratio_g2():
    t = rd(SRC['posthoc_b0'])
    rows = re.findall(r'(?m)^\| main \| \d+ \| \d+ \| log R_t,pred \(relaxation only\) \| (-?[0-9.]+) \|', t)
    if len(rows) != 2:
        raise SystemExit('posthoc_b0.md: expected two main log R_t,pred rows')
    return {'G1': math.exp(float(rows[0])), 'G2': math.exp(float(rows[1]))}


if __name__ == '__main__':
    ms, ctrl = ms_values()
    out = {'inputs': {k: {'path': os.path.relpath(v, os.path.dirname(os.path.dirname(R))), 'sha256': sha(v)} for k, v in SRC.items()},
           'ms': ms, 'ms_control': ctrl,
           'ms_c_intra_lo': min(ms['C']['intra_short_pct']), 'ms_c_intra_hi': max(ms['C']['intra_short_pct']),
           'ms_c_extra_lo': min(ms['C']['extra_long_pct']), 'ms_c_extra_hi': max(ms['C']['extra_long_pct']),
           'ms_w_intra_lo': min(ms['W']['intra_short_pct']), 'ms_w_intra_hi': max(ms['W']['intra_short_pct']),
           'ms_w_extra_lo': min(ms['W']['extra_long_pct']), 'ms_w_extra_hi': max(ms['W']['extra_long_pct']),
           'pv': pv_values(), 'margin': margin_value(), 'power': power_values(), 'ratio': ratio_g2()}
    if abs(out['ratio']['G1'] - 1.9088481551237584) > 1e-3:
        raise SystemExit('posthoc_b0.md: G1 ratio does not match N-1495')
    if abs(out['pv']['h1']['G1'] + 1.124) > 1e-9 or abs(out['pv']['h1']['G2'] + 1.1349) > 1e-9:
        raise SystemExit('results.md: H1 does not match N-1335 / N-1362')
    dst = P('ms', 'derived_v61.json')
    if '--dry' in sys.argv:
        print(json.dumps({k: v for k, v in out.items() if k != 'inputs'}, indent=1)[:3000])
    else:
        json.dump(out, open(dst, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
        print('written', dst, sha(dst))
