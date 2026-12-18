"""Values that v31 adds, copied or derived from named fields of their runs (no new model computation).   python -I -B derive_v31.py
Writes ms/derived_v31.json (every value with the sha256 of each input) and ms/ledger_additions_v31.csv (IDs N-1650 to N-1682, source
ms/derived_v31.json). Inputs: adni_results/results.md (T1, T4, T5), adni_results/replication_rep19fm.md and
adni_results/replication_rep19_2026-12-04.md (pooled contrast tables), nawm_age/out/results.json, the cells of the multi-site design
simulation (public_repo_v17m/decomp/results/design_sim/cells, balanced sites, V 0, H0), the second-TE fitter study
(rev_v17q/sim/out/stage2/B_S1e_v10_snr{10,20}_te70.json, spacing 40 ms) and the lesion prediction computed on 2026-11-28, before the
ADNI values (rev_v17q/lesion_pred/prediction.json); the center-bootstrap intervals of the H1 contrast come from
adni_results/posthoc_checks.md (plan 18-5, group-level)."""
import csv, glob, hashlib, io, json, os, re, sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
X15 = os.path.dirname(ROOT)
P = lambda *a: os.path.join(ROOT, *a)
CELLS = os.path.normpath(os.path.join(X15, '..', '..', '..', 'public_repo_v17m', 'decomp', 'results', 'design_sim', 'cells'))
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
rd = lambda p: open(p, encoding='utf-8').read()


def one(pat, text, what):
    m = re.findall(pat, text, re.M)
    if len(m) != 1:
        raise SystemExit(f'STOP: {what}: {len(m)} matches')
    return m[0]


def contrasts(path):
    out = {}
    for c, n, mean in re.findall(r'^\| (main|core|deep|pv) \| (\d+) \| \d+ \| Delta \(logit NDI\) \| (-?[\d.]+) \[', rd(path), re.M):
        out[c] = (int(n), float(mean))
    if sorted(out) != ['core', 'deep', 'main', 'pv']:
        raise SystemExit(f'STOP: contrasts of {path}: {sorted(out)}')
    return out


def main():
    inp = {}
    R = P('adni_results', 'results.md'); t = rd(R); inp['results.md'] = sha(R)
    g1 = int(one(r'^\| G1 \| 71 \| (\d+) \| yes \|$', t, 'T1 G1')); g2 = int(one(r'^\| G2 \| 71 \| (\d+) \| yes \|$', t, 'T1 G2'))
    n1 = int(one(r'^\| G1 \| NAWM \| (\d+) \|', t, 'T5 G1 NAWM n')); n2 = int(one(r'^\| G2 \| NAWM \| (\d+) \|', t, 'T5 G2 NAWM n'))
    dx = {}                                                  # T4: participants after E1-E8 by diagnosis, per analyzed model
    for g, nn in (('G1', n1), ('G2', n2)):
        blk = one(r'^Group ' + g + r': WMH volume \(ml\) by diagnosis\n\n((?:\|[^\n]*\n)+)', t, f'T4 {g} table')
        d = {k: int(one(r'^\| ' + k + r' \| (\d+) \|', blk, f'T4 {g} {k}')) for k in ('CN', 'MCI', 'Dementia')}
        d['none'] = nn - sum(d.values())
        if d['none'] < 5:
            raise SystemExit(f'STOP: {g} participants without a diagnosis {d["none"]} is a small cell')
        dx[g] = d
    dx2 = {k: dx['G1'][k] + dx['G2'][k] for k in ('CN', 'MCI', 'Dementia', 'none')}
    if sum(dx2.values()) != n1 + n2:
        raise SystemExit('STOP: diagnosis counts do not add up to the NAWM n')
    FM = P('adni_results', 'replication_rep19fm.md'); UC = P('adni_results', 'replication_rep19_2026-12-04.md')
    inp['replication_rep19fm.md'] = sha(FM); inp['replication_rep19_2026-12-04.md'] = sha(UC)
    fm, uc = contrasts(FM), contrasts(UC)
    larger = {c: uc[c][1] - fm[c][1] for c in fm}            # how much larger (more negative) with field-map correction
    orig = {}                                                # original sample, per model: H1 (T10) and S4 / S5 sensitivity rows (T8)
    t10 = {g: float(one(r'^\| ' + g + r' \| 71\.0 \| \d+ \| [\d.]+ \| [\d.]+ \| (-?[\d.]+) \|', t, f'T10 {g}')) for g in ('G1', 'G2')}
    t8 = t[t.index('## T8.'):t.index('## T9.')]
    blk1, blk2 = t8[:t8.index('Group G2')], t8[t8.index('Group G2'):]
    for c, row in (('core', 'S4'), ('pv', 'S5 periventricular'), ('deep', 'S5 deep')):
        orig[c] = [float(one(r'^\| ' + row + r' \| H1 \| (-?[\d.]+) \|', blk, f'T8 {row} H1')) for blk in (blk1, blk2)]
    orig['main'] = [t10['G1'], t10['G2']]
    fm_smaller = {c: [1 - fm[c][1] / o for o in orig[c]] for c in orig}   # share by which the field-map deficit is smaller
    PH = P('adni_results', 'posthoc_checks.md'); ph = rd(PH); inp['posthoc_checks.md'] = sha(PH)
    cboot = {}                                               # H1 contrast, 95 % center-bootstrap interval, per analyzed model
    for g, a, b in (('G1', '## Group G1', '## Group G2'), ('G2', '## Group G2', '## Over the scanner groups')):
        blk = ph[ph.index(a):ph.index(b)]
        n, k, mean, lo, hi = one(r'^\| main \| (\d+) \| (\d+) \| Delta \(logit NDI\) \| (-?[\d.]+) \| \[(-?[\d.]+), (-?[\d.]+)\] \|', blk,
                                 f'posthoc {g} main Delta')
        if abs(float(mean) - t10[g]) > 1e-3 or not float(lo) < float(mean) < float(hi):
            raise SystemExit(f'STOP: posthoc {g} main row is not the H1 contrast of T10')
        cboot[g] = [float(lo), float(hi)]
    S2D = os.path.join(X15, 'rev_v17q', 'sim', 'out', 'stage2')
    st = {}
    for snr in (10, 20):
        q = os.path.join(S2D, f'B_S1e_v10_snr{snr}_te70.json'); m = json.load(open(q))['metrics']
        inp['rev_v17q/sim/out/stage2/' + os.path.basename(q)] = sha(q)
        st[snr] = {'se_ratio': m['X40']['mean_se'] / m['M2_firstTE']['mean_se'], 'power': m['X40']['reject'],
                   'width': m['X40']['mean_width']}
    PR = os.path.join(X15, 'rev_v17q', 'lesion_pred', 'prediction.json'); inp['rev_v17q/lesion_pred/prediction.json'] = sha(PR)
    refA_mc = json.load(open(PR))['mc_dlogit_[2.5,50,97.5]']['71']['L20_vs_own_mean']
    NA = P('nawm_age', 'out', 'results.json'); na = json.load(open(NA)); inp['nawm_age/out/results.json'] = sha(NA)
    if na['controls_failed']:
        raise SystemExit('STOP: nawm_age controls failed')
    pl = na['Q1']
    cells, bias = {}, {}
    for p in sorted(glob.glob(os.path.join(CELLS, 'cell_*.json'))):
        d = json.load(open(p)); c = d['cell']
        if float(c['V']) == 0.0 and c['H'] == 'H0' and c['N'] == 'bal':
            cells[f"{c['D']} {c['S']}"] = os.path.basename(p)
            bias[f"{c['D']} {c['S']}"] = {k: d['metrics'][k]['bias'] for k in ('M1', 'M1c', 'M2')}
            inp['design_sim/cells/' + os.path.basename(p)] = sha(p)
    if len(bias) != 24:
        raise SystemExit(f'STOP: {len(bias)} design cells, not 24')
    dmax = max(abs(bias[k][m] - bias[k]['M1']) for k in ('D1 S2e', 'D1 S2b') for m in ('M1c', 'M2'))
    if not (isinstance(g1, int) and isinstance(g2, int)):
        raise SystemExit('STOP: model counts are not integers')
    v = {
        'adni_two_models_entered': g1 + g2, 'adni_two_models_after_exclusions': n1 + n2,
        'adni_two_models_dx': dx2, 'adni_two_models_dx_by_model': dx,
        'fm_original': orig, 'fm_smaller_share': fm_smaller,
        'fm_smaller_min': min(min(x) for x in fm_smaller.values()), 'fm_smaller_max': max(max(x) for x in fm_smaller.values()),
        'second_te_snr10': st[10], 'second_te_snr20': st[20], 'refA_mean_mc_te71': refA_mc, 'h1_center_bootstrap': cboot,
        'fm_larger': larger, 'fm_larger_min': min(larger.values()), 'fm_larger_max': max(larger.values()), 'fm_deep_n': fm['deep'][0],
        'nawm_B_far_both': pl['both']['B_far'], 'nawm_B_far_extra': pl['extra']['B_far'],
        'nawm_B_near_both': pl['both']['B_near'], 'nawm_B_near_extra': pl['extra']['B_near'],
        'nawm_L20_extra': pl['extra']['per_lesion'][0], 'nawm_L20_both': pl['both']['per_lesion'][0],
        'xstar_extra_point': {g: 100 * na['Q2']['extra'][g]['point'] for g in na['H1']},
        'xstar_extra_low': {g: 100 * na['Q2']['extra'][g]['interval_low'] for g in na['H1']},
        'xstar_both_point': {g: 100 * na['Q2']['both'][g]['point'] for g in na['H1']},
        'xstar_both_low': {g: 100 * na['Q2']['both'][g]['interval_low'] for g in na['H1']},
        'combat_bias_max_difference_D1': dmax, 'combat_controls_bias': {k: b['M1c'] for k, b in bias.items()},
        'combat_bias': {k: b['M1'] for k, b in bias.items()}, 'cells': cells,
    }
    out = {'inputs_sha256': inp, 'values': v}
    J = P('ms', 'derived_v31.json')
    json.dump(out, open(J, 'w'), indent=1, sort_keys=True)
    h = sha(J)
    f2 = lambda x: f'{x:.2f}'.replace('-', '−')
    f3 = lambda x: f'{x:.3f}'.replace('-', '−')
    rows = [
        ('N-1650', str(v['adni_two_models_entered']), v['adni_two_models_entered'], 'adni_two_models_entered', 'pre-specified',
         'derived: results.md T1, participants of G1 + G2 (the two analyzed scanner models)'),
        ('N-1651', str(v['adni_two_models_after_exclusions']), v['adni_two_models_after_exclusions'], 'adni_two_models_after_exclusions',
         'pre-specified', 'derived: results.md T5, NAWM n of G1 + G2 (after E1-E8)'),
        ('N-1652', f"{v['fm_larger_min']:.2f}", v['fm_larger_min'], 'fm_larger_min', 'registered',
         'plan 19-6 field-map diagnostic (exploratory): smallest increase of the four lesion deficits of Table 1'),
        ('N-1653', f"{v['fm_larger_max']:.2f}", v['fm_larger_max'], 'fm_larger_max', 'registered',
         'plan 19-6 field-map diagnostic (exploratory): largest increase of the four lesion deficits of Table 1'),
        ('N-1654', str(v['fm_deep_n']), v['fm_deep_n'], 'fm_deep_n', 'registered', 'plan 19-6 field-map diagnostic: deep contrast n'),
        ('N-1655', f2(v['nawm_B_far_both']), v['nawm_B_far_both'], 'nawm_B_far_both', 'exploratory', 'nawm_age plan: NAWM T2 +9.84 % both'),
        ('N-1656', f2(v['nawm_B_far_extra']), v['nawm_B_far_extra'], 'nawm_B_far_extra', 'exploratory', 'nawm_age plan: extra only'),
        ('N-1657', f"{v['xstar_extra_point']['Prisma']:.1f}", v['xstar_extra_point']['Prisma'], 'xstar_extra_point.Prisma', 'exploratory',
         'nawm_age plan: break-even extra-neurite NAWM lengthening (%), Prisma point'),
        ('N-1658', f"{v['xstar_extra_point']['Prisma Fit']:.1f}", v['xstar_extra_point']['Prisma Fit'], 'xstar_extra_point.Prisma Fit',
         'exploratory', 'nawm_age plan: break-even (%), Prisma Fit point'),
        ('N-1659', f"{v['combat_bias_max_difference_D1']:.3f}", v['combat_bias_max_difference_D1'], 'combat_bias_max_difference_D1',
         'exploratory', 'design simulation D1 S2e, S2b: largest |bias - standard ComBat bias| of ComBat on controls and the site term'),
        ('N-1660', f2(v['nawm_L20_extra']), v['nawm_L20_extra'], 'nawm_L20_extra', 'exploratory', 'nawm_age: L20 mean lesion, extra'),
        ('N-1661', f2(v['nawm_L20_both']), v['nawm_L20_both'], 'nawm_L20_both', 'exploratory', 'nawm_age: L20 mean lesion, both'),
        ('N-1662', f2(v['nawm_B_near_extra']), v['nawm_B_near_extra'], 'nawm_B_near_extra', 'exploratory', 'nawm_age: near end, extra'),
        ('N-1663', f2(v['nawm_B_near_both']), v['nawm_B_near_both'], 'nawm_B_near_both', 'exploratory', 'nawm_age: near end, both'),
        ('N-1664', f"{v['xstar_extra_low']['Prisma']:.1f}", v['xstar_extra_low']['Prisma'], 'xstar_extra_low.Prisma', 'exploratory',
         'nawm_age: break-even (%), Prisma family-interval lower end'),
        ('N-1665', f"{v['xstar_extra_low']['Prisma Fit']:.1f}", v['xstar_extra_low']['Prisma Fit'], 'xstar_extra_low.Prisma Fit',
         'exploratory', 'nawm_age: break-even (%), Prisma Fit family-interval lower end'),
        ('N-1666', f"{v['xstar_both_point']['Prisma']:.1f}", v['xstar_both_point']['Prisma'], 'xstar_both_point.Prisma', 'exploratory',
         'nawm_age: break-even both compartments (%), Prisma point'),
        ('N-1667', f"{v['xstar_both_point']['Prisma Fit']:.1f}", v['xstar_both_point']['Prisma Fit'], 'xstar_both_point.Prisma Fit',
         'exploratory', 'nawm_age: break-even both (%), Prisma Fit point'),
        ('N-1668', f"{v['xstar_both_low']['Prisma']:.1f}", v['xstar_both_low']['Prisma'], 'xstar_both_low.Prisma', 'exploratory',
         'nawm_age: break-even both (%), Prisma interval lower end'),
        ('N-1669', f"{v['xstar_both_low']['Prisma Fit']:.1f}", v['xstar_both_low']['Prisma Fit'], 'xstar_both_low.Prisma Fit',
         'exploratory', 'nawm_age: break-even both (%), Prisma Fit interval lower end'),
        ('N-1670', str(v['adni_two_models_dx']['CN']), v['adni_two_models_dx']['CN'], 'adni_two_models_dx.CN', 'pre-specified',
         'derived: results.md T4, CN n of G1 + G2 (after E1-E8)'),
        ('N-1671', str(v['adni_two_models_dx']['none']), v['adni_two_models_dx']['none'], 'adni_two_models_dx.none', 'pre-specified',
         'derived: results.md T5 NAWM n minus T4 CN, MCI and Dementia n, G1 + G2 (no matched diagnosis, after E1-E8)'),
        ('N-1672', str(v['adni_two_models_dx']['MCI']), v['adni_two_models_dx']['MCI'], 'adni_two_models_dx.MCI', 'pre-specified',
         'derived: results.md T4, MCI n of G1 + G2 (after E1-E8)'),
        ('N-1673', str(v['adni_two_models_dx']['Dementia']), v['adni_two_models_dx']['Dementia'], 'adni_two_models_dx.Dementia',
         'pre-specified', 'derived: results.md T4, Dementia n of G1 + G2 (after E1-E8)'),
        ('N-1674', f"{v['second_te_snr10']['se_ratio']:.1f}", v['second_te_snr10']['se_ratio'], 'second_te_snr10.se_ratio', 'post hoc',
         'second TE, spacing 40 ms, first TE 70 ms, SNR 10: mean SE / mean SE of the site term at the first TE (Table S2 (g))'),
        ('N-1675', f"{v['second_te_snr20']['se_ratio']:.1f}", v['second_te_snr20']['se_ratio'], 'second_te_snr20.se_ratio', 'post hoc',
         'as N-1674 at SNR 20'),
        ('N-1676', f"{v['second_te_snr10']['power']:.2f}", v['second_te_snr10']['power'], 'second_te_snr10.power', 'post hoc',
         'second TE, spacing 40 ms, first TE 70 ms, SNR 10: rejection rate with a fraction difference of extra-neurite size'),
        ('N-1677', f"{v['second_te_snr20']['power']:.2f}", v['second_te_snr20']['power'], 'second_te_snr20.power', 'post hoc',
         'as N-1676 at SNR 20'),
        ('N-1678', f2(v['refA_mean_mc_te71'][0]), v['refA_mean_mc_te71'][0], 'refA_mean_mc_te71.0', 'post hoc',
         'lesion prediction of 2026-11-28 (before the ADNI values): reference A, mean of five elderly lesions against the adult ACR mean '
         'of the same study, means drawn with SD/sqrt(5), TE 71 ms, 2.5th percentile'),
        ('N-1679', f3(v['h1_center_bootstrap']['G1'][0]), v['h1_center_bootstrap']['G1'][0], 'h1_center_bootstrap.G1.0', 'post hoc',
         'posthoc_checks.md (plan 18-5): H1 contrast, Prisma Fit, 95 % center-bootstrap interval, lower end (Table S7 (f))'),
        ('N-1680', f3(v['h1_center_bootstrap']['G1'][1]), v['h1_center_bootstrap']['G1'][1], 'h1_center_bootstrap.G1.1', 'post hoc',
         'as N-1679, upper end'),
        ('N-1681', f3(v['h1_center_bootstrap']['G2'][0]), v['h1_center_bootstrap']['G2'][0], 'h1_center_bootstrap.G2.0', 'post hoc',
         'as N-1679, Prisma, lower end'),
        ('N-1682', f3(v['h1_center_bootstrap']['G2'][1]), v['h1_center_bootstrap']['G2'][1], 'h1_center_bootstrap.G2.1', 'post hoc',
         'as N-1679, Prisma, upper end'),
    ]
    buf = io.StringIO(); w = csv.writer(buf, lineterminator='\n')
    w.writerow(['ID', 'value as shown', 'raw value', 'source file', 'field path', 'sha256 of source file', 'status', 'note'])
    for i, shown, raw, key, st, note in rows:
        w.writerow([i, shown, repr(raw), 'rev_v19/ms/derived_v31.json', f'json:values.{key}', h, st, note])
    open(P('ms', 'ledger_additions_v31.csv'), 'w', encoding='utf-8').write(buf.getvalue())
    print(buf.getvalue())


if __name__ == '__main__':
    main()
