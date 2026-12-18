"""Values that v32 adds: the share of the hyperintensity deficit that reported lesion relaxation alone produces (Section 4.3).
python -I -B derive_v32.py
Share = (logit-NDI shift from reported lesion T2, Section 4.1) / (H1 estimate, Table 1), both at TE 71 ms; no new model computation.
Inputs: the lesion prediction computed on 2026-11-28, before the ADNI values (rev_v17q/lesion_pred/prediction.json, fields
envelope.own_L20_adult_ACR.{min,max} = reference A, envelope.paper_control.{min,max} = reference B; the ledger rows N-1194, N-1195,
N-1198, N-1199 show these fields) and adni_results/results.md T6 (H1 estimate of G1 = Prisma Fit and G2 = Prisma; ledger N-1335, N-1362).
Writes ms/derived_v32.json and ms/ledger_additions_v32.csv (IDs N-1683 to N-1685, source ms/derived_v32.json).
Stops if the text's wording would not hold: reference B must reach beyond the whole deficit on one model («more than all of it») and
reference A must stay below it on both («31-77 %»)."""
import csv, hashlib, io, json, os, re, sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); X15 = os.path.dirname(ROOT)
P = lambda *a: os.path.join(ROOT, *a)
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
rd = lambda p: open(p, encoding='utf-8').read()


def one(pat, text, what):
    m = re.findall(pat, text, re.M)
    if len(m) != 1:
        raise SystemExit(f'STOP: {what}: {len(m)} matches')
    return m[0]


def main():
    inp = {}
    PR = os.path.join(X15, 'rev_v17q', 'lesion_pred', 'prediction.json'); inp['rev_v17q/lesion_pred/prediction.json'] = sha(PR)
    env = json.load(open(PR))['envelope']
    A = (env['own_L20_adult_ACR']['max'], env['own_L20_adult_ACR']['min'])     # (smallest, largest) shift, reference A
    B = (env['paper_control']['max'], env['paper_control']['min'])             # reference B
    R = P('adni_results', 'results.md'); t = rd(R); inp['results.md'] = sha(R)
    t6 = t[t.index('## T6.'):t.index('## T7.')]
    h1 = {}
    for g, a, b in (('G1', 'Group G1', 'Group G2'), ('G2', 'Group G2', None)):
        blk = t6[t6.index(a):t6.index(b)] if b else t6[t6.index(a):]
        h1[g] = float(one(r'^\| H1 \| (-?[\d.]+) \| 97\.5 % \|', blk, f'T6 {g} H1'))
    for g in h1:
        if not h1[g] < 0:
            raise SystemExit(f'STOP: H1 of {g} is not a deficit')
    for nm, ref in (('A', A), ('B', B)):
        if not (ref[1] < ref[0] < 0):
            raise SystemExit(f'STOP: reference {nm} envelope is not two negative shifts, smallest first')
    share = {f'{nm}_{g}': [ref[0] / h1[g], ref[1] / h1[g]] for nm, ref in (('A', A), ('B', B)) for g in h1}
    a_min = min(share['A_G1'][0], share['A_G2'][0]); a_max = max(share['A_G1'][1], share['A_G2'][1])
    b_min = min(share['B_G1'][0], share['B_G2'][0]); b_max = max(share['B_G1'][1], share['B_G2'][1])
    if not a_max < 1:
        raise SystemExit(f'STOP: reference A reaches the whole deficit ({a_max:.3f}); the sentence says 31-77 %')
    if not (b_min < 1 < b_max):
        raise SystemExit(f'STOP: reference B does not run from part of the deficit to more than all of it ({b_min:.3f}-{b_max:.3f})')
    v = {'h1': h1, 'refA_shifts': list(A), 'refB_shifts': list(B), 'share': share,
         'share_A_min': a_min, 'share_A_max': a_max, 'share_B_min': b_min, 'share_B_max': b_max}
    J = P('ms', 'derived_v32.json')
    json.dump({'inputs_sha256': inp, 'values': v}, open(J, 'w'), indent=1, sort_keys=True)
    h = sha(J)
    pc = lambda x: f'{100 * x:.0f}'
    rows = [
        ('N-1683', pc(a_min), 100 * a_min, 'share_A_min', 'post hoc',
         'share of the H1 deficit produced by reported lesion T2, reference A, smallest shift over both models (%)'),
        ('N-1684', pc(a_max), 100 * a_max, 'share_A_max', 'post hoc', 'as N-1683, largest shift (%)'),
        ('N-1685', pc(b_min), 100 * b_min, 'share_B_min', 'post hoc',
         'as N-1683, reference B, smallest shift (%); the largest exceeds the deficit (share_B_max > 1, checked)'),
    ]
    buf = io.StringIO(); w = csv.writer(buf, lineterminator='\n')
    w.writerow(['ID', 'value as shown', 'raw value', 'source file', 'field path', 'sha256 of source file', 'status', 'note'])
    for i, shown, raw, key, st, note in rows:
        w.writerow([i, shown, repr(raw), 'rev_v19/ms/derived_v32.json', f'json:values.{key}', h, st, note])
    open(P('ms', 'ledger_additions_v32.csv'), 'w', encoding='utf-8').write(buf.getvalue())
    print(buf.getvalue())
    print(f'share B largest {100 * b_max:.1f} % (more than all of the deficit)')


if __name__ == '__main__':
    main()
