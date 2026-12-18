"""Values that v36 adds (exploratory; group values only).   python -I -B derive_v36.py [--mutate]

The within-study reading of derive_v35 (step 3: lesion intra-neurite T2 at 71/69 of the control value, Lampinen et al. 2020 Table 3,
multiples only; extra-neurite T2, T1 and proton density at their most favorable values) applied to the registered replication
(adni_results/replication_rep19_2026-12-04.md: pooled models, 95 % center-bootstrap upper ends, |mean log R_in| of the lesion-free
contrast added for main and core) and, for the record, to the field-map diagnostic (adni_results/replication_rep19fm.md).
Uses the functions of derive_v35.py unchanged.
VALIDATION: the published replication reading J (the joint reading of the cores, prior and reported ranges) must be reproduced from the
same table, or the script stops. This validation has little power: the replication cores are reached at the corner of the prior (control
T2 ratio 1.0), so leaving out the lesion-free term, using means for upper ends or flipping the sign of log R_in all keep it; it does catch
a misread TE. The power of the readings rests on the validation of derive_v35 (every decided reading of the original sample reproduced
by the same functions). --mutate reads TE as half its value and must break the validation (exit 1); if it does not, the script exits 2
and writes nothing.
Writes ms/derived_v36.json.
"""
import hashlib, importlib.util, json, os, re, sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
P = lambda *a: os.path.join(ROOT, *a)
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
rd = lambda p: open(p, encoding='utf-8').read()
MUTATE = '--mutate' in sys.argv
_argv = sys.argv; sys.argv = [sys.argv[0]]          # derive_v35 reads --mutate from sys.argv at import
sp = importlib.util.spec_from_file_location('derive_v35', os.path.join(HERE, 'derive_v35.py'))
D35 = importlib.util.module_from_spec(sp); sp.loader.exec_module(D35)
sys.argv = _argv
CONTRASTS = ('main', 'pv', 'deep', 'core', 'core_pv', 'core_deep')


def table(path):
    t = rd(path)
    te, tr = (float(x) for x in D35.one(r'^Median TE (\d+) ms, median TR (\d+) ms\.$', t, f'{path} TE, TR'))
    up = {}
    for c in CONTRASTS + ('negctrl',):
        d = D35.one(rf'^\| {c} \| \d+ \| \d+ \| Delta \(logit NDI\) \| (-?[\d.]+) \[(-?[\d.]+), (-?[\d.]+)\] \|$', t, f'{path} {c} Delta')
        r = D35.one(rf'^\| {c} \| \d+ \| \d+ \| log R_in \| (-?[\d.]+) \[(-?[\d.]+), (-?[\d.]+)\] \|$', t, f'{path} {c} R_in')
        up[c] = dict(d_mean=float(d[0]), d_hi=float(d[2]), r_mean=float(r[0]), r_hi=float(r[2]))
    if MUTATE:
        te = te / 2
    j = re.findall(r'^\| J \| ([a-z ]+?) \| (?:yes|no) \|$', t, re.M)
    return dict(TE=te, TR=tr, up=up), (j[0] if len(j) == 1 else None)


def main():
    out, inp = {}, {}
    for name, fn in (('replication', 'replication_rep19_2026-12-04.md'), ('field_map', 'replication_rep19fm.md')):
        path = P('adni_results', fn); inp[f'rev_v19/adni_results/{fn}'] = sha(path)
        G, pub = table(path)
        got = D35.reading(G, 'core')[0]
        if name == 'replication':
            if pub is None:
                raise SystemExit('STOP: the replication table has no single published reading J')
            if got != pub:
                print(f'VALIDATION FAILED: replication J published {pub}, reproduced {got}')
                sys.exit(1)
        same = {c: D35.reading(G, c, mult_only=True, f_in=D35.LES_SAME / D35.AD_SAME)[0] for c in CONTRASTS}
        out[name] = dict(TE=G['TE'], TR=G['TR'], J_published=pub, J_reproduced=got, within_study_readings=same,
                         reached_within_study=sorted(c for c, r in same.items() if r != 'not reached'))
    if MUTATE:
        print('MUTATION NOT CAUGHT: the replication reading J was reproduced with TE read as half its value'); sys.exit(2)
    v = dict(f_same=D35.LES_SAME / D35.AD_SAME, **out)
    J = P('ms', 'derived_v36.json')
    json.dump({'inputs_sha256': inp, 'values': v}, open(J, 'w'), indent=1, sort_keys=True)
    for name in out:
        print(f"{name}: J published {out[name]['J_published']}, reproduced {out[name]['J_reproduced']}; within-study: "
              + '; '.join(f'{c} {r}' for c, r in out[name]['within_study_readings'].items()))
    print(f'wrote ms/derived_v36.json ({sha(J)[:12]})')


if __name__ == '__main__':
    main()
