"""Reference B when normal-appearing white matter has a longer T2 (PLAN.md, sha256 in PLAN.sha256).
python -I -B code/nawm_age.py        writes out/results.json and out/RESULTS.md
python -I -B code/nawm_age.py --plant runs control C2 with a planted sign error and must exit non-zero."""
import hashlib, importlib.util, json, os, sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
LP = os.path.normpath(os.path.join(ROOT, '..', '..', 'rev_v17q', 'lesion_pred'))
sp = importlib.util.spec_from_file_location('lesion_pred', os.path.join(LP, 'lesion_pred.py'))
L = importlib.util.module_from_spec(sp); sp.loader.exec_module(L)

X_SVD = 0.0984                                   # ledger N-928
H1 = {'Prisma Fit': (-1.124, -1.1541, -1.0939),  # results.md T6: point, family interval low, high
      'Prisma': (-1.1349, -1.1815, -1.0883)}
TE = L.TE_MAIN
CTRL = L.PAPER_CTRL                              # (T2_in, T2_en)
LES = [(L.L20_LESION[0][0], L.L20_LESION[1][0])] + list(L.L19_LESIONS)
SIGN = -1.0 if '--plant' in sys.argv else 1.0    # planted fault for C2: the lengthening applied with the wrong sign


def nawm(x, mode):
    ti, te = CTRL
    k = 1.0 + SIGN * x
    return (ti * k, te * k) if mode == 'both' else (ti, te * k)


def shifts(x, mode):
    return [L.delta_logit(TE, les, nawm(x, mode)) for les in LES]


def far_end(x, mode):
    return min(shifts(x, mode))                  # the end farthest from zero (most negative)


def break_even(target, mode):
    f = lambda x: far_end(x, mode) - target      # far end rises toward zero as x grows
    lo, hi = 0.0, 2.0
    if f(lo) > 0:
        return 0.0
    if f(hi) < 0:
        return None
    while hi - lo > 1e-10:
        mid = (lo + hi) / 2
        (lo, hi) = (mid, hi) if f(mid) < 0 else (lo, mid)
    return (lo + hi) / 2


def main():
    fails = []
    env = json.load(open(os.path.join(LP, 'prediction.json')))['envelope']['paper_control']
    s0 = shifts(0.0, 'extra')
    if abs(min(s0) - env['min']) > 1e-12 or abs(max(s0) - env['max']) > 1e-12:          # C1
        fails.append('C1')
    ti, te = CTRL
    for x in (0.05, X_SVD, 0.2):                                                          # C2, C4
        for a, b in zip(shifts(x, 'extra'), s0):
            if abs((a - b) - TE * (1 / te - 1 / (te * (1 + x)))) > 1e-12:
                fails.append(f'C2 x={x}'); break
        for a, b in zip(shifts(x, 'both'), s0):
            if abs((a - b) - TE * (1 / te - 1 / ti) * x / (1 + x)) > 1e-12:
                fails.append(f'C4 x={x}'); break
    if fails:                                                                             # stop before any result is formed
        print('FAIL', fails); sys.exit(1)
    res = {'plan_sha256': open(os.path.join(ROOT, 'PLAN.sha256')).read().split()[0],
           'lesion_pred_sha256': hashlib.sha256(open(os.path.join(LP, 'lesion_pred.py'), 'rb').read()).hexdigest(),
           'TE_ms': TE, 'control_T2_in_en_ms': CTRL, 'x_svd': X_SVD, 'H1': H1, 'Q1': {}, 'Q2': {}, 'Q3': {}}
    res['Q3'] = {'B_far': min(s0), 'B_near': max(s0)}
    for mode in ('extra', 'both'):
        s = shifts(X_SVD, mode)
        res['Q1'][mode] = {'B_far': min(s), 'B_near': max(s), 'per_lesion': s}
        res['Q2'][mode] = {}
        for g, (pt, lo, hi) in H1.items():
            r = {}
            for nm, tgt in (('point', pt), ('interval_low', lo)):
                xs = break_even(tgt, mode)
                r[nm] = xs
                if xs is not None and abs(far_end(xs, mode) - tgt) > 1e-8:               # C3
                    fails.append(f'C3 {mode} {g} {nm}')
            res['Q2'][mode][g] = r
    res['controls_failed'] = fails
    if fails:
        print('FAIL', fails); sys.exit(1)
    # reading (PLAN section 4)
    a, b = res['Q1']['extra']['B_far'], res['Q1']['both']['B_far']
    pts = [v[0] for v in H1.values()]
    within = lambda far: all(p >= far for p in pts)
    xa = [res['Q2']['extra'][g]['point'] for g in H1]
    if within(b) and not within(a):
        reading = (f'If the normal-appearing white matter of these participants had the 9.84 % longer T2 of small vessel disease, '
                   f'reference B would end at {b:.2f} with the lengthening in both compartments and at {a:.2f} with it in the '
                   f'extra-neurite compartment only; the deficit stays within reference B unless the extra-neurite T2 of '
                   f'normal-appearing white matter exceeds the control value by {100 * min(xa):.1f}–{100 * max(xa):.1f} % or more.')
    elif within(a) and within(b):
        reading = f'… reference B would still contain the deficit (ends {a:.2f} and {b:.2f}).'
    else:
        reading = f'… reference B would end at {b:.2f} and {a:.2f}, short of the deficit.'
    res['reading'] = reading
    json.dump(res, open(os.path.join(ROOT, 'out', 'results.json'), 'w'), indent=1)
    rows = '\n'.join(f'| {m} | {res["Q1"][m]["B_near"]:.4f} | {res["Q1"][m]["B_far"]:.4f} | ' +
                     ' | '.join('none' if res['Q2'][m][g][k] is None else f'{100 * res["Q2"][m][g][k]:.2f}'
                                for g in H1 for k in ('point', 'interval_low')) + ' |' for m in ('extra', 'both'))
    md = f"""# RESULTS — reference B with a longer NAWM T2

Plan sha256 {res['plan_sha256']}; lesion_pred.py sha256 {res['lesion_pred_sha256']}. Controls C1–C4 passed.
TE {TE} ms; control T2 (in, en) {CTRL} ms; NAWM lengthening 9.84 %.

Reference B at x = 0: {res['Q3']['B_near']:.4f} to {res['Q3']['B_far']:.4f}.

| NAWM lengthening (9.84 %) in | B near end | B far end | x* (%) Prisma Fit, point | x* Prisma Fit, interval low | x* Prisma, point | x* Prisma, interval low |
|---|---|---|---|---|---|---|
{rows}

x*: the NAWM lengthening at which the far end of reference B equals the H1 point estimate or the lower end of its 97.5 % family interval.

**Reading (PLAN section 4).** {reading}
"""
    open(os.path.join(ROOT, 'out', 'RESULTS.md'), 'w').write(md)
    print(md)


if __name__ == '__main__':
    main()
