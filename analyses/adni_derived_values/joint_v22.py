"""Joint reading of the core contrast with the exact solver (relaxsens.joint_region), for the v22 text.   python -I -B joint_v22.py

Reads only the frozen copy of the 18-5 group report (../adni_results/posthoc_checks.md, listed in SHA256SUMS) and the relaxsens module
of the repository (read-only; its sha256 is recorded). For each scanner group it takes the 95 % upper ends of Delta and log R_in of the
contrasts main, pv, deep and core, adds the |mean log R_in| of the negative control to main and core (plan 18-5), and records the
reading and the closest setting of control relaxation for each convention. Writes joint_v22.json. Group-level values only.
"""
import hashlib, json, math, os, re, sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
RS_PATH = '<repo>/decomp/relaxsens/relaxsens.py'
sys.path.insert(0, os.path.dirname(RS_PATH))
import relaxsens as RS  # noqa: E402

SRC = os.path.join(ROOT, 'adni_results', 'posthoc_checks.md')
T = open(SRC, encoding='utf-8').read()


def group_block(g):
    i = T.index(f'## Group {g} ')
    j = T.find('\n## ', i + 5)
    return T[i:j]


def upper(block, con, qty):
    m = re.search(rf'^\| {con} \| \d+ \| \d+ \| {re.escape(qty)} \| (-?[0-9.]+) \| \[(-?[0-9.]+), (-?[0-9.]+)\]', block, re.M)
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


out = dict(source='rev_v19/adni_results/posthoc_checks.md', source_sha256=hashlib.sha256(T.encode('utf-8')).hexdigest(),
           relaxsens_sha256=hashlib.sha256(open(RS_PATH, 'rb').read()).hexdigest(),
           prior={k: list(v) if isinstance(v, (list, tuple)) else v for k, v in RS.PRIOR.items()},
           reported={k: {kk: list(vv) if isinstance(vv, (list, tuple)) else vv for kk, vv in v.items()} if isinstance(v, dict) else v
                     for k, v in RS.REPORTED.items()},
           groups={})
for g in ('G1', 'G2'):
    b = group_block(g)
    te = float(re.search(r'median TE (\d+(?:\.\d+)?) ms', b).group(1))
    tr = float(re.search(r'median TR (\d+(?:\.\d+)?) ms', b).group(1))
    neg = abs(upper(b, 'negctrl', 'log R_in (intra-neurite)')[0])
    rows = {}
    for con in ('main', 'pv', 'deep', 'core', 'core_pv', 'core_deep'):
        d = upper(b, con, 'Delta (logit NDI)')
        r = upper(b, con, 'log R_in (intra-neurite)')
        sh = neg if con in ('main', 'core') else 0.0
        jr = RS.joint_region(d[2], math.exp(r[2] + sh), te, tr)
        rows[con] = dict(delta=d, log_rin=r, shift=sh, rin_upper=math.exp(r[2] + sh), reading=jr['lenient'],
                         ratio=jr['ratio'], absolute=jr['absolute'])
    out['groups'][g] = dict(te=te, tr=tr, negctrl_abs=neg, rows=rows)
json.dump(out, open(os.path.join(HERE, 'joint_v22.json'), 'w'), indent=1)
for g, v in out['groups'].items():
    for con, r in v['rows'].items():
        print(g, con, r['reading'], 'ratio:', r['ratio']['status'], r['ratio']['closest'], '| absolute:', r['absolute']['status'],
              r['absolute']['closest'])
print('prior', out['prior'])
