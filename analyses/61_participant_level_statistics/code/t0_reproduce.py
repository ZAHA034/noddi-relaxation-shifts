import sys, json; sys.dont_write_bytecode=True
sys.path.insert(0,'analyses/61_participant_level_statistics/code')
import numpy as np, loaders as L
JT, JW = L.JT, L.JW
units, V, REP = L.load_tong()
# reproduce with the original code
values = {c: {sb: {u: V[i, ci, k] for k, u in enumerate(units) if np.isfinite(V[i, ci, k]).all()} for i, sb in enumerate(L.SUBS_T)} for ci, c in enumerate(L.CENT)}
rep = {sb: [{u: REP[i, r, k] for k, u in enumerate(units) if np.isfinite(REP[i, r, k]).all()} for r in range(3)] for i, sb in enumerate(L.SUBS_T)}
res = JT.judge(values, rep)
print({co: (res['T_B'][co]['n_den'], res['T_B'][co]['n_retest'], round(res['T_B'][co]['ratio'],4)) for co in JT.COORDS})
allu, X, RP, data, own = L.wong_arrays()
w = JW.judge(data); print({co: (w['overall'][co]['n'], round(w['overall'][co]['linear_ratio'],4)) for co in ('x','y')})
print({sb: {co: (round(w['by_subject'][sb][co]['linear_ratio'],4), w['by_subject'][sb][co]['n_units'], round(w['by_subject'][sb][co]['s_rt'],4)) for co in ('x','y')} for sb in w['by_subject']})
print(len(allu), np.isnan(X[...,0]).sum(), np.isnan(RP[...,0]).sum())
