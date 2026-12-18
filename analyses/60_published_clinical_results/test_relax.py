import relax, sys
# Table 3 of the manuscript: (TE, ctrl, pat, d/TE, ext%, both%)
T3 = [(91, .60, .57, -1.36, 7.6, 23.6), (88, .58, .54, -1.85, 10.6, 35.1), (89, .6277, .6223, -0.26, 1.4, 3.8)]
ok = True
for te, c, p, s, e, b in T3:
    r = relax.row(c, p, te)
    good = abs(r['d_per_TE']-s) < 0.006 and abs(r['ext_pct']-e) < 0.06 and abs(r['both_pct']-b) < 0.06
    print(te, c, p, {k: round(v, 3) for k, v in r.items()}, 'OK' if good else 'FAIL')
    ok &= good
# worked example in Sec 2.4: NDI deficit 0.02 at TE 90, true NDI .46 -> about 5 %
r = relax.row(.46, .44, 90); print('Sec2.4 example', r); ok &= abs(r['ext_pct']-5) < 0.6
# must fail if d*TE replaces d/TE
bad = relax.logit(.57)-relax.logit(.60); wrong = bad*91
ok &= abs(wrong-(-1.36)) > 1
print('ALL OK' if ok else 'FAILED'); sys.exit(0 if ok else 1)
