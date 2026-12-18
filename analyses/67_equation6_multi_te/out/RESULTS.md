# D9 results (plan sha256 406bb30c06c9…)

Controls: C1 largest difference of unit NDI/FWF against the stored ROI tables 1.03e-07 (ok True); C2 synthetic passed (clean: T2,in 82.50, T2,en 52.00 ms; planted gain: normalized 82.50, not normalized 84.00 ms).
CSF reference voxels per participant × series: min 5313, max 13176.

**PRIMARY (kb_L1, csf1500): T2,in 110.4 ms, T2,en 72.4 ms → not consistent.**

| variant | route | T2,in median [IQR] | T2,en median [IQR] | T2,t | T2,iso | T2,in/T2,en | no decay (in/en/t/iso) | per participant T2,in |
|---|---|---|---|---|---|---|---|---|
| kb_L1 | csf1500 | 110.4 [92.5, 133.1] | 72.4 [65.0, 77.6] | 94.3 [81.3, 107.3] | 229.9 [175.7, 341.2] | 1.52 | 0/0/0/19 | 110 · 110 · 111 |
| kb_L1 | none | 80.2 [71.4, 92.0] | 58.6 [54.2, 61.8] | 71.7 [64.2, 79.1] | 149.0 [115.4, 234.7] | 1.37 | 0/0/0/4 | 82 · 83 · 79 |
| kb_L1 | csf1000 | 106.5 [89.7, 127.5] | 70.7 [63.6, 75.6] | 91.4 [79.1, 103.6] | 215.9 [166.6, 312.6] | 1.50 | 0/0/0/18 | 106 · 106 · 107 |
| kb_L1 | csf2000 | 112.4 [94.0, 136.2] | 73.3 [65.7, 78.6] | 95.8 [82.4, 109.2] | 239.1 [181.0, 361.8] | 1.53 | 0/0/0/19 | 112 · 112 · 113 |
| raw | csf1500 | 119.6 [101.5, 141.6] | 63.7 [56.5, 68.5] | 93.2 [79.9, 106.7] | 273.8 [203.8, 390.7] | 1.86 | 0/0/0/19 | 121 · 120 · 119 |
| raw | none | 84.8 [76.9, 95.1] | 52.2 [47.1, 56.4] | 71.3 [63.5, 78.5] | 151.4 [125.0, 218.0] | 1.64 | 0/0/0/6 | 88 · 88 · 83 |
| raw | csf1000 | 115.0 [98.2, 135.3] | 62.4 [55.4, 66.9] | 90.4 [77.8, 103.1] | 250.9 [190.8, 345.6] | 1.83 | 0/0/0/19 | 116 · 115 · 114 |
| raw | csf2000 | 122.1 [103.2, 145.1] | 64.4 [57.0, 69.2] | 94.7 [80.9, 108.7] | 286.9 [211.0, 418.0] | 1.88 | 0/0/0/19 | 123 · 122 · 121 |

## Reading (fixed rule, PLAN §4)
PRIMARY reading: **not consistent** — the pooled median T2,in (110.4 ms) lies 0.4 ms above the fixed window 60–110 ms; T2,en (72.4 ms) is below T2,in, as the rule requires. Reported as found; the secondary routes do not replace it.

## Diagnostics defined after the primary reading (post hoc, descriptive)
- The CSF reference itself decayed across TE with an apparent T2 of 266 · 270 · 232 ms (sub-01 · 02 · 03; OLS of ln S_csf on TE), far shorter than the T2 of CSF (above 1,000 ms at 3 T), so it is not a stable receive-gain reference (partial volume of tissue or flow-related loss in the FWF ≥ 0.9 voxels are possible causes; not tested). Normalizing by it removes part of the tissue decay and lengthens every T2.
- Without the reference (same receive gain in every series assumed): T2,in 80.2 ms [71.4, 92.0], T2,en 58.6 ms [54.2, 61.8], tissue 71.7 ms. The control values of the manuscript (T2,in 82.5 · T2,en 52 ms) give a mono-exponential tissue T2 of 67.8–71.9 ms over TE 62–132 ms (true NDI 0.46–0.60), against 71.7 ms here; the CSF-normalized tissue T2 is 94.3 ms.
- In every route and both fits T2,in exceeded T2,en (median ratio 1.37–1.88).
