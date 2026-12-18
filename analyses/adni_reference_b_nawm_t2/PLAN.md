# PLAN — reference B when normal-appearing white matter has a longer T2

Written 2026-12-07 09:46 KST (server clock; `PLAN.sha256`) **before any quantity of this plan was computed**. Requested in chat on
2026-12-07 («B 는 노년 백질 민감도만 해줘»), after an in-project reading of the v30 manuscript raised the question.
Grade: exploratory (defined after the ADNI results and after the v30 readings). Signal model only: no image, no person-level value and
no new ADNI output is read. It changes no earlier result file.

## 1. Question
Reference B (manuscript Section 4.1) gives the logit-NDI shift of reported lesion compartmental T2 against the control values of
Section 3.1 (T2,in 82.5 ms, T2,en 52 ms). The ADNI contrast is lesion against the normal-appearing white matter (NAWM) of older people
with hyperintensities, whose T2 may be longer than the control values. How far does reference B move when the NAWM T2 is longer, and at
what NAWM lengthening does the H1 deficit leave reference B?

## 2. Inputs (nothing else is read)
- Lesion values, control values, TE 71 ms and the shift function: imported from `../../rev_v17q/lesion_pred/lesion_pred.py`
  (`L19_LESIONS`, `L20_LESION`, `PAPER_CTRL`, `TE_MAIN`, `delta_logit`), the code that produced reference B (ledger N-1198, N-1199).
- NAWM lengthening: 9.84 % (ledger N-928; group means for NAWM in cerebral small vessel disease, manuscript Section 4.1).
- H1 deficits and family intervals (97.5 %), copied from `../adni_results/results.md` table T6 (group-level):
  Prisma Fit −1.124 [−1.1541, −1.0939]; Prisma −1.1349 [−1.1815, −1.0883].

## 3. Quantities
NAWM reference = control values with a lengthening x applied (a) to T2,en only, (b) to T2,in and T2,en.
Q1 reference B, the range of `delta_logit(71, lesion, NAWM)` over the six lesion entries, at x = 9.84 % for (a) and (b).
Q2 break-even x* for (a) and (b): the smallest x ≥ 0 at which the end of reference B farthest from zero equals the H1 point estimate,
    and the lower (more negative) end of its family interval, for each model; solved by bisection on [0, 2] (tolerance 1e-10);
    «none up to 200 %» if no root.
Q3 for reference, the same at x = 0 (must equal N-1198 and N-1199).

## 4. Reading (fixed now)
Let a = end of B under (a) at 9.84 %, b = under (b). With d the H1 point estimates of both models:
- if d lies within B under (b) and beyond B under (a): «If the normal-appearing white matter of these participants had the 9.84 %
  longer T2 of small vessel disease, reference B would end at {b} with the lengthening in both compartments and at {a} with it in the
  extra-neurite compartment only; the deficit stays within reference B unless the extra-neurite T2 of normal-appearing white matter
  exceeds the control value by {x*(a) min}–{x*(a) max} % or more.»
- if d lies within B under both: «… reference B would still contain the deficit (ends {a} and {b}).»
- if d lies beyond B under both: «… reference B would end at {b} and {a}, short of the deficit.»
The sentence is reported as found; the manuscript claim is reworded to match it.

## 5. Failure controls (each can fail)
C1 at x = 0 the range equals the stored envelope of reference B (`../../rev_v17q/lesion_pred/prediction.json`,
   envelope.paper_control min and max) within 1e-12.
C2 under (a) the change of every lesion's shift equals TE·(1/T2,en − 1/(T2,en(1 + x))) in closed form within 1e-12; a planted
   sign error in the lengthening must fail C2.
C3 at each break-even x* the end of reference B equals its target within 1e-8.
C4 under (b) the change of every shift equals TE·[(1/T2,en − 1/T2,in) · x/(1 + x)] in closed form within 1e-12.

## 6. Outputs
`out/results.json` (all numbers, full precision), `out/RESULTS.md` (tables, the reading). Runtime: seconds, CPU, numpy.
