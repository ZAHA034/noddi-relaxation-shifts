# RULES — Post hoc pseudoreplication reanalysis rules (English translation)

> English translation of the Korean original `RULES.md` (SHA-256 c69ec7d077e92e60d4543d534f69b7bcc7f0a507361913c7b7dc4065865d4f94), which is not part of this repository; checked by script for numbers and identifiers.

Written: 2026-11-28 (written before computing). All results are **post hoc** or **exploratory**. The original results · original verdicts · manuscript are not changed. No new verdict criteria are created. Test values are not tuned to new thresholds.

Seen before computing: the text of manuscript R64_v17p · supplement S-M7/S-M9/S-M12, the published values in `judgements.json`/`onh_pairs.json` (0.931 etc.), and the structure of one `roi.json`. New ROI values were not opened before computing. At the start, the loader is validated by reproducing the original verdict values (if they are not reproduced, stop and report).

## Scope
CPU only · threads ≤ 8 · seed fixed at 20261128. No writes outside the work folder.

## (a) Per-participant results [post hoc · descriptive]
- Negative control: the «retest level» proportion under the original rule as is (|Δ| ≤ t0.975(df)·√2·s, s = per-ROI · per-coordinate retest SD of the three c10 repeats, pooled over participants), for participants 1 · 2 · 3 separately, for x · y · ODI. Range = minimum – maximum.
- Multi-TE: the linear proportion under the original rule (8-TE quadratic-regression curvature ≤ 2√2 s_rt, per-participant s_rt), per participant (the original also used per-participant s_rt).

## (b) Hierarchical bootstrap [exploratory]
- Negative control: (B1) resampling the 3 participants with replacement (exact computation over all 27 combinations) · s and df recomputed from the repeats of the drawn participants ; (B2) participant → center (10 resampled with replacement, excluding duplicate pairs of the same center) → ROI (27 resampled with replacement), in that order, 2,000 iterations. 95 % percentile interval ; (B3) participant-level summary: mean of per-participant proportions ± t0.975(2)·SE.
- Multi-TE: participants resampled with replacement → ROIs resampled with replacement (s_rt also recomputed from the drawn ROI units); TE is a fixed design and is not resampled. 2,000 iterations + exhaustive enumeration at the participant stage only.
- Interpretation rule (in advance): with 3 participants there are only 10 distinct draws, so the intervals are coarse. If an interval covers the criterion (0.90 / 0.80), a statement «passed · did not pass the criterion» is read as one the data cannot decide. If the lower end is above the criterion, the reading goes only as far as «consistent within this sample».

## (c) Mixed-effects model [exploratory] (statsmodels MixedLM, REML ; comparisons by ML likelihood ratio)
- Multi-TE (x · y · ODI separately): TEc = (TE − 97)/30 (per 30 ms).
  - M1 (specified): value ~ TEc + (1|participant) + (TEc|participant, intercept – slope correlation 0) + (1|ROI).
  - M3 (extended · primary interpretation): M1 + per-ROI slope (TEc|ROI) + participant×ROI intercept + participant×ROI slope. The between-participant slope variance σ²_{participant×TE} has the participant×ROI×TE variance as its error term — a model that does not count ROIs as independent.
  - Test: likelihood ratio for σ²_{participant×TE} = 0 (on the boundary, hence a 0.5 χ²₀ + 0.5 χ²₁ mixture) · variance-component table.
  - Supporting 2-stage analysis: 81 OLS slopes, one per ROI unit (participant×ROI) → test of the participant effect within ROI blocks (F, exact permutation: 20,000 random permutations relabeling participants within ROI).
  - The original p = 0.40 / < 0.001 come from the test on «3 per-participant ROI-mean slopes and their standard errors» (S-M12). The comparison only places these values side by side with the p of the tests above.
- Negative control: value (r1 only for center c10) ~ 1 + (1|participant) + (1|ROI) + (1|participant×ROI) + (1|center) + (1|center×participant) + (1|center×ROI), residual = center×participant×ROI. x · y · ODI separately. Center variance component and the center SD / retest SD ratio. Likelihood ratio for center variance = 0 (0.5 mixture).

## (d) ON-Harmony [exploratory]
- First reproduce the original values: pair values · FISO sign S = −4 · agreement 2/8 · p 0.857 · τ_b(FISO) 0.222 · ODI τ_b 0.178 · ODI retest level 2/19.
- Participant-level aggregation: a «participant-weighted S» that uses per-participant signs (median over 27 ROIs) for each pair (S_part = Σ_pair Σ_participant predicted sign × observed sign / number of participants), tested with the same 5,040 scanner permutations.
- Participant bootstrap (20 participants resampled with replacement, drawing all sessions of each participant together), 4,000 iterations: 95 % intervals for the agreement proportion · S · τ_b · number of retest-level pairs ; influence of leaving out one participant at a time (leave-one-participant-out).
- Reading rule (in advance): if the original conclusions («sign prediction not supported» · «most ODI pairs outside retest level») point the same way in the participant-level analysis as well, «keep»; if they differ, «candidate for softer wording».

## (e) Recommendation criteria per manuscript sentence
- «Keep»: when values in the same direction as the original numbers also come out of the participant-level / mixed-effects model analyses, and the participant-level intervals lie on the same side.
- «Technical revision»: sentences whose numbers are right but rely on the number of independent ROI units (number of ROI units · p values).
- «Candidate for deletion»: when the participant-level analysis does not support the direction of the sentence, or when the p value flips with the choice of error term (p = 0.40 ↔ < 0.001).
