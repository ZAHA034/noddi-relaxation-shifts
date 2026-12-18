# Prior prediction of the WMH − NAWM apparent NDI difference from lesion compartment T2 (the relaxation-only share) (English translation)

> English translation of the Korean original `PREDICTION.md` (SHA-256 b5acf4ffe92d7685122b52be285086d2dd6e1795dd15540489e129801ed789d1), which is not part of this repository; checked by script for numbers and identifiers.

Version: draft 1 (2026-11-28). The plan (`../adni_plan/ANALYSIS_PLAN.md`) was not edited. (b) below is only a proposed block.
Reproduction: `PYTHONDONTWRITEBYTECODE=1 ../stats/.venv/bin/python -B -m unittest test_lesion_pred` (12 passed) and `... -B lesion_pred.py` (→ `prediction.json`).

## 0. Primary sources and bibliography (full texts opened and read directly — PubMed/PMC full text, 2026-11-28)

- Lampinen B, Szczepankiewicz F, Novén M, van Westen D, Hansson O, Englund E, Mårtensson J, Westin CF, Nilsson M. Searching for the neurite density with diffusion MRI: Challenges for biophysical modeling. Hum Brain Mapp 2019;40(8):2529–2545. DOI 10.1002/hbm.24542. PMID 30802367. PMC6503974.
- Lampinen B, Szczepankiewicz F, Mårtensson J, van Westen D, Hansson O, Westin CF, Nilsson M. Towards unconstrained compartment modeling in white matter using diffusion-relaxation MRI with tensor-valued diffusion encoding. Magn Reson Med 2020;84(3):1605–1623. DOI 10.1002/mrm.28216. PMID 32141131. PMC7652211.

(Bibliographic data copied from the PubMed records. The lesion values in the earlier table `../bench/benchmark.csv` — 2019 Table 4, 2020 results text — agreed with the full texts; 2020 Table 3 was read for the first time this time.)

Values read (all «read from the full text»; exact locations in `values.csv`):

| Value | 2019 (HBM) | 2020 (MRM) |
|---|---|---|
| Scanner · model | 3 T Prisma, b-tensor + multi-TE (group C TE 50 · 85 · 120 · 155 ms, TR 6.9 s, Table 2), ball/stick (+CSF) minimally constrained | 3 T Prisma, same laboratory, protocol IV (TE 50 · 85 · 120 · 155 and also TE 106), stick + zeppelin, 2 compartments |
| Lesion | Table 4, 5 lesions in the anterior corona radiata (ACR) (one per person): (T2,ball / T2,stick ms) 173/63 · 137/67 · 123/70 · 110/84 · 169/83; stick fraction .46 · .43 · .43 · .35 · .24 | Table 3, ACR lesions, n = 5 (controls of a Parkinson's disease study, 76 ± 3 years): T2,stick 71 (SD 30), T2,zeppelin 149 (SD 29), stick fraction .44 (.11) |
| Healthy reference | **No point estimate**: «compartment T2 could not be estimated precisely» (4.2); Table 5 is the valley of values that fit the data when the stick fraction is fixed (f_S 0.5: T2,ball 56 / T2,stick 69) and is not a measurement. For the normal ACR of the same group C only MD · MK are reported (no compartment T2) | Table 3, ACR, adults n = 5 (31 ± 5 years): T2,stick 69 (3), T2,zeppelin 60 (4), stick fraction .45 (.04). Centrum semiovale 82 (3) / 62 (3) is an alternative |
| Isotropic (CSF) fraction | not in Table 4 for the lesions (not in the searched text) | no isotropic compartment in the model |
| Lesion isotropic diffusivity | ball 1.56–1.78 µm²/ms | zeppelin 1.68 (.16) |

Caution: the lesion subjects of the two studies may overlap (2020 main text: «some of which contributed data to a previous study»). They are not combined as if independent. The «healthy reference» is, in neither study, NAWM of the same age; it is only adult volunteers (2020). The 2020 lesion stick fraction (.44) is the same as that of the adults (.45), but the 2019 lesions are .24–.46.

## 1. Model and exact result

From manuscript Eqs. (2)–(4), if the true fractions are equal and T1 · proton density are equal, the logit NDI difference between lesion and reference is
Δx = TE · [(R2,en − R2,in)_lesion − (R2,en − R2,in)_reference], R2 = 1/T2
(exact, **independent of the true NDI**). The primary quantity (order 1) is therefore Δx (the same scale as x of H1 in the plan), and the original-scale difference is converted from the «observed apparent NDI of NAWM»:
NDI_lesion = expit[ logit(NDI_NAWM,observed) + Δx ].
The true NDI range 0.40–0.65 has no effect on Δx and only a slight effect on the original-scale difference, of about −0.154 to −0.160 (L20 mean, true NDI 0.40 / 0.65).

Known-answer tests (tests that can fail, no tuning): the +9.84 % extra-neurite compartment only of manuscript 2.4 (0.46, 82.5/52 ms): −0.030 · −0.033 · −0.037 · −0.041 at TE 70 · 80 · 90 · 100 reproduced (tolerance ±0.0006); both compartments −0.011 … −0.015 reproduced; intra-neurite compartment only +0.018 reproduced (S-M2); Table S11 focal-lesion row −0.170 · −0.288 reproduced; the TE 71 values of plan 10-1 (−0.122 · −0.045 · −0.698 · −1.221) reproduced; «deficit 0.02, TE 90 ↔ about 5 % extra-neurite prolongation» reproduced (between 4–6 %, inverted and then checked forward); −0.007 to −0.009 at TE 70–100 from FISO 0.080 reproduced. **All reproduced; no reason to stop.** One test-design error was fixed: the FISO test at first also computed TE 100 with the true FISO fitted at TE 70 and failed; following the manuscript sentence, it was changed to «start from apparent 0.080 at each TE» and passed (the signal-model code unchanged; only the input of the test changed).

## 2. Prediction (TE 71 ms; values in `prediction.json`)

There are two choices of reference: (A) the study's own healthy values (2020 adult ACR 69/60 ms) — same laboratory · same model · same ROI as the lesions, so model bias partly cancels, hence **primary (order 1)**; (B) the manuscript control values 82.5/52 ms — link to manuscript Table S11 and sensitivity.

Δx (lesion − reference, logit NDI; pure-lesion values):

| Lesion | (A) study's own reference | (B) manuscript control values |
|---|---|---|
| 2020 mean (71/149) | −0.678 | −1.028 |
| 2019 ROI 1 (63/173) | −0.871 | −1.221 |
| ROI 2 (67/137) | −0.696 | −1.046 |
| ROI 3 (70/123) | −0.591 | −0.942 |
| ROI 4 (84/110) | −0.354 | −0.705 |
| ROI 5 (83/169) | −0.590 | −0.940 |
| Range | −0.354 … −0.871 | −0.705 … −1.221 |

(Pairing the 2019 lesions with the 2020 adult reference is a between-study comparison. 2019 has no healthy point estimate, so with the alternative reference «2019 Table 5, f_S 0.5 valley 69/56» the values are −0.439 … −0.955.)

Converted to the original scale (NAWM apparent NDI 0.60–0.70; pure lesion): (A) −0.08 … −0.21, (B) −0.16 … −0.29. At true NDI 0.46, (A) −0.088 … −0.205.

**Partial-volume scaling (0.65 · 0.80)**: these factors are an **assumption** from a synthetic phantom test (READINESS: within-person contrast about 65–80 % of the pure-lesion value), not a measurement. They may differ under the segmentation · registration · lesion-size distribution of the real data. Multiplied (applied to Δx; for the original scale, applied in the same way to the original-scale values):
- (A) Δx: ×0.65 −0.230 … −0.566, ×0.80 −0.283 … −0.697; original scale (NAWM 0.60–0.70) ×0.65 −0.051 … −0.139, ×0.80 −0.063 … −0.171.
- (B) Δx: ×0.65 −0.458 … −0.794, ×0.80 −0.564 … −0.977; original scale ×0.65 −0.107 … −0.190, ×0.80 −0.132 … −0.234.
(This is an approximation, because partial volume is not exactly multiplicative on the logit scale.)

TE grid 60–100 ms: Δx is exactly proportional to TE. (A) 2020 mean −0.573 (60) · −0.668 (70) · −0.764 (80) · −0.859 (90) · −0.955 (100); the two ends, ROI 4 and ROI 1, are −0.299 … −0.736 at TE 60 and −0.499 … −1.227 at TE 100.

**Monte Carlo (2020 values, seed 8141, 20 × 10^4 draws, truncation below 25 ms, stick · zeppelin assumed independent (no correlation reported))**, 2.5 · 50 · 97.5 percentiles of Δx, TE 71:
- Drawn with the between-person SD (population spread; the lesion stick T2 SD of 30 ms is 42 % of the mean of 71 ms): (A) −2.04 · −0.64 · −0.09; (B) −2.38 · −0.99 · −0.48.
- Drawn with the uncertainty of the mean (SD/√5): (A) −1.27 · −0.68 · −0.38.
That is, predicting one person's lesion Δx from the values of a single study with n = 5 gives a spread from near 0 to −2. The registered interval below is not this spread but **the range of the six reported lesion values** (individual spread does not enter the reading of the mean Δx, but if the lesion types differ, the mean may also lie outside this range).

Secondary quantities (order 2) (pure lesion, true NDI 0.46, isotropic T2 1000 ms equal, TE 71):
- Change in apparent logit FISO: −0.35 … −0.51 (almost independent of the true FISO; two references · six lesions). Change in apparent FISO: −0.022 … −0.034 at true FISO 0.03, −0.049 … −0.076 at 0.08, −0.072 … −0.112 at 0.15. **The sign is negative**: when the tissue compartment T2 lengthens, the apparent free water decreases (manuscript S-M2, plan 10-1). Therefore, if FWF is higher in WMH, relaxation alone does not explain it (model level).
- b = 0 signal ratio (lesion/reference, equal fractions · proton density): 1.28 … 1.68 (FISO 0.15–0.03). The direction agrees with lesions being bright on T2 weighting, but the proton-density (lesion water content) difference is not included, so the value is on the lower side, and no actual comparison value is at hand.

### Model mismatch and direction of bias

1. **Compartment definition**: the 2020 «zeppelin» T2 of 149 ms may not be NODDI's extra-neurite compartment and may include water close to the expanded extracellular · free water in lesions. In NODDI such water goes to FISO, so the compartment T2 contrast for NDI becomes smaller than the model used → the predicted size may be **over**estimated (an argument, not a measurement). Conversely, the predicted decrease of FISO changes (direction unknown).
2. **Three compartments + tortuosity + fixed diffusivities (d∥ 1.7, d_iso 3.0)**: in lesions the zeppelin isotropic diffusivity is high at 1.68 (adults 1.36), and this is a diffusion difference, not relaxation. In NODDI this tends to act toward lowering NDI further and raising FISO → it adds to the observed deficit besides relaxation, so the «relaxation-only» prediction becomes a **lower-side** component of the observation (an argument; size unknown).
3. **Equal-fraction assumption**: the stick fractions of the 2019 lesions are .24–.46, many of them lower than in adults/NAWM, so in reality the fractions differ too. Setting them equal is a counterfactual (in 2020 they are equal, .44 vs .45). Direction: in real lesions the fraction change adds on, and the observed deficit becomes larger (argument).
4. **Encoding · TE**: the two studies fitted compartment T2 with b-tensors and multi-TE at TE 50–155 ms; ADNI is single- or multi-shell linear encoding at a single TE of 71 ms. The single-exponential · no-exchange assumptions, and how TE-dependent diffusion (diffusion time) changes together with TE, are unknown → direction **unknown**.
5. **Reference tissue**: the 2020 reference is the ACR of 31-year-old adults, the lesions are in the ACR of 76-year-olds. If the extra-neurite compartment T2 of elderly NAWM is already long (the diffuse-pathology level + 9.84 % of manuscript S-M2), the lesion − NAWM contrast shrinks → **over**estimate (argument). 2019 has no reference point estimate, so the pairing is between studies.
6. **T1 · proton density**: lesions have long T1 and high water content (Jochems 2024: WMH − NAWM T1 +0.33 s). In logit NDI the effect is small if the intra- and extra-neurite T1 change proportionally and TR ≫ T1, but the ADNI TR was not found in the plan documents, so no value was filled in (not written from memory). Direction **unknown**.
7. **Lesion type**: 2019 · 2020 are «age-related lesions in elderly controls», n = 5, while the ADNI WMH are the whole FLAIR segmentation (periventricular + deep; many at the edge · partial volume). Direction **unknown**.

## 3. Reading rules — proposal (a)

**Prediction to be fixed**: the primary quantity (order 1) is the within-person mean D = mean(x_WMH − x_NAWM), x = logit NDI (the same quantity and the same interval as H1 of plan 9-1). The relaxation-only prediction interval (TE 71 ms, reference (A), six lesion values, partial volume applied) is [H, L] = [−0.87, −0.23] (L: the strongest attenuation 0.65 on the weakest lesion (ROI 4); H: no attenuation on the strongest lesion (ROI 1) — that is, the «upper end» is deliberately given no attenuation). On the original scale, −0.054 … −0.213 at NAWM apparent NDI 0.65. As a sensitivity analysis, [−1.22, −0.46] of reference (B) is also written (not used in the reading).

For the CI_PRIMARY (0.975) interval [a, b] of H1 (values of D; negative is a deficit):
- (i) a > L (the interval lies entirely on the 0 side of −0.23): «The within-person WMH − NAWM deficit in apparent NDI is smaller than the deficit that the compartment T2 values measured in a few elderly white-matter lesions produce in the signal model with equal fractions. The relaxation change reported for such lesions would therefore over-predict the deficit in this cohort; the difference may reflect lesions or reference tissue whose relaxation differs from those studies, a stronger partial-volume attenuation than the assumed 0.65–0.80, or opposing changes of fractions, which this analysis cannot separate.» (Here the wording is not «relaxation is sufficient» but «the relaxation of the measured lesions would, by its size, produce a larger deficit».)
- (ii) H ≤ a and b ≤ L (the interval lies entirely inside [H, L]): «The observed deficit is of the size that the signal model gives from the reported lesion compartment T2 values alone. It therefore does not by itself indicate a loss of neurite density beyond relaxation, nor does it exclude one; this analysis cannot apportion the deficit.»
- (iii) b < H (the interval lies entirely below −0.87): «The observed deficit exceeds the largest relaxation-only deficit computed from the reported lesion T2 values. Within the signal model, a change in fractions or in tissue properties outside the model must contribute, subject to the stated mismatch between those studies and this protocol and to partial volume.» (not a causal · disease-mechanism claim)
- Otherwise (the interval straddles a boundary): «Not decidable at this precision.»
- If the direction disagrees (D > 0), this reading is not used (following plan 10-3).

**Confidence level · status**: no new hypothesis is created. The CI_PRIMARY interval that H1 already computes is only classified by comparison with these three intervals given by [H, L], so multiple comparisons do not increase. This is set as a **pre-specified exploratory** reading — because the prediction interval rests on an external study with n = 5 and on model mismatch (1–7 above), the grounds for placing it in the family's «secondary, order 2 (CI_SECONDARY)» are weak. Raising it to a formal secondary (order 2) hypothesis would require CI_SECONDARY (0.9875), but this is not recommended. Separately for FWF (H3): if the observed D_FWF > 0, «it does not arise from tissue-compartment T2 prolongation alone (model level; prediction −0.35 … −0.51 logit)» is cited as the predicted value of this document (the same as the existing reading of 10-3).

## 4. Proposed block to add to the plan (only a proposal — not an edit of the plan)

> **10-5 (proposal). Relaxation-only prediction from measured lesion compartment T2.** The fixed constants are the compartment T2 values read from the full texts of Lampinen et al. (2019, Table 4; 2020, Table 3): lesion intra-neurite ("stick") and extra-neurite ("ball"/"zeppelin") T2 of 71 and 149 ms (2020 mean) and 63–84 and 110–173 ms (2019, five lesions), and the healthy anterior corona radiata of the 2020 adults (69 and 60 ms). With equal true fractions and equal T1 and proton density, the signal model of Eq. (4) gives Δx = TE·[(R2,en − R2,in)lesion − (R2,en − R2,in)reference]. At TE 71 ms the pure-lesion range is −0.35 to −0.87 on the logit scale; after multiplication by the partial-volume factors 0.65 and 0.80 (an assumption from a synthetic phantom, not a measurement) the band against which the H1 interval is read is [−0.87, −0.23]. The band applies the rules (i)–(iii) below to the CI_PRIMARY interval of H1; it is an exploratory reading, adds no test, and does not attribute the deficit to relaxation or to fractions. Limits: n = 5 elderly subjects in one research group, a two- or three-compartment model without NODDI's tortuosity constraint, reference tissue not matched in age, and lesion types that may differ from ADNI WMH.
> Rules: (i) interval above −0.23: smaller than; (ii) inside [−0.87, −0.23]: of the size expected from the reported lesion relaxation alone; (iii) below −0.87: a deficit beyond that relaxation remains; otherwise not decidable. (full wording in PREDICTION.md section 3)

Constants to add to the «분석 고정 값» (fixed analysis values) line (proposal; the existing T2_IN_MS=82.5 · T2_EN_MS=52 stay as they are):
`PRED_LES_T2_IN_MS=71 · PRED_LES_T2_EN_MS=149 · PRED_REF_T2_IN_MS=69 · PRED_REF_T2_EN_MS=60 · PRED_PV_LO=0.65 · PRED_PV_HI=0.80 · PRED_X_LO=-0.23 · PRED_X_HI=-0.87 · PRED_TE_MS=71`
(The range of the six lesion values is kept in the `L19_LESIONS` · `L20_*` constants of the code, following the plan's existing practice of having tests check the line against the constants of the code. The numbers −0.23 · −0.87 are the values that come out of the code as −0.2302 · −0.8709, written to the second decimal place: the exact values are `registered_band` in `prediction.json`.)

## 5. Honest limitations (c) — what an adversarial review would say

- «n = 5 elderly subjects, one laboratory, subjects overlapping between the two papers: an anecdote, not a sample.» Agreed. The SD of the lesion stick T2 is 30 ms (mean 71), and there was an outlier lesion in 2020.
- «The models differ (2 compartments, no tortuosity, no fixed diffusivities). The same compartment name does not mean the same water.» Agreed. In particular, the zeppelin 149 ms may not be NODDI's extra-neurite compartment (mismatch 1).
- «The reference is not NAWM of the same age (adult volunteers).» Agreed. 2019 has no healthy point estimate at all.
- «Lesion-type mismatch: ADNI WMH are mostly partial-volume · peripheral · mild lesions.» Agreed. The lesion T2 was likely measured in severe core regions. Then the within-person contrast in ADNI would be smaller, and the partial-volume factor reflects this only in part.
- «0.65–0.80 are synthetic-phantom values.» Agreed. They may be wrong for real data.
- «The equal-fraction assumption is false in lesions (2019 stick fraction .24–.46).» Agreed. This prediction is the counterfactual of the «relaxation-only share», not a prediction of the actual lesion deficit.
- «A single TE point cannot separate the T2 of the two compartments.» Agreed. That is why the reading makes no attribution in (ii).

## 6. Judgment (d): is the range informative?

**Only weakly informative.** Grounds:
- The width of the range [−0.87, −0.23] is a factor of 3.8 as a ratio of magnitudes (a factor of 2.5 for the pure-lesion values alone); the choice of reference alone shifts its location by about 0.35 logit ((B) −0.71 … −1.22), and the between-person spread (MC) is −2.0 … −0.09.
- This range almost covers the range of plausible observed deficits. For example, a WMH − NAWM original-scale NDI deficit of 0.07 – 0.25 (NAWM apparent 0.65) is −0.3 … −1.0 in logit, and the standard error of the within-person D is about 0.014 (plan 9-4; assumed), so the interval is narrow, but [H, L] covers most of that range, so (ii) is likely to result, and (ii) is the weak sentence «a size that relaxation can explain». (ii) excludes no interpretation.
- What is still gained: values several times (2–19-fold) larger than the relaxation at the diffuse-pathology level (9.84 %: Δx −0.045 … −0.122) come from lesion compartment T2, and the two sentences at the two ends, (i) · (iii), carry meaning. If the observed D is on the 0 side of −0.23 or below −0.87, it is distinguished. Also, the FWF direction (lower if relaxation only) is a clear prediction regardless of the range.
- The one study in the preview (section 7) (Jochems 2024, NDI deficit 0.253; the NAWM apparent NDI was not found in the text, so it was not converted to logit; assuming NAWM 0.60–0.75 as above, −1.0 … −1.1) is outside the upper end −0.87 of (A) and inside the (B) range — that is, the choice of reference changes the conclusion. This is a concrete example of «the prediction is not narrow».

## 7. Literature preview (exploratory; separate from the prediction) — WMH vs NAWM in single-TE NODDI

| Study | n | TE | Printed values and location | Observed difference | Against the prediction |
|---|---|---|---|---|---|
| Jochems ACC, Muñoz Maniega S, Clancy U, Arteaga C, Jaime Garcia D, Chappell FM, Hewins W, Locherty R, Backhouse EV, Barclay G, Jardine C, McIntyre D, Gerrish I, Kampaite A, Sakka E, Valdés Hernández M, Wiseman S, Bastin ME, Stringer MS, Thrippleton MJ, Doubal FN, Wardlaw JM. Magnetic Resonance Imaging Tissue Signatures Associated With White Matter Changes Due to Sporadic Cerebral Small Vessel Disease Indicate That White Matter Hyperintensities Can Regress. J Am Heart Assoc 2024;13(3):e032259. DOI 10.1161/JAHA.123.032259. PMID 38293936. PMC11056146 | NODDI 174 (mild ischemic stroke, 65.6 ± 11.1 years; within-person repeated-measures ANOVA, 3 T Prisma, multi-shell b 0/200/600/1000/2000) | **not found in the main text** (stated only to be in protocol reference 31) | Table 2 (Tukey post hoc): stable NAWM − stable WMH NDI = 0.253 (95 % CI 0.243–0.262); NAWM − progressing WMH 0.103; NAWM − regressing WMH 0.117. Table 4: FWF NAWM − stable WMH = −0.058 (−0.065 … −0.051), i.e., FWF higher in WMH | NDI deficit 0.253 (stable WMH); FWF increase 0.058 | NDI: inside the (B) pure-lesion range −0.16 … −0.29, outside the (A) upper limit −0.21 (estimate, assuming NAWM 0.60–0.75). FWF: **opposite** to the relaxation-only predicted direction (decrease) |
| Bussy A, Cathala C, Carneiro F, Kherif F, Lutti A, Draganski B. White matter microstructure fingerprint of cerebral small vessel disease. Brain 2026 (Jun). DOI 10.1093/brain/awag200. PMID 42249443 | 363 (community residents, 19.8–89.4 years) | no full text | no numbers in the abstract («extracellular fluid accumulation», «axonal loss»; layered from the WMH core to the surrounding NAWM) | not verified | not verified |

Second and below: Konieczny 2021 (Neurology 96:e698; DOI 10.1212/WNL.0000000000011213) has no WMH-NAWM NODDI contrast in the abstract, and the full text was not opened; Billiet 2014 (NeuroImage Clin 4:649; DOI 10.1016/j.nicl.2014.04.005) concerns UBOs in neurofibromatosis, not age-related WMH, and was not used. **Number of studies found: 1 verified from the full text**. «The TE of Jochems 2024 is not verified», «the apparent NDI values of NAWM are only in figures and are not verified». This single point is not used to assess the prediction (population: stroke patients; scanner · TE · segmentation differ).

## 8. What could not be verified

- The lesion CSF/isotropic fraction in 2019 Table 4, the TR of the 2020 lesions, the identity of the outlier lesion in 2020 Figure 6 (the figure was not seen).
- The full texts of Bussy 2026 · Konieczny 2021; the TE · NAWM apparent NDI of Jochems 2024.
- The TR of ADNI (not in the plan documents).
- The effect of the T1 · proton-density differences between lesion and NAWM (the code sets them equal).
