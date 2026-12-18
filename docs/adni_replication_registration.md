# Replication of within-person lesion readings of single-echo-time NODDI in further ADNI participants

Registration written before any replication image was downloaded.

- Code commit: 15ea9f89d5995e227e4186f63e6cd27b2da5dfd1 (repository deposited with the article; decomp/adni/replication.py, decomp/adni/plan_batches.py,
  decomp/relaxsens/relaxsens.py, decomp/adni/posthoc_checks.py)
- Analysis plan: decomp/adni/ANALYSIS_PLAN.md, section 19 (and 18-5), SHA-256 of the file at that commit: 225e98efa5b972062b44d9c790b0fd776fde4a2b6bdbaaa245fd2144dd7ed5f0
- State at registration: no replication image has been downloaded or viewed. A search listing of the archive (participant identifier,
  sex, visit, study date, age, series description) was used to count candidate participants (Section 2). The further checks of the
  earlier sample in section 18-5 of the plan are committed but have not been run.
- Relation to earlier registrations: osf.io/5juwv concerns other data (ON-Harmony); no earlier registration covers ADNI data.

## 1. Background and aim
In an earlier sample of ADNI participants (one multi-shell protocol at TE 71 ms), the neurite density index (NDI) of NODDI was lower in
white-matter hyperintensities than in normal-appearing white matter. Read after the results, deficits of lesion cores (hyperintensity
fraction at least 0.9) could not be reached by relaxation alone inside the prior range of control relaxation, whereas deficits of
deep-band lesions could. Relaxation alone is judged from two equations: the logit-NDI difference (Eq. 4 of the manuscript) and the
intra-neurite b0 signal ratio b0 (1 − FISO) NDI between the two tissues (Eq. 6). This registration fixes, before processing, the rules
by which these readings are tested in participants who were not in the earlier sample.

## 2. Sample
- Candidates: ADNI participants with a series named exactly «Axial MB DTI» (case ignored; ADNI3 advanced protocol; monopolar, TE 71 ms
  in the protocol document) and a FLAIR on the same date, who were not in the earlier sample's download lists; the earliest such date
  per participant. Name variants are not taken; their names and counts are reported.
- Seen before registration: counts only, made from series whose name contains «MB DTI» (derived maps left out; variants and other
  vendors included): 255 participants with such a series and a same-day FLAIR; 108 in the earlier lists; 147 new; fewer than 5 of
  them with a reverse phase-encoding b0 series. The number with the exact name is smaller and was not counted before registration.
  No image or NODDI value was seen.
- Kept after processing only if the sidecar and b-values show a Siemens Prisma or Prisma Fit, TE 69–73 ms, non-zero shells at 500,
  1,000 and 2,000 s/mm² (±5 %) only, and at least 90 diffusion-weighted volumes. Numbers left out are reported by reason.

## 3. Processing
The same code and settings as the earlier sample (FSL eddy, AMICO 2.1.1 NODDI with intrinsic parallel diffusivity 1.7 µm²/ms and
isotropic diffusivity 3.0 µm²/ms, SynthSeg and segcsvd hyperintensity segmentation, rigid FLAIR-to-b0 registration, the same quality
rules and eye checks; all staged sessions enter processing, and the filter of Section 2 is the only protocol filter). One difference,
fixed now: this series has no reverse phase-encoding b0 (a field map instead), so eddy runs without topup, and the exclusion of
sessions without a reverse series is not applied to this sample. The b0 image therefore differs too: the mean of the uncorrected b0
volumes here, the mean of the topup-corrected b0 volumes in the earlier sample. All other exclusions and the positive control (median
mean diffusivity of hyperintensities above that of normal-appearing white matter) are applied as before. Residual distortion is
expected to blur lesion borders and shrink the core deficit, but it can move the b0 ratio either way where it is large.

## 4. Primary readings (pooled over the two scanner models; centre bootstrap stratified by model, 10,000 draws, seed 8141, 95 %)
| Label | Quantity | Earlier sample | Agreement if |
|---|---|---|---|
| J | Lesion cores vs normal-appearing white matter: does relaxation alone reach the 95 % upper ends of the logit-NDI difference and of the intra-neurite b0 ratio at once inside the prior? (control intra-neurite T2 70–95 ms, intra/extra ratio 1.0–1.8, control T1 850–1100 ms; reported lesion values in two conventions; lesion T1 × 1.56; proton-density ratio 1.00; the absolute mean log ratio of a negative control, periventricular vs deep normal-appearing white matter, added to the ratio bound) | outside the prior only | outside the prior only, or not reached |
| R1 | Lesion cores: 95 % upper end of the logit-NDI difference | −1.43 | below −1.2214 × TE/71 |
| R3 | Deep band: 95 % interval of the logit-NDI difference | −0.83, −0.81 | entirely inside [−1.2214, −0.3541] × TE/71 |
| R4 | Deep band: joint reading | within the prior | within the prior |

J and R1 are read with at least 50 participants in the core contrast, R3 and R4 with at least 30 in the deep contrast; otherwise «too
few to read». A reading with enough participants that cannot be computed (no TR, no negative control, no interval) stops the analysis
without a label. J has no leave-one-centre-out check. A centre scanned on both models forms one cluster per model in the bootstrap.
The limits −1.2214 and −0.3541 (at 71 ms) come from the band function of the analysis plan at the median TE of the sample. Values by
scanner model are descriptive and are not read.

## 5. Pre-written sentences
- All four agree: «In {n} further ADNI participants, analysed with rules fixed before processing, the lesion-core values again lay
  beyond what relaxation alone reaches inside the prior range and the deep-lesion values within it.»
- J and R1 agree, deep band does not or is too few: «In {n} further participants the lesion-core values replicated; the deep-band
  reading did not replicate / was not read (too few).»
- J or R1 does not agree: «In {n} further participants analysed with rules fixed before processing, the lesion-core values did not
  replicate.» The core claim of the article is then lowered to «found in one sample, not replicated».
- Too few: «Too few further participants were available to read the replication.»

## 6. If the cores do not replicate
The same sample is processed again with field-map distortion correction (code committed first) and reported as an exploratory
diagnostic only; it does not change the reading above.
