# ADNI branch — scanner group · feasibility · diagnosis matching rules (fixed before computing the protocol counts) (English translation)

> English translation of `decomp/adni/GROUPING_RULE.md` (SHA-256 79f838ea7325ece74bbf4ed1b076c216dbbeafda7fe49699baec9ae755621b0c), checked by script for numbers and identifiers. The Korean file is the record; where the two differ, the Korean file governs.

Written 2026-11-25. Of the ADNI branch of the comprehensive analysis plan, the three sections «scanner group», «feasibility» and «diagnosis matching» are fixed first.
Before the protocol count script (`decomp/adni/protocol_summary.py`) is run on real data (including the pilot count), this document and the script
are committed together. These rules are not changed after the count results have been seen. If a change is needed, the reason and the time are recorded in section 8, and the analyses after it
are marked «rules changed after results».

Basis: decisions (2026-11-24 S92 · 2026-11-25 S96 · S98 · S99 · S100 — S99 approved the numbers in section 4 and the 20 participants in section 3, and S100 approved the content
incorporating S99) · an initial draft · check proposals (S99 1–5 · S100 verification of the gradient-scheme table against the source documents).

고정 값 (fixed values): TE_SPLIT=5 · MIN_SHELLS=2 · MIN_B_HIGH=1500 · MIN_GROUP=20 · MIN_TE_LEVELS=3 · MIN_TE_SPAN=15 · MIN_TE_SD=7.5 · MIN_PAIR_DIFF=15

진단 짝짓기 고정 값 (diagnosis matching fixed values): DX_WINDOW_DAYS=90

(The «고정 값» line and the table in section 1-1 must match the script's constants of the same names and `SCHEME_TABLE`. The test
`tests/test_adni_protocol_summary.py` compares the two and fails if only one side changes. The «진단 짝짓기 고정 값» line is compared
in the same way when the matching code is written.)

## 1. Scanner groups

- Scanner-group key = (manufacturer, scanner model, image name, shell combination, number of diffusion-weighted volumes, gradient scheme). The image name is the sidecar's
  SeriesDescription (ProtocolName if absent); the shell combination is the set of b-values rounded to multiples of 50 (b < 50 is b0); the number of diffusion-weighted volumes is
  the number of volumes with b ≥ 50 (corresponding to the «number of directions» in IDA); and the gradient scheme is the value set by the rule in section 1-1.
- Software version and TE are not part of the key. For software version, only its distribution in each scanner group is described (it is used only to set the gradient scheme).
- The TE of a scanner group is the median TE of its included participants. A scanner group is split only when its TE range (largest value − smallest value) exceeds 5 ms:
  the TEs are sorted and cut at the largest gap between neighbors (the lower one if tied), and this is repeated for each part until its range is 5 ms or less.
  A range of 5 ms or less is not cut, so a single protocol that straddles a cell boundary, such as 69.8 ms and 70.2 ms, is not split.
- If diffusion timing (δ, Δ) is given in the sidecar or the protocol documents, it is described for each scanner group; it does not split scanner groups.

### 1-1. Gradient scheme

DICOM headers usually do not contain the gradient scheme (monopolar · bipolar). The table below sets it; the header value (dcm2niix's DiffusionScheme) is used only when no table row
matches. If both the table and the header give a value and they differ, the result is «conflict»; if neither gives one, it is «unknown». Only monopolar · bipolar enter
the two-TE contrast of section 4.

The table is read from the top and the first matching row is used. A row matches when every non-empty string in it is contained (case-insensitive) in the scan's
manufacturer · scanner model · image name · software version. An empty cell (``) matches anything. The Vida software version
can be written in the header in the form «XA20» or in the form «VA20A» of the source-document footer, so both spellings are listed.

| Manufacturer | Scanner model | Image name | Software version | Gradient scheme | Source check (document, page) |
|---|---|---|---|---|---|
| `` | `prisma` | `axial mb dti` | `` | monopolar | ADNI3-Advanced-Prisma.pdf pp. 13–14 · 002_ADNI4_VE11C_Prisma_20220812.pdf pp. 24–25 · 003_ADNI4_VE11E_Prisma_20220901.pdf pp. 23–24 · 005_ADNI4_XA30_Prisma_20231101.pdf pp. 26–27 · 009_ADNI4_XA60_Prisma_20260128.pdf pp. 27–28 — «Diffusion Scheme: Monopolar», TE 71 ms |
| `` | `skyra` | `axial mb level 2` | `` | monopolar | 001_ADNI4_VE11C_Skyra_20230426.pdf pp. 24–25 («Axial MB Level 2 DTI PA (MSV22)», TE 71 ms) · 007_ADNI4_XA50_Adv_Skyra_20250506.pdf pp. 24–25 («Axial MB Level 2 dMRI PA (MSV25)», TE 91 ms) — «Monopolar» |
| `` | `vida` | `` | `xa50` | monopolar | 008_ADNI4_XA50_Vida_20250506.pdf pp. 24–25 («Axial MB Level 2 dMRI PA (MSV25)», Numaris/X VA50A, TE 85 ms) — «Monopolar» |
| `` | `vida` | `` | `va50` | monopolar | same document as above (only the spelling differs) |
| `` | `vida` | `` | `xa20` | bipolar | 004_ADNI4_XA20_Vida_20220901.pdf pp. 24–25 («Axial MB Level 2 dMRI PA (MSV21)», VA20A, TE 91 ms) · ADNI3-Advanced_Vida.pdf pp. 11–12 («Axial MB DTI s3 p2», VA20A, TE 91 ms) — «Bipolar» |
| `` | `vida` | `` | `va20` | bipolar | same documents as above (only the spelling differs) |
| `ge medical` | `` | `hb dmri` | `` | monopolar | 007_ADNI4_GE_29.1_MR750_Adv_32Nova_20220901.pdf p. 12 · 008_ADNI4_GE_Premiere_30_1_Adv_48ch_20250218.pdf p. 15 («Axial HB dMRI (MS21)») — «Dual Spin Echo: Off», TE «Minimum», 126 directions · b 2000 — interpretation (below) |
| `philips` | `` | `axial mb` | `` | monopolar | ADNI3_Philips_Adv_R56.pdf p. 9 («Axial MB DTI», actual TE 80 ms) · ADNI4_Advanced_Philips_5_6x_20221013.pdf p. 13 («Axial MB dMRI PA (MSV21)», actual TE 82 ms) · ADNI4_Advanced_Philips_5_6x_20240422.pdf pp. 39–41 (TE «shortest»; the protocol name could not be extracted as text) — «Diffusion mode: DTI», «sequence: SE» — interpretation (below) |

- Source check: on 2026-11-25 the documents above were downloaded from the MRI scanner protocols list on the ADNI website, and the text on the pages given in the table was read
  directly. Pages are PDF page numbers; for the Siemens documents they are the same as the printed page numbers. The documents are the versions with the sha256 (first 16 characters) below.
- Interpretation (the GE · Philips rows): the Siemens documents state Monopolar · Bipolar directly in the «Diffusion Scheme» cell. The GE · Philips documents
  have no such cell; GE gives «Dual Spin Echo: Off» and Philips gives «sequence: SE». Both are spin echoes with a single refocusing pulse, not a scheme that refocuses
  twice (Siemens Bipolar, GE Dual Spin Echo), so they are set to monopolar. These two rows are not the text of the source documents but an
  interpretation.
- The footer of the VE11C Skyra document (001) reads «SIEMENS MAGNETOM Prisma» (the document name · protocol folder say Skyra). It was read as a protocol for Skyra
  printed from a Prisma. The table row matches only when the scanner model in the header contains «skyra».
- Differences from the 2026-11-24 relayed summary (S92 section 3): all gradient-scheme values were the same. VE11C Skyra, which had no gradient scheme in the relayed summary, was filled in from the source document, and GE ·
  Philips were filled in by the interpretation above. For TE, the relayed «Philips 80/86 ms (2024)» was, in the source documents, the ADNI3 R56 document (80 ms main image · 86 ms
  reverse-phase image), and the ADNI4 2024 document gave «shortest» (no number). The table does not use TE, so the rules are not affected.
- After the pilot count, the only thing that may be changed is the text matching (the form in which manufacturer · scanner model · image name · software version are actually written in the header).
  Gradient-scheme values are changed only on the basis of protocol documents. Any change is recorded in section 8.

| Document | First 16 characters of sha256 |
|---|---|
| ADNI3-Advanced-Prisma.pdf | `68f708ea4e51b94a` |
| 002_ADNI4_VE11C_Prisma_20220812.pdf | `1b3d3cd9acb2368b` |
| 003_ADNI4_VE11E_Prisma_20220901.pdf | `59b17c13207b001b` |
| 005_ADNI4_XA30_Prisma_20231101.pdf | `08bbf580d8559372` |
| 009_ADNI4_XA60_Prisma_20260128.pdf | `17004d17213551b0` |
| 001_ADNI4_VE11C_Skyra_20230426.pdf | `fa14f53bf8ef0467` |
| 007_ADNI4_XA50_Adv_Skyra_20250506.pdf | `6b5bd6fe4683e567` |
| 008_ADNI4_XA50_Vida_20250506.pdf | `50aa4cdaa49a87d6` |
| 004_ADNI4_XA20_Vida_20220901.pdf | `204e7ff781ea2cb1` |
| ADNI3-Advanced_Vida.pdf | `8031cf99f13691f7` |
| 007_ADNI4_GE_29.1_MR750_Adv_32Nova_20220901.pdf | `3db4d6b6e269aa98` |
| 008_ADNI4_GE_Premiere_30_1_Adv_48ch_20250218.pdf | `3a67b029892701cd` |
| ADNI3_Philips_Adv_R56.pdf | `697a03335d7de519` |
| ADNI4_Advanced_Philips_5_6x_20221013.pdf | `63187d219062d777` |
| ADNI4_Advanced_Philips_5_6x_20240422.pdf | `774b28ef230dbb59` |

## 2. Included scans and included participants

- Included diffusion scans: scans with two or more shells other than 0, one of which has b ≥ 1500 s/mm² (the condition for fitting NODDI).
  IDA's DTI_DIRECTIONS is used only as a download filter; shells are counted from the .bval.
- Included participants: participants with an included diffusion scan and a FLAIR in the same session (same scan date). For each participant, only the earliest
  such session is used. If that session has several included diffusion scans, the one with the most diffusion-weighted volumes is used (if tied, the first in sidecar-name order).
- Sessions without a white-matter hyperintensities (WMH) mask (ADNI4 and others) use a mask made from the FLAIR with the segmentation method set in the plan, and this is
  flagged for each scanner group.

## 3. Scanner-group size and summary tables

- The scanner groups used in the analysis are those with 20 or more participants included under section 2. Scanner groups with fewer than 20 are excluded from the analysis, and only the number of such scanner groups and of their participants
  is reported.
- Rationale for 20: the meta-regression treats the standard error of each scanner-group mean as a known value. With 20 participants, the t critical value with 19 degrees of freedom (2.09) is 7 % larger
  than the normal critical value (1.96), and the relative error of the standard deviation estimate is about 16 % (1/√(2·19)), so this assumption does not depart much. (The number
  was set in the first draft; this rationale was written later at the request in S99.)
- Scanner groups are not merged after seeing results. The only merging set in advance is the TE rule of section 1 (a range of 5 ms or less is one scanner group) and leaving the software version out of
  the key.
- In summary tables, cells below 5 are masked as «<5». **Masking is not a privacy safeguard.** Totals are printed as well, so a masked cell
  can be revealed by subtraction. Session · participant counts per scanner are not individual-level data, and the agreement also allows publication of summary data. Masking
  is only an added layer that keeps single-person rows from showing.
- Output safety: before writing a summary, the script checks whether it contains any subject-ID pattern (3 digits, _S_, 4–5 digits), image-ID pattern (I + 5 or more digits), date, number with six or more
  digits, or path. If there is any, it writes nothing and stops. The tests confirm that deliberately planted IDs · dates · paths are caught.
  Numbers are printed with a comma every three digits (e.g., 29,105) so that they do not trip this check, and the head of each report gives the first 16 characters of the sha256 of the
  script that made the report, in groups of four.

## 4. Feasibility — which tier is run

Only scanner groups that pass section 3 are considered, and the first tier that applies, reading from the top, is run. Section 9 of the script prints the tier by the same rule.

- **Tier A — TE meta-regression.** When all three of the following hold:
  - 3 or more distinct TE levels. TE levels are counted from the scanner-group TEs (medians): starting from the lowest value, a value more than 5 ms
    above the first value of the current level starts a new level. With 3 levels, one straight line leaves 1 degree of freedom, so the straight-line assumption can be checked once.
  - The difference between the highest and the lowest scanner-group TE is 15 ms or more.
  - The standard deviation of scanner-group TEs weighted by number of participants (population formula) is 7.5 ms or more. The standard error of the intercept is then
    √(1 + (mean/standard deviation)²) times that of the weighted mean. At a mean of 75 ms this factor is about 10. For the eight ON-Harmony centers it is 7.14 (manuscript Table S13(f)).
- **Tier B — two-TE contrast (direction only).** When not A, and there are two scanner groups with the same manufacturer and the same gradient scheme (monopolar or bipolar) whose TEs
  differ by 15 ms or more. If there are several such pairs, the pair with the largest TE difference; if tied, the pair whose smaller group has more participants. The expected candidate is
  Siemens monopolar 71 ms (Prisma) vs 91 ms (Advanced Skyra · both monopolar in the source documents of section 1-1), but the choice is made by this rule.
- **Tier C — within-scanner-group analysis only (direction-agreement check).** When not A · B and there is at least one scanner group. For each scanner group, at its TE, it is checked only whether the directions of WMH vs
  normal white matter and of between-group differences agree with the model's predictions.
- **Tier D — excluded from G2.** When no scanner group has more than 20 participants. Only counts are reported.

At every tier, results are read only as «direction agreement and upper bound», because scanner model · gradient scheme · diffusion timing change together with TE
(the «timing follows TE» sentence in section 5.4 of the manuscript). Section 9 of the pilot count (2–3 participants per model) is D as expected, and the tier is read only
once, after the full download.

## 5. Diagnosis matching

Diagnoses for between-group comparisons are taken from DXSUM. Each session chosen under section 2 is matched to one diagnosis in the following order.

1. The DXSUM row of the same participant (RID) with the same visit code (the image's visit code = DXSUM's VISCODE2). If there are several such rows, the row whose exam
   date (EXAMDATE) is closest to the scan date.
2. If there is no row under 1, the DXSUM row of the same participant whose exam date is within ±90 days of the scan date and closest to it. If tied in distance, the earlier one.
3. If there is neither, no diagnosis: that participant is used only for the within-subject contrast (WMH vs normal white matter) and is excluded from between-group comparisons.

- Only codes 1 · 2 · 3 of the data dictionary (DXSUM.DIAGNOSIS in DATADIC) are used as diagnosis values. Rows with an empty cell or a value not in the dictionary are treated in matching
  as absent rows (such a row does not cause other rows to be skipped).

- Rationale for 90 days: it is shorter than half of ADNI's regular visit interval (6 months or 12 months), so the closest visit within the window does not spill over into a neighboring
  regular visit.
- The number of participants matched by each path (1 · 2 · 3) is reported as counts for each scanner group (with the masking of section 3).
- The column names (RID · VISCODE2 · EXAMDATE · the diagnosis column) are confirmed from the table's header row only. Rows containing values are not shown.
- This rule is fixed before the diagnosis values are seen. How the diagnostic categories (cognitively normal · mild cognitive impairment · dementia) are grouped for between-group comparisons
  is set in the comprehensive analysis plan.

## 6. Relation to the plan

This document takes sections 1–5 of the ADNI branch of the comprehensive analysis plan and fixes them in advance. The predictions and success criteria (the WMH vs normal white matter
NDI · FISO differences, the direction of the TE slope) are fixed before computing in the plan.

## 7. What was seen before the rules were set

- The Variable View graphs of IDA ARC Builder (series-level counts) were viewed (S98 section 1): a list of 16 variables,
  the DTI_DIRECTIONS distribution (mostly 41–42 · 55 · 48 directions · about 2,450 with 126–127 directions · fewer than 100 with 99–100 directions), DTI_TE
  spread over 55–105 ms (single-shell scans mixed in), and the top five DTI_MFR_MODEL values. The draft was written from a written summary of these only.
- The basis of the gradient-scheme table (section 1-1) is the public protocol documents on the ADNI website, not data. Those source documents were read directly
  on 2026-11-25 (S100).
- No one viewed the TE · number of participants per scanner group, the cross-table of TE and number of directions, participant-level counts, or diagnosis values.
- Changes made before the commit after seeing the summary above, and in response to check proposals: TE taken out of the key, with «split only when the range exceeds 5 ms» instead (the GE
  «minimum» hypothesis of S98 → S99 1), gradient scheme taken from the section 1-1 table instead of the header (S99 2), the pre-set contrast set by the section 4 rule instead of by naming, tiers A–D of section 4
  newly added (S98 section 3), the output safety check (S99 3), diagnosis matching (S99 4), the rationale for 20 and the masking sentences (S99 5). The numbers (3 · 15 ·
  7.5 · 20 · 90) were set not from the TE range in the summary above but from the manuscript's closed-form expression · the ON-Harmony reference · statistical reasoning · visit intervals.

## 8. Change record

(Only changes after the commit are recorded here.)

- 2026-11-25, after the R55 commit · before the count: the «output safety» sentence of section 3 — three-digit commas in report numbers, the script's sha256 at the head of each report.
  The scanner-group · size · tier · diagnosis matching rules and the fixed values were not changed. Reason: to use the same output check as the table summary script (`table_summary.py`)
  while keeping large numbers from tripping the «number with six or more digits» check, and to tie the version of the code that made a report to the report.
- 2026-11-26, before the pilot count: «number of participants with a reverse-phase diffusion image · field map in the same session» added to section 8 of the script, as descriptive output only.
  The reverse-phase image is found not by name but by the opposite phase-encoding direction on the same axis in the same session (in VE11C Skyra the main image and the AP image have
  different names). The scanner-group · size · tier · diagnosis matching rules and the fixed values were not changed.
- 2026-11-26, before the count: the processing targets were set — all participants of ADNI4 Prisma («Axial MB DTI PA (MSV21)», TE 71 ms) and ADNI4
  Advanced Skyra XA50 («Axial MB Level 2 dMRI PA (MSV25)», TE 91 ms) that enter under the scanner-group rules. The tier verdict rules and numbers are unchanged;
  if both series have more than 20 participants, the result is tier B of section 4 (same manufacturer · monopolar · TE difference 20 ms). Section 0 of the pilot summary checks whether the two series' manufacturer
  strings are the same (if they differ, the «same manufacturer» verdict for the tier B pair would be blocked by the spelling, so only the text matching is then changed and recorded here).
- 2026-11-26, after the Mac pilot summary (2 participants) · before processing: two implementation errors were repaired. (1) The script read the scanner model not from dcm2niix's BIDS key
  `ManufacturersModelName` but from another spelling, so all models in section 0 of the pilot summary were «not recorded». The script was changed to read both
  spellings. The key of section 1 is unchanged, and no scanner group or tier was set under this error (the pilot stopped with 0 processing targets). (2) Some XA-version
  sidecars have images with no phase-encoding sign (`PhaseEncodingDirection`), only the axis (`PhaseEncodingAxis`). Only in that case is the opposite partner chosen, among images in the same session ·
  on the same axis, by AP/PA in the image name; when the sidecar has the sign, the sign always takes precedence. The summary counts the two sources
  separately. The scanner-group · size · tier · diagnosis matching rules and the fixed values were not changed.
- 2026-11-26, after the table summary of the Mac pilot · before computing the diagnosis matching: one line, «only codes 1 · 2 · 3 of the data dictionary are used as diagnosis values», was
  added to section 5. The table summary (group counts only) showed that DXSUM's DIAGNOSIS has the value 10, which is not in the dictionary, only in TEAM-phase rows, and that it also has empty cells.
  The pairing of participant rows with diagnosis values was not viewed, and the matching order · window (90 days) · fixed values are unchanged. On the same day two summary displays were changed:
  quartiles in the scanner-group summary going outside the data range (negative times) (default method that extrapolates in small samples → a method that stays within the data), and section
  7 of the protocol summary recommending «convert again with -ba y» even for data already converted with -ba y (-ba y does not strip scanner · center keys → conversion again is recommended only when participant keys
  are present). Rules · numbers are unchanged.
- 2026-11-30, after the tier verdict · before seeing NODDI values: text matching (which section 1 allows) — the scanner-model string of the scanner-group key is matched: converted to lower case, a leading «magnetom» dropped, and «_» and repeated spaces turned into a single space (`protocol_summary.norm_model`). The only thing seen when deciding was one scanner-group table of the tier verdict
  report: the same series «Axial MB DTI PA (MSV21)» · shells 0/500/1000/2000 · 114 diffusion images · monopolar · TE 71 was split into four scanner groups by the scanner-model strings «Prisma_fit» (222) · «MAGNETOM Prisma Fit» (74) · «Prisma» (120) · «MAGNETOM Prisma» (55). NDI · ODI · FWF values were not viewed (the medians stay masked until frozen).
  Prisma and Prisma fit are different models and are not merged (this rule does not drop «fit»); other models (e.g., Skyra fit) are not merged either. The scanner-group · size · tier · diagnosis matching rules and the fixed values were not changed. Result: two scanner groups with 20 or more participants (prisma fit about 296 · prisma about 175), each analyzed separately (tier C). The tier report gives, below the scanner-group table, the original strings that were merged and their counts.
