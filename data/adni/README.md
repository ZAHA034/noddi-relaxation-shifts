# Patient data (ADNI): group-level tables

Group-level outputs of the ADNI branch (`decomp/adni/`), as written by its report scripts. No image, participant identifier, date of birth, scan date or participant-level value is stored here; ADNI data are available from adni.loni.usc.edu under its data use agreement. Each table names the script that wrote it and the first characters of that script's SHA-256, which is why the code in `decomp/adni/` is byte-identical to the version that ran.

| File | Contents | Article |
|---|---|---|
| `tier_summary.md` | Feasibility tier of the scanner groups | S9.1 |
| `dx_match_summary.md` | Diagnosis matching | S9.1 |
| `wmh_segment_summary.md`, `wmh_register_summary.md`, `roi_masks_summary.md` | Lesion segmentation, registration check, ROI masks | S9.1, S9.3; Table S7 (a), (b) |
| `qc_summary.md` | Quality gates | S9.3; Table S7 (a) |
| `results.md` | Primary results, sensitivity analyses and exploration (tables T1–T10 of the plan) | Section 4.3; Table 1; S9.4; Table S7 (b), (c) |
| `posthoc_b0.md` | Compartment signals from the mean b0 (plan 18-4) | Section 4.3; Fig. 3; S9.6; Table S7 (d) |
| `posthoc_checks.md` | Further checks of the within-person contrasts (plan 18-5) | S9.7; Table S7 (e)–(g) |
| `replication_rep19_2026-12-04.md`, `tier_rep19_2026-12-04.md`, `wmh_register_rep19_2026-12-04.md` | Registered replication (plan 19; osf.io/arvt2) | Sections 4.3, 5.1; S9.8; Table S7 (h), (i) |

Data used in preparation of this article were obtained from the Alzheimer's Disease Neuroimaging Initiative (ADNI) database (adni.loni.usc.edu). The tables were checked by their scripts for participant identifiers, dates, image numbers, long numbers and paths before they left the analysis computer, and cells of fewer than five participants are shown as «<5», except the number of registration failures among twenty randomly drawn participants, which the plan requires as an exact count (plan section 13).
| `replication_rep19fm.md`, `fmap19_branch_rep19fm.md` | Field-map diagnostic of the replication (plan 19-6) | Section 4.3; S9.8; Table S7 (j) |
