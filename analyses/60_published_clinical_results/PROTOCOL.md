# PROTOCOL — NDI × TE literature audit (written before any NDI value was extracted)

Date written: see PROTOCOL.sha256. Changes after the hash go to AMENDMENTS.md only.

## Aim
Systematic table of published patient–control (or lesion–NAWM) differences in white-matter NODDI NDI (ICVF, Vic, ficvf), each with the acquisition TE, to compute the relaxation sensitivity value (manuscript Section 2.4, Table 3, S-M13) and to run exploratory TE-association analyses.

## Scope and priority
1 multiple sclerosis (NAWM; lesions separately); 2 cerebral small vessel disease / WMH (NAWM, WMH); 3 Alzheimer's disease / MCI (white matter). Only if time remains: Parkinson, stroke, schizophrenia/MDD, ALS, TBI (table only, no analysis).

## Databases / tools
PubMed (search_articles, get_article_metadata, convert_article_ids, get_full_text_article for PMC open full texts), Consensus (semantic search, 3 records per call), reference lookup (DOI metadata). Every query with date and hit count in search_log.md. External requests contain topic terms only.
Search strings (PubMed, Title/Abstract; adapted per disease):
- S1: (NODDI OR "neurite orientation dispersion and density imaging") AND "multiple sclerosis"
- S2: (NODDI OR "neurite orientation dispersion and density imaging") AND ("small vessel disease" OR "white matter hyperintensit*" OR "leukoaraiosis" OR "vascular cognitive impairment")
- S3: (NODDI OR "neurite orientation dispersion and density imaging") AND ("Alzheimer" OR "mild cognitive impairment")
- S4 (extension, only if time): same NODDI term AND (Parkinson OR stroke OR schizophrenia OR "major depress*" OR "amyotrophic lateral sclerosis" OR "traumatic brain injury")
- Citation snowballing from included papers and reviews (reviews used only to find studies).
Screening: titles/abstracts; then full text via PMC when open (the only full-text route available; non-PMC papers stay abstract-only or "not accessible").

## Inclusion
Human; single-TE NODDI (fitter stated if given); white-matter region, skeleton, tract set or whole white matter; patient and control (or lesion and NAWM) group means of NDI/ICVF printed as numbers in text or tables (not read from figures); TE reported or recoverable from a cited protocol (flagged "TE from cited protocol"); field strength recorded (3 T primary; other fields flagged and kept out of the main analyses).
## Exclusion
Animal; ex vivo; grey-matter-only; multi-TE or relaxation-corrected NODDI; reviews and preprints without peer review (preprints noted but excluded); no group means (only coefficients or figures) -> excluded "no printed means"; no TE -> "TE unrecoverable".
Journal quartile is recorded (venue column) and NOT an inclusion criterion (differs from S-M13, which used Q1 only; this extension keeps all rows and marks the venue; S-M13's rows remain a subset).

## Row selection (study × region)
Following S-M13: where a whole/global white-matter (or whole skeleton) value is printed, that row is primary. Otherwise the region set the study itself names as primary (e.g. primary outcome, a-priori ROIs); if none is named, all printed regions are listed as rows flagged "all regions" and the study contributes the MEDIAN of its region-level d to analyses (one point per study × tissue class). Never chosen by effect size. Studies with several patient groups vs the same controls: one row per patient group (disease/tissue class differs), flagged as sharing controls; in analyses sharing controls counts as one cohort (distinct-cohort rule below). Lesion-vs-NAWM (within-patient) comparisons form their own tissue class "lesion".

## Extraction fields
Full reference as in bibliographic record (title, authors, journal, year, DOI, PMID); disease; tissue class (NAWM / lesion / WMH / WM-global / WM-other); n patients, n controls; mean ages; scanner vendor/model; field; TE, TR, b-values; fitter; region; NDI control mean (SD) and patient mean (SD) with location (table/page/section); raw or covariate-adjusted; venue. Each numeric value labelled "full text" / "abstract only" / "not accessible". Abstract-only rows kept, flagged, excluded from main computations. Nothing from memory; unconfirmed rows are "candidate, unconfirmed".

## Computation (manuscript Section 2.4 / S-M13)
d = logit(NDI_patient) − logit(NDI_control); sensitivity value d/TE (s^-1). Control T2,in = 82.5 ms, T2,en = 52 ms. Extra-neurite lengthening with intra unchanged: 1/T2en' = 1/T2en + d/TE; % = T2en'/T2en − 1. Both compartments by common factor k: 1/k = 1 + (d/TE)/(1/T2en − 1/T2in); "no solution" if 1/k <= 0; % = k − 1. Sign: negative = lengthening needed (NDI lower in patients); positive d gives shortening (reported as negative %). Known-answer test: reproduce Table 3 (91 ms 0.60→0.57: −1.36, 7.6 %, 23.6 %; 88 ms 0.58→0.54: −1.85, 10.6, 35.1; 89 ms 0.6277→0.6223: −0.26, 1.4, 3.8) within rounding; if not, stop.

## Exploratory analyses (labelled exploratory)
Per disease × tissue class with >= 5 full-text rows from distinct cohorts and 3 T (main set):
1. Distribution of required extra-neurite lengthening: median, range (lengthening defined as magnitude where NDI lower in patients; sign kept).
2. Association of d with TE. Because the model predicts d = TE·(ΔΔR2) for relaxation (slope through the origin) and no TE dependence for a fraction difference, report (a) Spearman rank correlation of d with TE (unweighted) with a bootstrap 95 % interval over studies; (b) weighted least squares of d on TE with intercept (inverse-variance weights from delta-method sampling variance of the logit difference using SDs and ns where printed; SD missing -> study excluded from the weighted analysis, not imputed), with 95 % interval from a t distribution on k−2 df implemented in numpy and cross-checked by bootstrap; (c) weighted slope through the origin.
3. Confounding of TE with vendor: cross-tabulation of TE class by vendor, and Cramér-style counts; state honestly.
4. Leave-one-study-out range of the slope.
5. Comparison with predicted slope for a relaxation difference: 9.84 % bulk-T2 illustration assigned to the extra-neurite compartment (d/TE from the model), and the slope that would be excluded / not excluded at the interval's limits (minimum detectable). With heterogeneous cohorts a null is uninformative about small effects; stated in AUDIT.md.
Figure: x = TE, y = required extra-neurite lengthening (%), marker by disease × tissue class, horizontal bands for bulk T2 changes of Table 3 (Bonnier 2014: 0.5–2.8 % for MS NAWM; Brandhofe 2021: 9.84 % for NAWM in small vessel disease).
