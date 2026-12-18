# Narrow prior-work searches, 2026-12-07

Purpose: re-search, narrowly, the two forms that the searches of 2026-11-02, 11-03, 11-17 and 12-02 (Supplementary Table S6) did not target, and scout prior work for candidate new settings (see ms/DESIGN_newframes_2026-12-07.md).

Targets:
- (T1) inverse reading of a reported NODDI group difference as the relaxation difference that alone produces it;
- (T2) b0 split into compartment signals by fitted fractions;
- (T3) site TE × group relaxation interaction under ComBat;
- (T4) TE dependence of other signal-fraction models;
- (T5) settings for new frames: iron-rich nuclei, longitudinal oedema, development.

No personal identifiers were used in any query.

## Rows

```
Query: PubMed "NODDI echo time relaxation bias"   Date: 2026-12-07
Opened: none (0 records)
Blocked: none
Stopped: no
Conclusion: 0 records.

Query: PubMed "neurite density T2 relaxation compartment group difference"   Date: 2026-12-07
Opened: 1 record, abstract (PMID 39320477, leukodystrophy quantitative MRI)
Blocked: none
Stopped: no
Conclusion: not relevant to T1.

Query: PubMed "diffusion relaxation white matter lesions intra-axonal T2 compartment"; "intra-axonal T2 lesions multi-echo diffusion"; "diffusion relaxation white matter hyperintensities compartment"; "harmonization diffusion echo time microstructure ComBat"; "NODDI iron deep gray matter neurite density R2*"; "neurite density index edema longitudinal pseudonormalization"   Date: 2026-12-07
Opened: none (0 records each)
Blocked: none
Stopped: no
Conclusion: 0 records each.

Query: PubMed "NODDI echo time" (11 records); "neurite density index echo time dependence" (2, subset)   Date: 2026-12-07
Opened: all 11 abstracts (metadata)
Blocked: none
Stopped: no
Conclusion: TE dependence of NDI is stated by Gong et al. 2020 (MTE-NODDI), the 2025 MTE-NODDI stroke paper and C-NODDI (2023); the MTE-NODDI glioblastoma paper (2025) applies the multi-TE model. None reads a reported group difference as a relaxation difference (T1).

Query: PubMed "free water fraction echo time"   Date: 2026-12-07
Opened: 52 records; 30 PMIDs returned; metadata fetched for 26, 20 returned and titles screened; 4 abstracts read (Molina-Romero 2018 MRM; Ferizi 2023 PMB; Farrher 2021 NeuroImage; Hedouin 2021 NeuroImage)
Blocked: none
Stopped: yes (page 2 of the 52 not fetched)
Conclusion: TE-dependent free-water elimination exists (Molina-Romero 2018; Farrher 2021, longitudinal stroke model in rats, which reports pseudo-normalisation of diffusivity and T2); Ferizi 2023 shows bias of the free-water fraction when compartment PD, T1 and T2 are ignored. None gives an inverse group reading.

Query: PubMed "echo time harmonization diffusion multi-site" (2); "T2 confound diffusion microstructure group differences" (4); "echo time dependence standard model white matter diffusion" (4)   Date: 2026-12-07
Opened: all 10 abstracts
Blocked: none
Stopped: no
Conclusion: none relevant to T1–T3 (preclinical ComBat across field strengths; DTI clinical papers).

Query: PubMed "NODDI substantia nigra Parkinson neurite density"   Date: 2026-12-07
Opened: 9 abstracts
Blocked: none
Stopped: no
Conclusion: lower nigral NDI/Vic in PD is reported (Kamagata 2016 Eur Radiol; Andica 2018), and one study measured QSM and NODDI in the same patients (Liu et al., Magn Reson Imaging 2026/2027: higher QSM with lower NDI in the left SNc in late-onset PD). None relates the NDI difference to iron-driven R2 change.

Query: Consensus (semantic; free plan, 3 results per query), six queries:
  (1) inverse T2 difference explaining NDI group difference;
  (2) b0 split by fitted fractions, proton density, lesions;
  (3) scanner TE bias with ComBat interaction;
  (4) development NODDI T2 maturation;
  (5) partial identification bounds in MRI microstructure;
  (6) optimal TE selection with CRLB and compartment T2.
Date: 2026-12-07
Opened: 18 records, abstracts in the result
Blocked: none
Stopped: yes (plan cap of 3 results per query)
Conclusion:
  (1) returns Gong 2020, Veraart 2018 TEdDI and multi-TE SANDI (ISMRM 2024), none with an inverse reading.
  (2) returns Ferizi 2023, Molina-Romero 2018 and SANDI.
  (3) returns Kim 2024 (J Med Imaging; ComBat assumptions), Fortin 2017 and Richter 2022; none on TE × group.
  (4) returns developmental NODDI with no relaxation correction.
  (5) nothing relevant.
  (6) returns Lampinen 2020 (CRLB-optimised b, b-shape and TE sampling) and Stabinska 2026 (T2-IVIM protocol optimisation).

Query: OpenAlex title search "echo time dependence free water diffusion tensor imaging"; "relaxation-weighted signal fractions diffusion group differences bias"   Date: 2026-12-07
Opened: 30 titles
Blocked: none
Stopped: no
Conclusion: the IVIM analogue is established: Jerome et al. 2016 PMB (extended T2-IVIM for the TE dependence of the pseudo-diffusion fraction); relaxation-VERDICT (2023). No inverse group reading.

Query: web search (4 queries): ISMRM abstracts on NODDI TE/T2 confound in patient groups; WMH multi-echo diffusion compartmental T2 NODDI; TE differences between sites under ComBat; free water in substantia nigra with TE/iron   Date: 2026-12-07
Opened: search summaries only (search-summary), then 4 pages read directly (below)
Blocked: none at search level
Stopped: no
Conclusion: see the page rows.

Query: page reads (abstract level)   Date: 2026-12-07
Opened:
  - ISMRM 2020 #4422, Gong, Tong, He, Zhong, Zhang, «TE-dependence of NODDI-derived parameters and its modelling with compartmental T2 relaxation times»: states that the method «could be useful in investigating diseases where changes of T2 and signal fraction interact»; no inverse formula.
  - ISMRM 2022 #2846, Alsameen et al., «NODDI-FAST derived parameters are echo-time independent»: NDI from NODDI is TE-dependent; no group study.
  - arXiv 2510.24879: NODDI factor analysis and cognition; not relevant.
  - arXiv 2505.14722, Jodoin et al., «ComBAT Harmonization for diffusion MRI: Challenges and Best Practices»: states that covariate effects «must be consistent across all harmonization sites»; no TE discussion found in the part read.
Blocked: Southampton MRFest poster (Zou; ComBat on single-site multi-TE diffusion data), HTTP 403
Stopped: no
Conclusion: within these abstracts, the confound is stated in the forward direction only.

```

## Conclusion within what was opened

Status: cited. Access: abstract-only, except the four pages read directly.

- **Forward direction is well documented.** The TE dependence of NDI and of other signal fractions is established for NODDI, free water, IVIM and SANDI. That T2 and signal-fraction changes can interact in disease is stated in the forward direction (Gong et al. ISMRM 2020).
- **What was not found.** In the sources that loaded, no study converted a reported group difference into the relaxation difference that alone produces it (T1). None split the measured b0 by fitted fractions as a second equation (T2). None stated a site TE × group relaxation interaction under ComBat (T3).
- **What was not searched or not opened.** Google Scholar, Scopus, Web of Science, Embase, full ISMRM/OHBM proceedings (only abstract pages found through web search) and full texts. The Zou poster was blocked.
- **Not claimed.** This search does not show that no such work exists.
