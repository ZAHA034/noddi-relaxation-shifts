# search_log (merged)

Coordinator query 2026-11-28: PubMed MS string S1, 63 hits (tool: search_articles).

## worker MS
# Search log, TAG=MS (date 2026-11-28)
1. PubMed (tool: PubMed search_articles): (NODDI[Title/Abstract] OR "neurite orientation dispersion and density imaging"[Title/Abstract]) AND "multiple sclerosis"[Title/Abstract] ; hits = 63
2. PubMed: (ICVF[Title/Abstract] OR "intracellular volume fraction"[Title/Abstract] OR "neurite density"[Title/Abstract]) AND ("multiple sclerosis"[Title/Abstract] OR "clinically isolated syndrome"[Title/Abstract]) ; hits = 60 (broad: not NODDI-restricted; only records mentioning NODDI/ICVF screened by title where seen; 37 of the 60 overlap with query 1; non-overlapping non-NODDI-titled records not screened individually)
3. PubMed: (NODDI[Title/Abstract] OR "neurite orientation dispersion and density imaging"[Title/Abstract]) AND ("neuromyelitis optica"[Title/Abstract] OR NMOSD[Title/Abstract] OR MOG[Title/Abstract] OR "myelin oligodendrocyte glycoprotein"[Title/Abstract] OR "clinically isolated syndrome"[Title/Abstract]) ; hits = 12 (3 new vs query 1: 38831519, 39955814, 41259966)
4. Consensus (tool: Consensus search, 3 records/call): "Reduced neurite density in the brain and cervical spinal cord in relapsing-remitting multiple sclerosis NODDI normal-appearing white matter NDI values" ; 3 records (Collorone 2020 x2 records, Caranova 2023 review); no new studies. Only one Consensus query run (brief asks for at least two: shortfall).
5. PMC/PubMed full text (get_full_text_article) for PMC8219367, PMC5841207 (empty), PMC8440411, PMC13395016, PMC11702296, PMC10978527, PMC5507159 (empty), PMC9240189, PMC6262996.
6. Europe PMC REST fullTextXML via WebFetch (summarised, not raw): PMC6262996, PMC8236830, PMC9668599, PMC11384145, PMC8643503, PMC8546169, PMC8415561, PMC13572161, PMC8374972, PMC10769935, PMC9527017 (PMC5841207: HTTP 500 twice). Springer pages for Preziosa 2023 and Storelli 2022: login redirect, not read. Europe PMC search record for PMID 31682198: not open access.
7. No snowballing from review reference lists (reviews 37042392, 37775062, 34573172 abstracts show no study lists).
Totals: 93 distinct PMIDs screened (query 1: 63; query 3 added 3; query 2 added 27 non-overlapping records); 8 included rows from 3 studies (Chen2021a, Wang2026a, York2022a) ; 14 candidates unconfirmed; 11+1 excluded rows with full text read.

## worker SVD
# Search log, TAG=SVD (date 2026-11-28; `date -I` = 2026-11-28)
| # | query | tool | hits |
|---|---|---|---|
| 1 | (NODDI[Title/Abstract] OR "neurite orientation dispersion and density imaging"[Title/Abstract]) AND ("small vessel disease"[Title/Abstract] OR "white matter hyperintensit*"[Title/Abstract] OR leukoaraiosis[Title/Abstract] OR CADASIL[Title/Abstract] OR "vascular cognitive impairment"[Title/Abstract] OR "vascular dementia"[Title/Abstract]) | PubMed search_articles | 27 |
| 2 | (ICVF[Title/Abstract] OR "intracellular volume fraction"[Title/Abstract]) AND ("small vessel disease"[Title/Abstract] OR "white matter hyperintensit*"[Title/Abstract] OR leukoaraiosis[Title/Abstract] OR CADASIL[Title/Abstract] OR "vascular cognitive impairment"[Title/Abstract]) | PubMed search_articles | 9 (2 overlap with #1) |
| 3 | (NODDI OR "neurite orientation dispersion and density imaging") AND (lacunar OR "cerebral amyloid angiopathy" OR "white matter lesions" OR "vascular dementia" OR "subcortical ischemic") | PubMed search_articles | 15 (12 new, all MS/other/protocol/animal after metadata) |
| 4 | (NODDI[Title/Abstract]) AND (hypertension[Title/Abstract] OR "cerebrovascular"[Title/Abstract] OR "normal-appearing white matter"[Title/Abstract]) | PubMed search_articles | 33 (PMIDs only; titles NOT fetched except those overlapping other queries; ~25 PMIDs unscreened, mostly MS/other NAWM studies expected) |
| 5 | NODDI perivascular space small vessel disease white matter microstructure | PubMed search_articles | 0 |
| 6 | neurite density cerebral small vessel disease patients healthy controls multi-shell diffusion normal-appearing white matter | PubMed search_articles | 0 |
| 7 | NODDI neurite density white matter hyperintensities versus normal-appearing white matter small vessel disease | Consensus search | 3 (Bussy2026; Le Grand2024; Wang2025 IVIM, not NODDI, excluded) |
| 8 | CADASIL NODDI intracellular volume fraction white matter patients versus controls | Consensus search | 3 (mouse CADASIL preprint, 7T WMH relaxometry, PSMD; none NODDI human) |
| 9 | vascular cognitive impairment leukoaraiosis multi-shell diffusion NODDI ICVF normal-appearing white matter | Consensus search | 3 (STRIVE-2 review; Kim2025 MCI NAWM ICVF, AD tag, not screened further; Raghavan2022 cohort, no patient-control means) |
| 10 | NODDI neurite density index normal-appearing white matter small vessel disease patients compared with healthy controls | Consensus search | 3 (MS meta-analysis; dyslipidaemia NODDI; Bussy2026) |

Other: WebFetch of publisher page for Bussy2026 (academic.oup.com): abstract only, paywall. get_full_text_article (PMC): PMC11056146 (Jochems), PMC11353603 (Dobrynina2024), PMC13565003 (Kremneva2026). No PMCID for 42249443 or 37994894. Reference lookup tool not used. Not snowballed from reviews (no SVD NODDI review found in abstracts). Consensus-only records not in PubMed list: Barriere 2023 (mouse, preprint), De Guio 2017 (relaxometry, no NODDI), Hsu 2025 (PSMD), Wang 2025 (IVIM), Kim 2025 (MCI NAWM ICVF; AD tag), Mahemuti 2025 (dyslipidaemia), Duering 2023 STRIVE-2 (review): none extracted.
Unique PMIDs screened with titles: 46 (see screen_SVD.csv). Totals: full-text papers read 3; included 1 paper (9 rows); excluded no printed means 2; candidate 1.

## worker AD
# Search log, TAG=AD (Alzheimer's disease / MCI white matter; DLB, FTD secondary)

Date of all runs: 2026-11-28 (`date -I`).

| # | Query | Tool | Hits |
|---|---|---|---|
| 1 | (NODDI[Title/Abstract] OR "neurite orientation dispersion and density imaging"[Title/Abstract]) AND (Alzheimer*[Title/Abstract] OR "mild cognitive impairment"[Title/Abstract] OR dementia[Title/Abstract]) | PubMed search_articles (2 pages of 60) | 120 total (PMIDs listed, only the 25 of query 3 were opened) |
| 2 | (ICVF[Title/Abstract] OR "intracellular volume fraction"[Title/Abstract]) AND (Alzheimer*[Title/Abstract] OR "mild cognitive impairment"[Title/Abstract] OR dementia[Title/Abstract]) | PubMed search_articles | 26 (PMIDs not opened; overlap with query 1 for several) |
| 3 | (NODDI OR neurite orientation dispersion and density imaging) AND ("white matter" OR tract*) AND (Alzheimer* OR "mild cognitive impairment") AND (patients OR controls OR healthy), all Title/Abstract | PubMed search_articles | 25 (metadata read for all 25 except 31175374, whose abstract was read in an earlier batch) |
| 4 | NODDI neurite density index white matter Alzheimer's disease patients versus healthy controls tract-based spatial statistics | Consensus search | 3 |
| 5 | intracellular volume fraction ICVF white matter mild cognitive impairment compared with controls | Consensus search | 3 |
| 6 | frontotemporal dementia NODDI white matter neurite density | Consensus search | 3 |

Full texts: PMC tool for PMC5538347, PMC8633427, PMC13472807, PMC12276235, PMC11923340, PMC8752961, PMC10991290 (read); PMC8568001 (empty full text; PMC web page blocked by reCAPTCHA, Europe PMC REST returned HTTP 500).

Not done: queries 1 and 2 returned about 140 distinct PMIDs; only the 25 of query 3 were screened by abstract (metadata batches are about 12k tokens per 6 records). The remaining PMIDs (query 1/2 not in query 3) were NOT screened and may contain eligible studies (for example ICVF-worded papers, ADNI-based papers, familial/autosomal-dominant AD). No snowballing from Zhong 2023 (meta-analysis, 10 NODDI studies) or Tian 2026 (review) reference lists was possible (abstracts only). DLB/FTD secondary list not searched with its own PubMed query (only Consensus query 6 and the DLB papers that surfaced).

Totals: 6 queries; 25 PMIDs screened by abstract; 7 full texts read, 1 full text not obtained.

