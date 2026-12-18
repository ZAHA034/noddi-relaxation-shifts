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
