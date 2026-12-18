# Search log (2026-11-28; topic terms only, no personal or project information in any query)

Tools: PubMed (search_articles, get_article_metadata, get_full_text_article = PMC), reference-lookup verify_reference (OpenAlex). Consensus was not used here.

## Task 1: primary sources (full text opened by the PubMed full-text tool, PMC)
| Source | PMID / PMCID | Opened | Notes |
|---|---|---|---|
| Lampinen et al. 2019, Hum Brain Mapp | 30802367 / PMC6503974 | full text, 65.8 k characters | Tables 2, 3, 4, 5 read as text |
| Lampinen et al. 2020, Magn Reson Med | 32141131 / PMC7652211 | full text, 52.0 k characters | Tables 2, 3 read as text; figures not seen (Fig 6 outlier lesion not identified) |
Bibliographic records copied from the PubMed metadata: see PREDICTION.md section 0 and values.csv.

## Task 4: literature preview (PubMed search_articles; the tool ANDs all terms)
| # | Query | Hits |
|---|---|---|
| 1 | NODDI white matter hyperintensities normal-appearing white matter neurite density | 3 (Chen 2025 MOGAD/NMOSD; Caranova 2023 MS review; Billiet 2014 NF1) |
| 2 | neurite orientation dispersion density imaging cerebral small vessel disease white matter hyperintensity | 8 (Le Grand 2024, Cai 2026, Jochems 2024, Zhuo 2026, Shi 2022 bibliometric, Alvim 2026, James 2023, Kremneva 2026) |
| 3 | NODDI NDI white matter hyperintensities compared with normal-appearing white matter (from 2015) | 1 (Caranova 2023) |
| 4 | NODDI isotropic volume fraction white matter hyperintensity lesion aging | 0 |
| 5 | NODDI leukoaraiosis | 4 (Kato 2022 MS/NMOSD; Konieczny 2021; Anaby 2022 TSC; Haykal 2022 glaucoma) |
| 6 | NODDI "white matter hyperintensities" | 10 (Brett 2024; Yue 2026; Bussy 2026; Faubion 2025; Wartolowska 2022; Rudolph 2026 and its medRxiv version; Mak 2026; Le Grand 2024; Kremneva 2026) |
| 7 | diffusion MRI multi-compartment white matter hyperintensity penumbra neurite density free water | 0 |
| 8 | NODDI small vessel disease white matter lesions neurite density index | 1 (PMID 41457927; title not fetched, not used) |
| 9 | NODDI Alzheimer white matter hyperintensity lesion microstructure | 1 (Mak 2026) |
Metadata (abstract) read for about 24 records. Full text opened: Jochems 2024 (PMC11056146), the only record with a within-person WMH vs NAWM NDI and FWF contrast found in the abstracts. Bussy 2026 (Brain, 10.1093/brain/awag200) has no PMC full text; its abstract has no numbers. Konieczny 2021 (Neurology) abstract reports no WMH vs NAWM NODDI contrast; full text not opened (no PMC id in the record). Billiet 2014 (NF1 UBOs, multi-shell NODDI plus multicomponent T2) is not age-related WMH and was not read beyond the abstract. Mak 2026, Brett 2024, Yue 2026, Kremneva 2026, Zhuo 2026: abstracts only; none read for a WMH-NAWM NDI number.
Reference check: Jochems 2024 verified by DOI in OpenAlex (status partial only because no authors were submitted; title and year agree, 'problems' empty).
Not searched: bioRxiv/medRxiv by keyword, conference abstracts, Google Scholar, ADNI-based NODDI WMH reports. The count of studies found is a count for these tools and queries, not for the literature.
