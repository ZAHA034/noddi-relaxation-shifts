# Figures of the article

Each figure with the script that drew it and the file of plotted values. The scripts are as run: they read the working layout of the project (ledger files, group tables, outputs of the analyses, text of the supplement), so they do not run from this repository as they stand; the values files hold the plotted values.

| Figure | File | Script | Values |
|---|---|---|---|
| Fig. 1 | `figures/v64/Fig1_v65.pdf` | `figures/v64/scripts/fig1_v65.py` (with `common_v45.py`, `common_v45b.py`) | `figures/v64/Fig1_v65_values.json` |
| Fig. 2 | `figures/v64/Fig2_v64.pdf` | `figures/v64/scripts/fig2_v64.py` | `figures/v64/Fig2_v64_values.json` |
| Fig. 3 | `figures/v64/Fig3_v45c.pdf` | `figures/v64/scripts/fig3_v45c.py` (reads the values of `figures/v64_supplement/scripts/fig3_v41.py`) | `figures/v64/Fig3_v45c_values.json`, `figures/v64_supplement/Fig3_v41_values.json` |
| Fig. 4 | `figures/v64/Fig4_v45c.pdf` | `figures/v64/scripts/fig4_v45c.py` (reads the values of `figures/v64_supplement/scripts/fig4_v41.py`) | `figures/v64/Fig4_v45c_values.json`, `figures/v64_supplement/Fig4_v41_values.csv` and `.json` |
| Fig. S1 | `F1_maps` (the file is in the supplementary material) | `decomp/manuscript/figures/src/make_F1.py` | read from processed images, which are not deposited |
| Fig. S2 | `figures/v64_supplement/FigS2_logratio_v41.pdf` | `figures/v64_supplement/scripts/figS2_logratio_v41.py` | `figures/v64_supplement/FigS2_values_v41.md` |
| Fig. S3 | `figures/v64_supplement/FigS3_power_v42.pdf` | `figures/v64_supplement/scripts/figS3_power_v42.py` | `figures/v64_supplement/FigS3_power_v42_values.json` |
| Fig. S4 | `F5_scanners` (in the supplementary material) | `decomp/manuscript/figures/src/make_F5.py` | described in the header of the script |
| Fig. S5 | `F6_te` (in the supplementary material) | `decomp/manuscript/figures/src/make_F6.py` | described in the header of the script |
| Fig. S6 | `figures/v64_supplement/FigS_nomogram_both_v41.pdf` | `figures/v64_supplement/scripts/figS_nomogram_both_v41.py` | `figures/v64_supplement/FigS_nomogram_both_v41_values.json` |
| Fig. S7 | `figures/v64_supplement/FigS7_field_v42.pdf` | `figures/v64_supplement/scripts/figS7_field_v42.py` | `figures/v64_supplement/FigS7_field_v42_values.json` |

`figures/v64_supplement/scripts/house_style_v41.py` and `nomogram_common_v41.py` are the shared style and nomogram code. The folders `figures/v36/` and `figures/v36_design_simulation/` hold earlier scripts and value files that the current scripts read as inputs (grid and values of the field of Fig. S7, points of the nomogram, earlier design-simulation values); their rendered figures were superseded and are not deposited. The suffixes (v18 to v64) are revision labels of the manuscript at which each script was last changed.
