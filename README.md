# Neurite loss or compartmental relaxation? Identifiability and a relaxation sensitivity value for group differences in single-echo-time NODDI

Code, records and derived data for the article of the same title.

- figshare: https://doi.org/10.6084/m9.figshare.35386591 (this repository together with the frozen weights, the simulated test data and the stored simulation fits)
- GitHub: https://github.com/ZAHA034/noddi-relaxation-shifts (this repository without those files)

No participant image is stored here. The public source images are available from their own repositories (see [data/README.md](data/README.md)). For the patient data (ADNI), only the analysis code, the frozen analysis plan and group-level tables are deposited; ADNI data are available from adni.loni.usc.edu under its data use agreement.

**Where to start.** [docs/deposit_index.md](docs/deposit_index.md) lists every place where the article or its supplementary material points to the deposit, with the files that hold what it names. [docs/analysis_register.md](docs/analysis_register.md) lists every analysis of Supplementary Table S5 with its plan, its definition and first-computation times and its folder.

**Names.** The article uses descriptive names; the code and records keep their working identifiers. The auxiliary simulation-trained estimator of the article (Supplementary Table S3, test T1; described in the deposit, Supplementary S8.2) is "the judge" here, and the fitter simulations of Supplementary S1, S2.5 and S6.3 are "the measurement-function environment" here. These and the other identifiers are listed in [docs/identifiers.md](docs/identifiers.md). Records written before submission cite the supplementary material by the numbers of an earlier draft (for example «S-M9» or «Table S17»); [docs/deposit_index.md](docs/deposit_index.md) uses the published numbers.

## What is here

| Path | Contents |
|---|---|
| `docs/` | English documents: the index of the deposit and the register of analyses (above); the fixed analysis document (`fixed_analysis_document.md`), the judge specification and computation record (`judge_specification.md`, `judge_computation_record.md`) and the verdict record (`verdict_record.md`); the dated plans of the later analyses (`post_verdict_plan.md`, `environment_analysis_plan.md`, `s73_*.md`, `design_sim_analysis_plan.md`, `design_sim_m6_plan.md`, `age_te_analysis_plan.md`, `age_te_e1_decision.md`, `rsv_table_plan.md`); the ADNI analysis plan, grouping rule and replication registration (`adni_analysis_plan.md`, `adni_grouping_rule.md`, `adni_replication_registration.md`); the commits and SHA-256 values of the fixed products (`fixed_products_and_commits.md`); clock times, deviation records and other details the supplementary material points to (`supplement_details.md`); the table of registered predictions and recorded outcomes of the earlier study of the same data (`earlier_study_outcomes.md`; osf.io/5juwv, none of whose predictions this article tests); identifiers, a guide to the Python files (`code_guide.md`) and a glossary of the Korean words that remain in result files and code (`glossary.md`) |
| `reproduce/` | The reproduction scripts described below |
| `data/` | Derived ROI values and other result tables of the public data, scheme files ([data/README.md](data/README.md)); group-level tables of the patient data in `data/adni/` ([README](data/adni/README.md)) |
| `ledger/` | Every number of the article that carries a ledger identifier, with its source (`numbers.csv`, `selectors.csv`); `ledger/sources/` keeps copies of cited working records, cut to the cited lines or words and in their original language; `ledger/derived/` holds the scripts that computed derived values from stored outputs, with their outputs, as they were run |
| `records/` | Literature search log, access records, the Tong run record |
| `decomp/stage1/`, `decomp/fixed/` | Signal generator, algebraic cards and predictions |
| `decomp/s4/` | The judge: simulation, training, validation |
| `decomp/remeasure/` | Image processing, ROI extraction and the tests fixed before computing. `MEASUREMENT_FIXED.md` is the fixed analysis document (Korean original; English in `docs/`) |
| `decomp/relaxsens/` | The relaxation sensitivity value, the intra-neurite b0 equation and the joint relaxation-only region (Sections 2 and 4 of the article) |
| `decomp/rules_env/` | The measurement-function environment; outputs in `decomp/results/rules_env/` |
| `decomp/results/` | Stored results. `decomp/results/remeasure/judgements.json` is the verdict record (English in `docs/`) |
| `decomp/explore/` | Analyses after the verdict, as run ([README](decomp/explore/README.md) there) |
| `decomp/design_sim/` | The multi-site design simulation (Supplementary S3) at the level of the signal model, with its addendum M6 (`PLAN_M6.md`, Korean original; English in `docs/`). Outputs in `decomp/results/design_sim/` and `decomp/results/design_sim_m6/` |
| `decomp/age_te/` | The age × TE analysis: plan (`ANALYSIS_PLAN.md`, Korean original; English in `docs/`) and code. Output in `decomp/results/age_te/`; no participant information is stored |
| `decomp/adni/` | The patient-data (ADNI) branch: processing, analysis and report code, the frozen plan `ANALYSIS_PLAN.md` and the grouping rule `GROUPING_RULE.md` (Korean originals that the code reads; English in `docs/`) |
| `decomp/v4_recompute/` | Recomputes the calibration test of the judge for its main condition or chosen pairs; `CRITERIA.md` gives the comparison rules |
| `decomp/plans/` | Korean original of the dated plan of the analyses after the verdict, as cited by the ledger (English in `docs/post_verdict_plan.md`) |
| `decomp/manuscript/` | Figure scripts of an earlier draft that drew the supplementary figures S1, S4 and S5 (and an earlier form of S2) ([figures/README.md](decomp/manuscript/figures/README.md)), checks of the environment numbers (`checks/`), and a summary of the judge's cards |
| `analyses/` | Analyses 60–69 of Table S5, the calibration at fitter output (Supplementary S2.7) and the analyses that support the patient data: plans fixed before computing, code as run, outputs and read logs ([README](analyses/README.md)) |
| `figures/` | Figs. 1–4 of the article and supplementary figures S2, S3, S6 and S7, with their scripts and plotted values ([README](figures/README.md)) |
| `dmri_cov/` | The package that `pyproject.toml` installs, from the project of the earlier study. The code of this article does not import it; its `coverage/` modules are kept because `prereg/scripts/lockd/` refers to them |
| `envs/reference/` | Locked environment of the reference fitting tools (AMICO) |
| `prereg/` | Files of the earlier registered study of the same ON-Harmony data (osf.io/5juwv) that the code reads. The folder name is fixed by the locked code. The analyses of the public data in this article were not preregistered; their rules were fixed before computing in the fixed analysis document. The folder also holds scripts of the earlier study that the code cites (`prereg/scripts/`, kept as records; those in `lockd/` import modules of that project that are not deposited, so they do not run here), the access logs of this study (`prereg/artifacts/decomp/`, empty here; see Notes) and the SHA-256 list of the Wongkornchaovalit et al. files |
| `examples/` | Short example that applies the reading rules of Table 2 to a table of ROI values |
| `tests/` | Tests of the code, the example and this repository |

### Files that are only on figshare

The figshare record has five files. Unpack the three data files in the top folder of this repository:

| File | Contents | Unpack with |
|---|---|---|
| `noddi-relaxation-shifts.zip` | This repository | `unzip`, `cd noddi-relaxation-shifts`, then `python3 reproduce/make_local_git.py` (see Setup) |
| `frozen_weights_and_test_data.zip` | Frozen weights and simulated test data of the judge | `unzip <download folder>/frozen_weights_and_test_data.zip -d data/s4` |
| `rules_env_work.zip` | Stored work files of the measurement-function environment: synthetic signals, job lists and fits of S1b, S2 and K8 | `unzip <download folder>/rules_env_work.zip -d data/rules_env_work` |
| `stage3_fits_E6.zip` | Stored fits of the stage-3 simulation run E6 (not analysis E6 of the environment), which analysis S1a of the environment reads | `unzip <download folder>/stage3_fits_E6.zip -d data/stage3_fits` |
| `SHA256SUMS.txt` | SHA-256 of the four archives and of every file inside the three data archives, at its unpacked path (the files of the repository archive are listed with their SHA-256 in `MANIFEST.csv`) | In the download folder: `sha256sum -c --ignore-missing SHA256SUMS.txt`. In the top folder of the repository, after unpacking: `sha256sum -c --ignore-missing <download folder>/SHA256SUMS.txt` |

The run logs of the environment and of the stage-3 fits are not included: they contain server paths and are not read by any computation.

## What the checks cover

| Check | Needs | Time | Covers |
|---|---|---|---|
| Step 1 | This repository | Seconds | The ledger: 666 rows, one for every number of the article (main text and supplementary material) that carries a ledger identifier in the manuscript source. 588 are recomputed from their source files, 565 of them also compared by SHA-256. 78 have no machine check of the value: 15 values from the literature and 6 values set by definition or counted from the study design, which name no file, and 57 values whose source file is compared by SHA-256 but whose value is read by a person (50 described fields of stored outputs and 7 literature values in deposited files). The check also compares every file marked `identical` in `MANIFEST.csv` with its recorded SHA-256. The article does not print the identifiers. Find a number by its printed form (column `printed_as`) and by `used_in`, which names the section, table, figure or box of the article, or the part of the supplementary material, where it is printed |
| Step 2 | This repository | Minutes | The pre-specified tests of the public data (Supplementary Table S3) from the ROI tables: Tong et al., Wongkornchaovalit et al., the ON-Harmony scanner pairs and the session SNR table |
| Step 2 with `--judge` | figshare `data/s4` as well | About 24 h on CPU | The calibration test of the judge (test T1) with its four sensitivity conditions. Not repeated in full from this repository; see below |
| Main condition of the calibration test | figshare `data/s4` as well | About 5 h on CPU | `decomp/v4_recompute/`. Recomputed from the deposit; see below |
| Environment | This repository; figshare `rules_env_work.zip` for analysis E6 and `stage3_fits_E6.zip` for analysis S1a | Seconds to minutes | The fitter simulations of the measurement-function environment, compared with the stored outputs; see below |
| Step 3 | Source images, FSL | Days | Image processing of the public data. Not repeated from this repository |
| Later analyses, patient data and figures | This repository | None | The code as it was run and its stored outputs (`analyses/`, `data/adni/`, `figures/`, `ledger/derived/`, `decomp/explore/`, `decomp/design_sim/`, `decomp/age_te/`). Step 1 checks the printed numbers against the stored outputs; most of these scripts name locations of the analysis server, so no command here recomputes them |
| Tests | This repository | Minutes | The code (the ADNI code on synthetic data), the example and this repository |

These checks do not add up to one command that reproduces the whole article. Training the judge needs the training data, which are not deposited because of their size; the code is in `decomp/s4/`, and the deposit holds the frozen weights. The patient-data results need the ADNI images, which only ADNI can provide.

## Requirements

Tested on Linux x86-64 only. The code uses `fcntl`, so it does not run on Windows. Install [uv](https://docs.astral.sh/uv/) 0.11 (0.11.19 or later, below 0.12): both `pyproject.toml` files set `required-version = ">=0.11.19,<0.12"`, and uv stops with any other version. uv installs Python 3.12 and the locked packages, which take about 6 GB of disk because the locked PyTorch build includes CUDA libraries. No GPU is needed: the judge code stops if a GPU is visible, and the scripts below hide it.

## Setup

From GitHub, use `git clone`. From the figshare archive, unpack it (`unzip noddi-relaxation-shifts.zip`, then `cd noddi-relaxation-shifts`) and run `python3 reproduce/make_local_git.py` once: the loader guard reads the Git history (see "Notes"), and the archive has none. Then install the environment:

```
uv sync --frozen
```

Unpack the figshare data files you need as shown in the table above, and check them from the top folder with `sha256sum -c --ignore-missing <download folder>/SHA256SUMS.txt`.

## Reproducing the results

**Step 1. Check the numbers.**

```
uv run --frozen python reproduce/step1_check_numbers.py
```

It ends with `RESULT all checked values agree` and exit status 0, or lists the rows that differ and exits with status 1.

**Step 2. Recompute the pre-specified tests** of the public data from the ROI tables, on CPU, without reading any image.

```
uv run --frozen python reproduce/step2_recompute.py
```

The script runs the unchanged analysis code with its outputs in a temporary folder and compares every number of the new outputs with the deposited outputs. The locked processing code also creates an empty lock file, `dmri_work/remeasure_locks/access_log.lock`, in the parent folder of this repository, so that folder must be writable.

**The calibration test of the judge** runs 5 conditions on 28 pairs (140 runs) and took about 24 h in the original run. Add `--judge` to run it all. To recompute only its main condition or chosen pairs, use `decomp/v4_recompute/run_subset.py` and `compare.py`.

The main condition (SNR 30, N_eff 50) was recomputed this way from the deposit, on CPU with 16 threads on the machine of the original run, in about 5 h. All 29 cells in the three variants (87 cells) have the same JSON text as `data/remeasure/onharmony/v4/v4_c3.json` (Level A in `decomp/v4_recompute/CRITERIA.md`). `decomp/v4_recompute/results/` holds the comparison outputs, including the two failure controls. This shows that the stored output comes from this code and these inputs on that machine. It does not promise the same digits on other hardware or with another thread count; Level B states what then counts as close; Level B alone detected neither failure control (the changed seed of control A and the changed ROI value of control B both met it), and only Level A reported them. The main-condition run used `run_subset.py` as it was before the read log that is written before each input is read was added (development commit ba1fbaf added `read_log.py` and the calls to it and removed no line); the computation is the same. The four sensitivity conditions were not recomputed, so the ledger rows that rest on them are checked only against the stored output.

**The measurement-function environment.** `decomp/rules_env/` applies the signal model of the article to stated acquisitions and relaxation, fits the synthetic signals with AMICO and reads the ROI values with the loaders of the fixed tests; its analysis plan was committed before any of its new quantities was computed (`docs/environment_analysis_plan.md`). Its outputs are in `decomp/results/rules_env/`. To recompute them and compare every number with the stored outputs:

```
uv run --frozen python reproduce/environment_recompute.py                            # E1–E6, S3 and the E1 fix; about 1 minute
uv run --frozen python reproduce/environment_recompute.py --fits                     # also refit S1b, S2 and K8 with AMICO; 5–8 minutes on 16 cores
uv run --frozen python reproduce/environment_recompute.py --stage3 data/stage3_fits  # also S1a
```

The script works in a temporary clone of this repository (run it from a clean checkout; `git` must be available), links the protocol files to the location the locked code expects and copies `data/`; it writes nothing in your working tree. Options: `--work DIR` (default `data/rules_env_work`), `--threads N` and `--keep DIR`; the exit status is 1 if any analysis fails or differs.

- E6 reads the stored S1b fits from the figshare file `rules_env_work.zip` (unpack it to `data/rules_env_work`); without them E6 is skipped with a message and the other analyses still run.
- `--fits` needs the locked AMICO environment: run `uv sync --frozen` in `envs/reference` once (this needs network access). New S1b fits are used for E6 only if their SHA-256 equal those of the stored fits.
- `--stage3` needs the stage-3 fits from the figshare file `stage3_fits_E6.zip` (unpack it to `data/stage3_fits`).

On the machine of the original run, all twelve analyses reproduced the stored outputs byte for byte, with and without `--fits`. `decomp/manuscript/checks/make_S17.py` prints the table of the environment analyses (Table S17 of an earlier draft, hence the file name) from these outputs, and `decomp/manuscript/checks/check_env_numbers.py` compared the numbers printed in that draft's environment section with these outputs; it needs the text of that draft, which is not part of this deposit, and the environment variables `REMEASURE_WORK=data/remeasure` and `DECOMP_WORK=data`.

**Step 3. Process the images.** Install FSL. Put a copy of the atlas in place with `python3 reproduce/get_atlas.py --from <file>`, which checks its SHA-256 (`prereg/artifacts/atlas/README.md`). Download the source datasets and place them where `decomp/remeasure/rconfig.py` expects them, relative to the parent of this folder:

| Setting in `rconfig.py` | Contents |
|---|---|
| `ONH_SEALED` | ON-Harmony images (OpenNeuro ds004712) |
| `ONH_META` | ON-Harmony metadata files of the same dataset |
| `TONG_ZIPS` | Archives of Tong et al. (figshare) |
| `WONG` | Data of Wongkornchaovalit et al. (Science Data Bank) |

`REMEASURE_WORK` and `REMEASURE_FSLDIR` set the output and FSL folders. The NODDI fits use AMICO 2.1.1 from the separate environment `envs/reference` (`uv sync --frozen` in that folder). Then run `decomp/remeasure/run.py`. Its commands, described in Korean in that locked file, are: `run.py onharmony-batch [N]` (the 110 first sessions and 10 repeat sessions, N at a time); `run.py onharmony <sub> <ses>` (one session); `run.py tong-extract <sub>`, then `run.py tong <sub> <ses>`; and `run.py wong <sub>`. Exit codes 77 (guard stop), 75 (too little free disk) and 76 (locked: another process is working on the same folder or session) are stops, not processing failures. The processing used FSL 6.0.7.23 with `eddy_cpu`. We have not repeated this step from this repository, and values may differ at floating-point level.

**Patient data (ADNI).** The processing of each session is `decomp/adni/pipeline.py` (topup, bet, eddy, dtifit and AMICO NODDI with the options of the public data), driven in batches by `decomp/adni/orchestrate.py`; the analysis stages after processing run through `decomp/adni/analyze.py`, whose header lists the stages in their order (segmentation of hyperintensities, registration, ROI masks, diagnosis matching, ROI values, quality control, results, the post hoc checks and the replication). The stages that read regional values refuse to run until the plan's «동결» (frozen) line is set and the eye-check record exists. The code needs ADNI images, the tools named in the plan (FSL, SynthSeg and the hyperintensity segmentation tool of plan section 4) and the ADNI tables of diagnoses and demographics; its outputs are the group-level tables of `data/adni/`. The tests run the same code on synthetic sessions (`tests/test_adni_*.py`, `tests/adni_dryrun.py`); tests that need FSL are skipped without it.

**Example.** `uv run --frozen python examples/reading_rules_example.py` applies the reading rules of Table 2 to a synthetic table.

**Tests.**

```
uv run --frozen python -m pytest tests
```

The 689 tests take about 3 minutes on CPU and need no file from figshare. Tests that need a program or file that is not installed are skipped with the reason: without FSL, 17 tests of the ADNI code; without the atlas, one test of the label-to-unit mapping. One further ADNI test is skipped by design because the plan's WMH_MODE is set. On the machine of the original run, without FSL and the atlas in the test environment, 670 passed and 19 were skipped.

## Notes

- **Locked files.** The 32 guarded files listed in `docs/fixed_products_and_commits.md`, the fixed document, the specification and the verdict record are byte-identical to the versions recorded in the article. So are the ADNI code and plan in `decomp/adni/` (the group-level tables record the SHA-256 of the scripts that wrote them) and the plans of `analyses/` whose SHA-256 was recorded before their run, except those in which server paths or a quoted message had to be replaced (`analyses/adni_lesion_snr_simulation/PLAN.md`, `analyses/calibration_multi_te_fitter_output/PLAN.md`, `analyses/68_69_fitter_response/PLAN_A.md` and `PLAN_B.md`); for these the original SHA-256 is in `MANIFEST.csv` and in the `.sha256` file beside the plan. The same holds for code files of the two analyses of 2026-12-11 and 2026-12-15 whose SHA-256 their outputs record: where a server path was replaced, the recorded value is that of the original (column `sha256_source` of `MANIFEST.csv`). Their SHA-256 values can be compared directly with `sha256sum` and `MANIFEST.csv`. A few of them name the folders of the development layout in their default paths; the environment variables above and `reproduce/` set the locations without changing the files. Some of them name the first author, and their comments and messages are in Korean.
- **Access logs.** The two log files under `prereg/artifacts/decomp/` start empty here, and the code appends to them when you run it, so Git shows them as changed afterwards. Supplementary S5.1 names the access records of image reads. Their released content is `records/access_records.csv`, together with that of two logs that are not deposited: `decomp/onharmony_access_log`, a read of ON-Harmony acquisition metadata on 2026-10-20 for the simulations, and `unseal/judge_read_log` of the earlier study. It has one row per logged file: `time` (UTC; empty for the rows of logs that list files and hashes without a time of their own), `session` (the session or reader the log names), `file`, `sha256`, `record` (the log the row comes from, as a path under `prereg/artifacts/`), `entry` (the number of the log entry) and `marker` (a deviation mark, in English). The later analyses keep their own read logs (`read_log.jsonl` in the folders of `analyses/`).
- **Other files.** `MANIFEST.csv` lists every file of this repository with its SHA-256, the SHA-256 of the file it was made from, and its status: `identical` (byte-identical to the source), `paths-neutralized` (only path strings differ; in two files also the author's name), `comments-translated` (Korean comments and docstrings replaced by English, paths neutralized as above; apart from docstrings and path strings the syntax tree is identical, which the build checked file by file), `redacted for this repository` (copies of the dated plan of the analyses after the verdict, with some process notes shortened or removed; the amendments of the literature audit, with the wording of how its extraction was divided; and, in the folders of the analyses of 2026-12-11 and 2026-12-15, the read logs and two plans, from which messages quoted in Korean were taken out), `adapted for this repository`, `cut to the cited line` (copies in `ledger/sources/`) and `new for this repository`. The source column names the development repository and its commit, the first assembly of this repository, or the working folder of an analysis, which is not a repository. `data/MANIFEST_data.csv` lists the data files of the public data. Tests of the development repository that read draft plans, the manuscript or the development layout were left out (among them the test of the field-map path with the real FSL and AMICO tools, which needs a helper of the development package; `tests/test_adni_fieldmap19.py` tests the same path with stand-in tools), and so were the ADNI scripts that were not used for the results (a preflight check and an unused draft stage) and the run notes of the analysis server. Path strings in some result files (for example `decomp/results/F1_compare.json`) name locations of the development layout that are not in this deposit, and `pyproject.toml` and `dmri_cov/__init__.py` mention development documents (`dMRI_PLAN.md`, `prereg/ext_tests.json`) that are not deposited.
- **Commit order.** The loader guard (`decomp/remeasure/guard.py`) requires the fixed document to be committed after the analysis code, so this repository was committed in that order, and `reproduce/make_local_git.py` makes the same three commits for the figshare archive. Keep these commits when you copy or mirror the repository (for example with `git push`); a single-commit upload does not pass the guard. The dates of these commits are not evidence of when the rules were fixed. Commit identifiers in the supplementary material and in `docs/` refer to the private development repository, whose history is available to editors and reviewers on request.
- **Tong command line.** The command-line entry of `decomp/remeasure/judge_tong.py` stops with an error, a defect recorded with the deviations (deviation (iii) in `docs/supplement_details.md`). `reproduce/tong_judge.py` calls the same functions, as the original run did.
- **Language.** All documents written for readers are in English, and Korean remains only where changing it would change a record that a hash, a test or the code checks. These places are: the locked files (above); the Korean originals that the code reads or the ledger cites, each with its English version — `decomp/remeasure/MEASUREMENT_FIXED.md`, `decomp/SPEC_S4.md`, `decomp/plans/EXPLORATORY_PLAN_2026-11-01_redacted.md`, `decomp/design_sim/PLAN_M6.md`, `decomp/age_te/ANALYSIS_PLAN.md`, `decomp/adni/ANALYSIS_PLAN.md`, `decomp/adni/GROUPING_RULE.md` (English in `docs/`) and `RULES.md` of `analyses/62_…` and `analyses/63_…` (English `RULES.en.md` beside them); the summary `analyses/63_…/out/SUMMARY.md` (English `SUMMARY.en.md` beside it); single Korean words or quotations inside some English plans of `analyses/`, whose SHA-256 was recorded before their run; keys, values and labels of result files and the string literals of the code, listed with their English in `docs/glossary.md`; the column `source_field` of `ledger/selectors.csv`, which quotes the cited Korean lines (the English description of each row is in `ledger/numbers.csv`); the source copies in `ledger/sources/`; the run record `records/x12_tong_driver.py`; and the test markers described in `pyproject.toml`, which is locked. The English versions of Korean originals that are not deposited (the plans of the environment, of the design simulation, of the analyses of 2026-11-16 and of the table of published results, the decision on E1 of the age × TE analysis, the excerpt of the earlier study's outcomes, and the plans of analysis 61 and of the lesion relaxation values in `analyses/`) give the SHA-256 of the original, which is available on request. Paths named in the Korean records refer to the development layout, and many of those files are not in this repository.
- **Working marks.** Marks of the form ⟦…⟧ inside dated records and code are working marks of the original documents and are kept unchanged. The other working labels of the records are explained in `docs/identifiers.md` ("Labels in the translated records").
- **Frozen weights.** The `.obj.pt` files are Python pickles, and loading a pickle can run code. Compare their SHA-256 with `docs/fixed_products_and_commits.md` before loading them.

## Licenses

Code: MIT ([LICENSE](LICENSE)). Documents, results and derived values: CC BY 4.0 ([LICENSE-docs.md](LICENSE-docs.md)), with attribution to the source datasets, which are under CC0 (ON-Harmony) and CC BY 4.0 (Tong et al.; Wongkornchaovalit et al.); see [data/README.md](data/README.md). The group-level tables of `data/adni/` are derived from ADNI data, whose use is governed by the ADNI data use agreement. Third-party software keeps its own licence, and the FSL atlas is not redistributed ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

## How to cite

Cite the article and this deposit: Park, J. (2026). Code, records and derived data for: Neurite loss or compartmental relaxation? Identifiability and a relaxation sensitivity value for group differences in single-echo-time NODDI [Data set]. figshare. https://doi.org/10.6084/m9.figshare.35386591. See also [CITATION.cff](CITATION.cff).
