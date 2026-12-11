# Reliability-aware CGM biomarkers: how many days, and how sure?

Course project P1, *Statistical Methods for Digital Health*. Analysis of the CGMacros dataset (Dexcom G6 Pro, 44 participants, 8–9 days each).

## 1. What is this project about?

A continuous glucose monitoring (CGM) biomarker computed from a few days is an *estimate* of a person's habitual value, not the value itself. We ask whether the uncertainty caused by finite monitoring can be built into the definition and interpretation of CGM biomarkers, for conventional metrics (mean glucose, SD, CV, time in range) and for the whole glucose distribution (quantile functions / Wasserstein geometry). We

- estimate how many days each biomarker needs to reach a pre-specified reliability of 0.80;
- show that common reliability formulas assume independent days, which fails for glucose level under consecutive monitoring;
- build reliability-adjusted values with person-specific, calibrated 95% intervals (method **C2-cal**) and a calibrated simultaneous band for the whole distribution;
- check whether adjustment changes the association with HbA1c (model ladder M1 → M2 → M3, leave-one-participant-out).

## 2. Is there a publication related to it?

The project report is `reports/paper.qmd` (rendered to `reports/paper.pdf` and attached to the GitHub release). The data come from: Das A, Kerr D, Glantz N, Bevier W, Santiago R, Gutierrez-Osuna R, Mortazavi B. *CGMacros: a pilot scientific dataset for personalized nutrition and diet monitoring.* Scientific Data (2025); dataset DOI [10.13026/3z8q-x658](https://doi.org/10.13026/3z8q-x658).

## 3. What is in this repository?

```
config/config.yaml        every analysis setting (seed, thresholds, bootstrap sizes, folds)
R/functions.R             all functions, documented, in one file
scripts/00_get_data.R     obtain + checksum-verify the raw CSV files
scripts/01_prepare.R      native 5-min readings, valid days, daily metrics and quantile functions
scripts/02_eda.R          exploratory analysis, one-day ICC
scripts/03_subsample.R    d-day estimate vs the person's other days
scripts/04_person_variance.R  person-specific day-to-day variance (A, B, Bt, C1, C2)
scripts/05_calibration.R  heavy tails, consecutive days, calibrated intervals (C2-cal)
scripts/06_hba1c_ladder.R model ladder for HbA1c
scripts/07_reliability_mfpca.R  reliability vs days, multilevel FPCA, day dependence, weekday check
scripts/08_distribution_band.R  calibrated band for the distributional biomarker
scripts/run_all.R         runs 01–08 in order
reports/paper.qmd         the paper; every number, table and figure is read from results/ when it renders
data/raw/  data/processed/  results/   created by code, not committed (each has a README)
metadata/                 data source, licence, SHA-256 of every raw file
docs/decisions.md         analysis decisions and why
docs/validation-python-vs-R.md  check that this R code reproduces the original Python analysis
docs/software-versions.txt      package versions (generated from pixi.lock)
pixi.toml, pixi.lock      the software environment (R 4.4, Quarto) for Windows, macOS and Linux
```

## 4. What hardware does it need?

An ordinary laptop: 8 GB RAM, ~2 GB free disk (≈1 GB for the environment; the optional download of the official archive is 657 MB). The full analysis takes about 15–20 minutes on one core. Internet is needed once to install the environment (and to download the data if `data/cgmacros.zip` is not provided).

## 5. How do I reproduce the analyses?

1. Install [pixi](https://pixi.sh) (one command, no administrator rights; it installs R and Quarto for this project only):
   - Windows (PowerShell): `powershell -ExecutionPolicy ByPass -c "irm -useb https://pixi.sh/install.ps1 | iex"`
   - macOS / Linux: `curl -fsSL https://pixi.sh/install.sh | sh`
2. Get the project and the data:
   ```
   git clone https://github.com/VadimG2/cgm_reliability_p1.git
   cd cgm_reliability_p1
   ```
   Optionally put the submitted `cgmacros.zip` (48 CSV files, 48 MB) into `data/`. Without it, step 3 downloads the official archive from PhysioNet and verifies its checksum.
3. Run everything:
   ```
   pixi install --locked
   pixi run reproduce
   ```
   This obtains and verifies the data, runs steps 01–08, and renders `reports/paper.pdf` and `reports/paper.html`.

Other commands: `pixi run analysis` (no paper), `pixi run clean` (delete everything rebuildable), `pixi run versions`.

*Without pixi:* install R ≥ 4.4 with packages `data.table ggplot2 patchwork yaml jsonlite digest knitr rmarkdown` and Quarto ≥ 1.5, then from the project folder run `Rscript scripts/00_get_data.R`, `Rscript scripts/run_all.R`, `quarto render reports/paper.qmd`. Exact versions are in `docs/software-versions.txt`.

## 6. What outputs should I expect?

- `results/figures/fig1_…png` – `fig9_…png` (main) and `figS*.png` (supplementary);
- `results/tables/*.csv` and `results/numbers.json`;
- `reports/paper.pdf` and `reports/paper.html`.

Main results to check: one-day ICC of mean glucose ≈ 0.89 and of CV ≈ 0.58; days to reach reliability 0.80: 1 (mean glucose, TIR, distribution), 2 (SD), 3 (CV); functional ICC 0.55 (daily curves) vs 0.84 (quantile functions); C2-cal coverage 0.94–0.95; LOO R² for HbA1c 0.14 (clinical) vs 0.68 (+ mean glucose and CV). Resampling-based numbers can differ in the third decimal across platforms.

## 7. How can I contact the authors or discuss the project?

Vadim Gvozdev — open an issue in this repository.

## Licences

Code: MIT (`LICENSE`). Text and figures: CC BY 4.0. Data: not included; CGMacros is distributed by PhysioNet under CC BY-NC-SA 4.0 and keeps that licence.

## Data and code availability

Data: CGMacros v1.0.0, PhysioNet, https://doi.org/10.13026/3z8q-x658 (files and checksums in `metadata/`). Code: this repository, release v1.0.0.
