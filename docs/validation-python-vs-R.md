# Validation: the R code reproduces the Python analysis

The analysis was first written in Python (`prep.py`, `common.py`, `eda.py`, `subsample.py`, `hetero.py`,
`refine.py`, `ladder.py`, `mfpca.py`, `distband.py`) and then ported to R (`R/functions.R`,
`scripts/01_prepare.R` ... `scripts/08_distribution_band.R`). This file records the check that the port is
faithful: every number quoted in the Python reports was compared with the R output (`results/numbers.json`,
`results/tables/`).

## How the comparison was done

* Same raw files (`data/raw/CGMacros`, checksums in `metadata/raw-files.sha256`), same settings
  (`config/config.yaml`; seed 2026, 5 folds, B = 500 / 1000 / 2000, 81-point prior grid, R* = 0.80).
* **Deterministic quantities** (no random numbers involved) must agree to rounding error (about 1e-12 or better).
  These are: participant and day counts, native readings, daily metrics, variance components and ICCs,
  every coverage, width and RMSE in steps 03, 04, 05 and 08 (all subsets are enumerated and the CV folds are a
  fixed round-robin by group), D*, MFPCA functional ICCs, PVEs and lag ratios, the leave-one-out R² of the
  `all` scenario, and the weekday checks.
* **Monte Carlo quantities** (bootstrap intervals, random partitions of days, random draws of one subset per
  person, the `equal2` and `unequal` ladder scenarios) use different random number generators in Python
  (numpy PCG64) and R (Mersenne-Twister). They cannot match digit for digit; they must agree within Monte Carlo
  noise.
* Two direct "same input" checks were run, because the random draws differ:
  1. **Ladder.** Eight `unequal` day selections drawn in Python were fed unchanged to R's `ladder_run()`.
     All six R² values agreed to < 1.1e-14 on every selection, including M2 adj-C2.
  2. **Ladder noise.** The Python `unequal` scenario (100 repetitions) was rerun with seeds 1-4. It gave
     M2 adj-C2 - M2 raw = -0.026, -0.026, -0.019, -0.031 (better in 24%, 15%, 29%, 20% of repetitions).
     The reported Python value (seed 2026) is -0.017 (38%); R gives -0.032 (23%). R is inside the
     seed-to-seed spread of Python itself.

## Verdict per step

| Step | Verdict |
|---|---|
| 01 prepare | **Identical.** 45 participants, 44 analysed (007 excluded), 394 valid days (42 × 9, 2 × 8), 126,075 native readings. The 394 × 6 daily metrics match `daily_metrics.csv` to 5e-13. |
| 02 EDA / one-day ICC | **Identical** for all ICCs, variance components, group ICCs, pointwise and tau-wise ICCs, W2 medians and Spearman correlations. Bootstrap CIs agree within MC noise (endpoints differ by ≤ 0.011). The T2D example participant differs because of an exact tie (note 1). |
| 03 subsampling | **Identical** for RMSE, shrinkage weights, coverage and coverage by thirds (≤ 6e-14). The random-draw empirical reliability agrees within MC noise (mean \|diff\| 0.002; largest 0.017 for TBR, whose correlation is very noisy). |
| 04 person-specific variance | **Identical** for every coverage, fairness gap, share < 80% and tau² (≤ 7e-16). Widths differ only at 1e-8 relative, because Python hard-coded z = 1.959964 and R uses qnorm(0.975) (note 3). |
| 05 calibration | **Identical** for all 160 coverages, gaps and shares (≤ 7e-16). The calibration multiplier q_cal agrees to 1e-12 in 39 of 40 cells. One cell (mean glucose, consecutive, d = 2) differs by 0.004 because of an exact tie in the weighted quantile (note 2). That cell's coverage is still identical. Student-t df ν agrees to ≤ 3e-4 (optimizer tolerance). |
| 06 HbA1c ladder | **Identical** leave-one-out R² for the `all` scenario (≤ 5e-15); `equal2` check passes (\|adj-A − raw\| ≤ 4e-16). Bootstrap CIs and the random scenarios agree within MC noise, with the same signs and conclusions (see the ladder checks above). |
| 07 reliability / MFPCA | **Identical** one-day ICC, D* and its bootstrap range, Spearman-Brown and consecutive-block curves, fICC, PVE of both levels, all lag ratios, weekday counts, χ² p, meal-timing Wilcoxon p and breakfast share. Bootstrap CIs and random-partition curves agree within MC noise (largest difference 0.010, CV random d = 4, from 10 partitions). |
| 08 distribution band | **Identical** simultaneous and pointwise coverage, gaps, widths and W2 errors (≤ 2e-13). One multiplier (A-cal, consecutive, d = 2) differs by 0.008 because of the same weighted-quantile tie (note 2); its coverage is identical. |

**Overall: the R code reproduces the Python analysis.** No difference changes any reported conclusion.

## Key numbers: Python vs R

"R - Python" is shown for numeric scalars; for pairs and intervals compare the two columns.
Metric labels are ASCII in R ("TIR 70-180 (%)", "Distribution (W2)").

| Step | Quantity | Python | R | R - Python | Type |
|---|---|---|---|---|---|
| 01 | participants analysed / excluded | 44 / [7] | 44 / [7] | - | deterministic |
| 01 | valid days (9-day / 8-day people) | 394 (42/2) | 394 (42/2) | - | deterministic |
| 01 | missing slots in valid days (%) | 0.0669769 | 0.0669769 | 2.8e-17 | deterministic |
| 01 | readings at 40 / 400 mg/dL | 69 / 66 | 69 / 66 | - | deterministic |
| 01 | daily metrics, 394 days x 6, max abs difference | - | 4.8e-13 | - | deterministic |
| 02 | one-day ICC Mean glucose | 0.891382 | 0.891382 | -1.1e-16 | deterministic |
| 02 |   95% CI Mean glucose | 0.824-0.928 | 0.827-0.927 | - | bootstrap (MC) |
| 02 | one-day ICC SD | 0.732209 | 0.732209 | -3.3e-16 | deterministic |
| 02 |   95% CI SD | 0.656-0.776 | 0.652-0.779 | - | bootstrap (MC) |
| 02 | one-day ICC CV (%) | 0.581552 | 0.581552 | 5.6e-16 | deterministic |
| 02 |   95% CI CV (%) | 0.457-0.667 | 0.459-0.662 | - | bootstrap (MC) |
| 02 | one-day ICC TIR 70-180 (%) | 0.87603 | 0.87603 | -3.3e-16 | deterministic |
| 02 |   95% CI TIR 70-180 (%) | 0.777-0.921 | 0.766-0.919 | - | bootstrap (MC) |
| 02 | one-day ICC TBR <70 (%) | 0.0847492 | 0.0847492 | 9.7e-17 | deterministic |
| 02 |   95% CI TBR <70 (%) | 0.018-0.163 | 0.027-0.161 | - | bootstrap (MC) |
| 02 | one-day ICC Distribution (W2) | 0.835613 | 0.835613 | -1.1e-16 | deterministic |
| 02 |   95% CI Distribution (W2) | 0.769-0.877 | 0.762-0.877 | - | bootstrap (MC) |
| 02 | ICC CV within T2D | 0.440015 | 0.440015 | -8.9e-16 | deterministic |
| 02 | pointwise ICC night 02-05 / day 08-20 | 0.655060 / 0.495736 | 0.655060 / 0.495736 | - | deterministic |
| 02 | W2 median between persons / within person | 26.571008 / 13.129797 | 26.571008 / 13.129797 | - | deterministic |
| 02 | ICC(tau=0.05) / ICC(tau=0.5) | 0.750855 / 0.862863 | 0.750855 / 0.862863 | - | deterministic |
| 02 | Spearman rho HbA1c vs mean glucose | 0.753509 | 0.753509 | 0.0e+00 | deterministic |
| 02 | example participants N/P/T2D | [4, 11, 42] | [4, 11, 28] | - | tie, see notes |
| 03 | RMSE change by shrinkage, CV (%), d=1 (%) | -19.6551 | -19.6551 | -1.1e-14 | deterministic |
| 03 | RMSE change by shrinkage, Distribution (W2), d=1 (%) | -6.93819 | -6.93819 | 0.0e+00 | deterministic |
| 03 | coverage shrunken, CV, d=2 random / consecutive | 0.938763 / 0.931818 | 0.938763 / 0.931818 | - | deterministic |
| 03 | empirical reliability mean glucose d=4 random / consecutive | 0.974 / 0.958 | 0.974 / 0.958 | - | random draws (MC) |
| 04 | CV d=4 coverage, method A | 0.941631 | 0.941631 | 4.4e-16 | deterministic |
| 04 | CV d=4 coverage, method Bt | 0.946645 | 0.946645 | 3.3e-16 | deterministic |
| 04 | CV d=4 coverage, method C1 | 0.946501 | 0.946501 | 3.3e-16 | deterministic |
| 04 | CV d=4 coverage, method C2 | 0.94412 | 0.94412 | 0.0e+00 | deterministic |
| 04 | CV d=4 stable-variable gap A / C2 | 0.1434 / 0.0968 | 0.1434 / 0.0968 | - | deterministic |
| 04 | tau^2 (first LOO fold) CV, C2 | 0.106079 | 0.106079 | -6.1e-16 | deterministic |
| 05 | mean glucose, consecutive d=4 coverage A | 0.905303 | 0.905303 | -3.3e-16 | deterministic |
| 05 | mean glucose, consecutive d=4 coverage C2 | 0.871212 | 0.871212 | -2.2e-16 | deterministic |
| 05 | mean glucose, consecutive d=4 coverage C2-t | 0.882576 | 0.882576 | 3.3e-16 | deterministic |
| 05 | mean glucose, consecutive d=4 coverage C2-cal | 0.943182 | 0.943182 | -2.2e-16 | deterministic |
| 05 | CV random d=4 coverage C2-cal / gap | 0.947367 / 0.0921 | 0.947367 / 0.0921 | - | deterministic |
| 05 | q_cal mean glucose consecutive d=4 | 1.29215 | 1.29215 | 5.6e-13 | deterministic |
| 05 | q_cal mean glucose consecutive d=2 | 1.20722 | 1.20319 | -4.0e-03 | tie, see notes |
| 05 | t df nu, mean glucose (mean of folds) | 8.35486 | 8.35488 | 2.1e-05 | optimizer |
| 05 | excess kurtosis, TAR | 2.55495 | 2.55495 | 3.9e-14 | deterministic |
| 06 | LOO R2, all days, M1 | 0.14279 | 0.14279 | -2.9e-15 | deterministic |
| 06 | LOO R2, all days, M2 raw | 0.674742 | 0.674742 | -2.3e-15 | deterministic |
| 06 | LOO R2, all days, M2 adj-A | 0.674715 | 0.674715 | -1.9e-15 | deterministic |
| 06 | LOO R2, all days, M2 adj-C2 | 0.666589 | 0.666589 | -2.3e-15 | deterministic |
| 06 | LOO R2, all days, M3 raw | 0.673452 | 0.673452 | -4.2e-15 | deterministic |
| 06 | LOO R2, all days, M3 adj-A | 0.673456 | 0.673456 | -2.0e-15 | deterministic |
| 06 | bootstrap CI R2 M2 raw (all days) | 0.439-0.790 | 0.448-0.789 | - | bootstrap (MC) |
| 06 | M2 raw - M1 (bootstrap mean, CI) | 0.529 (0.131, 0.856) | 0.530 (0.144, 0.868) | - | bootstrap (MC) |
| 06 | M3 raw - M2 raw (bootstrap mean) | -0.001 | -0.00103543 | -3.5e-05 | bootstrap (MC) |
| 06 | equal2 mean R2 M2 raw / M2 adj-C2 | 0.637 / 0.593 | 0.636 / 0.590 | - | random draws (MC) |
| 06 | equal2 max |adj-A - raw| (must be ~0) | 2.77556e-15 | 4.44089e-16 | -2.3e-15 | check |
| 06 | unequal: M2 adj-A - M2 raw mean (share better) | +0.0021 (0.56) | +0.0010 (0.54) | - | random draws (MC) |
| 06 | unequal: M2 adj-C2 - M2 raw mean (share better) | -0.0169 (0.38) | -0.0323 (0.23) | - | random draws (MC) |
| 06 | unequal: M3 adj-A - M3 raw mean (share better) | +0.0020 (0.58) | +0.0005 (0.51) | - | random draws (MC) |
| 07 | Mean glucose: one-day ICC, D* [boot range] | 0.891382, 1 [1.00-1] | 0.891382, 1 [1.00-1] | - | deterministic |
| 07 | Mean glucose: consecutive d=4 (CI) | 0.9416 (0.885-0.975) | 0.9416 (0.882-0.974) | - | point det., CI MC |
| 07 | Mean glucose: random d=4 | 0.972239 | 0.973056 | 8.2e-04 | random draws (MC) |
| 07 | CV (%): one-day ICC, D* [boot range] | 0.581555, 3 [2.48-5] | 0.581555, 3 [2.48-5] | - | deterministic |
| 07 | CV (%): consecutive d=4 (CI) | 0.8319 (0.743-0.898) | 0.8319 (0.732-0.895) | - | point det., CI MC |
| 07 | CV (%): random d=4 | 0.851253 | 0.841185 | -1.0e-02 | random draws (MC) |
| 07 | Distribution (W2): one-day ICC, D* [boot range] | 0.835613, 1 [1.00-2] | 0.835613, 1 [1.00-2] | - | deterministic |
| 07 | Distribution (W2): consecutive d=4 (CI) | 0.9281 (0.881-0.960) | 0.9281 (0.871-0.961) | - | point det., CI MC |
| 07 | Distribution (W2): random d=4 | 0.952018 | 0.954299 | 2.3e-03 | random draws (MC) |
| 07 | fICC curves (CI) | 0.552409 (0.448-0.624) | 0.552409 (0.449-0.625) | - | point det., CI MC |
| 07 | PVE level 1 / level 2, comp. 1, curves | 0.845892 / 0.160098 | 0.845892 / 0.160098 | - | deterministic |
| 07 | lag ratio lag 1 / lag 6, curves | 0.558823 / 0.558153 | 0.558823 / 0.558153 | - | deterministic |
| 07 | fICC quantiles (CI) | 0.836393 (0.762-0.877) | 0.836393 (0.758-0.876) | - | point det., CI MC |
| 07 | PVE level 1 / level 2, comp. 1, quantiles | 0.966250 / 0.594284 | 0.966250 / 0.594284 | - | deterministic |
| 07 | lag ratio lag 1 / lag 6, quantiles | 0.861915 / 0.785725 | 0.861915 / 0.785725 | - | deterministic |
| 07 | lag ratio mean glucose lag 1 / lag 6 | 0.920051 / 0.831989 | 0.920051 / 0.831989 | - | deterministic |
| 07 | start weekday counts Mon..Sun | [7, 11, 5, 5, 7, 4, 5] | [7, 11, 5, 5, 7, 4, 5] | - | deterministic |
| 07 | chi-square p (start weekday) | 0.503698 | 0.503698 | -1.1e-16 | deterministic |
| 07 | first meal hour weekday / weekend; Wilcoxon p | 8.7191 / 8.4646; 0.294034 | 8.7191 / 8.4646; 0.294034 | - | deterministic |
| 07 | share of breakfasts on Sat/Sun | 0.269142 | 0.269142 | 2.2e-16 | deterministic |
| 08 | simultaneous coverage, consecutive d=4, A-pw | 0.699242 | 0.699242 | -2.2e-16 | deterministic |
| 08 | simultaneous coverage, consecutive d=4, A-cal | 0.943182 | 0.943182 | -2.2e-16 | deterministic |
| 08 | simultaneous coverage, consecutive d=4, C2-cal | 0.94697 | 0.94697 | 2.2e-16 | deterministic |
| 08 | pointwise coverage A-pw, random d=4 | 0.941294 | 0.941294 | -2.2e-16 | deterministic |
| 08 | gap stable-variable, consecutive d=4, A-cal / C2-cal | 0.1667 / 0.0667 | 0.1667 / 0.0667 | - | deterministic |
| 08 | multiplier C2-cal, consecutive d=4 | 3.66509 | 3.66509 | 5.4e-14 | deterministic |
| 08 | multiplier A-cal, consecutive d=2 | 3.77474 | 3.76698 | -7.8e-03 | tie, see notes |
| 08 | width C2-cal / A-cal, consecutive d=4 | 0.824227 | 0.824227 | -1.6e-14 | deterministic |

## Differences and their causes

1. **Example participant for the T2D group (EDA figures only).** The 14 T2D participants have an even count,
   so the median person-mean glucose lies exactly halfway between participants 028 and 042. Both are
   1.51573 mg/dL from the median, an exact tie. Python's floating-point rounding happened to favour 042; R
   takes the first in id order (028). Only the example curves in `figS3_distributions.png` change; no
   statistic uses the example.
2. **Calibration multipliers at consecutive d = 2 (steps 05 and 08).** The multiplier is a weighted 95%
   quantile with weight 1/(number of subsets) per training person. With consecutive 2-day blocks, a 9-day person has 8
   blocks of weight 1/8, so partial sums of weights are multiples of 1/8 and can equal 33.25 exactly. With
   35 training people, the cumulative share then reaches exactly 33.25/35 = 0.95, so any value
   between two order statistics is a valid 95% quantile. numpy's summation rounds the cumulative sum to just
   below 0.95 and takes the next order statistic. R's rounding lands on 0.95 and takes the lower one. Affected:
   q_cal for mean glucose (1.207 vs 1.203) and the A-cal band multiplier (3.775 vs 3.767). Every coverage
   value is identical.
3. **z = 1.959964 vs qnorm(0.975) = 1.959963985.** Python hard-coded a rounded z; R computes it from
   `intervals.level`. Interval widths therefore differ by 8e-9 relative; no coverage changes.
4. **Student-t degrees of freedom (C2-t).** Python used `scipy.stats.t.fit` (Nelder-Mead, default
   tolerance); R maximizes the same likelihood with `optim` (Nelder-Mead, then BFGS). Fold-averaged ν agrees
   to ≤ 3e-4; all C2-t coverages are identical.
5. **Monte Carlo quantities** differ as expected (different generators). See the table and the two
   same-input ladder checks above.

## Issues found in the Python code (ported faithfully, not fixed)

These are kept as in Python so the R results match. Each one is listed with its impact.

* **Two variants of the ANOVA between-person mean square.** The EDA step (`eda.py`) centres the
  between-person sum of squares at the mean of all days (classical ANOVA). All later steps (`common.py`,
  `subsample.py`, `hetero.py`, `mfpca.py`, `distband.py`) centre it at the unweighted mean of person means. With
  42 × 9 and 2 × 8 days the two differ only in the 7th digit: one-day ICC of mean glucose 0.8913819 (EDA)
  vs 0.8913820 (step 07). R keeps both through the argument `grand_mean` of `variance_components()`.
* **Two ways of truncating σ_b² for functional ICCs.** `icc_functional()` (EDA) truncates σ_b²(τ) at 0 for
  each τ, then sums. `icc_blocks()` (step 07) sums the mean squares over τ, then truncates. Distributional
  one-day ICC: 0.83561287 vs 0.83561304. Negligible.
* **Spurious "native" readings in very short runs.** `native_readings()` treats every contiguous non-missing
  run separately. Where the stored 1-min series has alternating missing rows (e.g. participant 001, 2 May,
  02:45-02:54), each 1-row run is kept as a native reading even though it is an interpolated, non-integer
  value. 109 of 126,075 readings (0.09%) are affected. A few days therefore have 289-291 readings
  (coverage > 1; shown as 1 in `figS1_coverage.png`). The effect on daily metrics and quantiles is negligible;
  a stricter rule would keep only integer-valued points. Reproduced as in Python, because Python's daily
  metrics match R's to 5e-13.
* **Finer prior grid in step 04 only.** `hetero.py` used a 161-point grid; all later steps use 81 points.
  Kept (`intervals.prior_grid_points_step04: 161`). The effect is invisible at the reported precision.
* **In-sample calibration.** The C2-cal multiplier is computed on training people with parameters fitted on
  the same people, so it is mildly optimistic. This is stated in the Python report and the paper; nothing
  else leaks, because test people never enter the fit.
* **EDA participant filter.** `eda.py` kept people with ≥ 2 valid days, while all later steps use ≥ 8. The
  same 44 people result. R uses `cgm.min_valid_days` (8) everywhere.

## Settings added to `config/config.yaml`

These constants were hard-coded in Python and are now read from the config. Their values are unchanged:
`cgm.floor_mgdl` / `ceiling_mgdl` (40/400), `eda.bootstrap_B` (1000), `eda.example_window_hours` (55-58),
`subsample.reliability_reps` (300), `subsample.typical_days` (9), `reliability.max_lag` (8),
`reliability.n_components` (3), `intervals.prior_grid_points_step04` (161), `intervals.prior_grid_sd` (4),
`intervals.t_df_bounds` ([2.5, 200]), `ladder.equal_days` (2), `ladder.max_days` (9), `ladder.n_fpc` (2).

## Run time (R, `scripts/run_all.R`, 2-core Linux container)

| Step | seconds |
|---|---|
| 01 prepare | 5 |
| 02 EDA | 9 |
| 03 subsampling | 11 |
| 04 person-specific variance | 62 |
| 05 calibration | 123 |
| 06 HbA1c ladder | 33 |
| 07 reliability / MFPCA | 83 |
| 08 distribution band | 39 |
| **total** | **365 (about 6 min)** |

Every rerun writes the timings to `results/runtime.csv`.
