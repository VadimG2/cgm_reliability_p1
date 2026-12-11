# =====================================================================================
# R/functions.R -- every function used by scripts/01_prepare.R ... 08_distribution_band.R
#
# Project: how many days of CGM (Dexcom G6 Pro, CGMacros) are needed for a reliable
# person-level glucose biomarker, and how to give that biomarker an honest interval.
# This is a line-by-line port of a validated Python analysis (see docs/validation-python-vs-R.md).
#
# Sections
#   1. Project helpers: configuration, labels, file input/output, numbers.json
#   2. Data preparation: native 5-min readings, days, daily metrics, quantile functions, curves
#   3. One-way random-effects model: variance components, ICC, bootstrap over participants
#   4. Subsampling designs: which d days form an estimate, which days form the reference
#   5. Person-specific day-to-day variance: empirical-Bayes log-normal prior on a grid
#   6. Calibration helpers: weighted quantile, Student-t fit, kurtosis
#   7. HbA1c model ladder: OLS, FPCA scores, leave-one-out prediction
#   8. Reliability curves and multilevel FPCA (method of moments)
#   9. Calibrated simultaneous band for the distributional biomarker
#  10. Figures: theme, palettes, saving
#
# Conventions
#   * A "day" is a calendar day (00:00-24:00, clock time of the de-identified record).
#   * Rows of every day-level matrix are sorted by participant id (sid), then date.
#   * Nothing in this file runs on its own: it only defines functions (no side effects).
#   * All strings are ASCII so the code runs in any locale; Greek letters in figures use plotmath.
# =====================================================================================


# =====================================================================================
# 1. Project helpers
# =====================================================================================

#' Read the project settings.
#' @param path path of the YAML file (relative to the repository root).
#' @return nested list with every tunable of the analysis (seed, thresholds, B, days, folds, grids).
load_config <- function(path = "config/config.yaml") {
  yaml::read_yaml(path)
}

#' Create the output folders of the pipeline if they do not exist yet.
#' @return nothing (called for its effect on the file system).
ensure_output_dirs <- function() {
  for (p in c("data/processed", "results", "results/tables", "results/figures")) {
    dir.create(p, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(NULL)
}

#' The grid of probability levels tau for daily quantile functions.
#' @param cfg configuration list; cgm$quantile_grid = [from, to, number of points].
#' @return numeric vector, e.g. 0.01, 0.02, ..., 0.99 (same as numpy.linspace).
tau_grid <- function(cfg) {
  g <- unlist(cfg$cgm$quantile_grid)
  seq(g[1], g[2], length.out = g[3])
}

#' Normal quantile for a central interval of the given level (1.959964 for 95%).
#' @param level coverage level, e.g. 0.95.
#' @return z such that P(|Z| <= z) = level.
z_value <- function(level) qnorm(1 - (1 - level) / 2)

#' Names of the three diagnostic groups (ADA HbA1c cut-offs), in display order.
#' @return character vector.
group_names <- function() c("Normoglycemic", "Prediabetes", "T2D")

#' Internal keys of the daily CGM metrics, in the order used everywhere.
#' @param with_tbr include time below range? TBR is left out of steps 04-08 because
#'   90% of its days are exactly 0 and the normal random-effects model does not fit it (EDA).
#' @return character vector of keys.
metric_keys <- function(with_tbr = TRUE) {
  k <- c("mean_glucose", "sd", "cv", "tir", "tar", "tbr")
  if (with_tbr) k else k[k != "tbr"]
}

#' Display labels of the metrics (as in the tables of the paper).
#' @param cfg configuration (TIR limits are read from it).
#' @return named character vector, names = metric keys (plus "distribution").
metric_labels <- function(cfg) {
  lo <- cfg$cgm$tir_low
  hi <- cfg$cgm$tir_high
  c(mean_glucose = "Mean glucose", sd = "SD", cv = "CV (%)",
    tir = sprintf("TIR %g-%g (%%)", lo, hi), tar = sprintf("TAR >%g (%%)", hi),
    tbr = sprintf("TBR <%g (%%)", lo), distribution = "Distribution (W2)")
}

#' Short metric labels for figure panels.
#' @return named character vector.
metric_short_labels <- function() {
  c(mean_glucose = "Mean glucose", sd = "SD", cv = "CV", tir = "TIR", tar = "TAR",
    tbr = "TBR", distribution = "Distribution")
}

#' Merge-write one step's numbers into results/numbers.json.
#' Each script owns one top-level key and replaces only that key, so steps can be rerun alone.
#' @param key top-level key (data, eda, subsample, person_variance, calibration, ladder,
#'   reliability_mfpca, distribution_band).
#' @param value nested list of numbers.
#' @param path location of the JSON file.
#' @return nothing.
update_numbers <- function(key, value, path = "results/numbers.json") {
  numbers <- if (file.exists(path)) jsonlite::read_json(path, simplifyVector = FALSE) else list()
  numbers[[key]] <- value
  wanted <- c("data", "eda", "subsample", "person_variance", "calibration", "ladder",
              "reliability_mfpca", "distribution_band")
  numbers <- numbers[c(intersect(wanted, names(numbers)), setdiff(names(numbers), wanted))]
  jsonlite::write_json(numbers, path, auto_unbox = TRUE, digits = NA, pretty = TRUE,
                       na = "null", null = "null")
  invisible(NULL)
}

#' Write a results table (CSV, full precision) to results/tables/.
#' @param x data.frame or data.table.
#' @param name file name, e.g. "icc_one_day.csv".
#' @return nothing.
write_table <- function(x, name) {
  data.table::fwrite(x, file.path("results/tables", name))
  invisible(NULL)
}

#' Turn a data.frame into a list of row-lists (for numbers.json).
#' @param x data.frame.
#' @return list with one named list per row.
rows_to_list <- function(x) {
  x <- as.data.frame(x)
  lapply(seq_len(nrow(x)), function(i) as.list(x[i, , drop = FALSE]))
}


# =====================================================================================
# 2. Data preparation
# =====================================================================================

#' Read the participant table (bio.csv) and assign the diagnostic group.
#' Groups follow the ADA HbA1c cut-offs: < 5.7% normoglycemic, 5.7-6.4% prediabetes, >= 6.5% T2D.
#' @param raw_dir folder with bio.csv.
#' @param cfg configuration (cut-offs).
#' @return data.table with sid, age, gender, bmi, hba1c, fpg, group.
read_bio <- function(raw_dir, cfg) {
  bio <- suppressWarnings(data.table::fread(file.path(raw_dir, "bio.csv"), check.names = FALSE))
  data.table::setnames(bio, trimws(names(bio)))
  out <- data.table::data.table(
    sid = as.integer(bio$subject), age = as.numeric(bio$Age), gender = trimws(bio$Gender),
    bmi = as.numeric(bio$BMI), hba1c = as.numeric(bio[["A1c PDL (Lab)"]]),
    fpg = as.numeric(bio[["Fasting GLU - PDL (Lab)"]]))
  out[, group := hba1c_group(hba1c, cfg)]
  data.table::setorder(out, sid)
  out[]
}

#' Diagnostic group from HbA1c (%), intervals closed on the left as in pandas.cut(right=False).
#' @param hba1c numeric vector (%).
#' @param cfg configuration with hba1c_groups$prediabetes and $diabetes.
#' @return factor with levels group_names().
hba1c_group <- function(hba1c, cfg) {
  cut(hba1c, breaks = c(0, cfg$hba1c_groups$prediabetes, cfg$hba1c_groups$diabetes, 99),
      right = FALSE, labels = group_names())
}

#' Read one participant's CGMacros file (1-min rows), keeping the timestamp in UTC.
#' Using UTC avoids daylight-saving shifts: clock times in the file are kept exactly.
#' @param path CSV path.
#' @return data.table with all columns plus `time` (POSIXct, UTC).
read_cgm_file <- function(path) {
  raw <- data.table::fread(path, colClasses = c(Timestamp = "character"),
                           na.strings = c("", "NA"), check.names = FALSE)
  data.table::setnames(raw, trimws(names(raw)))
  raw[, time := as.POSIXct(Timestamp, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")]
  stopifnot(!anyNA(raw$time))
  raw[]
}

#' Positions of the native sensor readings inside a linearly interpolated 1-min series.
#' CGMacros stores CGM on a 1-min grid by linear interpolation between native readings.
#' Within each contiguous non-missing run the native readings sit on one phase of the sensor
#' period, and they are the only points that are always integers (sensors report whole mg/dL).
#' For each run we take the phase whose values are most often integers (first phase on ties).
#' @param x numeric vector of the stored series (NA where missing), in time order.
#' @param period native sampling period in rows (minutes): 5 for Dexcom, 15 for Libre.
#' @return integer vector of row positions of native readings.
native_reading_index <- function(x, period) {
  ok <- !is.na(x)
  n <- length(x)
  if (!any(ok)) return(integer(0))
  run <- cumsum(c(TRUE, ok[-1] != ok[-n]))          # id of each contiguous run (observed or missing)
  runs <- split(which(ok), run[ok])
  keep <- lapply(runs, function(idx) {
    share_integer <- sapply(0:(period - 1), function(ph) {
      if (ph + 1 > length(idx)) return(-Inf)         # phase does not exist in a very short run
      sel <- idx[seq.int(ph + 1, length(idx), by = period)]
      mean(abs(x[sel] - round(x[sel])) < 1e-6)
    })
    best <- which.max(share_integer) - 1              # which.max returns the first maximum
    idx[seq.int(best + 1, length(idx), by = period)]
  })
  unlist(keep, use.names = FALSE)
}

#' Native readings of one sensor column of one participant.
#' @param raw data.table from read_cgm_file().
#' @param column sensor column, e.g. "Dexcom GL".
#' @param period native period in minutes.
#' @return data.table(time, glucose).
native_readings <- function(raw, column, period) {
  idx <- native_reading_index(raw[[column]], period)
  data.table::data.table(time = raw$time[idx], glucose = raw[[column]][idx])
}

#' Calendar date and 5-min clock-time slot (0..287) of each reading.
#' @param time POSIXct in UTC.
#' @param period slot length in minutes.
#' @return list(date = IDate, slot = integer).
date_and_slot <- function(time, period) {
  seconds <- as.numeric(time)
  minute_of_day <- (seconds %% 86400) %/% 60
  list(date = data.table::as.IDate(floor(seconds / 86400)), slot = as.integer(minute_of_day %/% period))
}

#' Number of readings and coverage of every participant-day; a day is valid with >= min_cov
#' of the expected readings (70% of 288 by default).
#' @param readings data.table(sid, date, glucose).
#' @param per_day expected readings per day (288).
#' @param min_cov minimum coverage of a valid day.
#' @return data.table(sid, date, n, coverage, valid).
day_table <- function(readings, per_day, min_cov) {
  d <- readings[, .(n = .N), by = .(sid, date)]
  data.table::setorder(d, sid, date)
  d[, coverage := n / per_day]
  d[, valid := coverage >= min_cov]
  d[]
}

#' Conventional CGM metrics of one day (computed on native readings).
#' Mean, SD (n-1), CV = 100 SD / mean, % time in range [low, high], % above high, % below low.
#' @param x glucose readings of the day (mg/dL).
#' @param low,high range limits (70, 180).
#' @return named numeric vector of 6 metrics.
daily_metrics_one_day <- function(x, low, high) {
  m <- mean(x)
  s <- sd(x)
  c(mean_glucose = m, sd = s, cv = 100 * s / m,
    tir = 100 * mean(x >= low & x <= high), tar = 100 * mean(x > high), tbr = 100 * mean(x < low))
}

#' Linear interpolation of the (rare) missing slots of one daily curve; the ends are filled
#' with the nearest observed value (same as pandas interpolate(limit_direction="both")).
#' @param y numeric vector over clock-time slots with NA.
#' @return numeric vector without NA.
fill_gaps_linear <- function(y) {
  ok <- which(!is.na(y))
  if (length(ok) == length(y)) return(y)
  stats::approx(ok, y[ok], xout = seq_along(y), rule = 2)$y
}

#' Read the processed day-level files written by 01_prepare.R.
#' @param cfg configuration.
#' @return list with participants, metrics (data.table), X (metric matrix), Q (quantile matrix),
#'   ids (sid of each row), dates, sids, rows_of (row positions of each participant).
load_processed <- function(cfg) {
  participants <- data.table::fread("data/processed/participants.csv")
  participants[, group := factor(group, levels = group_names())]
  metrics <- data.table::fread("data/processed/daily_metrics.csv")
  quant <- data.table::fread("data/processed/daily_quantiles.csv")
  data.table::setorder(metrics, sid, date)
  data.table::setorder(quant, sid, date)
  stopifnot(identical(metrics$sid, quant$sid), identical(metrics$date, quant$date))
  ids <- metrics$sid
  sids <- sort(unique(ids))
  list(participants = participants, metrics = metrics,
       X = as.matrix(metrics[, metric_keys(TRUE), with = FALSE]),
       Q = as.matrix(quant[, -(1:2)]),
       ids = ids, dates = as.Date(metrics$date), sids = sids,
       rows_of = split(seq_along(ids), factor(ids, levels = sids)))
}

#' Read the gap-filled daily clock-time curves (rows in the same order as load_processed()).
#' @return numeric matrix, days x 288 slots.
load_daily_curves <- function() {
  curves <- data.table::fread("data/processed/daily_curves.csv")
  data.table::setorder(curves, sid, date)
  as.matrix(curves[, -(1:2)])
}

#' Own day-to-day SD (n-1) of every participant for each column of a day-level matrix.
#' @param X matrix (days x metrics); @param ids sid of each row.
#' @return matrix (participants x metrics), rows sorted by sid.
person_sd <- function(X, ids) {
  apply(X, 2, function(col) tapply(col, ids, sd))
}

#' Split participants into thirds of a person-level variability measure.
#' Ranks with ties broken by order (pandas rank(method="first")), then equal-frequency thirds
#' (pandas.qcut on the ranks); with 44 people the thirds have 15, 14, 15 people.
#' @param v numeric vector, one value per participant (sorted by sid).
#' @param labels labels of the thirds, from low to high variability.
#' @return factor.
variability_thirds <- function(v, labels = c("stable", "middle", "variable")) {
  r <- rank(v, ties.method = "first")
  cut(r, breaks = stats::quantile(r, c(0, 1 / 3, 2 / 3, 1)), include.lowest = TRUE, labels = labels)
}


# =====================================================================================
# 3. One-way random-effects model:  Y_ij = mu + b_i + e_ij,  b_i ~ (0, sigma_b^2), e_ij ~ (0, sigma_e^2)
# =====================================================================================

#' ANOVA (method-of-moments) estimator of the variance components, column by column.
#' Works for unbalanced data: n0 = (N - sum n_i^2 / N) / (k - 1) (Searle et al., ch. 3;
#' course: one-way random-effects model). sigma_b^2 is truncated at 0.
#' @param Y numeric vector or matrix (rows = days, columns = metrics or tau values).
#' @param ids participant of each row.
#' @param grand_mean "persons" = unweighted mean of person means in the between-person sum of
#'   squares (used by the subsampling, person-variance, calibration and ladder steps of the Python
#'   code); "observations" = mean of all days (classical ANOVA; used by the Python EDA step).
#'   With 42 people x 9 days and 2 x 8 days the two differ only in the 7th digit.
#' @return list(mu = mean of person means, sb2 = sigma_b^2, se2 = sigma_e^2), one value per column.
variance_components <- function(Y, ids, grand_mean = c("persons", "observations")) {
  grand_mean <- match.arg(grand_mean)
  Y <- as.matrix(Y)
  f <- factor(ids)
  n_i <- as.vector(table(f))
  k <- length(n_i)
  N <- sum(n_i)
  means <- rowsum(Y, f, reorder = TRUE) / n_i                      # person means (k x p)
  resid <- Y - means[as.integer(f), , drop = FALSE]
  msw <- colSums(resid^2) / max(N - k, 1)                           # within-person mean square
  centre <- if (grand_mean == "persons") colMeans(means) else colMeans(Y)
  msb <- colSums(n_i * sweep(means, 2, centre)^2) / (k - 1)         # between-person mean square
  n0 <- (N - sum(n_i^2) / N) / (k - 1)
  sb2 <- pmax((msb - msw) / n0, 0)
  list(mu = colMeans(means), sb2 = unname(sb2), se2 = unname(msw))
}

#' One-day intraclass correlation (reliability of a single day), column by column.
#' @inheritParams variance_components
#' @return numeric vector ICC = sigma_b^2 / (sigma_b^2 + sigma_e^2).
icc_one_day <- function(Y, ids, grand_mean = "observations") {
  vc <- variance_components(Y, ids, grand_mean)
  vc$sb2 / (vc$sb2 + vc$se2)
}

#' ICC of a whole function (quantile function, curve): ratio of summed components.
#' For quantile functions sum over tau of sigma^2(tau) is the Wasserstein-2 analogue of the
#' variance (cf. the functional ICC of Matabuena et al. 2023; here applied to quantile functions).
#' @inheritParams variance_components
#' @return scalar.
icc_functional <- function(Y, ids, grand_mean = "observations") {
  vc <- variance_components(Y, ids, grand_mean)
  sum(vc$sb2) / (sum(vc$sb2) + sum(vc$se2))
}

#' Spearman-Brown prophecy: reliability of the mean of d independent days.
#' @param icc one-day reliability; @param d number of days.
#' @return d icc / (1 + (d - 1) icc).
spearman_brown <- function(icc, d) d * icc / (1 + (d - 1) * icc)

#' Days needed to reach a reliability target (inverted Spearman-Brown, rounded up).
#' @param icc one-day reliability; @param target R* (0.80).
#' @return ceiling(R*/(1-R*) (1-icc)/icc).
days_needed <- function(icc, target) ceiling(target / (1 - target) * (1 - icc) / icc)

#' Participant (cluster) bootstrap of a statistic of day-level data: participants are drawn with
#' replacement and keep all their days; a person drawn twice counts as two people (course:
#' resample the independent unit).
#' @param stat function(Y, ids) returning a number.
#' @param Y matrix of day-level values; @param ids sid of each row.
#' @param B number of bootstrap replicates.
#' @return numeric vector of length B.
bootstrap_participants <- function(stat, Y, ids, B) {
  Y <- as.matrix(Y)
  people <- sort(unique(ids))
  rows_of <- split(seq_along(ids), factor(ids, levels = people))
  vapply(seq_len(B), function(b) {
    draw <- sample(length(people), length(people), replace = TRUE)
    rows <- unlist(rows_of[draw], use.names = FALSE)
    new_ids <- rep(seq_along(draw), lengths(rows_of[draw]))
    stat(Y[rows, , drop = FALSE], new_ids)
  }, numeric(1))
}

#' Percentile interval (numpy.percentile / R type 7).
#' @param x numeric vector; @param level coverage.
#' @return c(lo, hi).
percentile_interval <- function(x, level = 0.95) {
  a <- (1 - level) / 2
  unname(stats::quantile(x, c(a, 1 - a), type = 7, na.rm = TRUE))
}


# =====================================================================================
# 4. Subsampling designs
# =====================================================================================

#' All ways of choosing d of a person's n days.
#' "random": every subset of d days (all combinations, lexicographic, like itertools.combinations);
#' "consecutive": every block of d consecutive valid days.
#' @param n number of the person's days; @param d days used; @param scheme "random"/"consecutive".
#' @return integer matrix (number of subsets x d) of day positions 1..n.
day_subsets <- function(n, d, scheme) {
  if (scheme == "random") return(t(utils::combn(n, d)))
  matrix(outer(0:(n - d), 1:d, "+"), ncol = d)
}

#' Averaging matrices for an estimate and its reference.
#' Row j of `estimate` averages the d days of subset j; row j of `reference` averages all the
#' other n - d days of the same person (disjoint, so agreement is not inflated).
#' @param n number of days; @param subsets matrix from day_subsets().
#' @return list(estimate = matrix, reference = matrix, n_ref = n - d).
averaging_matrices <- function(n, subsets) {
  d <- ncol(subsets)
  A <- matrix(0, nrow(subsets), n)
  A[cbind(rep(seq_len(nrow(subsets)), d), as.vector(subsets))] <- 1 / d
  B <- (A == 0) / (n - d)
  list(estimate = A, reference = B, n_ref = n - d)
}

#' Shrink person estimates towards the population mean (best linear predictor of b_i).
#' @param raw matrix (rows = estimates, columns = metrics) or vector.
#' @param mu population mean per column; @param w shrinkage weight per column (or per row if a
#'   vector with one value per row and `by_row = TRUE`).
#' @return mu + w (raw - mu), same shape as raw.
shrink <- function(raw, mu, w, by_row = FALSE) {
  if (is.null(dim(raw))) return(mu + w * (raw - mu))
  centred <- sweep(raw, 2, mu)
  scaled <- if (by_row) centred * w else sweep(centred, 2, w, "*")
  sweep(scaled, 2, mu, "+")
}


# =====================================================================================
# 5. Person-specific day-to-day variance (empirical Bayes)
# =====================================================================================

#' Log-normal prior for a person's day-to-day variance, estimated by moments on training people.
#'   log sigma_e,i^2 ~ N(b0 + b1 x_i + b2 x_i^2, tau^2)   (C2; x_i = person's mean level)
#'   log sigma_e,i^2 ~ N(b0, tau^2)                       (C1)
#' log s_i^2 - (digamma(nu/2) - log(nu/2)) is unbiased for log sigma_i^2 with sampling variance
#' trigamma(nu/2) (nu = n_i - 1, normal days), so tau^2 = residual variance - mean trigamma.
#' (An inverse-gamma prior was tried in the Python work; the spread of log sigma^2 is too large for it.)
#' @param y day-level values of one metric; @param ids participant of each value.
#' @param use_level TRUE for C2 (quadratic in the person's level), FALSE for C1.
#' @param floor_fraction s_i^2 is floored at this fraction of the median s^2 before the log
#'   (e.g. TAR = 0 on all days gives s^2 = 0).
#' @param min_tau2 lower bound for tau^2.
#' @return list(coef = regression coefficients, tau2 = prior variance of log sigma^2).
lognormal_variance_prior <- function(y, ids, use_level = TRUE, floor_fraction = 1e-3, min_tau2 = 0.01) {
  f <- factor(ids)
  s2 <- as.vector(tapply(y, f, var))
  nu <- as.vector(tapply(y, f, length)) - 1
  level <- as.vector(tapply(y, f, mean))
  ok <- nu >= 1                                      # people with a single day carry no variance info
  s2 <- s2[ok]; nu <- nu[ok]; level <- level[ok]
  s2 <- pmax(s2, floor_fraction * stats::median(s2))
  log_s2 <- log(s2) - (digamma(nu / 2) - log(nu / 2))
  X <- if (use_level) cbind(1, level, level^2) else matrix(1, length(level), 1)
  coef <- qr.coef(qr(X), log_s2)
  resid <- as.vector(log_s2 - X %*% coef)
  tau2 <- max(sum((resid - mean(resid))^2) / (length(resid) - ncol(X)) - mean(trigamma(nu / 2)), min_tau2)
  list(coef = unname(coef), tau2 = tau2)
}

#' Posterior of a person's day-to-day variance on a grid (one row per estimate).
#' Prior: log sigma^2 = m0(x) + tau z, z on a standard-normal grid; likelihood of the person's own
#' d days: nu s^2 / sigma^2 ~ chi^2_nu (nu = d - 1; no likelihood term when nu = 0, i.e. d = 1).
#' @param coef,tau2 prior from lognormal_variance_prior().
#' @param level person's level estimated from the same days (vector, one per row).
#' @param s2 sample variance of the d days (vector; ignored where nu = 0).
#' @param nu degrees of freedom (scalar or vector).
#' @param grid standard-normal grid, e.g. seq(-4, 4, length.out = 81).
#' @return list(sig2 = matrix rows x grid of variance values, w = posterior weights, rows sum to 1).
posterior_variance_grid <- function(coef, tau2, level, s2, nu, grid) {
  n <- length(level)
  X <- cbind(1, level, level^2)[, seq_along(coef), drop = FALSE]
  prior_mean <- as.vector(X %*% coef)
  log_sig2 <- outer(prior_mean, sqrt(tau2) * grid, "+")
  sig2 <- exp(log_sig2)
  logw <- matrix(stats::dnorm(grid, log = TRUE), n, length(grid), byrow = TRUE)
  nu <- rep_len(nu, n)
  s2 <- rep_len(s2, n)
  s2[nu == 0] <- 0
  logw <- logw - (nu / 2) * log_sig2 - nu * s2 / (2 * sig2)   # vectors recycle down the rows
  row_max <- logw[cbind(seq_len(n), max.col(logw, ties.method = "first"))]
  w <- exp(logw - row_max)
  list(sig2 = sig2, w = w / rowSums(w))
}

#' Half-width of the central `level` interval of a scale mixture (normal or Student-t), row by row.
#' P(|Y| <= h) = sum_g w_g (2 F(h / sd_g) - 1) is solved for h by bisection (vectorized over rows).
#' Used for the posterior predictive of the reference: a mixture over the grid of person variances,
#' so uncertainty about the person's own variance widens the interval.
#' @param sd matrix rows x grid of component SDs; @param w matching weights.
#' @param level coverage (0.95); @param df NULL for normal components, else t degrees of freedom.
#' @param upper upper end of the bracket as a multiple of the largest SD.
#' @param iters bisection steps (45 from 60 x SD as in the Python code).
#' @return vector of half-widths.
mixture_halfwidth <- function(sd, w, level = 0.95, df = NULL, upper = 60, iters = 45) {
  cdf <- if (is.null(df)) stats::pnorm else function(z) stats::pt(z, df)
  n <- nrow(sd)
  lo <- numeric(n)
  hi <- upper * sd[cbind(seq_len(n), max.col(sd, ties.method = "first"))]
  for (i in seq_len(iters)) {
    mid <- (lo + hi) / 2
    f <- rowSums(w * (2 * cdf(mid / sd) - 1)) - level
    lo <- ifelse(f < 0, mid, lo)
    hi <- ifelse(f < 0, hi, mid)
  }
  (lo + hi) / 2
}

#' Did the interval cover the reference?
#' @param ref reference values; @param est centre; @param half half-width.
#' @return numeric 0/1.
covered <- function(ref, est, half) as.numeric(abs(ref - est) <= half)


# =====================================================================================
# 6. Calibration helpers
# =====================================================================================

#' Weighted quantile: the smallest x whose cumulative weight share reaches q
#' (numpy searchsorted on the normalized cumulative weights).
#' Used with weight 1/(number of subsets of a person), so every training person counts equally.
#' @param x values; @param w weights; @param q probability.
#' @return scalar.
weighted_quantile <- function(x, w, q) {
  o <- order(x)
  cw <- cumsum(w[o]) / sum(w)
  x[o][which(cw >= q)[1]]
}

#' Maximum-likelihood degrees of freedom of a Student-t with location fixed at 0
#' (scipy.stats.t.fit(z, floc=0)); the scale is estimated jointly and discarded.
#' @param z standardized deviations; @param bounds df is clipped to this range (2.5, 200).
#' @return scalar df.
fit_t_df <- function(z, bounds = c(2.5, 200)) {
  nll <- function(p) -sum(stats::dt(z / exp(p[2]), exp(p[1]), log = TRUE) - p[2])
  start <- c(log(5), log(stats::sd(z)))
  opt <- stats::optim(start, nll, control = list(reltol = 1e-12, maxit = 5000))
  opt <- stats::optim(opt$par, nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  min(max(exp(opt$par[1]), bounds[1]), bounds[2])
}

#' Excess kurtosis with population moments (scipy.stats.kurtosis default: Fisher, biased).
#' @param z numeric vector.
#' @return m4 / m2^2 - 3.
excess_kurtosis <- function(z) {
  m <- mean(z)
  mean((z - m)^4) / mean((z - m)^2)^2 - 3
}

#' Cross-validation folds by participant, stratified by group: participants are sorted by
#' (group, sid) and dealt round-robin into the folds (deterministic, as in the Python code).
#' @param participants data.table with sid and group.
#' @param sids participants analysed; @param n_folds number of folds.
#' @return integer vector of folds (0..n_folds-1), named by sid.
make_folds <- function(participants, sids, n_folds) {
  p <- participants[match(sids, participants$sid)]
  o <- order(as.integer(p$group), p$sid)
  fold <- integer(length(sids))
  fold[o] <- (seq_along(o) - 1) %% n_folds
  stats::setNames(fold, sids)
}


# =====================================================================================
# 7. HbA1c model ladder
# =====================================================================================

#' Fit ordinary least squares with an intercept on training rows and predict new rows.
#' @param X_train,y_train training design (without intercept) and outcome; @param X_new rows to predict.
#' @return predictions.
ols_predict <- function(X_train, y_train, X_new) {
  b <- stats::lm.fit(cbind(1, X_train), y_train)$coefficients
  as.vector(cbind(1, X_new) %*% b)
}

#' Functional PCA scores of person-level quantile functions, with the mean and the
#' eigenfunctions estimated on training people only (SVD of the centred training matrix).
#' The sign of an eigenfunction is arbitrary; it does not change OLS predictions.
#' @param Qm matrix people x tau; @param train logical vector of training people; @param k number of scores.
#' @return matrix people x k of scores.
fpca_scores <- function(Qm, train, k = 2) {
  mu <- colMeans(Qm[train, , drop = FALSE])
  V <- svd(sweep(Qm[train, , drop = FALSE], 2, mu), nu = 0, nv = k)$v
  sweep(Qm, 2, mu) %*% V
}

#' Leave-one-out R^2 = 1 - SSE / SST.
#' @param y outcome; @param pred predictions.
#' @return scalar.
r_squared <- function(y, pred) 1 - sum((y - pred)^2) / sum((y - mean(y))^2)

#' Which days each participant contributes in a ladder scenario.
#' all: every valid day; equal2: a block of `equal_days` consecutive days at a random start;
#' unequal: d_i ~ Uniform{1..max_days} (capped at the person's days), consecutive, random start.
#' @param scenario "all", "equal2" or "unequal"; @param rows_of row positions per person.
#' @param equal_days,max_days settings from the configuration.
#' @return list of selected row positions per person.
choose_days <- function(scenario, rows_of, equal_days, max_days) {
  lapply(rows_of, function(r) {
    k <- length(r)
    if (scenario == "all") return(r)
    d <- if (scenario == "equal2") equal_days else min(sample.int(max_days, 1), k)
    j <- sample.int(k - d + 1, 1)
    r[j:(j + d - 1)]
  })
}

#' One pass of the HbA1c ladder: leave-one-participant-out predictions of every model.
#'   M1 age, sex, BMI;  M2 = M1 + mean glucose + CV (raw / shrunken with common variance A /
#'   shrunken with person-specific variance C2);  M3 = M1 + 2 FPCA scores of the person-level
#'   quantile function (raw / shrunken A). Everything that is estimated (variance components,
#'   prior, population means, FPCA) uses the training people's selected days only.
#' @param sel list of selected rows per person (choose_days()).
#' @param X day-level metric matrix (columns mean_glucose, cv used); @param Q daily quantile matrix.
#' @param ids sid of each day; @param sids people; @param y HbA1c per person; @param C clinical covariates.
#' @param grid prior grid for C2; @param n_fpc number of FPCA scores.
#' @return list(preds = named list of prediction vectors, raw = raw person means of the CGM metrics).
ladder_run <- function(sel, X, Q, ids, sids, y, C, grid, n_fpc = 2) {
  cgm <- c("mean_glucose", "cv")
  n <- length(sids)
  obs <- unlist(sel, use.names = FALSE)
  oid <- ids[obs]
  d_of <- lengths(sel)
  raw <- t(sapply(sel, function(r) colMeans(X[r, cgm, drop = FALSE])))                  # n x 2
  rawQ <- t(sapply(sel, function(r) colMeans(Q[r, , drop = FALSE])))                    # barycentre of the days
  s2 <- t(sapply(sel, function(r) if (length(r) > 1) apply(X[r, cgm, drop = FALSE], 2, var) else c(0, 0)))
  models <- c("M1", "M2 raw", "M2 adj-A", "M2 adj-C2", "M3 raw", "M3 adj-A")
  preds <- stats::setNames(lapply(models, function(m) numeric(n)), models)
  for (i in seq_len(n)) {
    train <- seq_len(n) != i
    in_train <- oid %in% sids[train]
    adjA <- raw
    adjC <- raw
    for (j in seq_along(cgm)) {
      yy <- X[obs, cgm[j]][in_train]
      ii <- oid[in_train]
      vc <- variance_components(yy, ii)
      w <- d_of * vc$sb2 / (d_of * vc$sb2 + vc$se2)
      adjA[, j] <- vc$mu + w * (raw[, j] - vc$mu)
      prior <- lognormal_variance_prior(yy, ii, use_level = TRUE)
      post <- posterior_variance_grid(prior$coef, prior$tau2, raw[, j], s2[, j], d_of - 1, grid)
      sig2 <- rowSums(post$w * post$sig2)
      wk <- d_of * vc$sb2 / (d_of * vc$sb2 + sig2)
      adjC[, j] <- vc$mu + wk * (raw[, j] - vc$mu)
    }
    vq <- variance_components(Q[obs, , drop = FALSE][in_train, , drop = FALSE], oid[in_train])
    wQ <- d_of * sum(vq$sb2) / (d_of * sum(vq$sb2) + sum(vq$se2))
    adjQ <- shrink(rawQ, vq$mu, wQ, by_row = TRUE)
    pred <- function(D) ols_predict(D[train, , drop = FALSE], y[train], D[!train, , drop = FALSE])
    preds[["M1"]][i] <- pred(C)
    preds[["M2 raw"]][i] <- pred(cbind(C, raw))
    preds[["M2 adj-A"]][i] <- pred(cbind(C, adjA))
    preds[["M2 adj-C2"]][i] <- pred(cbind(C, adjC))
    preds[["M3 raw"]][i] <- pred(cbind(C, fpca_scores(rawQ, train, n_fpc)))
    preds[["M3 adj-A"]][i] <- pred(cbind(C, fpca_scores(adjQ, train, n_fpc)))
  }
  list(preds = preds, raw = raw)
}


# =====================================================================================
# 8. Reliability curves and multilevel FPCA
# =====================================================================================

#' One-way ANOVA ICC of block means, summed over columns (Python icc_blocks).
#' Note: here the between and within mean squares are summed over columns BEFORE the truncation
#' at 0, while icc_functional() truncates every column first; for these data both give the same
#' values to 6 decimals (kept as in the Python code). The grand mean is the mean of person means.
#' @param Y matrix of block means (rows = blocks, columns = metric or tau values).
#' @param person person index of each row (a person drawn twice in a bootstrap has two indices).
#' @return scalar ICC.
icc_blocks <- function(Y, person) {
  Y <- as.matrix(Y)
  f <- factor(person)
  n_i <- tabulate(f)
  k <- length(n_i)
  N <- sum(n_i)
  means <- rowsum(Y, f, reorder = TRUE) / n_i
  msw <- sum((Y - means[as.integer(f), , drop = FALSE])^2) / (N - k)
  msb <- sum(n_i * sweep(means, 2, colMeans(means))^2) / (k - 1)
  n0 <- (N - sum(n_i^2) / N) / (k - 1)
  sb <- max((msb - msw) / n0, 0)
  sb / (sb + msw)
}

#' Non-overlapping d-day blocks for a set of people, as block means.
#' consecutive: blocks of consecutive valid days starting at day `offset` + 1 of every person;
#' random: each person's days in random order, cut into floor(n_i / d) blocks.
#' Days that do not fill a whole block are not used.
#' @param Y day-level matrix; @param rows list of row positions per person (in date order).
#' @param d block length; @param how "consecutive" or "random"; @param offset first day skipped (consecutive).
#' @return list(means = block-mean matrix, person = person index of each block).
block_means <- function(Y, rows, d, how, offset = 0) {
  used <- vector("list", length(rows))
  block <- vector("list", length(rows))
  person <- vector("list", length(rows))
  next_id <- 0
  for (p in seq_along(rows)) {
    r <- rows[[p]]
    r <- if (how == "random") r[sample.int(length(r))] else r[(offset + 1):length(r)]
    m <- length(r) %/% d
    used[[p]] <- r[seq_len(m * d)]
    block[[p]] <- next_id + rep(seq_len(m), each = d)
    person[[p]] <- rep(p, m)
    next_id <- next_id + m
  }
  list(means = rowsum(Y[unlist(used), , drop = FALSE], unlist(block), reorder = TRUE) / d,
       person = unlist(person))
}

#' Reliability of d-day averages: Spearman-Brown from the one-day ICC, and the empirical ICC of
#' non-overlapping d-day block means built from consecutive days and from randomly grouped days.
#' consecutive: every offset 0..d-1 that leaves >= 2 full blocks for everybody, averaged;
#' random: `partitions` random groupings, averaged.
#' @param Y day-level matrix (1 column for a metric, 99 for quantile functions).
#' @param people participants (may repeat in a bootstrap sample); @param rows_of rows per sid.
#' @param days the d values; @param partitions random groupings per d.
#' @return list(SB, consecutive, random = vectors over d; icc1 = one-day ICC).
reliability_curves <- function(Y, people, rows_of, days, partitions) {
  rows <- rows_of[as.character(people)]
  one <- icc_blocks(Y[unlist(rows), , drop = FALSE], rep(seq_along(rows), lengths(rows)))
  n_min <- min(lengths(rows))
  out <- list(SB = spearman_brown(one, days))
  out$consecutive <- sapply(days, function(d) {
    offsets <- 0:(d - 1)
    offsets <- offsets[(n_min - offsets) %/% d >= 2]
    mean(sapply(offsets, function(o) { b <- block_means(Y, rows, d, "consecutive", o); icc_blocks(b$means, b$person) }))
  })
  out$random <- sapply(days, function(d) {
    mean(replicate(partitions, { b <- block_means(Y, rows, d, "random"); icc_blocks(b$means, b$person) }))
  })
  out$icc1 <- one
  out
}

#' Multilevel FPCA by the method of moments (Di et al. 2009; Crainiceanu et al. 2024, ch. 8):
#'   X_ij(t) = mu(t) + U_i(t) + W_ij(t).
#' K_X = total covariance of centred days; K_U = covariance between DIFFERENT days of the same
#' person (pairs weighted n_i (n_i - 1)); K_W = K_X - K_U; functional ICC = tr K_U / tr K_X.
#' Optionally the cross-product of two days of a person as a function of their calendar distance:
#' lag ratio(L) = mean over pairs at lag L of <x_a, x_b> / tr K_X (flat = fICC if days are exchangeable).
#' @param Y day-level matrix (days x grid); @param people sids (may repeat); @param rows_of rows per sid.
#' @param day_number list per sid of days since the person's first valid day (NULL = no lags).
#' @param max_lag largest lag kept.
#' @return list(mu, KX, KU, KW, ficc, lag = named vector by lag).
mfpca_moments <- function(Y, people, rows_of, day_number = NULL, max_lag = 8) {
  rows <- rows_of[as.character(people)]
  n_i <- lengths(rows)
  person <- rep(seq_along(rows), n_i)
  Ys <- Y[unlist(rows), , drop = FALSE]
  mu <- colMeans(rowsum(Ys, person, reorder = TRUE) / n_i)        # mean of person means
  Xc <- sweep(Ys, 2, mu)
  KX <- crossprod(Xc) / nrow(Xc)
  person_sums <- rowsum(Xc, person, reorder = TRUE)
  KU <- (crossprod(person_sums) - crossprod(Xc)) / sum(n_i * (n_i - 1))   # sum over pairs a != b
  out <- list(mu = mu, KX = KX, KU = KU, KW = KX - KU, ficc = sum(diag(KU)) / sum(diag(KX)))
  if (!is.null(day_number)) {
    G <- tcrossprod(Xc)                                             # inner products of all days
    start <- cumsum(c(0, n_i[-length(n_i)]))
    pairs <- do.call(rbind, lapply(seq_along(rows), function(p) start[p] + t(utils::combn(n_i[p], 2))))
    dn <- unlist(day_number[as.character(people)], use.names = FALSE)
    lag <- dn[pairs[, 2]] - dn[pairs[, 1]]
    keep <- lag <= max_lag
    lag_mean <- tapply(G[pairs][keep], lag[keep], mean)
    out$lag <- stats::setNames(as.vector(lag_mean) / sum(diag(KX)), names(lag_mean))
  }
  out
}

#' Leading eigenvalues/eigenfunctions of a covariance matrix and the share of variance they explain.
#' PVE is relative to the sum of POSITIVE eigenvalues (K_W from moments can have small negative ones).
#' @param K symmetric matrix; @param k number of components.
#' @return list(values, vectors, pve, all_values).
eigen_level <- function(K, k = 3) {
  e <- eigen(K, symmetric = TRUE)
  v <- e$values
  list(values = v[1:k], vectors = e$vectors[, 1:k, drop = FALSE], pve = v[1:k] / sum(v[v > 0]),
       all_values = v)
}


# =====================================================================================
# 9. Calibrated simultaneous band for the distributional biomarker
# =====================================================================================

#' Fit the band model on training participants.
#' Variance components of daily quantile functions per tau (sigma_b^2(tau), sigma_e^2(tau)) and their
#' Wasserstein totals SB, SE; a log-normal prior for the person's Wasserstein day-to-day variance
#' (mean over tau of the day-to-day variance), whose mean depends on the person's level.
#' @param Q daily quantile matrix; @param rows_of rows per sid; @param train_s training sids.
#' @return list(mu, sb2, se2, SB, SE, vbar, coef, tau2).
band_fit <- function(Q, rows_of, train_s) {
  rows <- rows_of[as.character(train_s)]
  pm <- t(vapply(rows, function(r) colMeans(Q[r, , drop = FALSE]), numeric(ncol(Q))))
  mu <- colMeans(pm)
  n_i <- lengths(rows)
  N <- sum(n_i)
  k <- length(rows)
  msw <- Reduce(`+`, lapply(rows, function(r) colSums(sweep(Q[r, , drop = FALSE], 2, colMeans(Q[r, , drop = FALSE]))^2))) / (N - k)
  msb <- colSums(n_i * sweep(pm, 2, mu)^2) / (k - 1)
  n0 <- (N - sum(n_i^2) / N) / (k - 1)
  sb2 <- pmax((msb - msw) / n0, 0)
  se2 <- msw
  v <- vapply(rows, function(r) mean(apply(Q[r, , drop = FALSE], 2, var)), numeric(1))
  nu <- n_i - 1
  x <- rowMeans(pm)
  lv <- log(v) - (digamma(nu / 2) - log(nu / 2))
  X <- cbind(1, x, x^2)
  coef <- qr.coef(qr(X), lv)
  resid <- as.vector(lv - X %*% coef)
  tau2 <- max(sum((resid - mean(resid))^2) / (length(resid) - 3) - mean(trigamma(nu / 2)), 0.01)
  list(mu = mu, sb2 = sb2, se2 = se2, SB = sum(sb2), SE = sum(se2), vbar = mean(se2),
       coef = unname(coef), tau2 = tau2)
}

#' Evaluate the band for every d-day subset of one person.
#' Estimate: Q_adj = mu + w (Qbar_d - mu), one weight w = d SB / (d SB + k SE) so it stays a quantile
#' function; band shape sd(tau) = sqrt((1 - w) sigma_b^2(tau) + k sigma_e^2(tau) / r).
#' A: k = 1 (common scale); C2: k = posterior mean of the person's variance scale / vbar.
#' The statistic max_tau |ref - est| / sd is what the calibration multiplier is a quantile of.
#' @param Q quantile matrix; @param rows the person's rows; @param d,scheme subset design;
#' @param P fit from band_fit(); @param grid prior grid.
#' @return list over methods "A","C2": est (subsets x tau), sd, stat; plus ref and qbar.
band_evaluate <- function(Q, rows, d, scheme, P, grid) {
  n <- length(rows)
  sub <- day_subsets(n, d, scheme)
  avg <- averaging_matrices(n, sub)
  Qp <- Q[rows, , drop = FALSE]
  qbar <- avg$estimate %*% Qp
  ref <- avg$reference %*% Qp
  r <- avg$n_ref
  out <- list(ref = ref, qbar = qbar)
  for (meth in c("A", "C2")) {
    if (meth == "A") {
      k <- rep(1, nrow(sub))
    } else {
      lvl <- rowMeans(qbar)
      s2 <- if (d >= 2) {
        apply(sub, 1, function(u) mean(apply(Qp[u, , drop = FALSE], 2, var)))
      } else rep(0, nrow(sub))
      post <- posterior_variance_grid(P$coef, P$tau2, lvl, s2, d - 1, grid)
      k <- rowSums(post$w * post$sig2) / P$vbar
    }
    w <- d * P$SB / (d * P$SB + k * P$SE)
    est <- shrink(qbar, P$mu, w, by_row = TRUE)
    sd <- sqrt(outer(1 - w, P$sb2) + outer(k, P$se2) / r)
    stat <- apply(abs(ref - est) / sd, 1, max)
    out[[meth]] <- list(est = est, sd = sd, stat = stat)
  }
  out
}


# =====================================================================================
# 10. Figures
# =====================================================================================

#' Colours of the diagnostic groups (fixed for the whole paper; colour-blind safe).
#' @return named character vector.
group_colours <- function() c(Normoglycemic = "#2a78d6", Prediabetes = "#eb6834", T2D = "#1baf7a")

#' Colours of the interval methods (Okabe-Ito based), identical in every figure.
#' @return named character vector.
method_colours <- function() {
  c("A" = "#6e6e6e", "B" = "#CC79A7", "Bt" = "#E69F00", "C1" = "#56B4E9", "C2" = "#009E73",
    "C2-t" = "#0072B2", "C2-cal" = "#D55E00",
    "A-pw" = "#b3b3b3", "A-cal" = "#3d3d3d")
}

#' Colours of the two ways of choosing days and of the Spearman-Brown prediction.
#' @return named character vector.
scheme_colours <- function() c(random = "#0072B2", consecutive = "#E69F00", "Spearman-Brown" = "black")

#' Clean minimal ggplot theme for journal figures (white background, light grid).
#' @param base_size base font size in points.
#' @return ggplot2 theme.
theme_paper <- function(base_size = 8.5) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      axis.line = ggplot2::element_line(colour = "grey35", linewidth = 0.3),
      axis.ticks = ggplot2::element_line(colour = "grey35", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = "grey25"),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = ggplot2::rel(0.95)),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.1), hjust = 0),
      plot.title.position = "plot",
      legend.position = "bottom", legend.title = ggplot2::element_blank(),
      legend.key.width = ggplot2::unit(14, "pt"), legend.key.height = ggplot2::unit(8, "pt"),
      legend.margin = ggplot2::margin(0, 0, 0, 0))
}

#' Save a figure as PNG, 300 dpi, white background, under results/figures/.
#' @param plot ggplot or patchwork object; @param name file name; @param width,height inches.
#' @return nothing.
save_figure <- function(plot, name, width = 7.2, height = 4) {
  ggplot2::ggsave(file.path("results/figures", name), plot, width = width, height = height,
                  dpi = 300, bg = "white")
  invisible(NULL)
}

#' x axis for clock time in hours (0, 6, ..., 24; label the axis "Clock time (h)").
#' @return ggplot2 scale.
scale_x_clock <- function() {
  ggplot2::scale_x_continuous(limits = c(0, 24), breaks = seq(0, 24, 6), expand = c(0.01, 0))
}
