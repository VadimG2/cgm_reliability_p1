# Step 3: how well does a biomarker from d days estimate the person's habitual value?
#   * for every participant and d = 1..4, the estimate uses d of the person's days and the reference
#     is the mean over ALL OTHER days of that person (disjoint, so agreement is not inflated);
#   * two ways of choosing the d days: every possible subset ("random") and consecutive blocks;
#   * variance components (mu, sigma_b^2, sigma_e^2) for a person are estimated on the OTHER
#     participants only (leave-one-participant-out), so nothing about the person leaks into its own
#     shrinkage or interval;
#   * raw d-day mean vs shrunken (reliability-adjusted) value; nominal 95% intervals for the reference;
#     empirical reliability vs the Spearman-Brown prediction; coverage by thirds of own variability.
# The only random part is the empirical reliability (one random subset per person, repeated).

suppressPackageStartupMessages({ library(data.table) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
X <- dat$X; Q <- dat$Q; ids <- dat$ids; sids <- dat$sids; rows_of <- dat$rows_of
labels <- metric_labels(cfg)
keys <- metric_keys(TRUE)
days <- unlist(cfg$reliability$days)
schemes <- c("random", "consecutive")
z <- z_value(cfg$intervals$level)

# ---- main loop: every person, d, scheme, subset ------------------------------------------------
person_rows <- list()          # person-level summaries (RMS error, coverage, weight)
draws <- list()                # estimate and reference of every subset, kept for the reliability draws
for (s in sids) {
  key_s <- as.character(s)
  rows <- rows_of[[key_s]]
  train <- ids != s
  vc <- variance_components(X[train, ], ids[train])                 # leave-one-participant-out
  vq <- variance_components(Q[train, ], ids[train])
  SB <- sum(vq$sb2); SE <- sum(vq$se2)                               # Wasserstein-sense totals
  n <- length(rows)
  for (d in days) for (scheme in schemes) {
    avg <- averaging_matrices(n, day_subsets(n, d, scheme))
    r <- avg$n_ref
    raw <- avg$estimate %*% X[rows, ]                                # d-day means (subsets x metrics)
    ref <- avg$reference %*% X[rows, ]                               # mean of the other r days
    w <- d * vc$sb2 / (d * vc$sb2 + vc$se2)                          # reliability of a d-day mean
    shr <- shrink(raw, vc$mu, w)
    half_raw <- z * sqrt(vc$se2 * (1 / d + 1 / r))                   # reference = theta + mean of r errors
    half_shr <- z * sqrt((1 - w) * vc$sb2 + vc$se2 / r)              # prediction error of theta, plus r errors
    cov_raw <- abs(ref - raw) <= matrix(half_raw, nrow(raw), ncol(raw), byrow = TRUE)
    cov_shr <- abs(ref - shr) <= matrix(half_shr, nrow(raw), ncol(raw), byrow = TRUE)
    qraw <- avg$estimate %*% Q[rows, ]
    qref <- avg$reference %*% Q[rows, ]
    wq <- d * SB / (d * SB + SE)
    qshr <- shrink(qraw, vq$mu, rep(wq, ncol(Q)))
    err_q_raw <- sqrt(rowMeans((qraw - qref)^2))                     # W2 distance to the reference
    err_q_shr <- sqrt(rowMeans((qshr - qref)^2))
    person_rows[[length(person_rows) + 1]] <- rbind(
      data.table(metric = labels[keys], scheme = scheme, d = d, sid = s,
                 err_raw = sqrt(colMeans((raw - ref)^2)), err_shr = sqrt(colMeans((shr - ref)^2)),
                 cov_raw = colMeans(cov_raw), cov_shr = colMeans(cov_shr), w = w),
      data.table(metric = labels[["distribution"]], scheme = scheme, d = d, sid = s,
                 err_raw = sqrt(mean(err_q_raw^2)), err_shr = sqrt(mean(err_q_shr^2)),
                 cov_raw = NA_real_, cov_shr = NA_real_, w = wq))
    draws[[paste(s, scheme, d)]] <- list(raw = raw, ref = ref, qraw = qraw, qref = qref)
  }
}
P <- rbindlist(person_rows)

# participant-weighted summaries: average over a person's subsets first, then over people
S <- P[, .(rmse_raw = sqrt(mean(err_raw^2)), rmse_shr = sqrt(mean(err_shr^2)),
           cover_raw = mean(cov_raw), cover_shr = mean(cov_shr), w = mean(w)), by = .(metric, scheme, d)]
S[, rmse_change_pct := 100 * (rmse_shr / rmse_raw - 1)]
write_table(S, "subsample_summary.csv")

# ---- empirical reliability: one random subset per person, correlation with the reference -----
# trace correlation of centred estimates and references (= Pearson correlation for a scalar metric);
# theory: both sides are means of days (d and typical - d of them), Spearman-Brown on each side.
vc_all <- variance_components(X, ids)
vq_all <- variance_components(Q, ids)
comp_full <- c(lapply(seq_along(keys), function(j) c(sb2 = vc_all$sb2[j], se2 = vc_all$se2[j])),
               list(c(sb2 = sum(vq_all$sb2), se2 = sum(vq_all$se2))))
names(comp_full) <- c(keys, "distribution")
reps <- cfg$subsample$reliability_reps
typical <- cfg$subsample$typical_days
trace_cor <- function(a, b) {
  a <- sweep(a, 2, colMeans(a)); b <- sweep(b, 2, colMeans(b))
  sum(a * b) / sqrt(sum(a^2) * sum(b^2))
}
empirical_reliability <- function(metric, scheme, d) {
  mean(replicate(reps, {
    pick <- lapply(sids, function(s) {
      dr <- draws[[paste(s, scheme, d)]]
      j <- sample.int(nrow(dr$raw), 1)                               # one subset of the person, uniformly
      if (metric == "distribution") list(dr$qraw[j, ], dr$qref[j, ]) else list(dr$raw[j, metric], dr$ref[j, metric])
    })
    trace_cor(do.call(rbind, lapply(pick, `[[`, 1)), do.call(rbind, lapply(pick, `[[`, 2)))
  }))
}
REL <- rbindlist(lapply(c(keys, "distribution"), function(m) {
  sb <- comp_full[[m]][["sb2"]]; se <- comp_full[[m]][["se2"]]
  rbindlist(lapply(days, function(d) data.table(
    metric = labels[[m]], d = d,
    theory = sb / sqrt((sb + se / d) * (sb + se / (typical - d))),
    SB_reliability = d * sb / (d * sb + se),
    random = empirical_reliability(m, "random", d),
    consecutive = empirical_reliability(m, "consecutive", d))))
}))
write_table(REL, "subsample_reliability.csv")

# ---- coverage of the shrunken interval by thirds of the person's own day-to-day SD ------------
own_sd <- person_sd(X, ids)
thirds <- rbindlist(lapply(keys, function(m) data.table(metric = labels[[m]], sid = sids,
                                                         third = variability_thirds(own_sd[, m], c("low", "middle", "high")))))
COVT <- merge(P[scheme == "random" & metric != labels[["distribution"]]], thirds, by = c("metric", "sid"))
COVT <- dcast(COVT[, .(cover_shr = mean(cov_shr)), by = .(metric, d, third)], metric + d ~ third, value.var = "cover_shr")
write_table(COVT, "subsample_coverage_by_variability.csv")

# ---- numbers ------------------------------------------------------------------------------------
get_s <- function(m_, d_, col, sc = "random") S[metric == m_ & d == d_ & scheme == sc][[col]]
all_labels <- unname(labels[c(keys, "distribution")])
update_numbers("subsample", list(
  components_full = setNames(lapply(comp_full, as.list), all_labels),
  rmse_change_pct_random = setNames(lapply(all_labels, function(m) setNames(as.list(sapply(days, function(d) get_s(m, d, "rmse_change_pct"))), days)), all_labels),
  coverage_shrunk_d2 = setNames(lapply(labels[keys], function(m) list(random = get_s(m, 2, "cover_shr"), consecutive = get_s(m, 2, "cover_shr", "consecutive"))), labels[keys]),
  coverage_by_variability_d2 = setNames(lapply(labels[keys], function(m) as.list(COVT[metric == m & d == 2, .(low, middle, high)])), labels[keys]),
  empirical_reliability = setNames(lapply(all_labels, function(m) list(
    random = setNames(as.list(REL[metric == m]$random), days),
    consecutive = setNames(as.list(REL[metric == m]$consecutive), days),
    theory = setNames(as.list(REL[metric == m]$theory), days))), all_labels)
))

cat(sprintf("03_subsample: CV from 2 random days: RMSE change by shrinkage %.1f%%, coverage %.3f; Mean glucose reliability d=4 random %.3f vs consecutive %.3f\n",
            get_s("CV (%)", 2, "rmse_change_pct"), get_s("CV (%)", 2, "cover_shr"),
            REL[metric == "Mean glucose" & d == 4]$random, REL[metric == "Mean glucose" & d == 4]$consecutive))
