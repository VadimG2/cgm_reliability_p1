# Step 7: reliability versus days, multilevel FPCA, dependence between days, weekday check.
#  (1) Reliability of d-day averages with participant-bootstrap intervals and the PRE-SPECIFIED target
#      R* = 0.80: Spearman-Brown from the one-day ICC (assumes independent days) and the empirical
#      ICC of non-overlapping d-day block means from consecutive days and from randomly grouped days.
#      D* = smallest d with Spearman-Brown reliability >= R*.
#  (2) Multilevel FPCA (Di et al. 2009; Crainiceanu et al. 2024, ch. 8) by the method of moments for
#      daily clock-time curves and daily quantile functions: X_ij(t) = mu(t) + U_i(t) + W_ij(t);
#      functional ICC = tr K_U / tr K_X; eigenfunctions per level.
#  (3) Are days independent given the person? Cross-product of two days of a person as a function of
#      their calendar lag, tr C(lag) / tr K_X: flat and equal to the fICC if days are exchangeable.
#  (4) Is the day of the week preserved in the de-identified dates? Record start weekdays, meal timing.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
X <- dat$X; Q <- dat$Q; ids <- dat$ids; sids <- dat$sids; rows_of <- dat$rows_of
curves <- load_daily_curves()
labels <- metric_labels(cfg)
keys <- metric_keys(FALSE)
rc <- cfg$reliability
days <- unlist(rc$days)
B <- rc$bootstrap_B
target <- rc$target
n <- length(sids)
tau <- tau_grid(cfg)
hours <- (seq_len(ncol(curves)) - 1) * cfg$cgm$native_period_min / 60
day_number <- lapply(rows_of, function(r) as.numeric(dat$dates[r] - dat$dates[r][1]))

# ---- (1) reliability curves ---------------------------------------------------------------------
features <- c(setNames(lapply(keys, function(m) X[, m, drop = FALSE]), labels[keys]),
              setNames(list(Q), labels[["distribution"]]))
rel_rows <- list(); rel_numbers <- list()
for (name in names(features)) {
  Y <- features[[name]]
  point <- reliability_curves(Y, sids, rows_of, days, rc$random_partitions)
  boots <- lapply(seq_len(B), function(b) reliability_curves(Y, sample(sids, n, replace = TRUE), rows_of, days, rc$random_partitions))
  icc1_boot <- sapply(boots, function(b) b$SB[1])
  dstar <- days_needed(point$icc1, target)
  dstar_ci <- percentile_interval(ceiling(target / (1 - target) * (1 - icc1_boot) / pmax(icc1_boot, 1e-6)))
  nums <- list(icc1 = point$icc1, dstar = dstar, dstar_ci = I(dstar_ci))
  for (curve in c("SB", "consecutive", "random")) {
    mat <- sapply(boots, function(b) b[[curve]])                     # d x B
    lo <- apply(mat, 1, function(v) percentile_interval(v)[1])
    hi <- apply(mat, 1, function(v) percentile_interval(v)[2])
    rel_rows[[length(rel_rows) + 1]] <- data.table(feature = name, curve = curve, d = days, estimate = point[[curve]],
                                                   lo = lo, hi = hi, icc1 = point$icc1, dstar = dstar,
                                                   dstar_lo = dstar_ci[1], dstar_hi = dstar_ci[2])
    for (i in seq_along(days)) {
      nums[[sprintf("%s_d%d", curve, days[i])]] <- point[[curve]][i]
      nums[[sprintf("%s_d%d_lo", curve, days[i])]] <- lo[i]
      nums[[sprintf("%s_d%d_hi", curve, days[i])]] <- hi[i]
    }
  }
  rel_numbers[[name]] <- nums
}
REL <- rbindlist(rel_rows)
write_table(REL, "reliability_curves.csv")

# ---- (2)-(3) multilevel FPCA and lag dependence ------------------------------------------------------
mf <- list(); mf_rows <- list(); lag_rows <- list()
for (what in c("curves", "quantiles")) {
  Y <- if (what == "curves") curves else Q
  f <- mfpca_moments(Y, sids, rows_of, day_number, rc$max_lag)
  bs <- lapply(seq_len(B), function(b) mfpca_moments(Y, sample(sids, n, replace = TRUE), rows_of, day_number, rc$max_lag))
  f$ficc_ci <- percentile_interval(sapply(bs, `[[`, "ficc"))
  lags <- names(f$lag)
  lag_boot <- sapply(bs, function(b) b$lag[lags])                    # lags x B
  f$lag_lo <- apply(lag_boot, 1, function(v) percentile_interval(v)[1])
  f$lag_hi <- apply(lag_boot, 1, function(v) percentile_interval(v)[2])
  f$eigU <- eigen_level(f$KU, rc$n_components)
  f$eigW <- eigen_level(f$KW, rc$n_components)
  ev <- f$eigW$all_values
  f$neg_share_W <- -sum(ev[ev < 0]) / sum(ev[ev > 0])
  f$grid <- if (what == "curves") hours else tau
  mf[[what]] <- f
  for (lev in c("U", "W")) {
    e <- f[[paste0("eig", lev)]]
    mf_rows[[length(mf_rows) + 1]] <- data.table(data = what, level = ifelse(lev == "U", "between persons (U)", "between days (W)"),
                                                 component = seq_len(rc$n_components), eigenvalue = e$values, pve = e$pve,
                                                 ficc = f$ficc, ficc_lo = f$ficc_ci[1], ficc_hi = f$ficc_ci[2],
                                                 negative_eigen_share_W = f$neg_share_W)
  }
  lag_rows[[length(lag_rows) + 1]] <- data.table(data = what, lag = as.integer(lags), ratio = f$lag, lo = f$lag_lo, hi = f$lag_hi, ficc = f$ficc)
}
mg <- mfpca_moments(X[, "mean_glucose", drop = FALSE], sids, rows_of, day_number, rc$max_lag)
lag_rows[[length(lag_rows) + 1]] <- data.table(data = "mean glucose (scalar)", lag = as.integer(names(mg$lag)), ratio = mg$lag,
                                               lo = NA_real_, hi = NA_real_, ficc = mg$ficc)
write_table(rbindlist(mf_rows), "mfpca_summary.csv")
write_table(rbindlist(lag_rows), "lag_dependence.csv")

# ---- (4) weekday check ------------------------------------------------------------------------------
nr <- fread("data/processed/native_readings.csv")[sid %in% sids]
nr[, time := as.POSIXct(time, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")]
start <- nr[, .(start = min(time)), by = sid]
weekday_names <- c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun")
start[, weekday := factor(weekday_names[(as.POSIXlt(start)$wday + 6) %% 7 + 1], levels = weekday_names)]
wd_counts <- table(start$weekday)
chi <- suppressWarnings(chisq.test(as.vector(wd_counts)))             # uniform over the 7 weekdays
meals <- fread("data/processed/meals.csv")[sid %in% sids]
meals[, time := as.POSIXct(time, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")]
meals[, `:=`(date = as.IDate(time), meal = tolower(trimws(meal_type)))]
first <- meals[, .(time = min(time)), by = .(sid, date)]
first[, `:=`(hour = as.POSIXlt(time)$hour + as.POSIXlt(time)$min / 60, weekend = as.POSIXlt(date)$wday %in% c(0, 6))]
pp <- dcast(first[, .(hour = mean(hour)), by = .(sid, weekend)], sid ~ weekend, value.var = "hour")
setnames(pp, c("sid", "weekday", "weekend"))
pp <- pp[!is.na(weekday) & !is.na(weekend)]
wil <- wilcox.test(pp$weekend, pp$weekday, paired = TRUE)
bf <- meals[meal == "breakfast"]
bf_weekend <- mean(as.POSIXlt(bf$time)$wday %in% c(0, 6))
years <- sort(unique(as.POSIXlt(start$start)$year + 1900))
weekday_tab <- rbind(
  data.table(item = paste("record start on", names(wd_counts)), value = as.numeric(wd_counts)),
  data.table(item = c("chi-square p (uniform start weekday)", "first record year", "last record year",
                      "participants with weekday and weekend days", "first meal hour, weekdays (mean of persons)",
                      "first meal hour, weekend (mean of persons)", "Wilcoxon signed-rank p (weekend vs weekday)",
                      "share of breakfasts on Sat/Sun"),
             value = c(chi$p.value, min(years), max(years), nrow(pp), mean(pp$weekday), mean(pp$weekend), wil$p.value, bf_weekend)))
write_table(weekday_tab, "weekday_check.csv")

# ---- numbers ----------------------------------------------------------------------------------
update_numbers("reliability_mfpca", list(
  target = target,
  reliability = rel_numbers,
  mfpca = lapply(mf, function(f) list(ficc = f$ficc, ficc_ci = I(f$ficc_ci), pveU = I(f$eigU$pve), pveW = I(f$eigW$pve),
                                      negative_eigen_share_W = f$neg_share_W,
                                      lag = as.list(f$lag), lag_ci = setNames(lapply(seq_along(f$lag), function(i) I(c(f$lag_lo[i], f$lag_hi[i]))), names(f$lag)))),
  lag_mean_glucose = as.list(mg$lag),
  start_weekday_counts = as.list(setNames(as.integer(wd_counts), names(wd_counts))),
  start_weekday_chisq_p = chi$p.value,
  start_years = I(years),
  first_meal_hour_weekday_vs_weekend = list(n = nrow(pp), weekday = mean(pp$weekday), weekend = mean(pp$weekend), wilcoxon_p = wil$p.value),
  breakfasts_on_weekend_share = bf_weekend
))

# ======================================================================== figures
# fig 4: reliability versus days
rp <- copy(REL)
rp[, panel := factor(sprintf("%s (D* = %d)", feature, dstar), levels = unique(sprintf("%s (D* = %d)", feature, dstar)))]
rp[, curve := factor(ifelse(curve == "SB", "Spearman-Brown", curve), levels = c("Spearman-Brown", "random", "consecutive"))]
dodge <- c("Spearman-Brown" = 0, random = -0.08, consecutive = 0.08)
rp[, x := d + dodge[as.character(curve)]]
p <- ggplot(rp, aes(x, estimate, colour = curve)) +
  geom_hline(yintercept = target, colour = "#009E73", linewidth = 0.4) +
  geom_ribbon(data = rp[curve == "Spearman-Brown"], aes(ymin = lo, ymax = hi), fill = "grey70", colour = NA, alpha = 0.3) +
  geom_line(data = rp[curve == "Spearman-Brown"], linetype = "dashed", linewidth = 0.5) +
  geom_errorbar(data = rp[curve != "Spearman-Brown"], aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.5) +
  geom_line(data = rp[curve != "Spearman-Brown"], linewidth = 0.5) +
  geom_point(data = rp[curve != "Spearman-Brown"], size = 1.3) +
  facet_wrap(~ panel, ncol = 3) +
  scale_colour_manual(values = scheme_colours(), labels = c("Spearman-Brown" = "Spearman-Brown (independent days)", random = "random days", consecutive = "consecutive days")) +
  scale_x_continuous(breaks = days) + scale_y_continuous(limits = c(min(0.4, min(rp$lo)), 1)) +
  labs(x = "Days averaged, d", y = "Reliability of a d-day average",
       title = sprintf("Reliability versus days (95%% participant-bootstrap intervals; line: R* = %.2f)", target)) +
  theme_paper()
save_figure(p, "fig4_reliability_curves.png", width = 7.2, height = 4.4)

# fig 5: lag dependence
lp <- rbindlist(lag_rows)[data %in% c("curves", "quantiles")]
lp[, data := factor(data, levels = c("curves", "quantiles"), labels = c("Daily clock-time curves", "Daily quantile functions"))]
p <- ggplot(lp, aes(lag, ratio)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#0072B2", alpha = 0.18) +
  geom_line(colour = "#0072B2", linewidth = 0.6) + geom_point(colour = "#0072B2", size = 1.4) +
  geom_hline(aes(yintercept = ficc), linetype = "dashed", linewidth = 0.4) +
  facet_wrap(~ data) + scale_x_continuous(breaks = seq_len(rc$max_lag)) +
  labs(x = "Days between the two days (lag)", y = expression("tr C(lag) / tr " * K[X]),
       title = "Similarity of two days of a person by their distance (dashed: fICC, independent days)") +
  theme_paper()
save_figure(p, "fig5_lag_dependence.png", width = 7.2, height = 3)

# fig 8 and S5: MFPCA eigenfunctions, mean +/- 2 sqrt(lambda) phi
mfpca_plot <- function(f, xlab, title, clock) {
  long <- rbindlist(lapply(c("U", "W"), function(lev) {
    e <- f[[paste0("eig", lev)]]
    rbindlist(lapply(seq_len(rc$n_components), function(k) {
      sgn <- sign(sum(e$vectors[, k])); if (sgn == 0) sgn <- 1
      shift <- 2 * sqrt(e$values[k]) * e$vectors[, k] * sgn
      lab <- sprintf("%s, component %d: %.0f%%", ifelse(lev == "U", "Level 1 (persons)", "Level 2 (days)"), k, 100 * e$pve[k])
      rbind(data.table(panel = lab, x = f$grid, y = f$mu, line = "mean"),
            data.table(panel = lab, x = f$grid, y = f$mu + shift, line = "mean + 2 sqrt(lambda) phi"),
            data.table(panel = lab, x = f$grid, y = f$mu - shift, line = "mean - 2 sqrt(lambda) phi"))
    }))
  }))
  long[, panel := factor(panel, levels = unique(panel))]
  p <- ggplot(long, aes(x, y, colour = line)) + geom_line(linewidth = 0.55) + facet_wrap(~ panel, ncol = 3) +
    scale_colour_manual(values = c("mean" = "grey55", "mean + 2 sqrt(lambda) phi" = "#0072B2", "mean - 2 sqrt(lambda) phi" = "#D55E00"),
                        labels = c("mean" = "mean", "mean + 2 sqrt(lambda) phi" = expression("mean + 2" * sqrt(lambda) * phi),
                                   "mean - 2 sqrt(lambda) phi" = expression("mean - 2" * sqrt(lambda) * phi))) +
    labs(x = xlab, y = "Glucose (mg/dL)", title = title) + theme_paper()
  if (clock) p <- p + scale_x_clock()
  p
}
save_figure(mfpca_plot(mf$curves, "Clock time (h)", sprintf("Multilevel FPCA of daily curves: fICC = %.2f (95%% CI %.2f-%.2f)",
                                                         mf$curves$ficc, mf$curves$ficc_ci[1], mf$curves$ficc_ci[2]), TRUE),
            "fig8_mfpca.png", width = 7.2, height = 4.6)
save_figure(mfpca_plot(mf$quantiles, expression("Probability level " * tau), sprintf("Multilevel FPCA of daily quantile functions: fICC = %.2f (95%% CI %.2f-%.2f)",
                                                                                     mf$quantiles$ficc, mf$quantiles$ficc_ci[1], mf$quantiles$ficc_ci[2]), FALSE),
            "figS5_mfpca_quantiles.png", width = 7.2, height = 4.6)

cat(sprintf("07_reliability_mfpca: D* mean glucose %d, CV %d; fICC curves %.3f, quantiles %.3f; lag-1/lag-6 ratio curves %.2f/%.2f; start weekday chi2 p = %.2f\n",
            rel_numbers[["Mean glucose"]]$dstar, rel_numbers[["CV (%)"]]$dstar, mf$curves$ficc, mf$quantiles$ficc,
            mf$curves$lag[["1"]], mf$curves$lag[["6"]], chi$p.value))
