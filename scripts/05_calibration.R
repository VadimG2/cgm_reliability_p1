# Step 5: refining C2 (person-specific day-to-day variance with a level-dependent prior).
#   A       common sigma_e^2 (baseline)
#   C2      partial pooling of sigma_e,i^2, prior mean depends on the person's level; normal mixture
#   C2-t    as C2, but day deviations are heavy-tailed: t_nu components (nu fitted on training
#           participants, variance kept equal), so the interval reflects occasional very different days
#   C2-cal  as C2, but the 95% multiplier is calibrated on the training participants: the
#           participant-weighted 95% quantile of |reference - estimate| / C2 half-width, per scheme and d.
#           A model-free fix for heavy tails AND for correlation between consecutive days.
# Random subsets and consecutive blocks, d = 1..4, reference = mean of the other days.
# 5-fold cross-validation by participant (stratified by group, deterministic round-robin): every
# parameter, nu and calibration factor is estimated on the 4 training folds only.
# The calibration factor uses the training people's own subsets with parameters fitted on the same
# people (a mild optimism, stated in the paper).

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
X <- dat$X; ids <- dat$ids; sids <- dat$sids; rows_of <- dat$rows_of
labels <- metric_labels(cfg)
keys <- metric_keys(FALSE)
days <- unlist(cfg$reliability$days)
schemes <- c("random", "consecutive")
level <- cfg$intervals$level
z <- z_value(level)
grid <- seq(-cfg$intervals$prior_grid_sd, cfg$intervals$prior_grid_sd, length.out = cfg$intervals$prior_grid_points)
folds <- make_folds(dat$participants, sids, cfg$intervals$folds)

#' Parameters of A, C2 and C2-t fitted on training days (y, idv).
fit_c2 <- function(y, idv) {
  vc <- variance_components(y, idv)
  prior <- lognormal_variance_prior(y, idv, use_level = TRUE)
  # heavy tails: deviations from the person's mean, scaled by the prior SD predicted from the
  # person's level, with the n/(n-1) correction for using the person's own mean
  pm <- ave(y, idv)
  n_i <- ave(y, idv, FUN = length)
  sig <- sqrt(exp(as.vector(cbind(1, pm, pm^2) %*% prior$coef)))
  zdev <- (y - pm) / sig * sqrt(n_i / (n_i - 1))
  list(mu = vc$mu, sb2 = vc$sb2, se2 = vc$se2, coef = prior$coef, tau2 = prior$tau2,
       nu = fit_t_df(zdev, unlist(cfg$intervals$t_df_bounds)), kurt = excess_kurtosis(zdev))
}

#' A, C2 (and optionally C2-t) intervals for every subset of one person.
evaluate_person <- function(y, rows, d, scheme, P, with_t) {
  n <- length(rows)
  sub <- day_subsets(n, d, scheme)
  avg <- averaging_matrices(n, sub)
  r <- avg$n_ref
  raw <- as.vector(avg$estimate %*% y[rows])
  ref <- as.vector(avg$reference %*% y[rows])
  s2 <- if (d >= 2) apply(sub, 1, function(u) var(y[rows[u]])) else rep(0, nrow(sub))
  wA <- d * P$sb2 / (d * P$sb2 + P$se2)
  shrA <- P$mu + wA * (raw - P$mu)
  hA <- z * sqrt((1 - wA) * P$sb2 + P$se2 / r)
  post <- posterior_variance_grid(P$coef, P$tau2, raw, s2, d - 1, grid)
  sig2 <- rowSums(post$w * post$sig2)
  w <- d * P$sb2 / (d * P$sb2 + sig2)
  shr <- P$mu + w * (raw - P$mu)
  sd_grid <- sqrt((1 - w) * P$sb2 + post$sig2 / r)
  hC <- mixture_halfwidth(sd_grid, post$w, level)
  # t components with the same variance: scale sd * sqrt((nu - 2) / nu)
  hT <- if (with_t) mixture_halfwidth(sd_grid * sqrt((P$nu - 2) / P$nu), post$w, level, df = P$nu) else NULL
  list(ref = ref, shrA = shrA, hA = rep(hA, length(ref)), shr = shr, hC = hC, hT = hT)
}

records <- list()
diag <- list()
for (f in sort(unique(folds))) {
  train_s <- sids[folds != f]
  test_s <- sids[folds == f]
  in_train <- ids %in% train_s
  for (m in keys) {
    y <- X[, m]
    P <- fit_c2(y[in_train], ids[in_train])
    diag[[length(diag) + 1]] <- data.table(fold = f, metric = labels[[m]], nu = P$nu, kurt = P$kurt)
    for (scheme in schemes) for (d in days) {
      # calibration multiplier on the training participants (each person weight 1)
      ratios <- list(); weights <- list()
      for (s in train_s) {
        e <- evaluate_person(y, rows_of[[as.character(s)]], d, scheme, P, with_t = FALSE)
        k <- abs(e$ref - e$shr) / e$hC
        ratios[[length(ratios) + 1]] <- k
        weights[[length(weights) + 1]] <- rep(1 / length(k), length(k))
      }
      qcal <- weighted_quantile(unlist(ratios), unlist(weights), level)
      for (s in test_s) {
        e <- evaluate_person(y, rows_of[[as.character(s)]], d, scheme, P, with_t = TRUE)
        records[[length(records) + 1]] <- rbind(
          data.table(method = "A", half = e$hA, cover = covered(e$ref, e$shrA, e$hA)),
          data.table(method = "C2", half = e$hC, cover = covered(e$ref, e$shr, e$hC)),
          data.table(method = "C2-t", half = e$hT, cover = covered(e$ref, e$shr, e$hT)),
          data.table(method = "C2-cal", half = qcal * e$hC, cover = covered(e$ref, e$shr, qcal * e$hC)))[
          , `:=`(metric = labels[[m]], scheme = scheme, d = d, sid = s, qcal = qcal)]
      }
    }
  }
}
R <- rbindlist(records)
D <- rbindlist(diag)

P_ <- R[, .(cover = mean(cover), width = 2 * mean(half)), by = .(metric, scheme, d, method, sid)]
own_sd <- person_sd(X[, keys], ids)
thirds <- rbindlist(lapply(keys, function(m) data.table(metric = labels[[m]], sid = sids, third = variability_thirds(own_sd[, m]))))
P_ <- merge(P_, thirds, by = c("metric", "sid"))
S <- P_[, .(coverage = mean(cover), width = mean(width), share_below_80 = mean(cover < 0.8)), by = .(metric, scheme, d, method)]
Tt <- dcast(P_[, .(cover = mean(cover)), by = .(metric, scheme, d, method, third)], metric + scheme + d + method ~ third, value.var = "cover")
S <- merge(S, Tt, by = c("metric", "scheme", "d", "method"))
S[, gap := stable - variable]
S[, width_vs_A := width / width[method == "A"], by = .(metric, scheme, d)]
QC <- R[, .(qcal = mean(qcal)), by = .(metric, scheme, d)]          # mean over test subsets of all folds
TL <- D[, .(nu = mean(nu), kurt = mean(kurt)), by = metric]
write_table(S, "calibration_summary.csv")
write_table(QC, "calibration_qcal.csv")
write_table(TL, "tails.csv")

# ---- numbers ----------------------------------------------------------------------------------
methods <- c("A", "C2", "C2-t", "C2-cal")
g <- function(m, sc, d_, meth, col) S[metric == m & scheme == sc & d == d_ & method == meth][[col]]
update_numbers("calibration", list(
  tails = setNames(lapply(labels[keys], function(m) list(nu = TL[metric == m]$nu, kurt = TL[metric == m]$kurt)), labels[keys]),
  max_kurtosis = max(TL$kurt),
  qcal = setNames(lapply(labels[keys], function(m) setNames(lapply(schemes, function(sc)
    setNames(as.list(QC[metric == m & scheme == sc][order(d)]$qcal), days)), schemes)), labels[keys]),
  d4 = setNames(lapply(labels[keys], function(m) setNames(lapply(schemes, function(sc) setNames(lapply(methods, function(meth) list(
    coverage = g(m, sc, 4, meth, "coverage"), gap = g(m, sc, 4, meth, "gap"), width_vs_A = g(m, sc, 4, meth, "width_vs_A"),
    stable = g(m, sc, 4, meth, "stable"), variable = g(m, sc, 4, meth, "variable"))), methods)), schemes)), labels[keys])
))

# ---- figure 6: coverage, fairness gap and width of A, C2, C2-cal ------------------------------------
shown <- c("A", "C2", "C2-cal")
fp <- S[method %in% shown]
fp[, metric := factor(metric, levels = labels[keys], labels = metric_short_labels()[keys])]
fp[, method := factor(method, levels = shown)][, scheme := factor(scheme, levels = schemes)]
long <- rbind(fp[, .(metric, method, scheme, d, value = coverage, panel = "Coverage")],
              fp[, .(metric, method, scheme, d, value = gap, panel = "Gap: stable - variable")],
              fp[, .(metric, method, scheme, d, value = width_vs_A, panel = "Width / width of A")])
long[, panel := factor(panel, levels = c("Coverage", "Gap: stable - variable", "Width / width of A"))]
ref_lines <- data.table(panel = factor(levels(long$panel), levels = levels(long$panel)), y = c(level, 0, 1))
p <- ggplot(long, aes(d, value, colour = method, linetype = scheme, shape = method)) +
  geom_hline(data = ref_lines, aes(yintercept = y), colour = "grey30", linewidth = 0.3, linetype = "dotted") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
  facet_grid(panel ~ metric, scales = "free_y", switch = "y") +
  scale_colour_manual(values = method_colours()[shown]) + scale_shape_manual(values = c(16, 18, 15)) +
  scale_linetype_manual(values = c(random = "solid", consecutive = "22")) +
  scale_x_continuous(breaks = days) +
  labs(x = "Days used, d", y = NULL, title = "95% intervals for the habitual value: coverage, fairness and width") +
  theme_paper() + theme(strip.placement = "outside")
save_figure(p, "fig6_coverage_methods.png", width = 7.4, height = 5)

cat(sprintf("05_calibration: d = 4 consecutive, mean glucose coverage A %.3f, C2 %.3f, C2-cal %.3f (qcal %.2f)\n",
            g("Mean glucose", "consecutive", 4, "A", "coverage"), g("Mean glucose", "consecutive", 4, "C2", "coverage"),
            g("Mean glucose", "consecutive", 4, "C2-cal", "coverage"), QC[metric == "Mean glucose" & scheme == "consecutive" & d == 4]$qcal))
