# Step 4: intervals with a person-specific day-to-day variance.
# One common sigma_e^2 gives ~95% coverage on average, but ~100% for stable people and less for
# variable ones (step 03). Each person now gets their own sigma_e,i^2, estimated in five ways:
#   A   common     one sigma_e^2 for everybody (baseline)
#   B   own (z)    sample variance of the person's own d days, normal quantile        (d >= 2)
#   Bt  own (t)    same, Student-t quantile with d - 1 df                               (d >= 2)
#   C1  pooled     empirical Bayes: log-normal prior for sigma_e,i^2 estimated on the other
#                  participants, updated with the person's own d days on a grid
#   C2  pooled+x   as C1, but the prior mean of log sigma_e,i^2 depends on the person's level
#                  (estimated from the same d days), so even d = 1 gets an individual variance
# Everything about the prior is estimated on the other participants (leave-one-participant-out).
# Interval for the reference (mean of the other r days):
#   theta_adj +/- q sqrt((1 - w_i) sigma_b^2 + sigma_e,i^2 / r),  w_i = d sigma_b^2 / (d sigma_b^2 + sigma_e,i^2)
# For C1/C2 the interval is the central 95% of the posterior predictive, a normal mixture over the
# grid of sigma_e,i^2 values, so uncertainty about the person's variance widens the interval.
# Random day subsets only (all combinations), d = 1..4. TBR is left out (zero-inflated, see EDA).

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
X <- dat$X; ids <- dat$ids; sids <- dat$sids; rows_of <- dat$rows_of
labels <- metric_labels(cfg)
keys <- metric_keys(FALSE)
days <- unlist(cfg$reliability$days)
level <- cfg$intervals$level
z <- z_value(level)
grid <- seq(-cfg$intervals$prior_grid_sd, cfg$intervals$prior_grid_sd, length.out = cfg$intervals$prior_grid_points_step04)

records <- list()
tau2_first <- list()
for (m in keys) {
  y <- X[, m]
  for (s in sids) {
    train <- ids != s
    vc <- variance_components(y[train], ids[train])
    priors <- list(C1 = lognormal_variance_prior(y[train], ids[train], use_level = FALSE),
                   C2 = lognormal_variance_prior(y[train], ids[train], use_level = TRUE))
    if (s == sids[1]) tau2_first[[labels[[m]]]] <- list(C1 = priors$C1$tau2, C2 = priors$C2$tau2)
    rows <- rows_of[[as.character(s)]]
    n <- length(rows)
    for (d in days) {
      sub <- day_subsets(n, d, "random")
      avg <- averaging_matrices(n, sub)
      r <- avg$n_ref
      raw <- as.vector(avg$estimate %*% y[rows])
      ref <- as.vector(avg$reference %*% y[rows])
      s2 <- if (d >= 2) apply(sub, 1, function(u) var(y[rows[u]])) else rep(NA_real_, nrow(sub))
      out <- list()
      # A, B, Bt: one plug-in variance per subset
      plug_in <- list(A = list(sig2 = rep(vc$se2, nrow(sub)), q = z))
      if (d >= 2) {
        plug_in$B <- list(sig2 = s2, q = z)
        plug_in$Bt <- list(sig2 = s2, q = qt(1 - (1 - level) / 2, d - 1))
      }
      for (meth in names(plug_in)) {
        sig2 <- plug_in[[meth]]$sig2
        w <- d * vc$sb2 / (d * vc$sb2 + sig2)
        est <- vc$mu + w * (raw - vc$mu)
        half <- plug_in[[meth]]$q * sqrt((1 - w) * vc$sb2 + sig2 / r)
        out[[meth]] <- data.table(method = meth, est = est, half = half)
      }
      # C1, C2: posterior of sigma_e,i^2 on the grid, predictive mixture interval
      for (meth in c("C1", "C2")) {
        post <- posterior_variance_grid(priors[[meth]]$coef, priors[[meth]]$tau2, raw,
                                        if (d >= 2) s2 else 0, d - 1, grid)
        sig2 <- rowSums(post$w * post$sig2)                         # posterior mean, used for the weight
        w <- d * vc$sb2 / (d * vc$sb2 + sig2)
        est <- vc$mu + w * (raw - vc$mu)
        sd_grid <- sqrt((1 - w) * vc$sb2 + post$sig2 / r)
        half <- mixture_halfwidth(sd_grid, post$w, level, upper = 50, iters = 55)   # root to ~1e-15 (Python: brentq)
        out[[meth]] <- data.table(method = meth, est = est, half = half)
      }
      res <- rbindlist(out)
      res[, `:=`(metric = labels[[m]], sid = s, d = d, ref = rep(ref, length(out)))]
      records[[length(records) + 1]] <- res
    }
  }
}
R <- rbindlist(records)
R[, cover := covered(ref, est, half)]

# participant-level summaries, then across participants (each person weight 1)
P <- R[, .(cover = mean(cover), width = 2 * mean(half)), by = .(metric, method, d, sid)]
own_sd <- person_sd(X[, keys], ids)
thirds <- rbindlist(lapply(keys, function(m) data.table(metric = labels[[m]], sid = sids, third = variability_thirds(own_sd[, m]))))
P <- merge(P, thirds, by = c("metric", "sid"))
S <- P[, .(coverage = mean(cover), width = mean(width), person_cov_sd = sd(cover),
           share_below_80 = mean(cover < 0.80)), by = .(metric, method, d)]
Tt <- dcast(P[, .(cover = mean(cover)), by = .(metric, method, d, third)], metric + method + d ~ third, value.var = "cover")
S <- merge(S, Tt, by = c("metric", "method", "d"))
S[, width_vs_A := width / width[method == "A"], by = .(metric, d)]
S[, tertile_gap := stable - variable]
S[, metric := factor(metric, levels = labels[keys])][, method := factor(method, levels = c("A", "B", "Bt", "C1", "C2"))]
setorder(S, metric, method, d)
S[, `:=`(metric = as.character(metric), method = as.character(method))]
write_table(S, "person_variance_summary.csv")

# ---- numbers ----------------------------------------------------------------------------------
g <- function(m, meth, d_, col) S[metric == m & method == meth & d == d_][[col]]
update_numbers("person_variance", list(
  tau2_first_fold = tau2_first,
  d4 = setNames(lapply(labels[keys], function(m) setNames(lapply(c("A", "B", "Bt", "C1", "C2"), function(meth) list(
    coverage = g(m, meth, 4, "coverage"), stable = g(m, meth, 4, "stable"), variable = g(m, meth, 4, "variable"),
    share_below_80 = g(m, meth, 4, "share_below_80"), width_vs_A = g(m, meth, 4, "width_vs_A"),
    width_vs_A_d2 = g(m, meth, 2, "width_vs_A"), tertile_gap = g(m, meth, 4, "tertile_gap"))), c("A", "B", "Bt", "C1", "C2"))),
    labels[keys])
))

# ---- figure S6: fairness gap and overall coverage of the five methods ----------------------------
fp <- copy(S)[, metric := factor(metric, levels = labels[keys], labels = metric_short_labels()[keys])]
fp[, method := factor(method, levels = c("A", "B", "Bt", "C1", "C2"))]
long <- rbind(fp[, .(metric, method, d, value = tertile_gap, panel = "Gap: stable - variable")],
              fp[, .(metric, method, d, value = coverage, panel = "Overall coverage")])
ref_lines <- data.table(panel = c("Gap: stable - variable", "Overall coverage"), y = c(0, level))
p <- ggplot(long, aes(d, value, colour = method, shape = method)) +
  geom_hline(data = ref_lines, aes(yintercept = y), linetype = "dashed", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
  facet_grid(panel ~ metric, scales = "free_y", switch = "y") +
  scale_colour_manual(values = method_colours()) + scale_shape_manual(values = c(16, 25, 24, 15, 18)) +
  scale_x_continuous(breaks = days) +
  labs(x = "Days used, d", y = NULL, title = "Person-specific day-to-day variance: coverage and fairness") +
  theme_paper() + theme(strip.placement = "outside")
save_figure(p, "figS6_person_variance_methods.png", width = 7.4, height = 3.8)

cat(sprintf("04_person_variance: CV, d = 4: coverage A %.3f (gap %.2f) vs C2 %.3f (gap %.2f)\n",
            g("CV (%)", "A", 4, "coverage"), g("CV (%)", "A", 4, "tertile_gap"),
            g("CV (%)", "C2", 4, "coverage"), g("CV (%)", "C2", 4, "tertile_gap")))
