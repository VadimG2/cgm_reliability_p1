# Step 8: a calibrated, person-specific uncertainty band for the DISTRIBUTIONAL biomarker.
# Biomarker: the person's quantile function from d days (Wasserstein barycentre = mean of daily
# quantile functions), reliability-adjusted with ONE weight so it stays a valid (monotone) quantile function:
#     Q_adj(tau) = mu(tau) + w (Qbar_d(tau) - mu(tau)),   w = d SB / (d SB + k_i SE),
# SB, SE = sums over tau of sigma_b^2(tau), sigma_e^2(tau); k_i = person's variance scale.
# Band shape: sd_i(tau) = sqrt((1 - w) sigma_b^2(tau) + k_i sigma_e^2(tau) / r), r = days in the reference.
# Target: the reference = barycentre of the person's OTHER days, covered at EVERY tau (simultaneous band).
# Methods
#   A-pw    common scale (k_i = 1), pointwise +/- 1.96 sd (naive: shows why pointwise is not enough)
#   A-cal   common scale, multiplier q = 95% quantile of max_tau |ref - est| / sd on training participants
#   C2-cal  person-specific k_i: empirical-Bayes partial pooling of the person's Wasserstein day-to-day
#           variance (log-normal prior, prior mean depends on the level), then the same max-calibration
# 5-fold CV by participant (stratified by group), random subsets and consecutive blocks, d = 1..4.
# Coverage overall and by thirds of the person's own day-to-day variability; width relative to A-cal.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
Q <- dat$Q; ids <- dat$ids; sids <- dat$sids; rows_of <- dat$rows_of
tau <- tau_grid(cfg)
days <- unlist(cfg$reliability$days)
schemes <- c("random", "consecutive")
level <- cfg$intervals$level
z <- z_value(level)
grid <- seq(-cfg$intervals$prior_grid_sd, cfg$intervals$prior_grid_sd, length.out = cfg$intervals$prior_grid_points)
folds <- make_folds(dat$participants, sids, cfg$intervals$folds)

records <- list(); examples <- list()
for (f in sort(unique(folds))) {
  train_s <- sids[folds != f]
  test_s <- sids[folds == f]
  P <- band_fit(Q, rows_of, train_s)
  for (scheme in schemes) for (d in days) {
    # calibration multipliers for A and C2 on the training participants (each person weight 1)
    train_eval <- lapply(train_s, function(s) band_evaluate(Q, rows_of[[as.character(s)]], d, scheme, P, grid))
    wts <- unlist(lapply(train_eval, function(e) rep(1 / length(e$A$stat), length(e$A$stat))))
    q <- c(A = weighted_quantile(unlist(lapply(train_eval, function(e) e$A$stat)), wts, level),
           C2 = weighted_quantile(unlist(lapply(train_eval, function(e) e$C2$stat)), wts, level))
    for (s in test_s) {
      e <- band_evaluate(Q, rows_of[[as.character(s)]], d, scheme, P, grid)
      for (meth in c("A-pw", "A-cal", "C2-cal")) {
        base <- if (meth == "C2-cal") e$C2 else e$A
        mult <- switch(meth, "A-pw" = z, "A-cal" = q[["A"]], "C2-cal" = q[["C2"]])
        half <- mult * base$sd
        inside <- abs(e$ref - base$est) <= half                         # subsets x tau
        records[[length(records) + 1]] <- data.table(
          scheme = scheme, d = d, sid = s, method = meth,
          sim_cover = as.numeric(rowSums(!inside) == 0), pw_cover = rowMeans(inside), width = 2 * rowMeans(half), mult = mult,
          w2_raw = sqrt(rowMeans((e$ref - e$qbar)^2)), w2_adj = sqrt(rowMeans((e$ref - base$est)^2)))
        if (scheme == "consecutive" && d == 2) {
          examples[[paste(s, meth)]] <- data.table(sid = s, method = meth, tau = tau, est = base$est[1, ], half = half[1, ],
                                                   ref = e$ref[1, ], qbar = e$qbar[1, ])
        }
      }
    }
  }
}
R <- rbindlist(records)
P_ <- R[, .(sim = mean(sim_cover), pw = mean(pw_cover), width = mean(width), w2_raw = mean(w2_raw),
            w2_adj = mean(w2_adj), mult = mean(mult)), by = .(scheme, d, method, sid)]
own_var <- sapply(rows_of, function(r) mean(apply(Q[r, ], 2, var)))     # Wasserstein day-to-day variance
P_ <- merge(P_, data.table(sid = sids, third = variability_thirds(own_var)), by = "sid")
S <- P_[, .(sim_cover = mean(sim), pw_cover = mean(pw), width = mean(width), share_below_80 = mean(sim < 0.8),
            mult = mean(mult), w2_raw = mean(w2_raw), w2_adj = mean(w2_adj)), by = .(scheme, d, method)]
Tt <- dcast(P_[, .(sim = mean(sim)), by = .(scheme, d, method, third)], scheme + d + method ~ third, value.var = "sim")
S <- merge(S, Tt, by = c("scheme", "d", "method"))
S[, gap := stable - variable]
S[, width_vs_Acal := width / width[method == "A-cal"], by = .(scheme, d)]
write_table(S, "distribution_band_summary.csv")

# ---- numbers ----------------------------------------------------------------------------------
methods <- c("A-pw", "A-cal", "C2-cal")
g <- function(sc, d_, meth, col) S[scheme == sc & d == d_ & method == meth][[col]]
update_numbers("distribution_band", list(
  sim_cover = setNames(lapply(schemes, function(sc) setNames(lapply(methods, function(meth)
    setNames(as.list(sapply(days, function(d_) g(sc, d_, meth, "sim_cover"))), days)), methods)), schemes),
  pointwise_cover_A_pw = setNames(lapply(schemes, function(sc) setNames(as.list(sapply(days, function(d_) g(sc, d_, "A-pw", "pw_cover"))), days)), schemes),
  d4 = setNames(lapply(schemes, function(sc) setNames(lapply(methods, function(meth) list(
    stable = g(sc, 4, meth, "stable"), variable = g(sc, 4, meth, "variable"), gap = g(sc, 4, meth, "gap"),
    width_vs_Acal = g(sc, 4, meth, "width_vs_Acal"), mult = g(sc, 4, meth, "mult"))), methods)), schemes),
  own_variance_summary = as.list(c(n = length(own_var), mean = mean(own_var), sd = sd(own_var), min = min(own_var),
                                   q25 = unname(quantile(own_var, 0.25)), median = median(own_var),
                                   q75 = unname(quantile(own_var, 0.75)), max = max(own_var)))
))

# ---- figure 7: simultaneous coverage, fairness gap and width ----------------------------------------
fp <- copy(S)[, method := factor(method, levels = methods)][, scheme := factor(scheme, levels = schemes)]
long <- rbind(fp[, .(method, scheme, d, value = sim_cover, panel = "Simultaneous coverage")],
              fp[, .(method, scheme, d, value = gap, panel = "Gap: stable - variable third")],
              fp[method != "A-pw", .(method, scheme, d, value = width_vs_Acal, panel = "Mean band width / A-cal")])
long[, panel := factor(panel, levels = c("Simultaneous coverage", "Gap: stable - variable third", "Mean band width / A-cal"))]
ref_lines <- data.table(panel = factor(levels(long$panel), levels = levels(long$panel)), y = c(level, 0, 1))
p <- ggplot(long, aes(d, value, colour = method, linetype = scheme, shape = method)) +
  geom_hline(data = ref_lines, aes(yintercept = y), colour = "grey30", linewidth = 0.3, linetype = "dotted") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
  facet_wrap(~ panel, scales = "free_y") +
  scale_colour_manual(values = method_colours()[methods]) + scale_shape_manual(values = c(1, 15, 18)) +
  scale_linetype_manual(values = c(random = "solid", consecutive = "22")) + scale_x_continuous(breaks = days) +
  labs(x = "Days used, d", y = NULL, title = "Band for a person's glucose distribution: does it contain the whole reference?") +
  theme_paper()
save_figure(p, "fig7_distribution_band.png", width = 7.2, height = 3)

# ---- figure 7b: most stable and most variable participant, first two consecutive days ----------------
pick <- c(as.integer(names(which.min(own_var))), as.integer(names(which.max(own_var))))
ex <- rbindlist(examples)[sid %in% pick & method %in% c("A-cal", "C2-cal")]
ex[, panel := factor(ifelse(sid == pick[1], sprintf("Participant %03d: most stable", sid), sprintf("Participant %03d: most variable", sid)),
                     levels = c(sprintf("Participant %03d: most stable", pick[1]), sprintf("Participant %03d: most variable", pick[2])))]
lines <- rbind(ex[method == "C2-cal", .(panel, tau, value = qbar, curve = "raw: 2 days")],
               ex[method == "C2-cal", .(panel, tau, value = est, curve = "adjusted (C2)")],
               ex[method == "C2-cal", .(panel, tau, value = ref, curve = "reference: other days")])
p <- ggplot() +
  geom_ribbon(data = ex, aes(tau, ymin = est - half, ymax = est + half, fill = method), alpha = 0.22) +
  geom_line(data = lines, aes(tau, value, colour = curve, linetype = curve), linewidth = 0.55) +
  facet_wrap(~ panel, scales = "free_y") +
  scale_fill_manual(values = method_colours()[c("A-cal", "C2-cal")], labels = c("A-cal band", "C2-cal band")) +
  scale_colour_manual(values = c("raw: 2 days" = "grey55", "adjusted (C2)" = "#D55E00", "reference: other days" = "black")) +
  scale_linetype_manual(values = c("raw: 2 days" = "solid", "adjusted (C2)" = "solid", "reference: other days" = "dashed")) +
  labs(x = expression("Probability level " * tau), y = "Glucose (mg/dL)",
       title = "First two days of the record: adjusted distribution with calibrated bands") +
  theme_paper()
save_figure(p, "fig7b_distband_examples.png", width = 7.2, height = 3.2)

cat(sprintf("08_distribution_band: simultaneous coverage d = 4 consecutive: A-pw %.3f, A-cal %.3f, C2-cal %.3f; gap A-cal %.2f vs C2-cal %.2f\n",
            g("consecutive", 4, "A-pw", "sim_cover"), g("consecutive", 4, "A-cal", "sim_cover"), g("consecutive", 4, "C2-cal", "sim_cover"),
            g("consecutive", 4, "A-cal", "gap"), g("consecutive", 4, "C2-cal", "gap")))
