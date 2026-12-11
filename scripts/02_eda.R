# Step 2: exploratory analysis and the one-day reliability (ICC) of every biomarker.
#   * participant characteristics by group
#   * daily curves: person-mean curves, group mean functions with participant-bootstrap bands,
#     pointwise between/within variance along clock time
#   * distributions: person-level quantile functions, Wasserstein distances
#   * one-way random-effects ICC of one day (ANOVA estimator) with participant-bootstrap CIs,
#     overall and within each group; ICC along tau for the quantile function
# Uses the classical ANOVA estimator (between-person sum of squares around the mean of all days),
# exactly as the original Python EDA.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
X <- dat$X; Q <- dat$Q; ids <- dat$ids; sids <- dat$sids
curves <- load_daily_curves()
days_tab <- fread("data/processed/day_table.csv")
bio <- dat$participants
tau <- tau_grid(cfg)
labels <- metric_labels(cfg)
B <- cfg$eda$bootstrap_B
target <- cfg$reliability$target
typical <- cfg$subsample$typical_days
hours <- (seq_len(ncol(curves)) - 1) * cfg$cgm$native_period_min / 60
grp_of <- setNames(as.character(bio$group), bio$sid)
gcol <- group_colours()

# ---- participant characteristics (analysed participants) -------------------------------------
an <- bio[kept == TRUE]
describe <- function(x, label) {
  data.table(group = label, n = nrow(x),
             age_mean = mean(x$age), age_sd = sd(x$age), female_n = sum(x$gender == "F"),
             bmi_mean = mean(x$bmi), bmi_sd = sd(x$bmi),
             hba1c_mean = mean(x$hba1c), hba1c_sd = sd(x$hba1c),
             valid_days = sum(x$n_valid_days), valid_days_min = min(x$n_valid_days), valid_days_max = max(x$n_valid_days))
}
part_tab <- rbind(rbindlist(lapply(group_names(), function(g) describe(an[group == g], g))), describe(an, "All"))
part_tab[, `:=`(age = sprintf("%.1f (%.1f)", age_mean, age_sd), bmi = sprintf("%.1f (%.1f)", bmi_mean, bmi_sd),
                hba1c = sprintf("%.2f (%.2f)", hba1c_mean, hba1c_sd))]
write_table(part_tab, "participants.csv")

# ---- example participants: closest to the group median of person-mean glucose ---------------
pm_glucose <- tapply(X[, "mean_glucose"], ids, mean)
examples <- sapply(group_names(), function(g) {
  s <- pm_glucose[grp_of[names(pm_glucose)] == g]
  as.integer(names(s)[which.min(abs(s - median(s)))])
})

# ---- curves: person means, group means with bootstrap bands, pointwise variance -------------
person_curve <- rowsum(curves, ids) / as.vector(table(ids))          # 44 x 288, sorted by sid
group_band <- rbindlist(lapply(group_names(), function(g) {
  Yg <- person_curve[grp_of[rownames(person_curve)] == g, , drop = FALSE]
  boot <- replicate(B, colMeans(Yg[sample.int(nrow(Yg), replace = TRUE), , drop = FALSE]))
  data.table(group = g, hour = hours, mean = colMeans(Yg),
             lo = apply(boot, 1, quantile, 0.025, type = 7), hi = apply(boot, 1, quantile, 0.975, type = 7), n = nrow(Yg))
}))
vc_t <- variance_components(curves, ids, grand_mean = "observations")
icc_t <- vc_t$sb2 / (vc_t$sb2 + vc_t$se2)

# ---- distributions: Wasserstein distances --------------------------------------------------
person_q <- rowsum(Q, ids) / as.vector(table(ids))                    # person barycentres
w2_dist <- function(A) sqrt(as.matrix(dist(A))^2 / ncol(A))          # W2 between quantile functions
order_h <- bio[kept == TRUE][order(hba1c)]$sid
D2 <- w2_dist(person_q[as.character(order_h), ])
w2_between <- median(D2[upper.tri(D2)])
w2_within <- median(sapply(dat$rows_of, function(r) { Dp <- w2_dist(Q[r, ]); mean(Dp[upper.tri(Dp)]) }))

# ---- one-day ICC table -----------------------------------------------------------------------
icc_stat <- function(Y, i) icc_one_day(Y, i, "observations")
icc_dist <- function(Y, i) icc_functional(Y, i, "observations")
rows <- list()
for (m in metric_keys(TRUE)) {
  vc <- variance_components(X[, m], ids, "observations")
  boot <- bootstrap_participants(icc_stat, X[, m], ids, B)
  rows[[m]] <- data.table(metric = labels[[m]], sigma_b2 = vc$sb2, sigma_e2 = vc$se2,
                          icc = vc$sb2 / (vc$sb2 + vc$se2),
                          lo = percentile_interval(boot)[1], hi = percentile_interval(boot)[2],
                          zero_days_pct = 100 * mean(X[, m] == 0))
}
vq <- variance_components(Q, ids, "observations")
boot_q <- bootstrap_participants(icc_dist, Q, ids, B)
rows[["distribution"]] <- data.table(metric = labels[["distribution"]], sigma_b2 = sum(vq$sb2), sigma_e2 = sum(vq$se2),
                                     icc = sum(vq$sb2) / (sum(vq$sb2) + sum(vq$se2)),
                                     lo = percentile_interval(boot_q)[1], hi = percentile_interval(boot_q)[2],
                                     zero_days_pct = NA_real_)
icc_tab <- rbindlist(rows)
icc_tab[, days_for_target := days_needed(icc, target)]
icc_tab[, reliability_typical_days := spearman_brown(icc, typical)]
for (g in group_names()) {
  sel <- grp_of[as.character(ids)] == g
  icc_tab[, (paste0("icc_", g)) := c(sapply(metric_keys(TRUE), function(m) icc_one_day(X[sel, m], ids[sel])),
                                       icc_functional(Q[sel, ], ids[sel]))]
}
write_table(icc_tab, "icc_one_day.csv")
icc_tau <- vq$sb2 / (vq$sb2 + vq$se2)

# ---- person-level metrics vs HbA1c ------------------------------------------------------------
pl <- data.table(sid = sids, rowsum(X, ids) / as.vector(table(ids)))
pl <- merge(pl, bio[, .(sid, hba1c)], by = "sid")
spearman <- sapply(c("mean_glucose", "cv", "tir"), function(m) cor(pl$hba1c, pl[[m]], method = "spearman"))

# ---- numbers ----------------------------------------------------------------------------------
in_hours <- function(a, b) mean(icc_t[hours >= a & hours < b])
update_numbers("eda", list(
  participants = rows_to_list(part_tab[, .(group, n, age_mean, age_sd, female_n, bmi_mean, bmi_sd, hba1c_mean, hba1c_sd, valid_days)]),
  examples = as.list(examples),
  group_mean_daily_glucose = as.list(setNames(group_band[, mean(mean), by = group]$V1, group_names())),
  pointwise_icc_range = I(range(icc_t)),
  pointwise_icc_night_02_05 = in_hours(2, 5),
  pointwise_icc_day_08_20 = in_hours(8, 20),
  W2_between_persons_median = w2_between,
  W2_between_days_same_person_median = w2_within,
  icc_table = rows_to_list(icc_tab),
  icc_tau_at = as.list(setNames(sapply(c(0.05, 0.25, 0.5, 0.75, 0.95), function(t) icc_tau[which.min(abs(tau - t))]),
                                c("0.05", "0.25", "0.5", "0.75", "0.95"))),
  spearman_hba1c = as.list(setNames(spearman, labels[names(spearman)]))
))

# ======================================================================== figures
# fig 2: person-mean curves and group mean functions with pointwise participant-bootstrap bands
pc_long <- data.table(sid = rep(as.integer(rownames(person_curve)), ncol(person_curve)),
                      hour = rep(hours, each = nrow(person_curve)), glucose = as.vector(person_curve))
pc_long[, group := factor(grp_of[as.character(sid)], levels = group_names())]
group_band[, group := factor(group, levels = group_names())]
tir_band <- annotate("rect", xmin = -Inf, xmax = Inf, ymin = cfg$cgm$tir_low, ymax = cfg$cgm$tir_high,
                     fill = "grey85", alpha = 0.35)
group_lab <- setNames(sprintf("%s (n = %d)", group_names(), sapply(group_names(), function(g) group_band[group == g, n[1]])), group_names())
p_a <- ggplot(pc_long, aes(hour, glucose, group = sid, colour = group)) + tir_band +
  geom_line(linewidth = 0.25, alpha = 0.6) +
  scale_colour_manual(values = gcol, labels = group_lab) + scale_x_clock() +
  labs(x = "Clock time (h)", y = "Glucose (mg/dL)", title = "A  Average day of each participant") + theme_paper()
p_b <- ggplot(group_band, aes(hour, mean, colour = group, fill = group)) + tir_band +
  geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.2) + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = gcol, labels = group_lab) +
  scale_fill_manual(values = gcol, guide = "none") + scale_x_clock() +
  labs(x = "Clock time (h)", y = "Glucose (mg/dL)", title = "B  Group mean functions, 95% bootstrap bands") + theme_paper()
save_figure((p_a + guides(colour = "none")) + p_b + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
            "fig2_group_curves.png", width = 7.2, height = 3.2)

# fig 3: one-day ICC with CIs, and ICC along tau
ip <- copy(icc_tab)[, metric := factor(metric, levels = rev(metric))]
ip[, kind := ifelse(metric == labels[["distribution"]], "distribution", "scalar")]
p_a <- ggplot(ip, aes(icc, metric, colour = kind)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.7, orientation = "y") + geom_point(size = 2) +
  geom_text(aes(x = hi, label = sprintf("%.2f", icc)), hjust = -0.3, size = 2.6, colour = "grey25") +
  scale_colour_manual(values = c(scalar = "#2a78d6", distribution = "black"), guide = "none") +
  scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
  labs(x = "One-day ICC (95% participant-bootstrap CI)", y = NULL, title = "A  Reliability of one day") + theme_paper()
p_b <- ggplot(data.table(tau = tau, icc = icc_tau), aes(tau, icc)) + geom_line(linewidth = 0.7) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = expression("Probability level " * tau), y = expression("ICC(" * tau * ")"), title = "B  Along the distribution") +
  theme_paper()
save_figure(p_a + p_b + plot_layout(widths = c(1.3, 1)), "fig3_icc.png", width = 7.2, height = 2.9)

# fig S1: Dexcom coverage by participant and calendar day of the record
cov <- copy(days_tab)[, day := seq_len(.N), by = sid]
cov <- merge(cov, bio[, .(sid, group, hba1c)], by = "sid")
cov[, participant := factor(sprintf("%03d", sid), levels = sprintf("%03d", bio[order(group, hba1c)]$sid))]
p <- ggplot(cov, aes(factor(day), participant, fill = coverage)) + geom_tile(colour = "white", linewidth = 0.2) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(low = "#f0efec", high = "#184f95", limits = c(0, 1), oob = scales::squish,   # > 288 readings shown as 1
                      name = "Share of 288 readings", guide = guide_colourbar(title.position = "top", barwidth = unit(120, "pt"))) +
  labs(x = "Calendar day of the record (1 = first, partial)", y = "Participant (ordered by HbA1c)",
       title = "Dexcom coverage by participant and day") +
  theme_paper() + theme(axis.text.y = element_text(size = 5), legend.title = element_text(size = 7),
                        strip.text.y = element_text(angle = 0), panel.grid = element_blank())
save_figure(p, "figS1_coverage.png", width = 7.2, height = 7)

# fig S2: daily values of conventional metrics, participants sorted by their mean
show <- c("mean_glucose", "cv", "tir", "tbr")
dm <- rbindlist(lapply(show, function(m) data.table(metric = labels[[m]], sid = ids, value = X[, m])))
dm[, person_mean := mean(value), by = .(metric, sid)]
dm[, group := factor(grp_of[as.character(sid)], levels = group_names())]
plots <- lapply(show, function(m) {
  t <- dm[metric == labels[[m]]]
  lev <- unique(t[order(person_mean)]$sid)
  t[, participant := factor(sprintf("%03d", sid), levels = sprintf("%03d", lev))]
  ggplot(t, aes(participant, value)) +
    geom_point(aes(colour = group), position = position_jitter(width = 0.18, height = 0, seed = cfg$seed),
               size = 0.7, alpha = 0.6) +
    geom_point(data = unique(t[, .(participant, person_mean)]), aes(y = person_mean), shape = 95, size = 4) +
    scale_colour_manual(values = gcol) + labs(x = NULL, y = labels[[m]]) +
    theme_paper() + theme(axis.text.x = element_text(size = 4.5, angle = 90, vjust = 0.5))
})
p <- wrap_plots(plots, ncol = 1) + plot_layout(guides = "collect") +
  plot_annotation(title = "Daily values (points) and participant means (bars), sorted by the mean",
                  theme = theme_paper()) & theme(legend.position = "bottom")
save_figure(p, "figS2_daily_metrics.png", width = 7.2, height = 8)

# fig S3: distributions (daily quantile functions, person barycentres, glucodensities)
ex_long <- rbindlist(lapply(group_names(), function(g) {
  r <- dat$rows_of[[as.character(examples[[g]])]]
  rbind(data.table(group = g, day = rep(seq_along(r), length(tau)), tau = rep(tau, each = length(r)), q = as.vector(Q[r, ]), kind = "day"),
        data.table(group = g, day = 0L, tau = tau, q = colMeans(Q[r, ]), kind = "mean"))
}))
ex_long[, group := factor(group, levels = group_names())]
p_a <- ggplot(ex_long[kind == "day"], aes(tau, q, colour = group, group = interaction(group, day))) +
  geom_line(linewidth = 0.25, alpha = 0.5) +
  geom_line(data = ex_long[kind == "mean"], aes(group = group), linewidth = 0.9) +
  scale_colour_manual(values = gcol) +
  labs(x = expression(tau), y = "Glucose (mg/dL)", title = "A  Days of 3 participants") + theme_paper()
pq <- data.table(sid = rep(as.integer(rownames(person_q)), length(tau)), tau = rep(tau, each = nrow(person_q)), q = as.vector(person_q))
pq[, group := factor(grp_of[as.character(sid)], levels = group_names())]
p_b <- ggplot(pq, aes(tau, q, colour = group)) + geom_line(aes(group = sid), linewidth = 0.25, alpha = 0.5) +
  geom_line(data = pq[, .(q = mean(q)), by = .(group, tau)], linewidth = 0.9) +
  scale_colour_manual(values = gcol) +
  labs(x = expression(tau), y = "Glucose (mg/dL)", title = "B  Person barycentres") + theme_paper()
nr <- fread("data/processed/native_readings.csv")[, date := as.IDate(date)]
nr <- nr[days_tab[valid == TRUE & kept == TRUE, .(sid, date)], on = .(sid, date)]
grid_x <- seq(40, 350, length.out = 400)
kde <- nr[, {                                                # Gaussian kernel, Scott's bandwidth (as scipy)
  bw <- sd(glucose) * length(glucose)^(-1 / 5)
  .(x = grid_x, density = density(glucose, bw = bw, from = 40, to = 350, n = 400)$y)
}, by = sid]
kde[, group := factor(grp_of[as.character(sid)], levels = group_names())]
p_c <- ggplot(kde, aes(x, density, colour = group, group = sid)) +
  annotate("rect", xmin = cfg$cgm$tir_low, xmax = cfg$cgm$tir_high, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.35) +
  geom_line(linewidth = 0.25, alpha = 0.6) + scale_colour_manual(values = gcol) +
  labs(x = "Glucose (mg/dL)", y = "Density", title = "C  Glucodensities") + theme_paper()
no_legend <- guides(colour = "none")                            # one shared legend, taken from panel C
save_figure((p_a + no_legend) + (p_b + no_legend) +
              (p_c + guides(colour = guide_legend(override.aes = list(linewidth = 0.8, alpha = 1))) + theme(legend.position = "bottom")) +
              plot_layout(guides = "collect") & theme(legend.position = "bottom"),
            "figS3_distributions.png", width = 7.2, height = 2.9)

# fig S4: between- and within-person SD along clock time, and pointwise ICC
pv <- rbind(data.table(hour = hours, sd = sqrt(vc_t$sb2), source = "Between participants"),
            data.table(hour = hours, sd = sqrt(vc_t$se2), source = "Between days of a participant"))
p_a <- ggplot(pv, aes(hour, sd, colour = source)) + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c("Between participants" = "#0072B2", "Between days of a participant" = "#D55E00")) +
  scale_x_clock() + labs(x = "Clock time (h)", y = "SD (mg/dL)", title = "A  Two sources of variation") + theme_paper()
p_b <- ggplot(data.table(hour = hours, icc = icc_t), aes(hour, icc)) + geom_line(linewidth = 0.7) +
  scale_x_clock() + scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Clock time (h)", y = "One-day ICC(t)", title = "B  Pointwise ICC") + theme_paper()
save_figure(p_a + p_b, "figS4_pointwise_variance.png", width = 7.2, height = 2.9)

cat(sprintf("02_eda: one-day ICC mean glucose %.3f, CV %.3f, TIR %.3f, distribution %.3f; W2 between/within medians %.1f/%.1f mg/dL\n",
            icc_tab$icc[1], icc_tab$icc[3], icc_tab$icc[4], icc_tab$icc[7], w2_between, w2_within))
