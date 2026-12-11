# Step 6: does a reliability-adjusted biomarker change the association with HbA1c?
# Model ladder (course: M1 -> M2 -> M3), outcome HbA1c, linear regression, leave-one-participant-out:
#   M1  clinical: age, sex, BMI
#   M2  M1 + conventional CGM metrics (mean glucose, CV)
#   M3  M1 + distribution: first two FPCA scores of the person-level quantile function
# Each CGM representation enters RAW (mean of the observed days) or ADJUSTED:
#   adj-A   shrinkage with a common sigma_e^2 (weight depends on the person's number of days)
#   adj-C2  shrinkage with the person-specific sigma_e,i^2 of method C2 (M2 only)
# Scenarios
#   all      every participant uses all 8-9 days (deterministic)
#   equal2   every participant has 2 consecutive days (shrinkage with a common weight is affine,
#            so M2 adj-A must equal M2 raw: a built-in check)
#   unequal  d_i ~ Uniform{1..9} consecutive days from a random start (wear time differs, as in
#            real studies); repeated
# Variance components, priors, population means and FPCA use training participants only.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

dat <- load_processed(cfg)
X <- dat$X; Q <- dat$Q; ids <- dat$ids; sids <- dat$sids; rows_of <- dat$rows_of
bio <- dat$participants[match(sids, sid)]
y <- bio$hba1c
C <- cbind(age = bio$age, male = as.numeric(bio$gender == "M"), bmi = bio$bmi)
grid <- seq(-cfg$intervals$prior_grid_sd, cfg$intervals$prior_grid_sd, length.out = cfg$intervals$prior_grid_points)
lc <- cfg$ladder
models <- c("M1", "M2 raw", "M2 adj-A", "M2 adj-C2", "M3 raw", "M3 adj-A")

runs <- list()
for (scen in c("all", "equal2", "unequal")) {
  reps <- switch(scen, all = 1, equal2 = lc$equal2_reps, unequal = lc$unequal_reps)
  for (rep in seq_len(reps)) {
    sel <- choose_days(scen, rows_of, lc$equal_days, lc$max_days)
    out <- ladder_run(sel, X, Q, ids, sids, y, C, grid, lc$n_fpc)
    rec <- data.table(scenario = scen, rep = rep, corr_meanglucose = cor(out$raw[, 1], y))
    for (k in models) rec[, (k) := r_squared(y, out$preds[[k]])]
    runs[[length(runs) + 1]] <- rec
    if (scen == "all") all_preds <- out$preds
  }
}
Rr <- rbindlist(runs)

# participant bootstrap of the leave-one-out R^2 for the "all" scenario (predictions held fixed)
boot <- t(replicate(lc$bootstrap_B, {
  b <- sample.int(length(y), replace = TRUE)
  sapply(models, function(k) r_squared(y[b], all_preds[[k]][b]))
}))
ci_all <- data.table(model = models, boot_mean = colMeans(boot),
                     lo = apply(boot, 2, function(v) percentile_interval(v)[1]),
                     hi = apply(boot, 2, function(v) percentile_interval(v)[2]))
diff_def <- list("M2 raw - M1" = c("M2 raw", "M1"), "M3 raw - M1" = c("M3 raw", "M1"), "M3 raw - M2 raw" = c("M3 raw", "M2 raw"))
ci_diff <- rbindlist(lapply(names(diff_def), function(k) {
  v <- boot[, diff_def[[k]][1]] - boot[, diff_def[[k]][2]]
  data.table(difference = k, mean = mean(v), lo = percentile_interval(v)[1], hi = percentile_interval(v)[2])
}))
U <- Rr[scenario == "unequal"]
paired_def <- list("M2 adj-A - M2 raw" = c("M2 adj-A", "M2 raw"), "M2 adj-C2 - M2 raw" = c("M2 adj-C2", "M2 raw"),
                   "M3 adj-A - M3 raw" = c("M3 adj-A", "M3 raw"))
paired <- rbindlist(lapply(names(paired_def), function(k) {
  v <- U[[paired_def[[k]][1]]] - U[[paired_def[[k]][2]]]
  data.table(difference = k, mean = mean(v), share_better = mean(v > 0), p2.5 = percentile_interval(v)[1], p97.5 = percentile_interval(v)[2])
}))
E2 <- Rr[scenario == "equal2"]
eq_check <- max(abs(E2[["M2 adj-A"]] - E2[["M2 raw"]]))

# summary table: "all" = point LOO R^2 with participant-bootstrap CI; other scenarios = mean and
# 2.5/97.5 percentiles over the random repetitions
ladder_tab <- rbind(
  data.table(scenario = "all", model = models, r2 = unlist(Rr[scenario == "all", ..models]),
             lo = ci_all$lo, hi = ci_all$hi, interval = "participant bootstrap 95% CI"),
  rbindlist(lapply(c("equal2", "unequal"), function(sc) {
    t <- Rr[scenario == sc]
    data.table(scenario = sc, model = models, r2 = sapply(models, function(k) mean(t[[k]])),
               lo = sapply(models, function(k) percentile_interval(t[[k]])[1]),
               hi = sapply(models, function(k) percentile_interval(t[[k]])[2]),
               interval = sprintf("2.5-97.5 percentiles over %d repetitions", nrow(t)))
  })))
write_table(ladder_tab, "ladder_summary.csv")
fwrite(Rr, "results/tables/ladder_runs.csv")

# ---- numbers ----------------------------------------------------------------------------------
to_named <- function(dt, key) setNames(lapply(seq_len(nrow(dt)), function(i) as.list(dt[i, -1])), dt[[key]])
update_numbers("ladder", list(
  r2_all_days = as.list(unlist(Rr[scenario == "all", ..models])),
  r2_all_days_boot = to_named(ci_all, "model"),
  r2_diff_all_days = to_named(ci_diff, "difference"),
  unequal_paired = to_named(paired, "difference"),
  equal2_max_abs_diff_adjA_raw = eq_check,
  mean_r2_by_scenario = setNames(lapply(c("all", "equal2", "unequal"), function(sc) as.list(sapply(models, function(k) mean(Rr[scenario == sc][[k]])))),
                                 c("all", "equal2", "unequal")),
  corr_meanglucose_hba1c_all_days = Rr[scenario == "all"]$corr_meanglucose
))

# ---- figure 9 -------------------------------------------------------------------------------------
scen_col <- c(all = "#0072B2", equal2 = "#E69F00", unequal = "#D55E00")
scen_lab <- c(all = "all 8-9 days (bootstrap CI)", equal2 = "2 days each", unequal = "1-9 days, differs by person")
lt <- copy(ladder_tab)[, model := factor(model, levels = models)][, scenario := factor(scenario, levels = names(scen_col))]
p_a <- ggplot(lt, aes(model, r2, colour = scenario)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.6, position = position_dodge(width = 0.6)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = scen_col, labels = scen_lab) +
  labs(x = NULL, y = expression("Leave-one-out " * R^2 * " for HbA1c"), title = "A  Model ladder") +
  theme_paper() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
pd <- rbindlist(lapply(names(paired_def), function(k) data.table(difference = k, value = U[[paired_def[[k]][1]]] - U[[paired_def[[k]][2]]])))
pd[, difference := factor(difference, levels = names(paired_def))]
p_b <- ggplot(pd, aes(difference, value)) + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_violin(fill = "#9ec5f4", colour = NA, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", colour = "#0072B2", size = 2) +
  scale_x_discrete(labels = function(x) gsub(" - ", "\n- ", x)) +
  labs(x = NULL, y = expression("Change in " * R^2), title = "B  Adjusted - raw, unequal wear") + theme_paper()
save_figure(p_a + p_b + plot_layout(widths = c(1.5, 1)), "fig9_ladder.png", width = 7.2, height = 3.4)

cat(sprintf("06_hba1c_ladder: LOO R2 all days M1 %.3f, M2 raw %.3f, M3 raw %.3f; unequal: adj-A - raw %+.4f (better in %.0f%%)\n",
            Rr[scenario == "all"]$M1, Rr[scenario == "all"][["M2 raw"]], Rr[scenario == "all"][["M3 raw"]],
            paired$mean[1], 100 * paired$share_better[1]))
