# Step 1: from raw CGMacros files to the day-level data used by every later step.
#   * recover the native 5-min Dexcom readings from the stored 1-min interpolated series
#   * calendar days, coverage, valid days (>= 70% of 288 readings), participants with >= 8 valid days
#   * daily metrics, daily quantile functions (tau = 0.01..0.99) and gap-filled daily curves
#   * figure 1: stored rows vs native readings
# Writes data/processed/*.csv (CSV so every intermediate file can be opened and checked by hand),
# results/numbers.json (key "data") and results/figures/fig1_interpolation.png.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("R/functions.R")
cfg <- load_config()
set.seed(cfg$seed)
ensure_output_dirs()

raw_dir <- cfg$data$raw_dir
column <- cfg$cgm$sensor_column
period <- cfg$cgm$native_period_min
per_day <- cfg$cgm$readings_per_day
tau <- tau_grid(cfg)

# ---- participants and native readings --------------------------------------------------------
bio <- read_bio(raw_dir, cfg)
files <- sort(Sys.glob(file.path(raw_dir, "CGMacros-*", "CGMacros-*.csv")))
readings <- list()
meals <- list()
for (f in files) {
  sid <- as.integer(substr(basename(f), 10, 12))
  raw <- read_cgm_file(f)
  nr <- native_readings(raw, column, period)
  readings[[length(readings) + 1]] <- data.table(sid = sid, nr)
  m <- raw[!is.na(`Meal Type`), .(time, meal_type = `Meal Type`, calories = Calories, carbs = Carbs)]
  meals[[length(meals) + 1]] <- data.table(sid = sid, m)
}
readings <- rbindlist(readings)
meals <- rbindlist(meals)
ds <- date_and_slot(readings$time, period)
readings[, `:=`(date = ds$date, slot = ds$slot)]

# ---- days and participants kept ------------------------------------------------------------
days <- day_table(readings, per_day, cfg$cgm$min_day_coverage)
n_valid <- days[valid == TRUE, .(n_valid_days = .N), by = sid]
kept <- n_valid[n_valid_days >= cfg$cgm$min_valid_days, sid]
days[, kept := sid %in% kept]
bio <- merge(bio, n_valid, by = "sid", all.x = TRUE)
bio[is.na(n_valid_days), n_valid_days := 0L]
bio[, kept := sid %in% kept]

valid <- readings[days[valid == TRUE & kept == TRUE, .(sid, date)], on = .(sid, date)]
setorder(valid, sid, date, time)

# ---- daily metrics and daily quantile functions (native readings, no interpolation) ----------
metrics <- valid[, as.list(daily_metrics_one_day(glucose, cfg$cgm$tir_low, cfg$cgm$tir_high)), by = .(sid, date)]
quant <- valid[, as.list(stats::quantile(glucose, tau, type = 7, names = FALSE)), by = .(sid, date)]
setnames(quant, c("sid", "date", sprintf("q%.2f", tau)))
setorder(metrics, sid, date)
setorder(quant, sid, date)
metrics <- merge(metrics, bio[, .(sid, group)], by = "sid", sort = FALSE)
setcolorder(metrics, c("sid", "date", "group"))
setorder(metrics, sid, date)

# ---- daily clock-time curves: 288 slots, short gaps filled linearly ------------------------
slot_means <- valid[, .(glucose = mean(glucose)), by = .(sid, date, slot)]
wide <- dcast(slot_means, sid + date ~ slot, value.var = "glucose")
missing_cols <- setdiff(as.character(0:(per_day - 1)), names(wide))
if (length(missing_cols)) wide[, (missing_cols) := NA_real_]
setcolorder(wide, c("sid", "date", as.character(0:(per_day - 1))))
setorder(wide, sid, date)
curve_matrix <- as.matrix(wide[, -(1:2)])
missing_pct <- 100 * mean(is.na(curve_matrix))
curve_filled <- t(apply(curve_matrix, 1, fill_gaps_linear))
curves <- data.table(wide[, .(sid, date)], curve_filled)
setnames(curves, c("sid", "date", sprintf("s%03d", 0:(per_day - 1))))

# ---- write processed data ---------------------------------------------------------------------
fwrite(bio, "data/processed/participants.csv")
fwrite(readings[, .(sid, time = format(time, "%Y-%m-%d %H:%M:%S"), glucose, date, slot)],
       "data/processed/native_readings.csv")
fwrite(days, "data/processed/day_table.csv")
fwrite(metrics, "data/processed/daily_metrics.csv")
fwrite(quant, "data/processed/daily_quantiles.csv")
fwrite(curves, "data/processed/daily_curves.csv")
fwrite(meals[, .(sid, time = format(time, "%Y-%m-%d %H:%M:%S"), meal_type, calories, carbs)],
       "data/processed/meals.csv")

# ---- numbers --------------------------------------------------------------------------------
per_person <- table(metrics[, .N, by = sid]$N)
excluded <- sort(setdiff(bio$sid, kept))
update_numbers("data", list(
  n_participants = nrow(bio),
  n_analysed = length(kept),
  excluded = I(excluded),
  valid_days_total = nrow(metrics),
  days_per_person = as.list(stats::setNames(as.integer(per_person), names(per_person))),
  n_native_readings_all = nrow(readings),
  n_native_readings_valid_days = nrow(valid),
  n_participant_days_all = nrow(days),
  missing_slots_in_valid_days_pct = missing_pct,
  readings_at_floor = sum(readings$glucose <= cfg$cgm$floor_mgdl),
  readings_at_ceiling = sum(readings$glucose >= cfg$cgm$ceiling_mgdl),
  groups_all = as.list(table(bio$group)),
  groups_analysed = as.list(table(bio[kept == TRUE]$group))
))

# ---- figure 1: stored 1-min rows vs native readings, participant 001, three hours ----------
raw1 <- read_cgm_file(file.path(raw_dir, "CGMacros-001", "CGMacros-001.csv"))
day0 <- as.POSIXct(format(min(raw1$time), "%Y-%m-%d"), tz = "UTC")
win <- unlist(cfg$eda$example_window_hours)
t0 <- day0 + win[1] * 3600
t1 <- day0 + win[2] * 3600
in_win <- function(t) t >= t0 & t <= t1
stored <- rbind(data.table(time = raw1$time, glucose = raw1[["Dexcom GL"]], sensor = "Dexcom G6 (5 min)"),
                data.table(time = raw1$time, glucose = raw1[["Libre GL"]], sensor = "Libre (15 min)"))[in_win(time)]
native <- rbind(data.table(native_readings(raw1, "Dexcom GL", 5), sensor = "Dexcom G6 (5 min)"),
                data.table(native_readings(raw1, "Libre GL", 15), sensor = "Libre (15 min)"))[in_win(time)]
sensor_col <- c("Dexcom G6 (5 min)" = "#2a78d6", "Libre (15 min)" = "#eb6834")
p <- ggplot() +
  geom_line(data = stored, aes(time, glucose, colour = sensor), linewidth = 0.4, alpha = 0.6) +
  geom_point(data = native, aes(time, glucose, colour = sensor, shape = sensor), size = 1.3) +
  scale_colour_manual(values = sensor_col) +
  scale_shape_manual(values = c(16, 15)) +
  scale_x_datetime(date_labels = "%H:%M", timezone = "UTC") +
  labs(x = "Clock time", y = "Glucose (mg/dL)",
       title = "Stored 1-min rows (lines) are interpolations of native readings (points)") +
  theme_paper()
save_figure(p, "fig1_interpolation.png", width = 7.2, height = 3)

cat(sprintf("01_prepare: %d participants, %d kept (excluded: %s), %d valid days, %d native readings; %.3f%% missing slots\n",
            nrow(bio), length(kept), paste(excluded, collapse = ","), nrow(metrics), nrow(readings), missing_pct))
