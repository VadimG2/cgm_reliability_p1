# Run the whole analysis, steps 01-08, in order, each in a fresh R process (so every step starts
# from its own seed and reads only what earlier steps wrote to disk). Run from the repository root:
#   Rscript scripts/run_all.R        (or: pixi run analysis)
# Step 00 (obtaining and checking the raw data) is run separately: Rscript scripts/00_get_data.R
# Writes the run time of every step to results/runtime.csv.

steps <- c("01_prepare.R", "02_eda.R", "03_subsample.R", "04_person_variance.R", "05_calibration.R",
           "06_hba1c_ladder.R", "07_reliability_mfpca.R", "08_distribution_band.R")
rscript <- file.path(R.home("bin"), "Rscript")
dir.create("results", showWarnings = FALSE)

timing <- data.frame(step = steps, seconds = NA_real_)
total_start <- Sys.time()
for (i in seq_along(steps)) {
  cat(sprintf("\n=== %s ===\n", steps[i]))
  start <- Sys.time()
  status <- system2(rscript, file.path("scripts", steps[i]))
  timing$seconds[i] <- round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1)
  if (status != 0) stop(sprintf("%s failed (exit status %d); later steps not run.", steps[i], status))
  cat(sprintf("--- %s finished in %.1f s\n", steps[i], timing$seconds[i]))
}
total <- as.numeric(difftime(Sys.time(), total_start, units = "secs"))
timing <- rbind(timing, data.frame(step = "total", seconds = round(total, 1)))
write.csv(timing, "results/runtime.csv", row.names = FALSE)
cat("\nRun time per step (seconds):\n")
print(timing, row.names = FALSE)
