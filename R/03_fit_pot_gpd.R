# 03: Fit the frequentist POT/GPD model and bootstrap all return levels.
source("R/utils.R")
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/example_config.R"
cfg <- load_config(config_path)
clean <- readRDS(file.path(cfg$output_dir, "01_clean_data.rds"))
events <- readRDS(file.path(cfg$output_dir, "02_events.rds"))
threshold <- events$threshold_mm[1]
excess <- events$excess_mm
observed_years <- (as.numeric(max(clean$date) - min(clean$date)) + 1) / 365.25
rate <- nrow(events) / observed_years

fit <- fit_gpd(excess, cfg$min_excess)
fit$threshold <- threshold
if (!fit$converged) {
  stop("Main GPD fit did not converge cleanly (optimizer code ", fit$convergence, "). No return levels produced.")
}
if (!fit$hessian_positive_definite) {
  warning("The main-fit Hessian is not positive definite; interpret Wald standard errors cautiously.")
}

periods <- sort(unique(c(
  cfg$return_periods,
  seq(cfg$plot_min_return_period, cfg$plot_max_return_period, by = cfg$plot_step)
)))
main_return_levels <- vapply(
  periods,
  gpd_return_level,
  numeric(1),
  threshold = threshold,
  scale = fit$scale,
  shape = fit$shape,
  rate = rate
)

replicates <- as.integer(cfg$bootstrap_replicates)
if (replicates < 100) stop("At least 100 bootstrap replicates are required; use more for real analyses.")
boot_return_levels <- matrix(NA_real_, nrow = replicates, ncol = length(periods), dimnames = list(NULL, periods))
boot_parameters <- matrix(NA_real_, nrow = replicates, ncol = 2, dimnames = list(NULL, c("scale", "shape")))
valid <- rep(FALSE, replicates)
set.seed(cfg$bootstrap_seed)

for (b in seq_len(replicates)) {
  resampled <- sample(excess, size = length(excess), replace = TRUE)
  boot_fit <- suppressWarnings(tryCatch(fit_gpd(resampled, cfg$min_excess), error = function(e) NULL))
  if (is.null(boot_fit) || !boot_fit$converged) next
  estimates <- tryCatch(
    vapply(
      periods, gpd_return_level, numeric(1), threshold = threshold,
      scale = boot_fit$scale, shape = boot_fit$shape, rate = rate
    ),
    error = function(e) rep(NA_real_, length(periods))
  )
  if (all(is.finite(estimates))) {
    valid[b] <- TRUE
    boot_return_levels[b, ] <- estimates
    boot_parameters[b, ] <- c(boot_fit$scale, boot_fit$shape)
  }
}
if (sum(valid) < 30) {
  stop("Fewer than 30 bootstrap replicates converged; uncertainty bands are not reported.")
}

fit$rate <- rate
fit$observed_years <- observed_years
fit$return_periods <- periods
fit$return_levels <- main_return_levels
saveRDS(fit, file.path(cfg$output_dir, "03_model_fit.rds"))
saveRDS(
  list(
    return_levels = boot_return_levels,
    parameters = boot_parameters,
    valid = valid,
    threshold = threshold,
    rate = rate,
    periods = periods,
    seed = cfg$bootstrap_seed
  ),
  file.path(cfg$output_dir, "03_bootstrap.rds")
)
write_summary(file.path(cfg$output_dir, "03_fit_summary.csv"), list(
  station_id = clean$station[1],
  threshold_mm = round(threshold, 6),
  independent_events = nrow(events),
  observed_years = round(observed_years, 6),
  annual_event_rate = round(rate, 6),
  scale_mm = round(fit$scale, 6),
  scale_wald_se = round(fit$scale_se, 6),
  shape = round(fit$shape, 6),
  shape_wald_se = round(fit$shape_se, 6),
  negative_log_likelihood = round(fit$nll, 6),
  optimizer_convergence_code = fit$convergence,
  optimizer_converged = fit$converged,
  support_valid = fit$support_ok,
  hessian_positive_definite = fit$hessian_positive_definite,
  bootstrap_requested = replicates,
  bootstrap_valid = sum(valid),
  bootstrap_success_rate = round(mean(valid), 4),
  bootstrap_threshold = "fixed",
  bootstrap_rate = "fixed",
  bootstrap_seed = cfg$bootstrap_seed
))
cat(
  "03 complete: shape =", round(fit$shape, 3), "; scale =", round(fit$scale, 3),
  "mm;", sum(valid), "of", replicates, "bootstrap replicates retained.\n"
)
