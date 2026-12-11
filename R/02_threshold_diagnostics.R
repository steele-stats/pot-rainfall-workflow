# 02: Run threshold diagnostics, apply the fixed threshold rule, and decluster events.
source("R/utils.R")
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/example_config.R"
cfg <- load_config(config_path)
clean <- readRDS(file.path(cfg$output_dir, "01_clean_data.rds"))

wet_days <- clean[clean$prcp > cfg$wet_day_min_mm, ]
if (nrow(wet_days) < cfg$min_excess) stop("Too few wet days for POT diagnostics.")
probabilities <- sort(unique(c(cfg$threshold_probabilities, cfg$threshold_probability)))
thresholds <- as.numeric(stats::quantile(wet_days$prcp, probs = probabilities, names = FALSE, type = 7))
selected_threshold <- as.numeric(stats::quantile(
  wet_days$prcp, probs = cfg$threshold_probability, names = FALSE, type = 7
))

mrl <- do.call(rbind, lapply(seq_along(thresholds), function(i) {
  excess <- wet_days$prcp[wet_days$prcp > thresholds[i]] - thresholds[i]
  data.frame(
    probability = probabilities[i],
    threshold_mm = thresholds[i],
    n_exceedances = length(excess),
    mean_excess_mm = if (length(excess)) mean(excess) else NA_real_,
    mean_excess_se = if (length(excess) > 1) stats::sd(excess) / sqrt(length(excess)) else NA_real_
  )
}))

stability <- do.call(rbind, lapply(seq_along(thresholds), function(i) {
  excess <- wet_days$prcp[wet_days$prcp > thresholds[i]] - thresholds[i]
  fit <- tryCatch(fit_gpd(excess, cfg$min_excess), error = function(e) e)
  if (inherits(fit, "error")) {
    return(data.frame(
      probability = probabilities[i], threshold_mm = thresholds[i], n_exceedances = length(excess),
      scale = NA_real_, scale_se = NA_real_, shape = NA_real_, shape_se = NA_real_,
      converged = FALSE, status = conditionMessage(fit), stringsAsFactors = FALSE
    ))
  }
  data.frame(
    probability = probabilities[i], threshold_mm = thresholds[i], n_exceedances = length(excess),
    scale = fit$scale, scale_se = fit$scale_se, shape = fit$shape, shape_se = fit$shape_se,
    converged = fit$converged,
    status = if (fit$converged) "converged" else paste("optimizer code", fit$convergence, fit$message),
    stringsAsFactors = FALSE
  )
}))

clusters <- decluster_exceedances(clean, selected_threshold, cfg$dry_days)
events <- clusters$events
if (nrow(events) < cfg$min_excess) {
  stop("Only ", nrow(events), " independent events remain; at least ", cfg$min_excess, " are required.")
}
events$threshold_mm <- selected_threshold
events$excess_mm <- events$prcp - selected_threshold
observed_years <- (as.numeric(max(clean$date) - min(clean$date)) + 1) / 365.25
rate <- nrow(events) / observed_years

write.csv(mrl, file.path(cfg$output_dir, "02_mean_residual_life.csv"), row.names = FALSE)
write.csv(stability, file.path(cfg$output_dir, "02_threshold_stability.csv"), row.names = FALSE)
write.csv(clusters$exceedances, file.path(cfg$output_dir, "02_raw_exceedances.csv"), row.names = FALSE)
write.csv(events, file.path(cfg$output_dir, "02_independent_events.csv"), row.names = FALSE)
saveRDS(events, file.path(cfg$output_dir, "02_events.rds"))
saveRDS(
  list(mrl = mrl, stability = stability, selected_threshold = selected_threshold),
  file.path(cfg$output_dir, "02_diagnostics.rds")
)
write_summary(file.path(cfg$output_dir, "02_event_summary.csv"), list(
  station_id = clean$station[1],
  wet_day_definition_mm = paste0(">", cfg$wet_day_min_mm),
  wet_days = nrow(wet_days),
  threshold_rule = paste0(cfg$threshold_probability * 100, "th percentile of wet days; R type 7"),
  threshold_mm = round(selected_threshold, 6),
  raw_exceedances = nrow(clusters$exceedances),
  declustering_rule = paste0("new cluster when exceedance dates are >", cfg$dry_days, "days apart"),
  independent_events = nrow(events),
  observed_years = round(observed_years, 6),
  annual_event_rate = round(rate, 6)
))

make_diagnostic_plot <- function() {
  filename <- file.path(cfg$output_dir, "02_threshold_diagnostics.png")
  grDevices::png(filename, width = 3000, height = 1200, res = 300)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))

  with(mrl, graphics::plot(
    threshold_mm, mean_excess_mm, type = "b", pch = 16, col = "#145DA0",
    xlab = "Threshold (mm)", ylab = "Mean excess (mm)", main = "Mean residual life",
    ylim = range(c(mean_excess_mm - 1.96 * mean_excess_se,
                   mean_excess_mm + 1.96 * mean_excess_se, 0), na.rm = TRUE)
  ))
  with(mrl, graphics::arrows(
    threshold_mm, mean_excess_mm - 1.96 * mean_excess_se,
    threshold_mm, mean_excess_mm + 1.96 * mean_excess_se,
    code = 3, angle = 90, length = 0.03, col = "grey45"
  ))
  graphics::abline(v = selected_threshold, col = "#C23B22", lty = 2)
  graphics::mtext("Approximate 95% Wald intervals; selected rule shown in red", side = 3, line = 0.2, cex = 0.65)

  for (parameter in c("shape", "scale")) {
    values <- stability[[parameter]]
    se <- stability[[paste0(parameter, "_se")]]
    lower <- values - 1.96 * se
    upper <- values + 1.96 * se
    ylim <- range(c(values, lower, upper), na.rm = TRUE)
    if (!all(is.finite(ylim))) ylim <- c(0, 1)
    graphics::plot(
      stability$threshold_mm, values, type = "b", pch = 16, col = "#145DA0",
      xlab = "Threshold (mm)", ylab = parameter, main = paste("Threshold stability:", parameter),
      ylim = ylim
    )
    graphics::arrows(
      stability$threshold_mm, lower, stability$threshold_mm, upper,
      code = 3, angle = 90, length = 0.03, col = "grey45"
    )
    graphics::abline(v = selected_threshold, col = "#C23B22", lty = 2)
    graphics::grid(col = "grey90")
  }
}
make_diagnostic_plot()
cat(
  "02 complete: threshold =", round(selected_threshold, 2), "mm;",
  nrow(clusters$exceedances), "raw exceedances;", nrow(events), "independent events.\n"
)
