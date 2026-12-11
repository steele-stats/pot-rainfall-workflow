# 04: Produce the return-level curve, direct bootstrap bands, and 50/100-year table.
source("R/utils.R")
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/example_config.R"
cfg <- load_config(config_path)
clean <- readRDS(file.path(cfg$output_dir, "01_clean_data.rds"))
fit <- readRDS(file.path(cfg$output_dir, "03_model_fit.rds"))
boot <- readRDS(file.path(cfg$output_dir, "03_bootstrap.rds"))
periods <- fit$return_periods

quantiles <- apply(
  boot$return_levels, 2, stats::quantile,
  probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE, type = 7
)
curve <- data.frame(
  return_period_years = periods,
  estimate_mm = fit$return_levels,
  lower_95_mm = quantiles[1, ],
  upper_95_mm = quantiles[2, ],
  stringsAsFactors = FALSE
)
if (any(!is.finite(as.matrix(curve[, -1])))) stop("Non-finite return-level output; inspect the fit and bootstrap artifacts.")
write.csv(curve, file.path(cfg$output_dir, "04_return_level_curve.csv"), row.names = FALSE)

indices <- match(cfg$return_periods, periods)
if (any(is.na(indices))) stop("Requested return periods are missing from the fitted return-level curve.")
report <- curve[indices, ]
report$bootstrap_valid_replicates <- sum(boot$valid)
write.csv(
  report,
  file.path(cfg$output_dir, "04_return_levels.csv"),
  row.names = FALSE
)

make_return_level_plot <- function() {
  filename <- file.path(cfg$output_dir, "04_return_level_plot.png")
  grDevices::png(filename, width = 2700, height = 1800, res = 300)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(5, 5, 6.5, 1.5))
  ymax <- max(curve$upper_95_mm, clean$prcp) * 1.08
  graphics::plot(
    curve$return_period_years, curve$estimate_mm, type = "n", log = "x",
    xlim = range(periods), ylim = c(0, ymax), xaxt = "n",
    xlab = "Return period (years)", ylab = "Daily rainfall (mm)"
  )
  graphics::title(main = paste0("POT/GPD return levels: ", clean$station[1]), line = 4.5)
  graphics::axis(1, at = c(2, 5, 10, 20, 50, 100, 150), labels = c(2, 5, 10, 20, 50, 100, 150))
  graphics::polygon(
    c(curve$return_period_years, rev(curve$return_period_years)),
    c(curve$lower_95_mm, rev(curve$upper_95_mm)),
    col = grDevices::adjustcolor("#2E75B6", alpha.f = 0.20), border = NA
  )
  graphics::lines(curve$return_period_years, curve$estimate_mm, col = "#145DA0", lwd = 2.5)
  graphics::abline(h = pretty(c(0, ymax)), col = "grey92", lty = 1)
  graphics::abline(v = c(50, 100), col = "grey55", lty = 2)

  observed <- annual_maxima_plotting_positions(clean)
  observed <- observed[observed$return_period >= min(periods) & observed$return_period <= max(periods), ]
  graphics::points(observed$return_period, observed$prcp, pch = 16, cex = 0.8, col = "#C23B22")
  graphics::legend(
    "bottomright",
    legend = c("Fitted POT/GPD", "95% bootstrap confidence band", "Observed annual maxima"),
    col = c("#145DA0", grDevices::adjustcolor("#2E75B6", alpha.f = 0.35), "#C23B22"),
    lty = c(1, NA, NA), lwd = c(2.5, NA, NA), pch = c(NA, 15, 16), bty = "n", cex = 0.85
  )
  graphics::mtext(
    paste0(
      format(min(clean$date)), " to ", format(max(clean$date)),
      " | threshold ", round(fit$threshold, 1), " mm | ", fit$n, " independent events | ",
      sum(boot$valid), " valid bootstrap replicates"
    ),
    side = 3, line = 3.0, cex = 0.78
  )
  graphics::mtext(
    "Bands are frequentist percentile-bootstrap intervals, not posterior credible intervals.",
    side = 3, line = 1.8, cex = 0.72, col = "grey35"
  )
}
make_return_level_plot()
cat("04 complete: return-level plot, curve, and 50/100-year table written to", cfg$output_dir, "\n")
