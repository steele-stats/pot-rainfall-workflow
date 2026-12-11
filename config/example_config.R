# Minimal example configuration. Copy this file for a real NOAA station.
config <- list(
  station_id = "SIM00000001",
  start_date = "2000-01-01",
  end_date = "2019-12-31",
  input_csv = "data/example_daily_rainfall.csv",
  output_dir = "output/example",
  units = "mm",
  wet_day_min_mm = 1,
  threshold_probability = 0.98,
  threshold_probabilities = c(0.90, 0.95, 0.98, 0.99, 0.995),
  dry_days = 3,
  min_excess = 8,
  bootstrap_replicates = 500,
  bootstrap_seed = 2024,
  return_periods = c(50, 100),
  plot_min_return_period = 2,
  plot_max_return_period = 150,
  plot_step = 2
)
