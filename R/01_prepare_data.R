# 01: Validate and clean one station's NOAA daily rainfall CSV.
source("R/utils.R")
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/example_config.R"
cfg <- load_config(config_path)
ensure_dir(cfg$output_dir)

if (!identical(cfg$units, "mm")) stop("This version requires precipitation in millimeters (units = 'mm').")
if (!file.exists(cfg$input_csv)) stop("Input CSV not found: ", cfg$input_csv)
raw <- read.csv(cfg$input_csv, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("STATION", "DATE", "PRCP")
if (!all(required %in% names(raw))) {
  stop("Input must contain STATION, DATE, and PRCP columns (NOAA daily-summaries CSV).")
}
if (!nrow(raw)) stop("The input CSV contains no observations.")

stations <- unique(raw$STATION)
if (length(stations) != 1 || is.na(stations) || stations == "") {
  stop("Exactly one non-missing STATION identifier is required.")
}
if (!identical(as.character(stations), as.character(cfg$station_id))) {
  stop("Configured station_id does not match the STATION column.")
}

clean <- data.frame(
  station = as.character(raw$STATION),
  date = parse_iso_dates(raw$DATE),
  prcp = suppressWarnings(as.numeric(raw$PRCP)),
  stringsAsFactors = FALSE
)
if (any(is.na(clean$date))) stop("One or more DATE values could not be parsed.")
if (any(!is.na(clean$prcp) & clean$prcp < 0)) stop("Negative PRCP values are not valid daily rainfall totals.")

start_date <- as.Date(cfg$start_date)
end_date <- as.Date(cfg$end_date)
if (is.na(start_date) || is.na(end_date) || start_date > end_date) {
  stop("start_date and end_date must be valid ISO dates in chronological order.")
}
clean <- clean[clean$date >= start_date & clean$date <= end_date, ]
missing_prcp <- sum(is.na(clean$prcp))
clean <- clean[!is.na(clean$prcp), ]
clean <- clean[order(clean$date), ]
if (!nrow(clean)) stop("No valid observations remain after date filtering and missing-value removal.")
if (anyDuplicated(clean$date)) stop("Duplicate dates remain; v1 requires one precipitation value per date.")

observed_years <- (as.numeric(max(clean$date) - min(clean$date)) + 1) / 365.25
summary_values <- list(
  station_id = clean$station[1],
  start_date = min(clean$date),
  end_date = max(clean$date),
  valid_daily_rows = nrow(clean),
  missing_prcp_rows_removed = missing_prcp,
  wet_day_definition_mm = paste0(">", cfg$wet_day_min_mm),
  wet_days = sum(clean$prcp > cfg$wet_day_min_mm),
  maximum_daily_rainfall_mm = max(clean$prcp),
  observed_years = round(observed_years, 6),
  units = "mm"
)

saveRDS(clean, file.path(cfg$output_dir, "01_clean_data.rds"))
write.csv(clean, file.path(cfg$output_dir, "01_clean_data.csv"), row.names = FALSE)
write_summary(file.path(cfg$output_dir, "01_data_summary.csv"), summary_values)
cat("01 complete:", nrow(clean), "valid days;", sum(clean$prcp > cfg$wet_day_min_mm), "wet days.\n")
