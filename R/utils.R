# Shared functions for the POT rainfall workflow.

load_config <- function(path) {
  if (!file.exists(path)) stop("Configuration file not found: ", path)
  env <- new.env(parent = baseenv())
  sys.source(path, envir = env)
  if (!exists("config", envir = env, inherits = FALSE)) {
    stop("The configuration file must define a list named 'config'.")
  }
  get("config", envir = env, inherits = FALSE)
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

write_summary <- function(path, values) {
  data.frame(
    field = names(values),
    value = vapply(values, function(x) as.character(x)[1], character(1)),
    stringsAsFactors = FALSE
  ) |> write.csv(path, row.names = FALSE, na = "")
}

parse_iso_dates <- function(x) {
  x <- trimws(as.character(x))
  valid_format <- grepl("^\\d{4}-\\d{2}-\\d{2}$", x) | is.na(x) | x == ""
  dates <- suppressWarnings(as.Date(x))
  if (any(!valid_format | (is.na(dates) & !is.na(x) & x != ""))) {
    stop("DATE must contain ISO dates (YYYY-MM-DD), as supplied by the NOAA CSV API.")
  }
  dates
}

gpd_nll <- function(par, excess) {
  scale <- exp(par[1])
  shape <- par[2]
  if (!is.finite(scale) || scale <= 0 || !is.finite(shape)) return(1e100)

  if (abs(shape) < 1e-8) {
    return(length(excess) * log(scale) + sum(excess) / scale)
  }

  support <- 1 + shape * excess / scale
  if (any(!is.finite(support)) || any(support <= 0)) return(1e100)
  length(excess) * log(scale) + (1 + 1 / shape) * sum(log(support))
}

fit_gpd <- function(excess, min_excess = 8) {
  excess <- as.numeric(excess)
  excess <- excess[is.finite(excess) & excess > 0]
  if (length(excess) < min_excess) {
    stop("At least ", min_excess, " positive excesses are required; received ", length(excess), ".")
  }

  scale_starts <- unique(pmax(c(mean(excess), stats::sd(excess), stats::median(excess)), 1e-4))
  starts <- expand.grid(scale = scale_starts, shape = c(-0.15, 0.05, 0.25))
  fits <- vector("list", nrow(starts))

  for (i in seq_len(nrow(starts))) {
    fits[[i]] <- tryCatch(
      stats::optim(
        par = c(log(starts$scale[i]), starts$shape[i]),
        fn = gpd_nll,
        excess = excess,
        method = "BFGS",
        control = list(maxit = 1000, reltol = 1e-10),
        hessian = TRUE
      ),
      error = function(e) NULL
    )
  }
  fits <- Filter(function(x) !is.null(x) && is.finite(x$value), fits)
  if (!length(fits)) stop("All GPD optimization starts failed.")
  converged_fits <- Filter(function(x) x$convergence == 0, fits)
  candidates <- if (length(converged_fits)) converged_fits else fits
  best <- candidates[[which.min(vapply(candidates, function(x) x$value, numeric(1)))]]

  scale <- exp(best$par[1])
  shape <- best$par[2]
  support_ok <- all(1 + shape * excess / scale > 0)
  se_log_scale <- NA_real_
  se_shape <- NA_real_
  hessian_ok <- FALSE
  if (all(is.finite(best$hessian))) {
    covariance <- tryCatch(solve(best$hessian), error = function(e) NULL)
    if (!is.null(covariance) && all(diag(covariance) >= 0)) {
      se_log_scale <- sqrt(covariance[1, 1])
      se_shape <- sqrt(covariance[2, 2])
      hessian_ok <- all(eigen(best$hessian, symmetric = TRUE, only.values = TRUE)$values > 0)
    }
  }

  list(
    threshold = NA_real_,
    n = length(excess),
    scale = scale,
    shape = shape,
    scale_se = scale * se_log_scale,
    shape_se = se_shape,
    nll = best$value,
    convergence = best$convergence,
    converged = best$convergence == 0 && support_ok && is.finite(best$value),
    support_ok = support_ok,
    hessian_positive_definite = hessian_ok,
    message = if (is.null(best$message)) "" else paste(best$message, collapse = "; "),
    excess = excess
  )
}

gpd_return_level <- function(period, threshold, scale, shape, rate) {
  rate_period <- rate * period
  if (any(rate_period <= 0)) stop("Return periods and exceedance rate must be positive.")
  if (abs(shape) < 1e-8) {
    threshold + scale * log(rate_period)
  } else {
    threshold + (scale / shape) * (rate_period^shape - 1)
  }
}

decluster_exceedances <- function(data, threshold, dry_days = 3) {
  exceedances <- data[data$prcp > threshold, c("date", "prcp")]
  exceedances <- exceedances[order(exceedances$date), ]
  rownames(exceedances) <- NULL
  if (!nrow(exceedances)) stop("No observations exceed the selected threshold.")

  gaps <- as.numeric(diff(exceedances$date), units = "days")
  exceedances$cluster_id <- cumsum(c(TRUE, gaps > dry_days))
  pieces <- split(seq_len(nrow(exceedances)), exceedances$cluster_id)
  events <- do.call(rbind, lapply(pieces, function(idx) {
    local <- exceedances[idx, ]
    peak <- which.max(local$prcp)[1]
    data.frame(
      date = local$date[peak],
      prcp = local$prcp[peak],
      cluster_id = local$cluster_id[peak],
      cluster_size = nrow(local)
    )
  }))
  rownames(events) <- NULL
  list(exceedances = exceedances, events = events)
}

annual_maxima_plotting_positions <- function(data) {
  years <- as.integer(format(data$date, "%Y"))
  maxima <- stats::aggregate(data$prcp, by = list(year = years), FUN = max)
  names(maxima)[2] <- "prcp"
  maxima <- maxima[order(-maxima$prcp), ]
  maxima$rank <- seq_len(nrow(maxima))
  maxima$return_period <- (nrow(maxima) + 1) / maxima$rank
  maxima[order(maxima$return_period), ]
}
