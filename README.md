# POT Rainfall Return-Level Workflow

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25101616.svg)](https://doi.org/10.5281/zenodo.25101616)

> **Commercial-license notice:**
> **Commercial-license notice:** Copyright © 2026 Joel (Mike) Steele. Non-commercial use of the documentation and reference source code is licensed under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Commercial use—including integration into a sold product or service, internal use by a for-profit entity, or paid consulting based on these works—requires a separate written commercial license from the copyright holder. See [LICENSE.md](LICENSE.md).

## Citation

If you use this workflow, please cite the archived software release:

Steele, M. (2026). *POT Rainfall Return-Level Workflow* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25101616

## Overview

This workflow takes one NOAA GHCN-Daily station ID and an inclusive date range, validates daily precipitation data, performs threshold diagnostics, defines and declusters peaks over threshold (POT), fits a generalized Pareto distribution (GPD), and produces return-level estimates with 95% uncertainty bands. Version 1 is a frequentist, single-station method using maximum likelihood and a nonparametric bootstrap. Its auditable sequence and stated assumptions are the licensed reference method; the estimator alone is not presented as a novel method.

## Repository map

```text
pot-rainfall-workflow/
├── README.md
├── LICENSE.md
├── run_example.sh
├── config/
│   └── example_config.R
├── data/
│   └── example_daily_rainfall.csv
├── R/
│   ├── utils.R
│   ├── 01_prepare_data.R
│   ├── 02_threshold_diagnostics.R
│   ├── 03_fit_pot_gpd.R
│   └── 04_return_levels.R
└── output/example/                 # generated artifacts
    ├── 01_clean_data.rds
    ├── 01_clean_data.csv
    ├── 01_data_summary.csv
    ├── 02_threshold_diagnostics.png
    ├── 02_mean_residual_life.csv
    ├── 02_threshold_stability.csv
    ├── 02_raw_exceedances.csv
    ├── 02_independent_events.csv
    ├── 02_events.rds
    ├── 02_diagnostics.rds
    ├── 02_event_summary.csv
    ├── 03_model_fit.rds
    ├── 03_bootstrap.rds
    ├── 03_fit_summary.csv
    ├── 04_return_level_curve.csv
    ├── 04_return_levels.csv
    └── 04_return_level_plot.png
```

Each numbered script has one responsibility and writes the inputs required by the next script. RDS files preserve R objects; CSV and PNG files make the same stage boundaries inspectable without reading the code.

## Inputs and units

- **Station:** one NOAA GHCN-Daily station ID, matching the CSV's `STATION` field.
- **Dates:** inclusive `start_date` and `end_date`, in `YYYY-MM-DD` format.
- **Data:** a local CSV downloaded from NOAA's daily-summaries API, with at least `STATION`, `DATE`, and `PRCP` columns. Dates must be ISO `YYYY-MM-DD`; Excel serial dates are rejected rather than silently reinterpreted.
- **Units:** daily precipitation in **millimeters**. The NOAA request must use `units=metric`.

A NOAA download URL has this form:

```text
https://www.ncei.noaa.gov/access/services/data/v1?dataset=daily-summaries&stations=STATION_ID&startDate=YYYY-MM-DD&endDate=YYYY-MM-DD&units=metric&format=csv
```

Step 01 filters the requested dates, removes rows with missing `PRCP`, rejects negative values and duplicate dates, and requires one station. It does not treat missing dates as zero-rain days.

## How to run

**Requirement:** R 4.1 or newer with `Rscript` on the command path. The pipeline uses base R only; no packages, API token, or network access are needed for the example.

From the repository root:

```bash
bash run_example.sh
```

Or run the four stages explicitly:

```bash
Rscript R/01_prepare_data.R config/example_config.R
Rscript R/02_threshold_diagnostics.R config/example_config.R
Rscript R/03_fit_pot_gpd.R config/example_config.R
Rscript R/04_return_levels.R config/example_config.R
```

The deterministic simulated example uses 500 bootstrap replicates and seed 2024. Its output demonstrates execution and file contracts only; it is not a real climatic risk estimate. Increase the replicate count (for example, to 2,000 or more) for an actual analysis after reviewing convergence behavior.

For a station analysis, copy `config/example_config.R`, replace the simulated station, date range, input path, and output directory, then pass the new configuration to all four commands above. No raw NOAA data or credentials are included in this repository.

## Codified diagnostics and assumptions

### 1. Data preparation

A wet day is defined as daily precipitation **strictly greater than 1 mm**. Observed record length is the inclusive calendar span divided by 365.25 days. This is a prototype convention, not a correction for station relocations, missing-day patterns, or changing instruments.

### 2. Threshold diagnostics and event definition

The fixed selection rule is the **98th percentile of wet-day rainfall**, using R's type-7 sample quantile. This retains a small upper tail while leaving enough events for estimation; it is a transparent v1 rule, not proof that the threshold is optimal.

The following checks are explicit artifacts:

- **Mean residual life plot:** mean positive excess over candidate wet-day thresholds, with approximate 95% Wald error bars and exceedance counts.
- **Threshold stability check:** GPD scale and shape estimates at the 90th, 95th, 98th, 99th, and 99.5th wet-day percentiles, subject to the minimum-exceedance rule. The plots support inspection; they do not automatically change the threshold.
- **Declustering:** exceedances separated by no more than three calendar days belong to the same cluster; a new cluster starts when event dates are more than three days apart. The largest observation in each cluster is retained. The output records raw exceedances, cluster membership, cluster sizes, and retained peaks. With missing daily records, calendar separation is only a proxy for three dry days.
- **Convergence diagnostics:** the main fit reports optimizer status, support validity, negative log-likelihood, Hessian status, and Wald standard errors when available. Multiple optimization starts are used. MCMC diagnostics are not applicable to frequentist v1.

The annual event rate is the number of declustered peaks divided by observed years. Return levels use the standard stationary POT/Poisson relation, with the exponential limit when the fitted shape is near zero.

### 3. Model and uncertainty

Step 03 fits the GPD to positive excesses over the fixed threshold by maximum likelihood. It resamples the declustered excesses with replacement and refits the model for every valid bootstrap replicate. The threshold and annual event rate remain fixed, matching the prototype's uncertainty scope.

Step 04 computes bootstrap return levels **directly at every plotted return period**; it does not interpolate between the 50- and 100-year intervals. Pointwise 2.5th and 97.5th bootstrap percentiles form the 95% confidence band. Failed or non-finite replicates are excluded and counted in `03_fit_summary.csv` and on the plot.

## Outputs

[View the sample output PDF](output/example/sample_output_from_licensed_code_RRE.pdf)

The main deliverables are:

- `output/example/04_return_level_plot.png`: fitted return-level curve, pointwise 95% bootstrap band, and observed annual maxima using Weibull plotting positions, \((n+1)/r\).
- `output/example/04_return_levels.csv`: 50- and 100-year point estimates, lower and upper 95% limits in millimeters, and valid bootstrap count.
- `output/example/04_return_level_curve.csv`: the complete plotted curve and bands.
- Stage-specific CSV summaries and the threshold-diagnostic figure make input cleaning, event selection, fitting, and convergence auditable.

A return level is a model-based daily rainfall quantile associated with the stated return period under the fitted stationary model. It is not a deterministic forecast or a guarantee of safety.

## Known limitations and scope boundary

- The current prototype uses **one station** and a **fixed threshold rule**. It has no spatial pooling, covariates, trend, seasonality model, or automated threshold selection.
- The historical Los Angeles prototype had only **18 exceedances**; such a modest tail sample makes estimates sensitive to individual events. The simulated example is not evidence of climatic validity.
- The **100-year estimate is an extrapolation** beyond the observed record and should be interpreted with corresponding caution.
- The bootstrap interval is a **frequentist confidence interval, not a posterior credible interval**. It does not include threshold-selection, declustering-rule, station-representation, or model-form uncertainty, and it holds the fitted event rate fixed.
- The method assumes approximately independent declustered events, a stationary event rate and tail distribution, and adequate data quality. These assumptions require application-specific review.
- The example's successful execution is a software check, not validation for engineering design, insurance, or regulatory use.

## Planned Bayesian POT upgrade

A Bayesian POT variant is a **planned versioned upgrade**, not a prerequisite or hidden component of v1. A future release should document priors, posterior sampling, chain mixing, effective sample sizes, R-hat, posterior predictive checks, and posterior return-level credible bands. No Bayesian rainfall POT results are claimed here, and no bootstrap output in v1 should be relabeled as Bayesian.
