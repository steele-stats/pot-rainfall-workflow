#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

Rscript R/01_prepare_data.R config/example_config.R
Rscript R/02_threshold_diagnostics.R config/example_config.R
Rscript R/03_fit_pot_gpd.R config/example_config.R
Rscript R/04_return_levels.R config/example_config.R

echo "Example complete. See output/example/04_return_level_plot.png and output/example/04_return_levels.csv."
