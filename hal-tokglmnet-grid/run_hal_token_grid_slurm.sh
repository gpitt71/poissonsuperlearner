#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

command -v Rscript >/dev/null 2>&1 || {
  echo "Rscript is not on PATH. Load R before starting the pipeline." >&2
  exit 1
}

mkdir -p logs logs/slurm logs/slurm-scripts
log_file="logs/controller-hal-token-grid.log"
if [[ -s "$log_file" ]]; then
  mv "$log_file" "${log_file}.$(date +%Y%m%d_%H%M%S)"
fi
exec > >(tee "$log_file") 2>&1

export HAL_TOKEN_SMOKE=false
export HAL_TOKEN_USE_SLURM=true
export HAL_TOKEN_WORKERS="${HAL_TOKEN_WORKERS:-6}"
export HAL_TOKEN_MEMORY_GB="${HAL_TOKEN_MEMORY_GB:-8}"
export HAL_TOKEN_PARTITION="${HAL_TOKEN_PARTITION:-long}"
export HAL_TOKEN_TIME_MINUTES="${HAL_TOKEN_TIME_MINUTES:-10080}"
export HAL_TOKEN_SECONDS_LAUNCH="${HAL_TOKEN_SECONDS_LAUNCH:-604800}"
export HAL_TOKEN_SECONDS_IDLE="${HAL_TOKEN_SECONDS_IDLE:-600}"
export HAL_TOKEN_TASKS_MAX="${HAL_TOKEN_TASKS_MAX:-Inf}"

# Each Slurm allocation receives one CPU. Prevent BLAS/data.table
# from oversubscribing that CPU inside a worker.
export R_DATATABLE_NUM_THREADS=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLIS_NUM_THREADS=1

printf 'Multi-application HAL glmnet versus tokglmnet benchmark\n'
printf 'Host: %s\nPartition: %s\nWorkers: %s\nMemory per worker: %s GB\n' \
  "$(hostname)" "$HAL_TOKEN_PARTITION" "$HAL_TOKEN_WORKERS" "$HAL_TOKEN_MEMORY_GB"

Rscript -e '
targets::tar_make(script = "_targets.R", store = "_targets_hal_token_grid")
summary <- targets::tar_read(summary_table, store = "_targets_hal_token_grid")
validated <- targets::tar_read(validated, store = "_targets_hal_token_grid")
print(summary, row.names = FALSE)
stopifnot(isTRUE(validated))
cat("HAL TOKEN GRID BENCHMARK VALIDATED\n")
'
