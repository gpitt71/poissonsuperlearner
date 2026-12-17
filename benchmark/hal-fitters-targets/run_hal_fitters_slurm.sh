#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

command -v Rscript >/dev/null 2>&1 || {
  echo "Rscript is not on PATH. Load R before starting the pipeline." >&2
  exit 1
}

mkdir -p logs logs/slurm logs/slurm-scripts
log_file="logs/controller-hal-fitters-small.log"
if [[ -s "$log_file" ]]; then
  mv "$log_file" "${log_file}.$(date +%Y%m%d_%H%M%S)"
fi
exec > >(tee "$log_file") 2>&1

export HAL_FITTERS_SMOKE=false
export HAL_FITTERS_USE_SLURM=true
export HAL_FITTERS_WORKERS="${HAL_FITTERS_WORKERS:-8}"
export HAL_FITTERS_MEMORY_GB="${HAL_FITTERS_MEMORY_GB:-8}"
export HAL_FITTERS_PARTITION="${HAL_FITTERS_PARTITION:-long}"
export HAL_FITTERS_WORKER_TIME_MINUTES="${HAL_FITTERS_WORKER_TIME_MINUTES:-10080}"
export HAL_FITTERS_SECONDS_LAUNCH="${HAL_FITTERS_SECONDS_LAUNCH:-604800}"
export HAL_FITTERS_SECONDS_IDLE="${HAL_FITTERS_SECONDS_IDLE:-600}"
export HAL_FITTERS_TASKS_MAX="${HAL_FITTERS_TASKS_MAX:-Inf}"

# Each crew worker is a one-CPU sbatch job. Prevent thread oversubscription.
export R_DATATABLE_NUM_THREADS=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLIS_NUM_THREADS=1

printf 'HAL fitter comparison targets pipeline\n'
printf 'Host: %s\nPartition: %s\nWorkers: %s\nMemory per worker: %s GB\n' \
  "$(hostname)" "$HAL_FITTERS_PARTITION" \
  "$HAL_FITTERS_WORKERS" "$HAL_FITTERS_MEMORY_GB"

Rscript -e '
targets::tar_make(script = "_targets.R", store = "_targets_hal_fitters_small")
validated <- targets::tar_read(validated, store = "_targets_hal_fitters_small")
summary <- targets::tar_read(summary_results, store = "_targets_hal_fitters_small")
stopifnot(isTRUE(validated))
print(summary, row.names = FALSE)
cat("HAL FITTER COMPARISON VALIDATED\n")
'
