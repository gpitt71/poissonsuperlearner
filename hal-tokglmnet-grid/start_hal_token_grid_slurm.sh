#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

command -v tmux >/dev/null 2>&1 || {
  echo "tmux is required." >&2
  exit 1
}
command -v Rscript >/dev/null 2>&1 || {
  echo "Rscript is not on PATH. Load R before starting the pipeline." >&2
  exit 1
}

session="${HAL_TOKEN_TMUX_SESSION:-hal-token-grid}"
if tmux has-session -t "=$session" 2>/dev/null; then
  echo "Session '$session' already exists; refusing a second controller." >&2
  exit 2
fi

mkdir -p logs
tmux new-session -d -s "$session" -c "$PWD" \
  "bash run_hal_token_grid_slurm.sh"
sleep 2
if tmux has-session -t "=$session" 2>/dev/null; then
  echo "HAL token benchmark started in tmux session '$session'."
  echo "Attach: tmux attach -t $session"
  echo "Log:    tail -f logs/controller-hal-token-grid.log"
  echo "Queue:  squeue -u \"$USER\""
else
  echo "Controller exited during startup:" >&2
  tail -n 100 logs/controller-hal-token-grid.log >&2 || true
  exit 1
fi
