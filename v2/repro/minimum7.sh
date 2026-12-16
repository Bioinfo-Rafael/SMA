#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")/../.."
. v2/repro/alt_env.sh
export SMA_ACCELERATOR=cpu
d=v2/results/repro/seven
python v2/repro/minimum7.py prepare
pids=()
for seed in 0 1 2 3 4; do
  python -u v2/repro/minimum7.py "$seed" >"$d/min1pct_${seed}.log" 2>&1 &
  pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
python -u v2/repro/minimum7.py graph
