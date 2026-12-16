#!/usr/bin/env bash
source v3/env.sh
for kind in inputs omitA omitB balance; do
    "$PYTHON" v3/sensitivity.py "$kind" > "$SMA_RUN/logs/$kind.log" 2>&1 &
    jobs_list+=("$!")
done
for job in "${jobs_list[@]}"; do wait "$job"; done
