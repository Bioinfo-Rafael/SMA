#!/usr/bin/env bash
source v3/env.sh
for scope in count9 count10 all11; do
    "$PYTHON" v3/rank_agreement.py "$scope" > "$SMA_RUN/logs/ranks_$scope.log" 2>&1 &
    jobs_list+=("$!")
done
for job in "${jobs_list[@]}"; do wait "$job"; done
