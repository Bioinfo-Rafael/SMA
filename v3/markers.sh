#!/usr/bin/env bash
source v3/env.sh
for scope in count9 all11 count10; do
    "$PYTHON" v3/markers.py "$scope" > "$SMA_RUN/logs/markers_$scope.log" 2>&1 &
    jobs_list+=("$!")
done
for job in "${jobs_list[@]}"; do wait "$job"; done
