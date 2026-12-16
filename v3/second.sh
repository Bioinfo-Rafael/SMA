#!/usr/bin/env bash
source v3/env.sh
run_graph() {
    local tag="${1}_${2}"
    "$PYTHON" v3/stability.py "$1" "$2" > "$SMA_RUN/logs/$tag.log" 2>&1
    "$PYTHON" v3/graph.py "$tag" >> "$SMA_RUN/logs/$tag.log" 2>&1
}
for scope in count9 count10 all11; do
    for method in pca harmony scvi; do
        if [[ "$method" == scvi && "$scope" == all11 ]]; then continue; fi
        run_graph "$scope" "$method" &
        jobs_list+=("$!")
    done
done
for job in "${jobs_list[@]}"; do wait "$job"; done
