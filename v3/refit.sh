#!/usr/bin/env bash
source v3/env.sh
for tag in count9 count10; do
    (
        "$PYTHON" v3/embed.py "$tag" &&
        "$PYTHON" v3/train.py "$tag"
    ) > "$SMA_RUN/$tag.log" 2>&1 &
    jobs_list+=("$!")
done
for job in "${jobs_list[@]}"; do wait "$job"; done
