#!/usr/bin/env bash
source v3/env.sh
"$PYTHON" v3/select_cells.py harmony
"$PYTHON" v3/graph.py first_harmony > "$SMA_RUN/first_map.log" 2>&1 &
map=$!
"$PYTHON" v3/select_cells.py pca > "$SMA_RUN/first_pca.log" 2>&1 &
base=$!
"$PYTHON" v3/select_cells.py harmony repeat > "$SMA_RUN/first_repeat.log" 2>&1 &
repeat=$!
"$PYTHON" v3/embed.py all11 > "$SMA_RUN/all11.log" 2>&1 &
linear=$!
for job in "$linear" "$map" "$base" "$repeat"; do
    wait "$job"
done
