#!/usr/bin/env bash
source v3/env.sh
for path in "$SMA_RUN"/full/GSE*.h5ad; do
    basename "$path" .h5ad
done | xargs -n 1 -P 3 "$PYTHON" v3/features.py
"$PYTHON" v3/features.py collect
