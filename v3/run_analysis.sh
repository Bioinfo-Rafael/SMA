#!/usr/bin/env bash
# Run on the GPU host after staging inputs as described in README.md.
# Each stage reads earlier checkpoints. Point SMA_RUN at a fresh directory.
source v3/env.sh
for input in audit.csv.gz config.json reference.csv.gz; do
    test -s "v3/$input" || { echo "Missing staged v3/$input" >&2; exit 1; }
done
if [[ -e "$SMA_RUN/cortex.h5ad" ]]; then
    echo "Existing run: set SMA_RUN to a fresh path or invoke the remaining stages directly." >&2
    exit 1
fi

"$PYTHON" v3/cortex.py
bash v3/qc.sh
bash v3/annotate.sh
"$PYTHON" v3/embed.py first
bash v3/first.sh
bash v3/refit.sh
bash v3/second.sh
bash v3/retrain.sh
bash v3/sensitivity.sh
"$PYTHON" v3/sensitivity.py model
"$PYTHON" v3/mixture.py
"$PYTHON" v3/archive.py
bash v3/markers.sh
bash v3/agree.sh
"$PYTHON" v3/states.py
"$PYTHON" v3/outcomes.py
bash v3/figures.sh
for scope in all11 count10 count9; do
    "$PYTHON" v3/figures.py "$scope"
done
echo "Tables and figures are in $SMA_RUN"
