#!/usr/bin/env bash
source v3/env.sh
"$PYTHON" v3/prepare.py metadata
run_qc() {
    local study=$1
    "$PYTHON" v3/prepare.py "$study" > "$SMA_RUN/logs/$study.log" 2>&1
}
export -f run_qc
printf '%s\n' GSE295514 GSE219201 GSE208629 GSE242939 GSE206330 GSE287569 GSE173524 GSE178693 GSE167198 GSE167327 GSE167331 |
    xargs -P 3 -n 1 bash -c 'run_qc "$1"' _
"$PYTHON" v3/prepare.py summarize
