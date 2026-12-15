#!/bin/bash
# Rebuild report 6 in an isolated workspace. No existing results are overwritten.
set -euo pipefail
cd "$(dirname "$0")/../.."
case "${1:-plots}" in
  plots|remote) ;;
  *) echo 'Usage: bash v2/repro/run6.sh [plots|remote]' >&2; exit 2 ;;
esac
py=${PYTHON:-"$PWD/v2/.venv/bin/python"}
"$py" -c 'import pandas, numpy, matplotlib, PIL, reportlab'
work=$(mktemp -d)
echo "Workspace $work"
mkdir -p "$work/v2/repro/tables" "$work/v2/results/repro/first6/tables"
cp v2/repro/{*6.py,config.json} "$work/v2/repro/"
cp -R v2/repro/frozen6/{trace98,alternatives,audit.csv.gz} "$work/v2/results/repro/"
if [[ ${1:-plots} == remote ]]; then
    run=$(ssh rafael 'cd ~/Learn/SMA && mktemp -d "$PWD/v2/results/first6.XXXXXXXX"')
    echo "Remote $run"
    tar -czf - v2/repro/{first6.py,second6.py,stress6.py,maps6.py,grid6.py,prepare.py,discover.py,replay.py,alt_input.py,alt_train.py,alt_env.sh,config.json,samples.csv,inputs.sha256,frozen6/audit.csv.gz} |
      ssh rafael "cd '$run' && tar -xzf -"
    ssh rafael "cd '$run' && bash -s" <<'REMOTE'
set -eo pipefail
export PATH="$HOME/Learn/SMA/.venv-gpu/bin:$PATH" SMA_ACCELERATOR=gpu
. v2/repro/alt_env.sh
ln -s "$HOME/Learn/SMA/v2/data" v2/data
mkdir -p v2/results/repro/alternatives
cp v2/repro/frozen6/audit.csv.gz v2/results/repro/
grep -E 'GSE208629|config.json|samples.csv' v2/repro/inputs.sha256 | sha256sum -c -
for stage in first second stress maps grid; do
    python -u "v2/repro/${stage}6.py" >"$stage.log" 2>&1 || { tail -20 "$stage.log"; exit 1; }
done
REMOTE
    ssh rafael "cd '$run/v2/results/repro/first6' && tar -czf - tables maps *.csv.gz" |
        tar -xzf - -C "$work/v2/results/repro/first6"
else
    cp -R v2/repro/frozen6/first6/. "$work/v2/results/repro/first6/"
    cp v2/repro/tables/first6/{first.csv,first.genes,second.genes,first_deg.csv,first_detection.csv,first_mean.csv,pca_deg.csv,scvi_deg.csv} "$work/v2/results/repro/first6/tables/"
fi
export MPLBACKEND=Agg
for stage in review stability plot atlas hvg; do
    "$py" "$work/v2/repro/${stage}6.py"
done
echo "$work/v2/repro/tables/first6"
