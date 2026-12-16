#!/usr/bin/env bash
# Rebuild the audit in a scratch directory, leaving both v2 trees untouched.
set -euo pipefail
cd "$(dirname "$0")/.."
local_python=${PYTHON:-v2/.venv/bin/python}
host=${SMA_HOST:-rafael}
remote_root=/home/suzuki/Learn/SMA
mkdir -p v3/results
work=$(mktemp -d "$PWD/v3/results/review.XXXXXXXX")
remote_work=$(ssh "$host" 'mktemp -d /tmp/sma-review.XXXXXXXX')
[[ "$remote_work" =~ ^/tmp/sma-review\.[A-Za-z0-9]+$ ]] || exit 1
trap 'ssh "$host" "rm -rf -- $remote_work"' EXIT

"$local_python" v3/compare_history.py export --v2 v2 --work "$work"
scp v3/*.py v3/markers.csv "$work/reference.csv.gz" "$host:$remote_work/"
ssh "$host" "cd $remote_root && bash -s -- $remote_work" <<'REMOTE'
set -euo pipefail
scratch=$1
python=.venv-gpu/bin/python
"$python" "$scratch/audit_inputs.py" --v2 v2 --out "$scratch/out"
"$python" "$scratch/compare_history.py" compare --v2 v2 --work "$scratch" --out "$scratch/out"
"$python" "$scratch/verify_matrices.py" --v2 v2 --out "$scratch/out"
REMOTE
mkdir "$work/tables"
scp "$host:$remote_work/out/*.csv" "$work/tables/"
"$local_python" v3/geo_accessions.py --cache "${GEO_CACHE:-$work/geo}" --out "$work/tables"
echo "Review tables in $work/tables"
diff -ru v3/tables "$work/tables"
