#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")/../.."
. v2/repro/alt_env.sh
export SMA_ACCELERATOR=cpu
d=v2/results/repro/seven
mkdir -p "$d"
summarize_seven() {
  python v2/repro/origin7.py
  python v2/repro/review7.py
  python v2/repro/verify7.py
  python v2/repro/plot7.py
  python v2/repro/composition7.py
}
case "${1:-tables}" in
  tables) summarize_seven; exit ;;
  fit) ;;
  *) echo 'Usage: bash v2/repro/run7.sh [tables|fit]' >&2; exit 2 ;;
esac
if [ -e "$d/all/ref_0_30.npz" ]; then
  echo "Use a fresh worktree for refitting. Existing fits in $d" >&2; exit 1
fi
grep -E 'GSE208629|config.json|samples.csv' v2/repro/inputs.sha256 | shasum -a 256 -c -
python -u v2/repro/fit7.py prepare
pids=()
for tag in all no18 no41 neither; do
  python -u v2/repro/fit7.py "$tag" >"$d/${tag}_ref.log" 2>&1 &
  pids+=("$!")
done
python -u v2/repro/graph7.py pca
python -u v2/repro/control7.py
python -u v2/repro/neighbor7.py
for p in "${pids[@]}"; do wait "$p"; done
python -u v2/repro/graph7.py scvi
bash v2/repro/minimum7.sh
summarize_seven
