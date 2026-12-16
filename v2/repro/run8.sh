#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")/../.."
. v2/repro/alt_env.sh
case "${1:-plots}" in
  counts)
    grep -E 'GSE208629|config.json|samples.csv' v2/repro/inputs.sha256 | shasum -a 256 -c -
    python v2/repro/markers8.py
    python v2/repro/check8.py
    ;;
  plots) ;;
  *) echo 'Usage: bash v2/repro/run8.sh [plots|counts]' >&2; exit 2 ;;
esac
python v2/repro/plot8.py
python v2/repro/verify8.py
