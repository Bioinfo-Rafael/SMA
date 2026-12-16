#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")/../.."
. v2/repro/alt_env.sh
case "${1:-tables}" in
  tables) python v2/repro/dam8.py ;;
  counts)
    grep -E 'GSE208629|GSE287569|config.json|samples.csv' v2/repro/inputs.sha256 | shasum -a 256 -c -
    python v2/repro/dam8.py counts ;;
  *) echo 'Usage: bash v2/repro/run_dam8.sh [tables|counts]' >&2; exit 2 ;;
esac
python v2/repro/damplot8.py
