#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")/../.."
. v2/repro/alt_env.sh
grep -E 'GSE208629|GSE287569|config.json|samples.csv' v2/repro/inputs.sha256 | shasum -a 256 -c -
python v2/repro/states9.py
python v2/repro/plot9.py
