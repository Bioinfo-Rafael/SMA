#!/usr/bin/env bash
source v3/env.sh
printf '%s\n' first count9_harmony count9_scvi count9_pca all11_pca all11_harmony count10_pca count10_harmony count10_scvi |
    xargs -n 1 -P 3 "$PYTHON" v3/figures.py
