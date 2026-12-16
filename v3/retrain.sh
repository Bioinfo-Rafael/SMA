#!/usr/bin/env bash
source v3/env.sh
# Separate stochastic training runs from the fixed-latent Leiden grid.
for scope in count9 count10; do
    for seed in 1 2 3 4; do echo "$scope $seed 30"; done
    for dim in 20 50; do echo "$scope 0 $dim"; done
done | xargs -P 3 -n 3 "$PYTHON" v3/train.py
