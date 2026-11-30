#!/bin/bash
# R^3 experiments of the paper, C = k only, one run at a time on a single core (2026-10-29).
set -e
cd "$(dirname "$0")"/data
python3 ../bench.py --dim 3 --grid paper3d_dense --offsets 0 --cores 2 -o results3d.csv > run_paper3d.log 2>&1
python3 ../bench.py --dim 3 --grid paper3d_dense --offsets 0 --cores 2 --timeout 60 --stop-after-timeout \
    --variant none='--prune none' --variant nested='--prune nested' --variant bounds='--prune bounds' -o pruning3d.csv > run_pruning3d.log 2>&1
echo done
