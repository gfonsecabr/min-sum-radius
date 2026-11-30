#!/bin/bash
# Paper experiments, one run at a time on a single core (2026-10-21).
set -e
cd "$(dirname "$0")"/data
C=2
python3 ../bench.py --grid paper --cores $C -o results.csv > run_paper.log 2>&1
python3 ../bench.py --grid ablation --cores $C --variant nested='--prune nested' \
    --variant bounds='--prune bounds' --variant full= -o ablation.csv > run_ablation.log 2>&1
python3 ../bench.py --grid ablation --ks 3 --cores $C --timeout 120 --variant none='--prune none' -o ablation_none.csv > run_ablation_none.log 2>&1
python3 ../bench.py --grid ablation --ks 4,5 --seeds 1 --cores $C --timeout 120 --variant none='--prune none' -o ablation_none.csv >> run_ablation_none.log 2>&1
python3 ../bench.py --grid paper --offsets 0 --cores $C --timeout 60 --stop-after-timeout \
    --variant none='--prune none' --variant nested='--prune nested' --variant bounds='--prune bounds' -o pruning.csv > run_pruning.log 2>&1
echo done
