#!/bin/bash
# Running-time figure of the introduction (fig_intro_time.tex): wide-gap
# pruning (--prune gaps, the default), C = k, n = 500, 1000, ..., 10000 for k = 2..4,
# in the plane and in R^3, one run at a time on a single core of the idle machine.
# Then: python3 gen_exp_figs.py --intro intro_gaps.csv intro3d_gaps.csv
set -e
cd "$(dirname "$0")"/data
C=2
G="gaps=--prune gaps"
python3 ../bench.py --grid intro --offsets 0 --cores $C --variant "$G" -o intro_gaps.csv > run_intro_gaps.log 2>&1
python3 ../bench.py --dim 3 --grid intro --offsets 0 --cores $C --variant "$G" -o intro3d_gaps.csv > run_intro3d_gaps.log 2>&1
echo done
