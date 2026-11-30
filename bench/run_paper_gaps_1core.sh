#!/bin/bash
# Wide-gap pruning (--prune gaps, the new default) for the paper, one run at a
# time on a single core (2026-11-11).  The other levels keep their earlier data
# (run_paper_1core.sh, run_paper3d_1core.sh); calib_cutoffs.csv repeats the
# cutoffs level on the ablation grid to check that the machine still measures
# the same times as on 2026-10-21.
set -e
cd "$(dirname "$0")"/data
C=2
G="gaps=--prune gaps"
python3 ../bench.py --grid ablation --cores $C --variant full='--prune cutoffs' -o calib_cutoffs.csv > run_calib_cutoffs.log 2>&1
python3 ../bench.py --grid paper --cores $C --variant "$G" -o results_gaps.csv > run_paper_gaps.log 2>&1
python3 ../bench.py --grid ablation --cores $C --variant "$G" -o ablation_gaps.csv > run_ablation_gaps.log 2>&1
python3 ../bench.py --grid n100 --offsets 0 --cores $C --variant "$G" -o n100_gaps.csv > run_n100_gaps.log 2>&1
python3 ../bench.py --dim 3 --grid paper3d_dense --offsets 0 --cores $C --variant "$G" -o results3d_gaps.csv > run_paper3d_gaps.log 2>&1
python3 ../bench.py --dim 3 --grid n100 --offsets 0 --cores $C --variant "$G" -o n100_3d_gaps.csv > run_n100_3d_gaps.log 2>&1
echo done
