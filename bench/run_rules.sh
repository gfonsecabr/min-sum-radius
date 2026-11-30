#!/bin/bash
# All 2^5 subsets of the five pruning rules (kmsr --disable) on the ablation
# grid, for the table of the appendix (tab_rules.tex).  A variant
# is named by the rules that are on, in the order nested, intervals, reuse,
# cutoffs, gaps (N I R C G), with '-' for a rule that is off: NIRCG is the
# default (--prune gaps), ----- keeps only the cap of the branch and bound.
#   CORES=2 ./run_rules.sh          one run at a time (clean timings)
#   CORES=1,2,3,4,5,7,8,9,10,11 ./run_rules.sh   ten in parallel
cd "$(dirname "$0")"/data
CORES=${CORES:-2}
OUT=${OUT:-rules.csv}
RULES=(nested intervals reuse cutoffs gaps)
LETTERS=(N I R C G)
args=()
for m in $(seq 0 31); do
    name="" off=""
    for i in 0 1 2 3 4; do
        if (( m >> i & 1 )); then name+="-"; off+="${off:+,}${RULES[i]}"; else name+="${LETTERS[i]}"; fi
    done
    args+=(--variant "$name=--disable ${off:-,}")
done
python3 ../bench.py --grid ablation --cores "$CORES" --timeout 120 "${args[@]}" -o "$OUT"
