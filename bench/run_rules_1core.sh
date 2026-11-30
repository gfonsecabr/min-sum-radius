#!/bin/bash
# Single-core rerun of the 2^5-rules ablation (run_rules.sh): one run at a time
# on core 2, only for the cells (k, subset of rules) in which every instance
# finished within the time limit in the 10-parallel run rules_par10.csv.  The
# other cells are reported by table.py as the number of instances that timed
# out in the parallel run.  Waits until the parallel run has finished.
#   ./run_rules_1core.sh > run_rules_1core.log 2>&1
cd "$(dirname "$0")"/data
CORE=${CORE:-2}
PAR=${PAR:-rules_par10.csv}
OUT=${OUT:-rules.csv}
while pgrep -f "bench.py --grid ablation .*-o $PAR" > /dev/null; do sleep 60; done
echo "parallel run finished, starting $(date -Is)"
for k in 3 4 5; do
    # The variants of this k without timeouts, as bench.py --variant arguments.
    mapfile -t args < <(python3 - "$PAR" "$k" <<'EOF'
import csv, sys
from collections import defaultdict
path, k = sys.argv[1], sys.argv[2]
rows = [r for r in csv.DictReader(open(path)) if r["k"] == k]
runs, bad = defaultdict(int), set()
for r in rows:
    runs[r["variant"]] += 1
    if r["status"] != "ok":
        bad.add(r["variant"])
full = max(runs.values())
rules = ["nested", "intervals", "reuse", "cutoffs", "gaps"]
for v in sorted(runs):
    if v in bad or runs[v] < full:
        continue
    off = ",".join(rules[i] for i, c in enumerate(v) if c == "-") or ","
    print("--variant")
    print(f"{v}=--disable {off}")
EOF
)
    echo "k=$k: $(( ${#args[@]} / 2 )) variants"
    (( ${#args[@]} )) || continue  # without --variant, bench.py would run the default
    python3 ../bench.py --grid ablation --ks "$k" --cores "$CORE" --timeout 120 "${args[@]}" -o "$OUT"
done
echo "done $(date -Is)"
