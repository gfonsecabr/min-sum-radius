# Exact k-MinSumRadius by recursive splitting: implementation and experiments

This repository contains the implementation and the experiments of the section
"Practical Implementation" and its appendix "Details of the Experiments" of the paper

> Guilherme D. da Fonseca and Yan Gerard.
> [Faster Sum-of-Radii Clustering with Few Balls](https://arxiv.org/abs/2612.01186).
> arXiv:2612.01186, 2026.

It contains:

- `kmsr.cpp`: the solver in the plane;
- `kmsr3d.cpp`: the solver in R^3;
- the brute-force solvers used to cross-check both;
- the instance generators and the benchmark runner;
- the scripts that turn the measurements into the paper's tables and figures;
- the measured data (`bench/data/*.csv`).

## Citing

If you use this code, please cite the paper:

```bibtex
@misc{dafonseca2026fastersumofradiiclusteringballs,
  title         = {Faster Sum-of-Radii Clustering with Few Balls},
  author        = {Guilherme D. da Fonseca and Yan Gerard},
  year          = {2026},
  eprint        = {2612.01186},
  archivePrefix = {arXiv},
  primaryClass  = {cs.CG},
  url           = {https://arxiv.org/abs/2612.01186},
}
```

## Requirements

- Linux, with a C++23 compiler (we used GCC 16.2) and a C compiler.
- `git`, to fetch [pgl](https://github.com/gfonsecabr/pgl). pgl is a public header-only
  library for planar geometry; we pin commit `af802fd`. `kmsr.cpp` uses its exact
  predicates, its minimum enclosing disk and its SVG canvas. `kmsr3d.cpp` uses only its
  `BigInt`.
- Python 3 (standard library only), for the generators, checks and scripts.
- `taskset` (util-linux), used by `bench.py` to pin each run to one core.

```
make            # clones pgl into ./pgl, then builds kmsr, kmsr3d, bruteK, bruteK3
```

## Running the solvers

```
./kmsr -k 4 points.txt                  # file: n, then n lines "x y" (integers, |x|,|y| <= 10^7)
./kmsr -k 4 --gen disks --n 1000 --seed 3 --svg out.svg
./kmsr -k 5 points.txt --values         # only OPT_1 .. OPT_5
./kmsr3d -k 3 points3.txt               # file: n, then n lines "x y z" (integers, |x|,|y|,|z| <= 2^18)
```

`-` reads the points from standard input. The output contains:

- OPT_1, ..., OPT_k;
- the running time, without input and output;
- the numbers of recursive calls and memo hits;
- an optimal k-clustering, with the centre, radius and size of each ball.

`--assign FILE` writes the cluster index of every point.
`./kmsr --help` lists all options.

All geometric predicates are exact; only the radii and the bounds derived from them are
floating-point numbers. The comments at the top of each source file describe the
implementation.

### Pruning levels

`--prune none|nested|bounds|cutoffs|gaps` selects the pruning level. Each level includes
the previous ones, and all levels give the same optimum. `gaps` is the default.

| level | adds |
|---|---|
| `nested` | lower bounds from nested parts |
| `bounds` | the interval bound and the reuse of 2-clusterings |
| `cutoffs` | cutoffs passed to the children |
| `gaps` | wide gaps |

`full` is an alias of `cutoffs`, and the CSV files call that level `full`.
`--disable nested,intervals,reuse,cutoffs,gaps` turns single rules off; the appendix
table of all 2^5 subsets uses it.

## Checking against brute force

`bruteK` (plane) and `bruteK3` (R^3) compute OPT_1..OPT_k of small sets exactly, by a
dynamic program over all subsets. `bruteK3` computes minimum enclosing balls
independently of Welzl's algorithm. The check scripts compare the solvers with them at
every pruning level, and check that the reported clustering covers all points at cost
OPT_k:

```
python3 check_brute.py 1500 17 8 1        # TRIALS NMAX KMAX SEED
python3 check_brute.py 300 15 7 1 rules   # all 32 subsets of --disable instead of the levels
python3 check_brute3d.py 1500 16 8 1
```

The instances are random integer points, on grids from 3×3 up to 10^6×10^6. The small
grids produce collinear and cocircular points, and ties along the split directions.

## Instances

`bench/gen_points.py FAMILY N SEED --clusters C [--dim 3]` writes an instance. Its
docstring defines the families:

- in the plane: `gaussian`, `rings`, `squares`, `segments`;
- in R^3: `gaussian`, `shells`, `cubes`, `segments`.

The output depends only on the arguments. `bench.py` generates the instances it needs
and caches them in `bench/instances/`.

## Reproducing the experiments

`bench/bench.py` runs a grid of instances for given pruning variants, and appends one
CSV row per run. A row records:

- the instance and the variant;
- the status and the time;
- OPT_k and the call statistics;
- the 1-minute load average, the core, the host and the date.

In the shipped data the host name is replaced by `machine`. We measured the data on an
AMD Ryzen 9 9900X, one run at a time on core 2 of an otherwise idle machine. The scripts
below write their CSV files into `bench/data/`, so copy the shipped files elsewhere
first if you want to keep them. The full runs take several hours.

| script | output (`bench/data/`) |
|---|---|
| `bench/run_paper_1core.sh` | `results.csv`, `ablation.csv`, `ablation_none.csv`, `pruning.csv` (plane; level `full` = `cutoffs` and weaker) |
| `bench/run_paper_gaps_1core.sh` | `results_gaps.csv`, `ablation_gaps.csv`, `results3d_gaps.csv` (level `gaps`), and three CSV files the paper does not use |
| `bench/run_paper3d_1core.sh` | `results3d.csv`, `pruning3d.csv` (R^3) |
| `bench/run_rules.sh`, `bench/run_rules_1core.sh` | `rules_par10.csv` (10 runs in parallel, with `CORES=1,2,3,4,5,7,8,9,10,11 OUT=rules_par10.csv`), then `rules.csv` (one at a time, only the subsets without timeouts) |
| `bench/run_intro_1core.sh` | `intro_gaps.csv`, `intro3d_gaps.csv` |

A quicker run: `cd bench/data && python3 ../bench.py --grid quick --seeds 1 -o quick.csv`.

### Tables and figures

From `bench/`:

```
mkdir -p tables
python3 table.py runtime  data/results_gaps.csv                    > tables/tab_runtime.tex
python3 table.py ablation data/ablation.csv data/ablation_gaps.csv > tables/tab_ablation.tex
python3 table.py rules    data/rules.csv data/rules_par10.csv      > tables/tab_rules.tex
python3 table.py dims     data/results_gaps.csv data/results3d_gaps.csv > tables/tab_dims.tex
python3 gen_exp_figs.py   # fig_families, fig_runtime, fig_pruning
python3 gen_exp_figs.py --dims data/results_gaps.csv data/results3d_gaps.csv
python3 gen_exp_figs.py --pruning3d data/results3d.csv data/pruning3d.csv data/results3d_gaps.csv
python3 gen_exp_figs.py --intro intro_gaps.csv intro3d_gaps.csv
```

The figures are written to `bench/figures/` as TikZ/pgfplots code. They use colours
`cA`..`cE` (`0072B2`, `C87800`, `009E73`, `CC79A7`, `56B4E9`), which the
including document must define. `fig_families` runs `./kmsr` on one instance of each
family.

| paper item | data |
|---|---|
| running-time figure of the introduction | `intro_gaps.csv`, `intro3d_gaps.csv` |
| running time in the plane (figure and appendix table) | `results_gaps.csv` |
| pruning levels in the plane (figure) | `results.csv`, `pruning.csv`, `results_gaps.csv` |
| pruning levels in the plane (appendix table) | `ablation.csv`, `ablation_gaps.csv`; `none` in the text: `ablation_none.csv` |
| subsets of the pruning rules (appendix table) | `rules.csv`, timeouts from `rules_par10.csv` |
| R^2 against R^3 (table and figures) | `results_gaps.csv`, `results3d_gaps.csv` |
| pruning levels in R^3 (figure) | `results3d.csv`, `pruning3d.csv`, `results3d_gaps.csv` |
