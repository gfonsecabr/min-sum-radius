"""Cross-check kmsr (C++) against the exact subset-DP brute force bruteK.c.

Usage: python3 check_brute.py TRIALS NMAX KMAX SEED [rules]
Random integer instances: uniform on a large grid (general position), and on
small grids (many collinear/cocircular points, ties along split directions,
support sets with four or more boundary points).  All five pruning levels
(--prune gaps, the default, and cutoffs, bounds, nested, none) are compared
with OPT_1..OPT_k of the brute force, and the reconstructed clustering must cover all points with cost OPT_k.
With "rules", all 32 subsets of --disable (the five pruning rules) replace the levels.
"""
import os, random, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
BRUTE = os.path.join(HERE, "bruteK")
KMSR = os.path.join(HERE, "kmsr")
RULES = ["nested", "intervals", "reuse", "cutoffs", "gaps"]


def run(cmd, text):
    return subprocess.run(cmd, input=text, capture_output=True, text=True, check=True).stdout.split()


def main():
    trials, nmax, kmax, seed = map(int, sys.argv[1:5])
    # With a fifth argument "rules": all 32 subsets of --disable, instead of the levels.
    if sys.argv[5:] == ["rules"]:
        variants = [["--disable", ",".join(r for i, r in enumerate(RULES) if m >> i & 1) or ","]
                    for m in range(32)]
    else:
        variants = [[], ["--prune", "cutoffs"], ["--prune", "bounds"], ["--prune", "nested"], ["--prune", "none"]]
    rng = random.Random(seed)
    grids = [3, 4, 5, 6, 8, 10, 20, 1000, 10**6]
    bad = checked = 0
    for t in range(trials):
        G = rng.choice(grids)
        n = rng.randint(1, nmax)
        k = rng.randint(1, kmax)
        pts = [(rng.randrange(G), rng.randrange(G)) for _ in range(n)]
        pts = sorted(set(pts))          # bruteK has no duplicate handling issue, but keep n honest
        n = len(pts)
        body = "\n".join(f"{x} {y}" for x, y in pts) + "\n"
        ref = list(map(float, run([BRUTE], f"{k} {n}\n" + body)[:k]))
        for extra in variants:
            got = list(map(float, run([KMSR, "-k", str(k), "-", "--values", "--seed", str(t)] + extra,
                                      f"{n}\n" + body)))
            checked += 1
            if any(abs(a - b) > 1e-7 * max(1.0, b) for a, b in zip(got, ref)):
                bad += 1
                print("MISMATCH", "G", G, "k", k, extra, "got", got, "ref", ref, "pts", pts)
        # The reconstructed clustering must cover every point and cost OPT_k.
        out = subprocess.run([KMSR, "-k", str(k), "-", "--seed", str(t)], input=f"{n}\n" + body,
                             capture_output=True, text=True, check=True).stdout
        total = float(re.search(r"sum of radii (\S+)", out).group(1))
        sizes = sum(map(int, re.findall(r"points (\d+)", out)))
        nclus = int(re.search(r"\((\d+) clusters\)", out).group(1))
        checked += 1
        if abs(total - ref[k - 1]) > 1e-7 * max(1.0, ref[k - 1]) or sizes != n or nclus > k:
            bad += 1
            print("BAD CLUSTERING", "k", k, total, ref[k - 1], sizes, n, nclus, pts)
    print(f"{checked} runs ({trials} instances, n<={nmax}, k<={kmax}), mismatches: {bad}")


if __name__ == "__main__":
    main()
