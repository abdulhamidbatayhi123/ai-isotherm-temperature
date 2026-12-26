"""Development set: choose settings and estimate the spread. python -I scripts/dev_summary.py results/dev_tuning_*.jsonl"""
import collections, glob, json, sys
import numpy as np
R = [json.loads(l) for a in sys.argv[1:] for f in glob.glob(a) for l in open(f)]
A = collections.defaultdict(lambda: collections.defaultdict(list))
for r in R:
    key, t, w, l2, lam = r["id"]
    for c, v in r["r"].items():
        A[(c, w, l2, lam if "pen" in c else 0.0)][r["group"]].append(np.log10(max(v["E"], 1e-6)))
full = max(len(g) for g in A.values())
print("rows", len(R), "groups", full)
best = {}
for k, g in sorted(A.items()):
    n = sum(map(len, g.values())); m = np.mean([np.mean(x) for x in g.values()])
    if len(g) == full: best.setdefault(k[0], []).append((round(float(m), 4), n) + k[1:])
for c, v in best.items():
    print(c, "n", v[0][1], "| best (mean log10 E, n, width, l2, lam):", sorted(v)[:3], "worst", sorted(v)[-1][0])
