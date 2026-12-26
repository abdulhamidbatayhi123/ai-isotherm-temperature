"""Share of the total log gain carried by tasks in which the free network breaks the temperature rule (exploratory)."""
import collections, glob, json, math, os, pathlib
os.chdir(pathlib.Path(__file__).resolve().parents[1]); L = lambda g: [json.loads(l) for f in sorted(glob.glob(g)) for l in open(f, encoding="utf-8")]
V = {tuple(r["id"]): r["r"]["off-off"]["T"] > .01 for r in L("results/violations_*.jsonl")}; g = collections.defaultdict(lambda: collections.defaultdict(list)); a = [0, 0]
for r in L("results/confirmatory_main_*.jsonl"): g[r["group"]][r["id"][0]].append((V[tuple(r["id"])], math.log10(r["r"]["off-hard"]["E"] / r["r"]["off-off"]["E"])))
for s in g.values():
    for t in s.values():
        for b, x in t: a[b] += x / len(t) / len(s) / len(g)
json.dump(dict(share_broken=a[1] / sum(a)), open("paper/split.json", "w")); print(a[1] / sum(a))
