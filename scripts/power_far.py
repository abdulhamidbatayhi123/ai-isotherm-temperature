"""Power for near and far steps. Confirmatory data are used only for their temperatures. python scripts/power_far.py"""
import collections, glob, json, pathlib, sys
import numpy as np
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src"))
import study
def step(iso, t):
    T = sorted(iso); tr = T[:-1] if t == "high" else T[1:]; o = T[-1] if t == "high" else T[0]
    return min(abs(1 / o - 1 / x) for x in tr) / (1 / min(tr) - 1 / max(tr))
C = study.load(str(R / "data_raw/iso"), str(R / "results/screen.json")); D = {d["key"]: d for d in study.load(str(R / "data_raw/dev"), str(R / "results/dev_screen.json"))}
CUT = (0.5, 0.75, 1.0)
for c in CUT: print("cut", c, "confirmatory groups with a far task", len({d["group"] for d in C for t, _ in study.tasks(d["iso"]) if step(d["iso"], t) >= c}),
                    "near", len({d["group"] for d in C for t, _ in study.tasks(d["iso"]) if step(d["iso"], t) < c}))
E = collections.defaultdict(dict); g = {}
for f in glob.glob(str(R / "results/dev_tuning_*.jsonl")):
    for l in open(f):
        r = json.loads(l); k, t, w, l2, lam = r["id"]
        if (w, l2, lam) == (4, 1e-4, 1.0):
            g[k, t] = r["group"]
            for c, v in r["r"].items(): E[c][k, t] = np.log10(max(v["E"], 1e-6))
rng = np.random.default_rng(2)
def ngroups(c, far): return len({d["group"] for d in C for t, _ in study.tasks(d["iso"]) if (step(d["iso"], t) >= c) == far})
for a, b in (("off-hard", "off-off"), ("off-pen", "off-off"), ("hard-off", "off-off"), ("pen-pen", "hard-hard")):
    for c in CUT:
        for far in (True, False):
            q = collections.defaultdict(list)
            for j in g:
                if (step(D[j[0]]["iso"], j[1]) >= c) == far: q[g[j]].append(E[a][j] - E[b][j])
            d = np.array([np.mean(v) for v in q.values()]); n = ngroups(c, far)
            x = rng.choice(d, (5000, n)); z = np.abs(x.mean(1)) / (x.std(1, ddof=1) / n ** .5)
            print(f"{a} vs {b} cut {c} {'far ' if far else 'near'}: dev groups {len(d)}, mean R {10**d.mean():.2f}, median R {10**np.median(d):.2f}, SD {d.std(ddof=1):.2f}; P(mean resolved at 5 %, n={n}) {np.mean(z > 1.99):.2f}, at 1.67 % {np.mean(z > 2.45):.2f}")
