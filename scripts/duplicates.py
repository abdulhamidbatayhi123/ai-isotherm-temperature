"""Added after the results: sets in which two temperatures carry the same points (a database error), and the main results without them."""
import glob, itertools, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, verdict as v
bad = {}
for d in study.load("data_raw/all", "results/screen_all.json"):
    for a, b in itertools.combinations(sorted(d["iso"]), 2):
        A, B = d["iso"][a], d["iso"][b]; same = len({tuple(x) for x in A} & {tuple(x) for x in B}) / min(len(A), len(B))
        lo, hi = max(A[0, 0], B[0, 0]), min(A[-1, 0], B[-1, 0]); g = np.linspace(lo, hi, 50) if hi > lo else []
        gap = float(np.max(np.abs(np.interp(g, *A.T) - np.interp(g, *B.T))) / max(A[:, 1].max(), B[:, 1].max())) if len(g) else 9
        if same > .5 or gap < 1e-3: bad.setdefault(d["key"], []).append([a, b, len(A), len(B), round(same, 2), round(gap, 5)])
for k, x in bad.items(): print(k, x)
M = [json.loads(l) for f in sorted(glob.glob("results/confirmatory_main_*.jsonl")) for l in open(f, encoding="utf-8")]; out = dict(sets=bad)
for n, a, b, far in (("H1", "off-hard", "off-off", 1), ("H2", "off-hard", "off-off", 0), ("H3", "off-pen", "off-hard", 1), ("H4", "hard-off", "off-off", 1)):
    d = v.groups([(r["group"], *r["id"], np.log10(r["r"][a]["E"] / r["r"][b]["E"])) for r in M if (r["step"] >= 1) == bool(far) and r["id"][0] not in bad]); lo, hi = v.interval(d, .95)
    out[n] = dict(groups=len(d), R=10 ** d.mean(), R95=[10 ** lo, 10 ** hi], p=v.signflip(d)); print(n, len(d), "%.3f [%.3f, %.3f]" % (10 ** d.mean(), 10 ** lo, 10 ** hi), out[n]["p"])
json.dump(out, open("results/duplicates.json", "w"), indent=1)
