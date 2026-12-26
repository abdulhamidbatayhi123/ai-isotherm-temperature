"""Development set: are the rules about the typical error or about large failures? python scripts/dev_tail.py"""
import collections, glob, json, pathlib, sys
import numpy as np
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src"))
import study
D = {d["key"]: d for d in study.load(str(R / "data_raw/dev"), str(R / "results/dev_screen.json"))}
E, S, X, grp = collections.defaultdict(dict), collections.defaultdict(dict), {}, {}
for f in glob.glob(str(R / "results/dev_tuning_*.jsonl")):
    for l in open(f):
        r = json.loads(l); k, t, w, l2, lam = r["id"]
        if (w, l2, lam) == (4, 1e-4, 1.0) or (w, l2) == (2, 1e-4):
            for c, v in r["r"].items(): E[c][k, t] = v["E"]; S[c][k, t] = v["E_seeds"]
            T = sorted(D[k]["iso"]); grp[k, t] = r["group"]
            inv = [1 / x for x in T]; tr = inv[:-1] if t == "high" else inv[1:]; out = inv[-1] if t == "high" else inv[0]
            X[k, t] = min(abs(out - x) for x in tr) / (max(tr) - min(tr))      # step beyond the data / training range, in 1/T
J = sorted(X); far = np.array([X[j] > np.median(list(X.values())) for j in J])
print("tasks", len(J), "relative step: median", round(float(np.median(list(X.values()))), 2), "range", round(min(X.values()), 2), round(max(X.values()), 2))
for c in list(E):
    if set(E[c]) < set(J): print(c, "incomplete", len(E[c])); continue
    e = np.array([E[c][j] for j in J]); s = np.array([S[c][j] for j in J])
    print(f"{c:10s} median {np.median(e):.3f} p90 {np.quantile(e, .9):.3f} max {e.max():.2f} | share E>0.1 {np.mean(e > .1):.2f}, >0.2 {np.mean(e > .2):.2f} | single seeds: p90 {np.quantile(s, .9):.3f}, >0.2 {np.mean(s > .2):.2f}"
          f" | near/far geometric mean {10**np.log10(e[~far]).mean():.3f} {10**np.log10(e[far]).mean():.3f}")
