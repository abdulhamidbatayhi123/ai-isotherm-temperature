"""Power from the development spread, for the confirmatory number of groups. python -I scripts/power.py"""
import collections, glob, json
import numpy as np
from math import comb
SET = (4, 1e-4, 1.0); N = 79
G = collections.defaultdict(lambda: collections.defaultdict(list))
for f in glob.glob("results/dev_tuning_*.jsonl"):
    for l in open(f):
        r = json.loads(l); w, l2, lam = r["id"][2:]
        if (w, l2, lam) == SET:
            for c, v in r["r"].items(): G[c][r["group"]].append(np.log10(max(v["E"], 1e-6)))
        if (w, l2) == (2, 1e-4): G["classical"][r["group"]].append(np.log10(max(r["r"]["classical"]["E"], 1e-6)))
def order(n, conf):
    """Largest k with exact coverage of (x_(k+1), x_(n-k)) at least conf; 0-based k."""
    c = 0.0
    for k in range(n):
        c += comb(n, k) / 2 ** n
        if 1 - 2 * c < conf: return k - 1
K95, K90, K98 = order(N, .95), order(N, .90), order(N, 1 - .05 / 3)
rng = np.random.default_rng(1)
for name, a, b in (("H1 temperature rule: hard vs off", "off-hard", "off-off"), ("H2 pressure rule: hard vs off", "hard-off", "off-off"),
                   ("H3 penalty vs hard, both rules", "pen-pen", "hard-hard"), ("H4 hard-hard vs classical", "hard-hard", "classical")):
    if not G[b]: print(name, "not run yet"); continue
    d = np.array([np.mean(np.array(G[a][g]) - np.array(G[b][g])) for g in G[a] if len(G[b][g]) == len(G[a][g])]); med = np.median(d)
    x = np.sort(rng.choice(d, (20000, N)), axis=1); z = np.sort(rng.choice(d - med, (20000, N)), axis=1)
    m = np.log10(1.25)
    print(f"{name}: groups {len(d)}, dev R {10**med:.2f}, mean-based {10**d.mean():.2f}, SD {d.std(ddof=1):.3f}, better in {np.mean(d < 0):.0%} | "
          f"P(resolved, Holm-first) {np.mean((x[:, N-1-K98] < 0) | (x[:, K98] > 0)):.2f}, P(resolved, 95 %) {np.mean((x[:, N-1-K95] < 0) | (x[:, K95] > 0)):.2f}, "
          f"P(within 25 % if truly equal) {np.mean((z[:, N-1-K90] < m) & (z[:, K90] > -m)):.2f}")
