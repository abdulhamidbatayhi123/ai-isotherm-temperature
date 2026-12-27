"""Added after the results: every formula fitted in the same two ways, without regularisation (r0) and with the network's (r4: mu = 1e-4 on
the same quantities as in the network, w = n * sd(ln p) and v = n * H, divided by the number of sites). Bounded least squares, best of five
starts, as in formulas.py. python scripts/formulas_same.py SHARD N -> results/same_SHARD.jsonl; python scripts/formulas_same.py test"""
import json, os, pathlib, sys, warnings
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study
from scipy.optimize import least_squares
from scipy.special import expit
warnings.filterwarnings("ignore"); M = dict(lang1=(1, "l"), lang2=(2, "l"), sips1=(1, "s"), sips2=(2, "s"), toth=(1, "t")); LO, HI = [-8, -40, 0, .1], [5, 40, 15, 5]


def model(kind, t, s, b, jac=False):
    """t: ln Q, B, H, n per site (n fixed to 1 for Langmuir); returns uptake or the Jacobian."""
    y, J = 0, []
    for lq, B, H, n in t.reshape(-1, 4):
        x, a = B + H * b + s, np.exp(lq)
        if kind == "t": f = a * np.exp(x - np.logaddexp(0, n * x) / n); e = expit(n * x); g = f * (1 - e); d = f * (np.logaddexp(0, n * x) / n ** 2 - e * x / n)
        else: e = expit(n * x); f = a * e; h = f * (1 - e); g, d = h * n, h * x
        y = y + f; J += [f, g, g * b, d]
    return np.stack(J, 1) if jac else y


def fit(name, s, b, q, mu, seeds=5):
    k, kind = M[name]; r = np.random.default_rng(0); sd = max(s.std(), .5); N = len(q); c = np.sqrt(N * mu / k); free = np.tile([1, 1, 1, kind != "l"], k).astype(bool); best = None
    def full(x): t = np.tile([0., 0, 0, 1], k); t[free] = x; return t
    def res(x): t = full(x); u = t.reshape(-1, 4); return np.concatenate([model(kind, t, s, b) - q, c * u[:, 3] * sd, c * u[:, 3] * u[:, 2]])
    def jac(x):
        t = full(x); u = t.reshape(-1, 4); A, Z = np.zeros((k, 4 * k)), np.zeros((k, 4 * k))
        for i in range(k): A[i, 4 * i + 3] = c * sd; Z[i, 4 * i + 3] = c * u[i, 2]; Z[i, 4 * i + 2] = c * u[i, 3]
        return np.concatenate([model(kind, t, s, b, True), A, Z])[:, free]
    lo, hi = np.tile(LO, k).astype(float)[free], np.tile(HI, k).astype(float)[free]
    for _ in range(seeds):
        x0 = np.concatenate([[r.uniform(-.7, 1), -np.quantile(s, r.uniform(.3, 1)), r.uniform(.1, 1.5), r.uniform(.5, 1.3)] for _ in range(k)])[free]
        o = least_squares(res, x0, jac=jac, bounds=(lo, hi), max_nfev=200)
        if best is None or o.cost < best.cost: best = o
    return full(best.x), res, jac, best.x


if sys.argv[1] == "test":
    s = np.tile(np.linspace(-4, 2, 15), 3); b = np.repeat([-1., 0, 1], 15)
    for name, (k, kind) in M.items():
        t = np.array([.2, .5, .8, .7, -.3, -2, .4, 1.2][:4 * k]); t[3::4] = 1 if kind == "l" else t[3::4]; q = model(kind, t, s, b); u, res, jac, x = fit(name, s, b, q, 0.); e = np.abs(model(kind, u, s, b + 2) - model(kind, t, s, b + 2)).max()
        _, res, jac, x = fit(name, s, b, q, 1e-2, 1); D = np.stack([(res(x + h) - res(x - h)) / 2e-6 for h in 1e-6 * np.eye(len(x))], 1); g = np.abs(D - jac(x)).max(); print(name, "extrapolation error", e, "| derivative error", g); assert e < 1e-3 and g < 1e-6
else:
    k, n = int(sys.argv[1]), int(sys.argv[2]); out = f"results/same_{k}.jsonl"; done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
    with open(out, "a", encoding="utf-8") as f:
        for d, t, T in [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]:
            if (d["key"], t) in done: continue
            iso = d["iso"]; x, q, _, xt, qt = study.problem(iso, T); s = np.log(np.concatenate([w[:, 0] for z, w in sorted(iso.items()) if z != T])); lt = np.log(iso[T][study.inside(iso, T)][:, 0]); r = {}
            for name in M:
                for tag, mu in (("r0", 0.), ("r4", 1e-4)): u = fit(name, s, x[1], q, mu)[0]; r[f"{name}_{tag}"] = float(np.sqrt(np.mean((model(M[name][1], u, lt, xt[1]) - qt) ** 2)))
            f.write(json.dumps(dict(id=[d["key"], t], group=d["group"], r=r)) + "\n"); f.flush()
