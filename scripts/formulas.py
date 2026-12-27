"""Added after the results: more textbook formulas with van't Hoff affinities, fitted by bounded least squares to the same training points.
lang1  q = Q bp/(1+bp)                 langmuir, 3 parameters        lang2  two Langmuir sites, 6
sips1  one Sips site, 4                toth   q = Q bp/(1+(bp)^t)^(1/t), 4      b = exp(B + H * b_scaled), H >= 0
Uptake is scaled by the largest training uptake; five starts, best training fit. 'aicc' picks the formula with the lowest AICc.
Mean square error is the target, as for the networks. python scripts/formulas.py SHARD N -> results/formulas_SHARD.jsonl; python scripts/formulas.py test"""
import json, os, pathlib, sys, warnings
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study
from scipy.optimize import least_squares
from scipy.special import expit
warnings.filterwarnings("ignore")
# parameters per site: ln Q, B, H (and n or t); s = scaled ln p, b = scaled 1/T
def lang(t, s, b, k): return sum(np.exp(t[3 * i]) * expit(t[3 * i + 1] + t[3 * i + 2] * b + s) for i in range(k))
F = dict(lang1=(3, lambda t, s, b: lang(t, s, b, 1)), lang2=(6, lambda t, s, b: lang(t, s, b, 2)), sips1=(4, lambda t, s, b: np.exp(t[0]) * expit(t[3] * (t[1] + t[2] * b + s))),
         toth=(4, lambda t, s, b: np.exp((lambda x: t[0] + x - np.logaddexp(0, t[3] * x) / t[3])(t[1] + t[2] * b + s))))


def jac(name, t, s, b):
    """Analytic derivatives, checked against differences in 'test'."""
    if name[:4] == "lang":
        o = []
        for i in range(len(t) // 3): y = expit(t[3 * i + 1] + t[3 * i + 2] * b + s); a = np.exp(t[3 * i]); g = a * y * (1 - y); o += [a * y, g, g * b]
        return np.stack(o, 1)
    x = t[1] + t[2] * b + s; n = t[3]; y = expit(n * x)
    if name == "sips1": a = np.exp(t[0]); g = a * y * (1 - y); return np.stack([a * y, g * n, g * n * b, g * x], 1)
    f = F[name][1](t, s, b); g = f * (1 - y); return np.stack([f, g, g * b, f * (np.logaddexp(0, n * x) / n ** 2 - y * x / n)], 1)


def fit(name, lnp, b, q, seeds=5):
    m, f = F[name]; r = np.random.default_rng(0); lo, hi = np.tile([-8, -40, 0], 2)[:m].astype(float), np.tile([5, 40, 15], 2)[:m].astype(float)
    if m == 4: lo, hi = np.array([-8, -40, 0, .1]), np.array([5, 40, 15, 5.])
    best = None
    for k in range(seeds):
        x = np.concatenate([[r.uniform(-.7, 1), -np.quantile(lnp, r.uniform(.3, 1)), r.uniform(.1, 1.5)] for _ in range(2)])[:m]
        if m == 4: x[3] = r.uniform(.5, 1.3)
        o = least_squares(lambda t: f(t, lnp, b) - q, x, jac=lambda t: jac(name, t, lnp, b), bounds=(lo, hi), max_nfev=200)
        if best is None or o.cost < best.cost: best = o
    n = len(q); aicc = n * np.log(max(2 * best.cost / n, 1e-14)) + 2 * (m + 1) + (2 * (m + 1) * (m + 2) / (n - m - 2) if n - m - 2 > 0 else np.inf)
    return best.x, float(aicc)


def main(k, n):
    out = f"results/formulas_{k}.jsonl"; J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]; done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
    with open(out, "a", encoding="utf-8") as g:
        for d, t, T in J:
            if (d["key"], t) in done: continue
            iso = d["iso"]; x, q, _, xt, qt = study.problem(iso, T); lnp = np.log(np.concatenate([w[:, 0] for s, w in sorted(iso.items()) if s != T])); lt = np.log(iso[T][study.inside(iso, T)][:, 0]); r = {}
            for name in F:
                p, a = fit(name, lnp, x[1], q); y = F[name][1](p, lt, xt[1]); r[name] = dict(E=float(np.sqrt(np.mean((y - qt) ** 2))), aicc=a, top=float(y[-1]))
            r["aicc"] = r[min(F, key=lambda z: r[z]["aicc"])]; g.write(json.dumps(dict(id=[d["key"], t], group=d["group"], r=r)) + "\n"); g.flush()


if sys.argv[1] == "test":
    r = np.random.default_rng(3); lnp = np.tile(np.linspace(-4, 2, 15), 3); b = np.repeat([-1., 0, 1], 15)
    for name, t in dict(lang1=[.2, .5, .8], lang2=[-.3, 2, .9, .1, -2, .5], sips1=[.1, .4, .7, .8], toth=[.3, .6, .9, .6]).items():
        z = np.array(t); D = np.stack([(F[name][1](z + h, lnp, b) - F[name][1](z - h, lnp, b)) / 2e-6 for h in 1e-6 * np.eye(len(t))], 1); assert np.abs(D - jac(name, z, lnp, b)).max() < 1e-7
        q = F[name][1](np.array(t), lnp, b); p, _ = fit(name, lnp, b, q); e = np.abs(F[name][1](p, lnp, np.full(45, 2.)) - F[name][1](np.array(t), lnp, np.full(45, 2.))).max(); print(name, "max error when extrapolated", e); assert e < 1e-3
else: main(int(sys.argv[1]), int(sys.argv[2]))
