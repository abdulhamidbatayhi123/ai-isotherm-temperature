"""Data sets, tasks, scaling, fitting and scoring. One code path for the development and the confirmatory sets."""
import collections, glob, itertools, json, os
import numpy as np, torch
import net

P_MAX = 10.0            # bar; above this measured excess uptake may fall with pressure for physical reasons
MIN_POINTS, MIN_T, MIN_SPAN, MIN_INSIDE = 8, 3, 20, 5
CELLS = list(itertools.product(net.RULES, repeat=2))
T_MARGIN = 40.0         # K; penalties act this far beyond the training temperatures, without knowing the held-out one


def load(raw, screen):
    keep = {(s["doi"], s["material"], s["gas"]): s for s in json.load(open(screen, encoding="utf-8"))["sets"]}
    S = collections.defaultdict(dict)
    for f in glob.glob(os.path.join(raw, "*.json")):
        d = json.load(open(f, encoding="utf-8"))
        k = (d["DOI"].lower(), d["adsorbent"]["hashkey"], d["adsorbates"][0]["name"])
        if k in keep:
            pts = sorted({(p["pressure"], p["species_data"][0]["adsorption"]) for p in d["isotherm_data"]
                          if 0 < (p["pressure"] or 0) <= P_MAX and (p["species_data"][0]["adsorption"] or 0) > 0})
            if len(pts) >= MIN_POINTS:
                S[k][round(float(d["temperature"]))] = np.array(pts, float)
    out = []
    for k in sorted(S):
        x = S[k]
        if len(x) >= MIN_T and max(x) - min(x) >= MIN_SPAN and all(inside(x, T).sum() >= MIN_INSIDE for T in (max(x), min(x))):
            out.append(dict(key="|".join(k), group=keep[k]["group"], gas=k[2], iso=x))
    return out


def inside(iso, T_out):
    """Held-out points within the pressure range covered by the training temperatures."""
    tr = [v for t, v in iso.items() if t != T_out]
    lo, hi = min(v[0, 0] for v in tr), max(v[-1, 0] for v in tr)
    return (iso[T_out][:, 0] >= lo) & (iso[T_out][:, 0] <= hi)


def problem(iso, T_out):
    """Scaling uses training points only."""
    tr = [(p, t, q) for t, v in sorted(iso.items()) if t != T_out for p, q in v]
    p, T, q = map(np.array, zip(*tr))
    sc = dict(m=np.log(p).mean(), sd=max(np.log(p).std(), 0.5), b0=(1 / T).mean(), bs=(1 / T).std(), q=q.max())
    f = lambda p, T: ((np.log(p) - sc["m"]) / sc["sd"], (1 / T - sc["b0"]) / sc["bs"])
    cs, cT = np.meshgrid(np.linspace(np.log(p.min()), np.log(p.max()), 20), np.linspace(T.min() - T_MARGIN, T.max() + T_MARGIN, 7))
    te = iso[T_out][inside(iso, T_out)]
    return f(p, T), q / sc["q"], f(np.exp(cs.ravel()), cT.ravel()), f(te[:, 0], np.full(len(te), float(T_out))), te[:, 1] / sc["q"]


def predict(p, x, rp, rT):
    return net.forward(p, torch.as_tensor(x[0]), torch.as_tensor(x[1]), rp, rT)[0].numpy()


def run_task(iso, T_out, cells=CELLS, width=8, lam=1.0, l2=1e-4, seeds=5, iters=100, offset=True):
    """Error E = RMSE / largest training uptake of the pointwise median over seeds (a median of functions that obey a rule
    obeys it too), the per-seed errors and the training error."""
    x, q, col, xt, qt = problem(iso, T_out)
    P, L = net.fit_cells(*x, q, cells, width=width, lam=lam, l2=l2, n_seeds=seeds, iters=iters, colloc=col, offset=offset)
    out = {}
    for i, c in enumerate(cells):
        y = predict(net.cell_params(P, i), xt, *c)
        rm = lambda e: float(np.sqrt((e ** 2).mean()))
        out["-".join(c)] = dict(E=rm(np.median(y, 0) - qt), E_seeds=[rm(v - qt) for v in y], train=float(L[i].min().sqrt()))
    return out


def tasks(iso):
    return (("high", max(iso)), ("low", min(iso)))


def step(iso, task):
    """Distance from the held-out to the nearest training temperature over the training range, in 1/T. FAR means >= 1."""
    T = sorted(iso)
    tr, out = (T[:-1], T[-1]) if task == "high" else (T[1:], T[0])
    return min(abs(1 / out - 1 / x) for x in tr) / (1 / min(tr) - 1 / max(tr))
