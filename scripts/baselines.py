"""Added after the results (not pre-registered): two baselines without a fitted model, scored against the frozen models.

nearest: the isotherm of the nearest training temperature, copied. All held-out points.
clausius: at each loading, ln p is taken linear in 1/T over the training isotherms (least squares), extrapolated to the held-out
          temperature and read back as uptake. Only defined where at least two training isotherms share the loading, so every model
          is scored again on those points alone ("sub"); tasks with fewer than 5 such points are left out.
python scripts/baselines.py SHARD N   writes results/baselines_SHARD.jsonl, then python scripts/baselines.py score"""
import collections, glob, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, net, torch, verdict as v
torch.set_num_threads(1); C = json.load(open("FREEZE.json"))["settings"]


def curve(w):
    """Uptake as a non-decreasing function of ln p (duplicate pressures averaged)."""
    p = np.unique(w[:, 0]); q = np.array([w[w[:, 0] == x, 1].mean() for x in p])
    return np.log(p), np.maximum.accumulate(q)


def clausius(iso, T_out, lp):
    """Uptake at ln p = lp, or nan where the method is not defined."""
    tr = {t: curve(w) for t, w in iso.items() if t != T_out}
    g = np.linspace(min(q[0] for _, q in tr.values()), max(q[-1] for _, q in tr.values()), 400); L = np.full((len(tr), 400), np.nan)
    for i, (x, q) in enumerate(tr.values()):
        u, j = np.unique(q, return_index=True); ok = (g >= u[0]) & (g <= u[-1]); L[i, ok] = np.interp(g[ok], u, x[j])
    b = np.array([1 / t for t in tr]); out = np.full(400, np.nan)
    for j in range(400):
        ok = np.isfinite(L[:, j])
        if ok.sum() >= 2: out[j] = np.polyval(np.polyfit(b[ok] - 1 / T_out, L[ok, j], 1), 0)
    ok = np.isfinite(out)
    if ok.sum() < 2: return np.full(len(lp), np.nan)
    y = np.maximum.accumulate(out[ok]); u, j = np.unique(y, return_index=True)
    return np.interp(lp, u, g[ok][j], left=np.nan, right=np.nan)


def run(k, n):
    out = f"results/baselines_{k}.jsonl"; J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]
    done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set(); rm = lambda e: float(np.sqrt(np.mean(e ** 2)))
    with open(out, "a", encoding="utf-8") as f:
        for d, t, T in J:
            if (d["key"], t) in done: continue
            iso = d["iso"]; x, q, col, xt, qt = study.problem(iso, T); qm = max(w[:, 1].max() for s, w in iso.items() if s != T)
            lp = np.log(iso[T][study.inside(iso, T)][:, 0]); near = min((s for s in iso if s != T), key=lambda s: abs(1 / s - 1 / T))
            cc = clausius(iso, T, lp) / qm; ok = np.isfinite(cc); row = dict(id=[d["key"], t], group=d["group"], points=len(lp), covered=int(ok.sum()), nearest=rm(np.interp(lp, *curve(iso[near])) / qm - qt))
            if ok.sum() >= 5:
                cells = [("off", "off"), ("off", "hard"), ("hard", "hard")]; P, _ = net.fit_cells(*x, q, cells, width=C["width"], lam=C["lam"], l2=C["l2"], iters=100, colloc=col)
                Q, _ = net.fit_cells(*x, q, [("hard", "hard")], width=2, l2=C["classical_l2"], iters=100, offset=False)
                Y = {"-".join(c): np.median(study.predict(net.cell_params(P, i), xt, *c), 0) for i, c in enumerate(cells)}; Y["classical"] = np.median(study.predict(net.cell_params(Q, 0), xt, "hard", "hard"), 0)
                row["check"] = {c: rm(y - qt) for c, y in Y.items()}; row["sub"] = dict({c: rm((y - qt)[ok]) for c, y in Y.items()}, clausius=rm((cc - qt)[ok]))
            f.write(json.dumps(row) + "\n"); f.flush()


def score():
    L = lambda g: [json.loads(l) for f in sorted(glob.glob(g)) for l in open(f, encoding="utf-8")]
    M = {tuple(r["id"]): r for r in L("results/confirmatory_main_*.jsonl")}; B = L("results/baselines_*.jsonl"); assert len(B) == len(M) == 676 and len({tuple(r["id"]) for r in B}) == 676
    out = dict(max_refit_difference=max(abs(r["check"][c] - M[tuple(r["id"])]["r"][c]["E"]) for r in B if "check" in r for c in r["check"]), tasks_nearest_zero=sum(r["nearest"] <= 1e-6 for r in B), tasks_clausius=sum("sub" in r for r in B),
               share_points_covered=float(np.mean([r["covered"] / r["points"] for r in B])))
    def add(n, rows):
        d = v.groups(rows); lo, hi = v.interval(d, .95); l9, h9 = v.interval(d, .9)
        out[n] = dict(groups=len(d), tasks=len(rows), R=10 ** d.mean(), R95=[10 ** lo, 10 ** hi], R_median=10 ** float(np.median(d)), p=v.signflip(d), words=v.words(lo, hi, l9, h9))
    for w in ("far", "near"):
        S = [r for r in B if (M[tuple(r["id"])]["step"] >= 1) == (w == "far")]
        for c in ("off-off", "off-hard", "classical"): add(f"{c} / nearest | {w}", [(r["group"], *r["id"], np.log10(M[tuple(r["id"])]["r"][c]["E"] / r["nearest"])) for r in S if r["nearest"] > 1e-6])   # a copied curve in the database gives exactly 0, see scripts/duplicates.py
        for c in ("off-off", "off-hard", "hard-hard", "classical"): add(f"{c} / clausius | {w}", [(r["group"], *r["id"], np.log10(r["sub"][c] / r["sub"]["clausius"])) for r in S if "sub" in r and r["sub"]["clausius"] > 1e-6])
    json.dump(out, open("results/baselines.json", "w"), indent=1)
    for k, x in out.items(): print(k, x if not isinstance(x, dict) else f"n {x['groups']} R {x['R']:.2f} [{x['R95'][0]:.2f}, {x['R95'][1]:.2f}] med {x['R_median']:.2f} p {x['p']:.4f} {x['words']}")


if __name__ == "__main__":
    if sys.argv[1] == "score": score()
    else: run(int(sys.argv[1]), int(sys.argv[2]))
