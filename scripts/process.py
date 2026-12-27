"""Added after the results: quantities a process model needs, at the hidden temperature, for the frozen settings.
low    error E over the points where the measured uptake is below 10 % of the largest training uptake (at least 3 such points)
swing  uptake difference between the nearest measured temperature and the hidden one at the highest usable pressure, measured and predicted
Q      isosteric heat (kJ/mol) at half of the smallest end-point uptake: from all measured isotherms (straight line of ln p in 1/T,
       the hidden one included) and from the model at the hidden temperature, Eq. (qst), at the measured pressure of that uptake
python scripts/process.py SHARD N -> results/process_SHARD.jsonl"""
import json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path[:0] = [str(R / "src"), str(R / "scripts")]; os.chdir(R)
import numpy as np, study, net, torch
from baselines import curve
torch.set_num_threads(1); C = json.load(open("FREEZE.json"))["settings"]; k, n = int(sys.argv[1]), int(sys.argv[2]); out = f"results/process_{k}.jsonl"
CELLS = [("off", "off"), ("off", "pen"), ("off", "hard"), ("hard", "off"), ("hard", "hard")]; rm = lambda e: float(np.sqrt(np.mean(e ** 2)))
def lnp_at(w, q): x, y = curve(w); u, j = np.unique(y, return_index=True); return float(np.interp(q, u, x[j])) if u[0] <= q <= u[-1] else np.nan
J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]; done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
with open(out, "a", encoding="utf-8") as f:
    for d, t, T in J:
        if (d["key"], t) in done: continue
        iso = d["iso"]; x, q, col, xt, qt = study.problem(iso, T); tr = [s for s in iso if s != T]; qm = max(iso[s][:, 1].max() for s in tr); near = min(tr, key=lambda s: abs(1 / s - 1 / T)); te = iso[T][study.inside(iso, T)]
        P, _ = net.fit_cells(*x, q, CELLS, width=C["width"], lam=C["lam"], l2=C["l2"], iters=100, colloc=col); Q, _ = net.fit_cells(*x, q, [("hard", "hard")], width=2, l2=C["classical_l2"], iters=100, offset=False)
        M = {"-".join(c): (net.cell_params(P, i), c) for i, c in enumerate(CELLS)}; M["classical"] = (net.cell_params(Q, 0), ("hard", "hard"))
        lp = np.log(np.concatenate([iso[s][:, 0] for s in tr])); it = np.concatenate([np.full(len(iso[s]), 1 / s) for s in tr]); sd, bs = max(lp.std(), .5), it.std()
        low = qt < .1; w = iso[near]; top = te[-1]; ok = w[0, 0] <= top[0] <= w[-1, 0]; qn = float(np.interp(np.log(top[0]), *curve(w))) / qm if ok else None
        qs = .5 * min(v[:, 1].max() for v in iso.values()); L = np.array([lnp_at(iso[s], qs) for s in sorted(iso)]); b = np.array([1 / s for s in sorted(iso)]); h = np.isfinite(L); Qref = float(-8.314e-3 * np.polyfit(b[h] - b.mean(), L[h], 1)[0]) if h.sum() >= 2 else None; ph = lnp_at(iso[T], qs)
        row = dict(id=[d["key"], t], group=d["group"], swing=None if qn is None else (qn - float(qt[-1])) * (1 if T > near else -1), Q=Qref, r={})
        for c, (p, r) in M.items():
            y = np.median(study.predict(p, xt, *r), 0); z = dict(E=rm(y - qt)); row["r"][c] = z
            if low.sum() >= 3: z["low"] = rm((y - qt)[low])
            if qn is not None: z["swing"] = (qn - float(y[-1])) * (1 if T > near else -1)
            if np.isfinite(ph):
                s0, b0, e = (ph - lp.mean()) / sd, (1 / T - it.mean()) / bs, 1e-3; m = np.median(study.predict(p, (np.array([s0 + e, s0 - e, s0, s0]), np.array([b0, b0, b0 + e, b0 - e])), *r), 0); a, g = (m[0] - m[1]) / sd, (m[2] - m[3]) / bs
                z["Q"] = float(8.314e-3 * g / a) if a > 1e-9 else None
        f.write(json.dumps(row) + "\n"); f.flush()
