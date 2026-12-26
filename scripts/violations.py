"""Share of predictions that break a rule at the held-out temperature. Refits the frozen settings. python scripts/violations.py SHARD N"""
import json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, net, torch
torch.set_num_threads(1); k, n = int(sys.argv[1]), int(sys.argv[2]); C = json.load(open("FREEZE.json"))["settings"]; out = f"results/violations_{k}.jsonl"
J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]
done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
with open(out, "a", encoding="utf-8") as f:
    for d, t, T in J:
        if (d["key"], t) in done: continue
        x, q, col, xt, qt = study.problem(d["iso"], T)
        P, _ = net.fit_cells(*x, q, study.CELLS, width=C["width"], lam=C["lam"], l2=C["l2"], iters=100, colloc=col)
        s = np.linspace(col[0].min(), col[0].max(), 60); b = np.full(60, xt[1][0]); inner = x[1][np.argmin(abs(x[1] - b[0]))]; r = {}
        for i, c in enumerate(study.CELLS):
            y = np.median(study.predict(net.cell_params(P, i), (s, b), *c), 0); y0 = np.median(study.predict(net.cell_params(P, i), (s, np.full(60, inner)), *c), 0)
            up = (y - y0) * np.sign(b[0] - inner)          # colder must not take up less than the nearest measured temperature
            r["-".join(c)] = dict(P=float(max(0, np.max(np.maximum.accumulate(y) - y))), T=float(max(0, -up.min())), E=float(np.sqrt(np.mean((np.median(study.predict(net.cell_params(P, i), xt, *c), 0) - qt) ** 2))))
        f.write(json.dumps(dict(id=[d["key"], t], group=d["group"], r=r)) + "\n"); f.flush()
