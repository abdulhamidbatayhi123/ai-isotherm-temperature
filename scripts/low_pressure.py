"""Added after the results: is the offset c the reason for the larger low-pressure error? Both rules guaranteed, four units, c = 0.
Same tasks and points as "low" in process.py. python scripts/low_pressure.py SHARD N -> results/low_SHARD.jsonl"""
import json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, net, torch
torch.set_num_threads(1); k, n = int(sys.argv[1]), int(sys.argv[2]); out = f"results/low_{k}.jsonl"; C = [("off", "hard"), ("hard", "hard")]
J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]; done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
with open(out, "a", encoding="utf-8") as f:
    for d, t, T in J:
        x, q, col, xt, qt = study.problem(d["iso"], T); low = qt < .1
        if low.sum() < 3 or (d["key"], t) in done: continue
        P, _ = net.fit_cells(*x, q, C, width=4, l2=1e-4, iters=100, colloc=col, offset=False)
        f.write(json.dumps(dict(id=[d["key"], t], group=d["group"], r={"-".join(c): float(np.sqrt(np.mean((np.median(study.predict(net.cell_params(P, i), xt, *c), 0) - qt)[low] ** 2))) for i, c in enumerate(C)})) + "\n"); f.flush()
