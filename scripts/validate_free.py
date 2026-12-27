"""Added after the results: a free network that chooses its own setting. In sets with at least four temperatures the training temperature
next to the hidden one is hidden as well, the free network is fitted under seven settings, and the setting with the smallest error there is
taken. The final error under that setting comes from results/sens (all training temperatures). python scripts/validate_free.py SHARD N"""
import json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path[:0] = [str(R / "src"), str(R / "scripts")]; os.chdir(R)
import numpy as np, study, net, torch
from sensitivity import CFG
torch.set_num_threads(1); k, n = int(sys.argv[1]), int(sys.argv[2]); out = f"results/validate_{k}.jsonl"; NAMES = ["base", "it50", "it200", "it400", "l2_1e5", "l2_1e3", "l2_1e2"]
done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
with open(out, "a", encoding="utf-8") as f:
    for d, t, T in [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") if len(d["iso"]) > 3 for t, T in study.tasks(d["iso"])][k::n]:
        if (d["key"], t) in done: continue
        tr = {s: w for s, w in d["iso"].items() if s != T}; V = max(tr) if t == "high" else min(tr); m = int(study.inside(tr, V).sum()); r = None
        if m >= 5:
            x, q, col, xv, qv = study.problem(tr, V); r = {}
            for c in NAMES: P, _ = net.fit_cells(*x, q, [("off", "off")], colloc=col, **CFG[c]); r[c] = float(np.sqrt(np.mean((np.median(study.predict(net.cell_params(P, 0), xv, "off", "off"), 0) - qv) ** 2)))
        f.write(json.dumps(dict(id=[d["key"], t], group=d["group"], points=m, r=r)) + "\n"); f.flush()
