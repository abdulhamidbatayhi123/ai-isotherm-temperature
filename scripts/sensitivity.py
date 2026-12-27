"""Added after the results: the same tasks under other network settings. python scripts/sensitivity.py CONFIG SHARD N -> results/sens/CONFIG_SHARD.jsonl
Each row: error E, largest violation of the temperature rule (as in violations.py), and the prediction at the highest usable pressure."""
import json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, net, torch
torch.set_num_threads(1); os.makedirs("results/sens", exist_ok=True)
B = dict(width=4, l2=1e-4, lam=1.0, iters=100, offset=True)
CFG = dict(base=B, k2=dict(B, width=2), k8=dict(B, width=8), l2_1e5=dict(B, l2=1e-5), l2_1e3=dict(B, l2=1e-3), l2_1e2=dict(B, l2=1e-2), it50=dict(B, iters=50), it200=dict(B, iters=200), it400=dict(B, iters=400), lam100=dict(B, lam=100.0), lam001=dict(B, lam=.01), no_offset=dict(B, offset=False), random_sign=B)
CELLS = [("off", "off"), ("off", "hard"), ("hard", "off"), ("hard", "hard"), ("off", "pen")]


def main(name, k, n):
    c, out = CFG[name], f"results/sens/{name}_{k}.jsonl"; J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]
    done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set(); cells = [("off", "pen")] if name.startswith("lam") else CELLS
    start = None
    if name == "random_sign":
        p, g = net.init(5, c["width"], 0), torch.Generator().manual_seed(1); start = {a: x.repeat(len(cells), 1) for a, x in p.items()}
        for a in "wv": s = torch.where(torch.rand(p[a].shape, generator=g) < .5, -1.0, 1.0).double(); start[a] = (p[a] * s).repeat(len(cells), 1)
    with open(out, "a", encoding="utf-8") as f:
        for d, t, T in J:
            if (d["key"], t) in done: continue
            iso = d["iso"]; x, q, col, xt, qt = study.problem(iso, T); P, _ = net.fit_cells(*x, q, cells, colloc=col, start=start, **c); s = np.linspace(col[0].min(), col[0].max(), 60); b = np.full(60, xt[1][0]); inner = x[1][np.argmin(abs(x[1] - b[0]))]; r = {}
            for i, cc in enumerate(cells):
                m = net.cell_params(P, i); y, y0 = (np.median(study.predict(m, (s, z), *cc), 0) for z in (b, np.full(60, inner))); h = np.median(study.predict(m, xt, *cc), 0)
                r["-".join(cc)] = dict(E=float(np.sqrt(np.mean((h - qt) ** 2))), T=float(max(0, -((y - y0) * np.sign(b[0] - inner)).min())), top=float(h[-1]))
            f.write(json.dumps(dict(id=[d["key"], t], group=d["group"], r=r)) + "\n"); f.flush()


if __name__ == "__main__": main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
