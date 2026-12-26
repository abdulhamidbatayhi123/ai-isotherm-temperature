"""Development set only. python scripts/tune_dev.py DEV_SCREEN.json OUT.jsonl SHARD N   (resumable)"""
import json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src"))
import study, torch
torch.set_num_threads(1)
screen, out, k, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
D = study.load(str(R / "data_raw" / "dev"), screen)
PEN = [c for c in study.CELLS if "pen" in c]
J = [(d, t, T, w, l2, lam) for w in (4, 8) for l2 in (1e-6, 1e-4, 1e-2) for lam in (1.0, 0.01, 100.0) for d in D for t, T in study.tasks(d["iso"])]
J += [(d, t, T, 2, l2, None) for l2 in (1e-6, 1e-4, 1e-2) for d in D for t, T in study.tasks(d["iso"])]
done = {tuple(json.loads(l)["id"]) for l in open(out)} if os.path.exists(out) else set()
print("sets", len(D), "groups", len({d["group"] for d in D}), "jobs", len(J[k::n]), flush=True)
with open(out, "a") as f:
    for d, t, T, w, l2, lam in J[k::n]:
        i = (d["key"], t, w, l2, lam or 0.0)
        if i in done: continue
        if lam is None: r = {"classical": study.run_task(d["iso"], T, [("hard", "hard")], 2, 1.0, l2, offset=False)["hard-hard"]}
        else: r = study.run_task(d["iso"], T, study.CELLS if lam == 1.0 else PEN, w, lam, l2)
        f.write(json.dumps(dict(id=i, group=d["group"], r=r)) + "\n"); f.flush()
