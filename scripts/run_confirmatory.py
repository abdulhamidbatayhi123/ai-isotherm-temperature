"""Confirmatory fits. Refuses to run unless FREEZE.json exists and every frozen file is unchanged.
python scripts/run_confirmatory.py SHARD N [nolimit]   (resumable)"""
import hashlib, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import study, torch
sha = lambda p: hashlib.sha256((R / p).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
F = json.load(open("FREEZE.json"))
bad = [p for p, h in F["files"].items() if sha(p) != h]
assert not bad, f"changed since the freeze: {bad}"
torch.set_num_threads(1); k, n = int(sys.argv[1]), int(sys.argv[2]); tag = sys.argv[3] if len(sys.argv) > 3 else "main"
if tag == "nolimit": study.P_MAX = float("inf")
C = F["settings"]; out = f"results/confirmatory_{tag}_{k}.jsonl"
J = [(d, t, T) for d in study.load("data_raw/all", "results/screen_all.json") for t, T in study.tasks(d["iso"])][k::n]
done = {tuple(json.loads(l)["id"]) for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
with open(out, "a", encoding="utf-8") as f:
    for d, t, T in J:
        if (d["key"], t) in done: continue
        r = study.run_task(d["iso"], T, study.CELLS, C["width"], C["lam"], C["l2"])
        r["classical"] = study.run_task(d["iso"], T, [("hard", "hard")], 2, 1.0, C["classical_l2"], offset=False)["hard-hard"]
        f.write(json.dumps(dict(id=[d["key"], t], group=d["group"], gas=d["gas"], step=study.step(d["iso"], t), n_T=len(d["iso"]), r=r)) + "\n"); f.flush()
print("done", len(J))
