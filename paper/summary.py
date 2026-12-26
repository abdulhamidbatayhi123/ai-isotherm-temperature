"""Descriptive numbers for the paper (paper/summary.json), from the raw data and result files."""
import glob, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, verdict as v
L = lambda g: [json.loads(l) for f in sorted(glob.glob(g)) for l in open(f, encoding="utf-8")]
D = study.load("data_raw/all", "results/screen_all.json"); M = L("results/confirmatory_main_*.jsonl"); K = [d["key"].split("|") for d in D]
T = [t for d in D for t in d["iso"]]; span = [max(d["iso"]) - min(d["iso"]) for d in D]; pm = [max(w[-1, 0] for w in d["iso"].values()) for d in D]
S = dict(sets=len(D), groups=len({d["group"] for d in D}), papers=len({k[0] for k in K}), materials=len({k[1] for k in K}), gases=len({k[2] for k in K}), tasks=len(M), isotherms=len(T), points=int(sum(len(w) for d in D for w in d["iso"].values())),
         T_min=min(T), T_max=max(T), span_median=float(np.median(span)), span_max=max(span), three_T=sum(len(d["iso"]) == 3 for d in D), pmax_median=float(np.median(pm)), p_min=min(w[0, 0] for d in D for w in d["iso"].values()),
         far_tasks=sum(r["step"] >= 1 for r in M), near_tasks=sum(r["step"] < 1 for r in M), step_median=float(np.median([r["step"] for r in M])), step_max=max(r["step"] for r in M), shift_K_median=float(np.median([min(abs(T - s) for s in d["iso"] if s != T) for d in D for _, T in study.tasks(d["iso"])])))
S["error"] = {w: {c: dict(E=10 ** float(v.groups([(r["group"], *r["id"], np.log10(r["r"][c]["E"])) for r in M if (r["step"] >= 1) == (w == "far")]).mean()), over=float(v.groups([(r["group"], *r["id"], float(r["r"][c]["E"] > .2)) for r in M if (r["step"] >= 1) == (w == "far")]).mean()))
                  for c in M[0]["r"]} for w in ("far", "near")}
S["train"] = {c: 10 ** float(v.groups([(r["group"], *r["id"], np.log10(max(r["r"][c]["train"], 1e-9))) for r in M]).mean()) for c in M[0]["r"]}
json.dump(S, open("paper/summary.json", "w"), indent=1); print(json.dumps(S))
