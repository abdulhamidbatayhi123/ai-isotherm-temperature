"""Verdicts of PREREG. python scripts/analyse.py OUT.json FILE.jsonl ..."""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import verdict as v
H = [("H1", "off-hard", "off-off", True), ("H2", "off-hard", "off-off", False), ("H3", "off-pen", "off-hard", True), ("H4", "hard-off", "off-off", True),
     ("H6 far", "hard-hard", "classical", True), ("H6 near", "hard-hard", "classical", False)]
def compare(R, a, b, far, cut=1.0):
    q = [(r["group"], r["id"][0], r["id"][1], np.log10(max(r["r"][a]["E"], 1e-6)) - np.log10(max(r["r"][b]["E"], 1e-6))) for r in R if far is None or (r["step"] >= cut) == far]
    d = v.groups(q); l95, h95 = v.interval(d, .95); l90, h90 = v.interval(d, .90)
    return dict(groups=len(d), tasks=len(q), R=10 ** d.mean(), R95=[10 ** l95, 10 ** h95], R90=[10 ** l90, 10 ** h90], R_median=10 ** float(np.median(d)), better=float(np.mean(d < 0)), p=v.signflip(d), words=v.words(l95, h95, l90, h90))
def analyse(R):
    out = {n: compare(R, a, b, far) for n, a, b, far in H}
    p = sorted((out[k]["p"], k) for k in ("H2", "H3", "H4")); m = 0
    for i, (x, k) in enumerate(p): m = max(m, min(1.0, x * (3 - i))); out[k]["p_holm"] = m
    big = {c: float(np.mean(v.groups([(r["group"], *r["id"], float(r["r"][c]["E"] > .2)) for r in R]))) for c in R[0]["r"]}
    return dict(tests=out, share_E_above_0_2=big)
if __name__ == "__main__":
    R = [json.loads(l) for f in sys.argv[2:] for l in open(f, encoding="utf-8")]
    A = analyse(R); json.dump(A, open(sys.argv[1], "w"), indent=1)
    for k, x in A["tests"].items(): print(k, {a: (np.round(b, 3).tolist() if not isinstance(b, str) else b) for a, b in x.items()})
    print({a: round(b, 3) for a, b in A["share_E_above_0_2"].items()})
