"""Secondary analyses named in PREREG.md (code written after the freeze and after seeing the primary results)."""
import collections, copy, glob, json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent)); import analyse as A
L = lambda g: [json.loads(l) for f in sorted(glob.glob(g)) for l in open(f, encoding="utf-8")]
R = L("results/confirmatory_main_*.jsonl")
exp = {(s["doi"], s["material"]) for s in json.load(open("results/screen.json", encoding="utf-8"))["sets"]}
BAD = json.load(open("results/rule_breaking_sets.json", encoding="utf-8"))
def seeds(R):
    R = copy.deepcopy(R)
    for r in R:
        for c in r["r"].values(): c["E"] = 10 ** np.mean(np.log10(np.maximum(c["E_seeds"], 1e-6)))
    return R
def paper(R): return [dict(r, group=r["id"][0].split("|")[0]) for r in R]
V = {"primary": R, "single seeds": seeds(R), "category exp only": [r for r in R if tuple(r["id"][0].split("|")[:2]) in exp], "without rule-breaking sets": [r for r in R if r["id"][0] not in BAD],
     "CO2 only": [r for r in R if r["gas"] == "Carbon Dioxide"], "one group = one paper": paper(R), "3 temperatures": [r for r in R if r["n_T"] == 3], "more than 3": [r for r in R if r["n_T"] > 3],
     "predict hottest": [r for r in R if r["id"][1] == "high"], "predict coldest": [r for r in R if r["id"][1] == "low"]}
N = L("results/confirmatory_nolimit_*.jsonl")
if len(N) >= 676: V["no pressure limit"] = N          # only when the run is complete
SH, NS = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
V = dict(list(V.items())[SH::NS])
T = [("rule T guaranteed / off", "off-hard", "off-off"), ("rule P guaranteed / off", "hard-off", "off-off"), ("T penalised / guaranteed", "off-pen", "off-hard"), ("T penalised / off", "off-pen", "off-off"),
     ("both guaranteed / off", "hard-hard", "off-off"), ("both / T alone", "hard-hard", "off-hard"), ("both / classical", "hard-hard", "classical"), ("off / classical", "off-off", "classical")]
out = {}
for v, q in V.items():
    for n, a, b in (T if v == "primary" else T[:3]):
        for far in (True, False):
            x = out[f"{v} | {n} | {'far' if far else 'near'}"] = A.compare(q, a, b, far)
            print(f"{v:27s}{n:27s}{'far ' if far else 'near'} n {x['groups']:3d} R {x['R']:.2f} [{x['R95'][0]:.2f}, {x['R95'][1]:.2f}] median {x['R_median']:.2f} p {x['p']:.4f} {x['words']}", flush=True)
for cut in ((.5, .75) if SH == NS - 1 else ()):
    for far in (True, False):
        x = out[f"cut {cut} | T | {far}"] = A.compare(R, "off-hard", "off-off", far, cut); print(f"cut {cut} rule T {'far ' if far else 'near'} n {x['groups']} R {x['R']:.2f} [{x['R95'][0]:.2f}, {x['R95'][1]:.2f}]")
# H5: share of large errors, groups resampled together
if SH == NS - 1:
    q = [(r["group"], *r["id"], float(r["r"]["off-hard"]["E"] > .2) - float(r["r"]["off-off"]["E"] > .2)) for r in R]
    d = A.v.groups(q); lo, hi = A.v.interval(d, .95)
    out["H5"] = dict(difference=float(d.mean()), R95=[lo, hi], p=A.v.signflip(d)); print("H5 change in share E > 0.2:", {k: np.round(x, 4).tolist() for k, x in out["H5"].items()})
json.dump(out, open(f"results/secondary_{SH}.json", "w"), indent=1)
