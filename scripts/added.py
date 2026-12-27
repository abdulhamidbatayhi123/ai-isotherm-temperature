"""Added after the results: all further comparisons, from result files only. python scripts/added.py -> results/added.json
Same averaging, intervals and tests as the frozen analysis (src/verdict.py)."""
import collections, glob, hashlib, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, verdict as v
L = lambda g: [json.loads(l) for f in sorted(glob.glob(g)) for l in open(f, encoding="utf-8")]
M = L("results/confirmatory_main_*.jsonl"); I = {tuple(r["id"]): r for r in M}; BAD = {s["key"] for s in json.load(open("results/record_errors.json"))["sets"]}; O = {}
far = lambda r: r["step"] >= 1
CF = pathlib.Path("data_raw/stat_cache.json"); CF.parent.mkdir(exist_ok=True); CACHE = json.load(open(CF)) if CF.exists() else {}   # keyed by the exact group values and the code of verdict.py; delete to recompute
VH = hashlib.sha256(open("src/verdict.py", "rb").read()).hexdigest()
def stat(rows):
    d = v.groups(rows); key = hashlib.sha256(VH.encode() + d.tobytes()).hexdigest()
    if key not in CACHE: CACHE[key] = stat_(d, rows); len(CACHE) % 10 or CF.write_text(json.dumps(CACHE))
    return dict(CACHE[key], tasks=len(rows))
def stat_(d, rows):
    lo, hi = v.interval(d, .95); l9, h9 = v.interval(d, .9); return dict(groups=len(d), tasks=len(rows), R=float(10 ** d.mean()), R95=[float(10 ** lo), float(10 ** hi)], R_median=10 ** float(np.median(d)), p=float(v.signflip(d)), words=v.words(lo, hi, l9, h9))
def cmp(name, S, a, b, w=("far", "near"), ea=None, eb=None):
    """S: rows with id, group; ea, eb give the two errors of a row."""
    ea, eb = ea or (lambda r: r["r"][a]["E"]), eb or (lambda r: r["r"][b]["E"])
    for z in w: O[f"{name} | {z}"] = stat([(r["group"], *r["id"], np.log10(max(ea(r), 1e-6) / max(eb(r), 1e-6))) for r in S if z == "all" or far(I[tuple(r["id"])]) == (z == "far")])
share = lambda rows: float(v.groups(rows).mean())
C = [("T / off", "off-hard", "off-off"), ("P / off", "hard-off", "off-off"), ("pen / T", "off-pen", "off-hard"), ("both / classical", "hard-hard", "classical"), ("off / classical", "off-off", "classical")]
for n, a, b in (("T / P", "off-hard", "hard-off"), ("both / P", "hard-hard", "hard-off")): cmp(n, M, a, b, ("far", "near", "all"))
G = [r for r in M if r["id"][0] not in BAD]
for n, a, b in C: cmp("clean " + n, G, a, b)
O["clean over"] = {w: {c: share([(r["group"], *r["id"], float(r["r"][c]["E"] > .2)) for r in G if far(r) == (w == "far")]) for c in M[0]["r"]} for w in ("far", "near")}
O["clean E"] = {w: {c: 10 ** share([(r["group"], *r["id"], np.log10(r["r"][c]["E"])) for r in G if far(r) == (w == "far")]) for c in M[0]["r"]} for w in ("far", "near")}
O["clean counts"] = dict(sets=len({r["id"][0] for r in G}), groups=len({r["group"] for r in G}), E_max_all=max(r["r"]["off-off"]["E"] for r in M), E_max_clean=max(r["r"]["off-off"]["E"] for r in G))
for n, a, b in C:                                   # leave one group out
    for w in ("far", "near"):
        S = [r for r in M if far(r) == (w == "far")]; gs = sorted({r["group"] for r in S}); d = v.groups([(r["group"], *r["id"], np.log10(r["r"][a]["E"] / r["r"][b]["E"])) for r in S]); x = 10 ** ((d.sum() - d) / (len(d) - 1)); i = int(np.argmax(abs(np.log(x) - d.mean() * np.log(10))))
        O[f"loo {n} | {w}"] = dict(min=x.min(), max=x.max(), group=gs[i]); cmp(f"loo {n} without the most influential group", [r for r in S if r["group"] != gs[i]], a, b, (w,))
for w in ("far", "near", "all"):
    x = np.array([r["r"]["off-hard"]["E"] / r["r"]["off-off"]["E"] for r in M if w == "all" or far(r) == (w == "far")]); O[f"tasks T / off | {w}"] = dict(n=len(x), median=float(np.median(x)), better=float((x < 1).mean()))
F = [r for r in M if far(r)]; O["far tasks"] = dict(n=len(F), three=sum(r["n_T"] == 3 for r in F), coldest=sum(r["id"][1] == "low" for r in F), three_coldest_near=sum(r["n_T"] == 3 and r["id"][1] == "low" for r in M if not far(r)))
three = [r for r in M if r["n_T"] == 3]; cmp("three temperatures T / off", three, "off-hard", "off-off", ("far", "near", "all"))
for t, n in (("low", "coldest"), ("high", "hottest")): cmp(f"three temperatures, {n} hidden T / off", [r for r in three if r["id"][1] == t], "off-hard", "off-off")
q = np.quantile([r["step"] for r in M], [1 / 3, 2 / 3]); O["step cuts"] = q.tolist()
for i in range(3): cmp(f"step third {i + 1} T / off", [r for r in M if np.searchsorted(q, r["step"]) == i], "off-hard", "off-off", ("all",))
cmp("per material T / off", [dict(r, group=r["id"][0].split("|")[1]) for r in M], "off-hard", "off-off")
SYN = {104: 20, 110: 23, 107: 8, 57: 3, 84: 77, 68: 20}   # the same solid under two names (MSC-5A, MIL-125, CPO-27-Ni, CuBTC; probably Maxsorb and 13X)
Y = [dict(r, group=SYN.get(r["group"], r["group"])) for r in M]
for n, a, b in C[:3]: cmp("synonyms merged " + n, Y, a, b)
N = [r for r in L("results/baselines_*.jsonl")]
# added formulas
Q = L("results/formulas_*.jsonl")
if len(Q) == 676:
    for f in ("lang1", "lang2", "sips1", "toth", "aicc"):
        e = {tuple(r["id"]): r["r"][f]["E"] for r in Q}
        for n, a in (("off", "off-off"), ("T", "off-hard"), ("both", "hard-hard"), ("classical", "classical")): cmp(f"{n} / {f}", M, a, None, eb=lambda r: e[tuple(r["id"])])
        O[f"E {f}"] = {w: dict(E=10 ** share([(r["group"], *r["id"], np.log10(max(r["r"][f]["E"], 1e-6))) for r in Q if far(I[tuple(r["id"])]) == (w == "far")]), over=share([(r["group"], *r["id"], float(r["r"][f]["E"] > .2)) for r in Q if far(I[tuple(r["id"])]) == (w == "far")])) for w in ("far", "near")}
# settings
for c in sorted({os.path.basename(f).rsplit("_", 1)[0] for f in glob.glob("results/sens/*.jsonl")}):
    Z = L(f"results/sens/{c}_[0-9].jsonl")
    if len(Z) != 676: print("incomplete", c, len(Z)); continue
    if c == "base": O["base refit difference"] = max(abs(r["r"][k]["E"] - I[tuple(r["id"])]["r"][k]["E"]) for r in Z for k in r["r"])
    if c.startswith("lam"): cmp(f"{c} pen / T", Z, "off-pen", None, eb=lambda r: I[tuple(r["id"])]["r"]["off-hard"]["E"]); cmp(f"{c} pen / off", Z, "off-pen", None, eb=lambda r: I[tuple(r["id"])]["r"]["off-off"]["E"])
    else:
        for n, a, b in (("T / off", "off-hard", "off-off"), ("P / off", "hard-off", "off-off"), ("both / T", "hard-hard", "off-hard"), ("pen / T", "off-pen", "off-hard")): cmp(f"{c} {n}", Z, a, b)
        for n, a in (("off", "off-off"), ("both", "hard-hard"), ("T", "off-hard")): cmp(f"{c} {n} / classical", Z, a, None, eb=lambda r: I[tuple(r["id"])]["r"]["classical"]["E"]); cmp(f"{c} {n} / same at base", Z, a, None, eb=lambda r: I[tuple(r["id"])]["r"][a]["E"])
    O[f"{c} violations"] = {k: share([(r["group"], *r["id"], float(r["r"][k]["T"] > .01)) for r in Z]) for k in Z[0]["r"]}
# all formulas fitted in the same two ways
Q = L("results/same_*.jsonl")
if len(Q) == 676:
    e = {tuple(r["id"]): r["r"] for r in Q}
    for f in Q[0]["r"]:
        for n, a in (("off", "off-off"), ("T", "off-hard"), ("both", "hard-hard"), ("classical", "classical")): cmp(f"{n} / {f}", M, a, None, eb=lambda r: e[tuple(r["id"])][f])
        if f.endswith("r4"): cmp(f"{f} / {f[:-2]}r0", Q, None, None, ea=lambda r: r["r"][f], eb=lambda r: r["r"][f[:-2] + "r0"])
        d = [(r["group"], *r["id"], np.log10(max(r["r"]["hard-hard"]["E"], 1e-6) / max(e[tuple(r["id"])][f], 1e-6))) for r in M if far(r)]; g = sorted({x[0] for x in d}); w = g[int(np.argmin(v.groups(d)))]
        cmp(f"loo both / {f} without the most favourable group", [r for r in M if r["group"] != w], "hard-hard", None, ("far",), eb=lambda r: e[tuple(r["id"])][f])
    for t in ("r0", "r4"): cmp(f"sips2 / lang2 {t}", Q, None, None, ea=lambda r: r["r"][f"sips2_{t}"], eb=lambda r: r["r"][f"lang2_{t}"])
# free networks at better settings, against the guaranteed one at the frozen setting; and a free network that chooses its setting
SE = {c: {tuple(r["id"]): r["r"] for r in L(f"results/sens/{c}_[0-9].jsonl")} for c in ("base", "it50", "it200", "it400", "l2_1e5", "l2_1e3", "l2_1e2", "no_offset")}
for c in ("it50", "l2_1e3"): cmp(f"T at base / off at {c}", M, "off-hard", None, eb=lambda r: SE[c][tuple(r["id"])]["off-off"]["E"])
VA = L("results/validate_*.jsonl")
if len(VA) == 252:
    ok = [r for r in VA if r["r"]]; ch = {tuple(r["id"]): min(r["r"], key=r["r"].get) for r in ok}; O["validate"] = dict(tasks=len(ok), groups=len({r["group"] for r in ok}), sets=len({r["id"][0] for r in ok}), chosen=collections.Counter(ch.values()))
    S4 = [I[tuple(r["id"])] for r in ok]; own = lambda r: SE[ch[tuple(r["id"])]][tuple(r["id"])]["off-off"]["E"]
    for n, a in (("off", "off-off"), ("T", "off-hard"), ("both", "hard-hard"), ("classical", "classical")): cmp(f"{n} at base / off self-tuned", S4, a, None, ("near", "all"), eb=own)
    cmp("four or more temperatures T / off", S4, "off-hard", "off-off", ("near", "all"))
sp = {c: [(r["group"], *r["id"], float(np.std(np.log10(np.maximum(r["r"][c]["E_seeds"], 1e-6))))) for r in M] for c in ("off-off", "off-pen", "off-hard", "hard-hard")}; O["seed spread"] = {c: share(x) for c, x in sp.items()}
# process quantities
Z = L("results/process_*.jsonl")
if len(Z) == 676:
    O["process refit difference"] = max(abs(r["r"][k]["E"] - I[tuple(r["id"])]["r"][k]["E"]) for r in Z for k in r["r"])
    W = [r for r in Z if "low" in r["r"]["off-off"]]
    for n, a, b in C: cmp("low pressure " + n, W, a, b, ea=lambda r: r["r"][a]["low"], eb=lambda r: r["r"][b]["low"])
    lo_ = {tuple(r["id"]): r["r"] for r in L("results/low_*.jsonl")}
    if len(lo_) == len(W):
        for n, a in (("both", "hard-hard"), ("T", "off-hard")): cmp(f"low pressure, no offset {n} / classical", W, None, None, ea=lambda r: lo_[tuple(r["id"])][a], eb=lambda r: r["r"]["classical"]["low"]); cmp(f"low pressure, no offset {n} / with offset", W, None, None, ea=lambda r: lo_[tuple(r["id"])][a], eb=lambda r: r["r"][a]["low"])
    O["low"] = dict(tasks=len(W), groups=len({r["group"] for r in W}))
    U = [r for r in Z if r["swing"] is not None and r["swing"] > .02]; H = [r for r in Z if r["Q"] is not None and 5 < r["Q"] < 200 and "Q" in r["r"]["off-off"]]; O["swing"], O["Q"] = dict(tasks=len(U), groups=len({r["group"] for r in U})), dict(tasks=len(H), groups=len({r["group"] for r in H}), median=float(np.median([r["Q"] for r in H])))
    O["Q none"] = {k: sum(r["r"][k].get("Q", 0) is None for r in H) for k in Z[0]["r"]}
    diff = lambda S, f, a, b: (lambda d: [float(d.mean()), *map(float, v.interval(d, .95))])(v.groups([(r["group"], *r["id"], float(f(r, a)) - float(f(r, b))) for r in S]))
    f20, wrong, qv = (lambda r, k: abs(r["r"][k]["swing"] / r["swing"] - 1) < .2), (lambda r, k: r["r"][k]["swing"] < 0), (lambda r, k: r["r"][k]["Q"] if r["r"][k].get("Q") is not None else np.inf); far10 = lambda r, k: not abs(qv(r, k) - r["Q"]) < 10
    UA = [r for r in Z if r["swing"]]; HA = [r for r in Z if r["Q"] is not None and "Q" in r["r"]["off-off"]]; bad = lambda r, k: r["r"][k]["swing"] * r["swing"] < 0
    O["process checks"] = dict(swing_classical=diff(U, f20, "off-hard", "classical"), heat_classical=diff(H, far10, "off-hard", "classical"), heat_all=dict(tasks=len(HA), diff=diff(HA, far10, "off-hard", "off-off"), **{k: share([(r["group"], *r["id"], float(far10(r, k))) for r in HA]) for k in ("off-off", "off-hard")}),
                               swing_all=dict(tasks=len(UA), diff=diff(UA, bad, "off-hard", "off-off"), **{k: share([(r["group"], *r["id"], float(bad(r, k))) for r in UA]) for k in ("off-off", "off-hard")}), low_near=sum("low" in r["r"]["off-off"] and not far(I[tuple(r["id"])]) for r in Z), low_far=sum("low" in r["r"]["off-off"] and far(I[tuple(r["id"])]) for r in Z))
    for k in Z[0]["r"]:
        e = lambda r: abs(r["r"][k]["swing"] / r["swing"] - 1); O["swing"][k] = dict(within20=share([(r["group"], *r["id"], float(e(r) < .2)) for r in U]), within50=share([(r["group"], *r["id"], float(e(r) < .5)) for r in U]), wrong_sign=share([(r["group"], *r["id"], float(r["r"][k]["swing"] < 0)) for r in U]))
        z = lambda r: r["r"][k]["Q"] if r["r"][k]["Q"] is not None else np.inf; O["Q"][k] = dict(negative=share([(r["group"], *r["id"], float(z(r) < 0)) for r in H]), off10=share([(r["group"], *r["id"], float(not abs(z(r) - r["Q"]) < 10)) for r in H]), median_abs=float(np.median([abs(z(r) - r["Q"]) for r in H])))
    for w in ("within20", "wrong_sign"): d = v.groups([(r["group"], *r["id"], float(f(r, "off-hard")) - float(f(r, "off-off"))) for f in [(lambda r, k: abs(r["r"][k]["swing"] / r["swing"] - 1) < .2) if w == "within20" else (lambda r, k: r["r"][k]["swing"] < 0)] for r in U]); O["swing"]["change " + w] = [float(d.mean()), *map(float, v.interval(d, .95))]
    hQ = lambda r, k: not abs((r["r"][k]["Q"] if r["r"][k]["Q"] is not None else np.inf) - r["Q"]) < 10; d = v.groups([(r["group"], *r["id"], float(hQ(r, "off-hard")) - float(hQ(r, "off-off"))) for r in H]); O["Q"]["change off10"] = [float(d.mean()), *map(float, v.interval(d, .95))]
CF.write_text(json.dumps(CACHE)); json.dump(O, open("results/added.json", "w"), indent=1)
for k, x in O.items(): print(f"{k:62s}", f"n {x['groups']:3d}/{x['tasks']:3d} {x['R']:.3f} [{x['R95'][0]:.3f}, {x['R95'][1]:.3f}] med {x['R_median']:.2f} p {x['p']:.4f} {x['words']}" if isinstance(x, dict) and "R95" in x else json.dumps(x)[:900])
