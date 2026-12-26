"""Second scorer, written from the text of the pre-registration, sharing no code with src/verdict.py or scripts/analyse.py.
Standard library only; t-based interval as a cross-check of the bootstrap. python -I scripts/second_scorer.py ANALYSIS.json FILE.jsonl ..."""
import json, math, random, statistics as st, sys
rows = [json.loads(x) for f in sys.argv[2:] for x in open(f, encoding="utf-8")]
A = json.load(open(sys.argv[1]))["tests"]; worst = 0.0
PLAN = {"H1": ("off-hard", "off-off", 1), "H2": ("off-hard", "off-off", 0), "H3": ("off-pen", "off-hard", 1), "H4": ("hard-off", "off-off", 1),
        "H6 far": ("hard-hard", "classical", 1), "H6 near": ("hard-hard", "classical", 0)}
for h, (a, b, far) in PLAN.items():
    tree = {}
    for r in rows:
        if int(r["step"] >= 1) == far:
            tree.setdefault(r["group"], {}).setdefault(r["id"][0], []).append(math.log(max(r["r"][a]["E"], 1e-6) / max(r["r"][b]["E"], 1e-6), 10))
    d = [st.fmean(st.fmean(s) for s in g.values()) for g in tree.values()]
    m, se = st.fmean(d), st.stdev(d) / math.sqrt(len(d)); rnd = random.Random(7); N = 4000
    p = (1 + sum(abs(st.fmean(x if rnd.random() < .5 else -x for x in d)) >= abs(m) - 1e-15 for _ in range(N))) / (N + 1)
    w = A[h]; worst = max(worst, abs(10 ** m - w["R"])); same = len(d) == w["groups"] and abs(10 ** m - w["R"]) < 1e-9 and abs(p - w["p"]) < 0.03
    print(h, "groups", len(d), "R %.4f" % 10 ** m, "t-interval 95 %% %.3f %.3f" % (10 ** (m - 2 * se), 10 ** (m + 2 * se)), "p %.4f" % p, "| main:", [round(x, 3) for x in w["R95"]], round(w["p"], 4), w["words"], "| AGREE" if same else "| DISAGREE")
print("largest difference in R", worst)
