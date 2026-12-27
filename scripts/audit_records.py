"""Added after the results: automatic checks of the database records, applied to every set of the study. No model is used.
copied     >= 90 % of the points (at least 5) of one isotherm reappear in the isotherm of another gas, material or temperature
jump       median uptake ratio of two neighbouring temperatures above 10 or below 1/10 at equal pressure
saturated  water above 1.2 times its saturation pressure (Buck equation)
nitrogen   more than 2 mmol/g (45 cm3(STP)/g) of N2 at or below 0.5 bar and T >= 273 K, which points to 77 K data
flat       all pressures of an isotherm identical (total pressure stored in place of partial pressure)
python scripts/audit_records.py  writes results/record_audit.json"""
import collections, glob, json, math, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study
D = study.load("data_raw/all", "results/screen_all.json"); unit = {"|".join((s["doi"], s["material"], s["gas"])): s["unit"] for s in json.load(open("results/screen_all.json", encoding="utf-8"))["sets"]}
hit = collections.defaultdict(list); pts = collections.defaultdict(set); size = {}
for d in D:
    for T, w in d["iso"].items():
        size[d["key"], T] = len(w)
        for p, q in w: pts[round(p, 7), round(q, 7)].add((d["key"], T))
share = collections.Counter(); [share.update((a, b) for a in s for b in s if a != b) for s in pts.values() if len(s) < 50]
for (a, b), n in sorted(share.items()):
    if n >= 5 and n >= .9 * min(size[a], size[b]): hit[a[0]].append(["copied", a[1], b[0], b[1], n])
buck = lambda T: 6.1121e-3 * math.exp((18.678 - (T - 273.15) / 234.5) * ((T - 273.15) / (T - 273.15 + 257.14)))
for d in D:
    k, iso = d["key"], d["iso"]; Ts = sorted(iso)
    for a, b in zip(Ts, Ts[1:]):
        A, B = iso[a], iso[b]; g = B[(B[:, 0] >= A[0, 0]) & (B[:, 0] <= A[-1, 0])]
        if len(g) >= 3:
            r = float(np.median(g[:, 1] / np.interp(g[:, 0], *A.T)))
            if r > 10 or r < .1: hit[k].append(["jump", a, b, r])
    for T, w in iso.items():
        if d["gas"] == "Water" and T < 373 and w[-1, 0] > 1.2 * buck(T): hit[k].append(["saturated", T, float(w[-1, 0] / buck(T))])
        lim = {"mmol/g": 2, "mol/kg": 2, "cm3(STP)/g": 45, "ml/g": 45, "mg/g": 56}.get(unit[k]); lo = w[w[:, 0] <= .5]
        if d["gas"] == "Nitrogen" and T >= 273 and lim and len(lo) and lo[:, 1].max() > lim: hit[k].append(["nitrogen", T, float(lo[:, 1].max()), unit[k]])
        if np.ptp(w[:, 0]) < 1e-9: hit[k].append(["flat", T, float(w[0, 0])])
json.dump(hit, open("results/record_audit.json", "w"), indent=1)
for k, x in hit.items(): print(k, x[:4], "...", len(x))
print(len(hit), "sets")
