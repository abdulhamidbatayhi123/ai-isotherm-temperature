"""Apply docs/SCREENING_RULES.md to fetched ISODB files: python -I scripts/screen.py RAW_DIR OUT.json [N_EXPECTED]"""
import collections, glob, json, os, re, sys
raw, out = sys.argv[1:3]
MASS = {"mmol/g", "mol/kg", "mmol/kg", "mg/g", "g/g", "wt%", "cm3(STP)/g", "ml/g"}
sets, units, name = collections.defaultdict(dict), collections.defaultdict(set), {}
liquid = set()
files = glob.glob(os.path.join(raw, "*.json"))
for f in files:
    d = json.load(open(f, encoding="utf-8"))
    k = (d["DOI"].lower(), d["adsorbent"]["hashkey"], d["adsorbates"][0]["InChIKey"])
    if d.get("compositionType") == "concentration":
        liquid.add(k)
    name[k] = (d["adsorbent"].get("name"), d["adsorbates"][0].get("name"))
    units[k].add((d["adsorptionUnits"], d["pressureUnits"]))
    pts = {(p["pressure"], p["species_data"][0]["adsorption"]) for p in d["isotherm_data"]
           if (p["pressure"] or 0) > 0 and (p["species_data"][0]["adsorption"] or 0) > 0}
    sets[k][round(float(d["temperature"]))] = sorted(pts)
flow, kept = collections.Counter(), []
def inside(T, S):
    lo = min(S[t][0][0] for t in S if t != T); hi = max(S[t][-1][0] for t in S if t != T)
    return sum(lo <= p <= hi for p, _ in S[T])
for k, S in sorted(sets.items()):
    ok = lambda s: len(s) >= 3 and max(s) - min(s) >= 20
    flow["0 fetched sets"] += 1
    if not ok(S): flow["x incomplete (not all files fetched)"] += 1; continue
    if k in liquid: flow["x rule 1b not marked as gas phase"] += 1; continue
    if re.match(r"R-[45]\d\d", name[k][1] or ""): flow["x rule 6 refrigerant blend"] += 1; continue
    if len(units[k]) > 1: flow["x rule 2 mixed units"] += 1; continue
    S = {t: p for t, p in S.items() if len(p) >= 8}
    if not ok(S): flow["x rules 3-4 too few points or temperatures"] += 1; continue
    if min(inside(max(S), S), inside(min(S), S)) < 5: flow["x rule 5 no pressure overlap"] += 1; continue
    flow["kept"] += 1
    u = next(iter(units[k]))
    kept.append(dict(doi=k[0], material=k[1], material_name=name[k][0], gas=name[k][1], unit=u[0], per_mass=u[0] in MASS,
                     temperatures=sorted(S), points={t: len(S[t]) for t in sorted(S)}))
g = collections.defaultdict(set)
for s in kept: g[s["gas"]].add(s["material"])
par = {}
def root(x):
    par.setdefault(x, x)
    while par[x] != x: x = par[x]
    return x
for s in kept: par[root(("d", s["doi"]))] = root(("m", s["material"]))
ids = {r: i for i, r in enumerate(sorted({root(("m", s["material"])) for s in kept}))}
for s in kept: s["group"] = ids[root(("m", s["material"]))]
res = dict(groups=len(ids), files=len(files), flow=dict(flow), materials=len({s["material"] for s in kept}), papers=len({s["doi"] for s in kept}),
           materials_4T=len({s["material"] for s in kept if len(s["temperatures"]) >= 4}),
           materials_by_gas=dict(sorted(((a, len(v)) for a, v in g.items()), key=lambda x: -x[1])), sets=kept)
json.dump(res, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print({k: v for k, v in res.items() if k != "sets"})
