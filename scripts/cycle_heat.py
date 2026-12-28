"""Added after the results: heat per mole of gas released in an ideal temperature swing cycle at constant pressure.
This definition was written before any value of it was computed for any model.

  h = cs * (T_hot - T_cold) / dn + Q        (kJ per mol of released gas)

T_hot, T_cold  the hidden temperature and the nearest measured one, in the order that makes T_hot the hotter
dn             uptake at T_cold minus uptake at T_hot at the highest usable pressure ("swing" of process.py), in mol per kg
Q              isosteric heat ("Q" of process.py), measured: straight line through all isotherms; model: at the hidden temperature
cs             specific heat of the solid, 1 kJ/(kg K); 0.6 and 1.4 are the variants (0.4, the lowest value of doi 10.1038/s41563-022-01374-3, was added after the first run)
No heat recovery, no void gas, no heat capacity of the adsorbed gas: this is a yardstick for the isotherm model, not a process design.

Tasks   unit of uptake per mass (screen: per_mass); measured swing > 2 % of the largest training uptake; measured heat 5 to 200 kJ/mol;
        the same two filters as for the swing and the heat in process.py.
Score   main: a model misses if |h_model / h_measured - 1| > 0.2, or if its swing is not positive, or if it gives no heat.
        also: the same with 0.1 and 0.5, near and far tasks apart, and the three values of cs.
Compared: guaranteed temperature rule against no rule (main), both rules and the two-site Sips formula (context).
python scripts/cycle_heat.py -> results/cycle_heat.json"""
import glob, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path[:0] = [str(R / "src"), str(R / "scripts")]; os.chdir(R)
import numpy as np, study, verdict as v

Z = {tuple(r["id"]): r for f in sorted(glob.glob("results/process_*.jsonl")) for r in map(json.loads, open(f, encoding="utf-8"))}; assert len(Z) == 676
meta = {(s["doi"], s["material"], s["gas"]): s for s in json.load(open("results/screen_all.json", encoding="utf-8"))["sets"]}
# uptake in the unit of the set -> mol/kg; wt% and mass units need the molar mass and are left out
TO = {"mmol/g": 1.0, "mmol/kg": 1e-3, "cm3(STP)/g": 1 / 22.414}
T = []
for d in study.load("data_raw/all", "results/screen_all.json"):
    s = next(m for k, m in meta.items() if "|".join(k) == d["key"])
    for t, hid in study.tasks(d["iso"]):
        r = Z[(d["key"], t)]; tr = [x for x in d["iso"] if x != hid]; near = min(tr, key=lambda x: abs(1 / x - 1 / hid))
        if s["unit"] not in TO or r["swing"] is None or r["swing"] <= .02 or r["Q"] is None or not 5 < r["Q"] < 200: continue
        step = abs(1 / hid - 1 / near) / (1 / min(tr) - 1 / max(tr))
        T.append(dict(r=r, id=(d["key"], t), group=r["group"], far=step >= 1, dT=abs(hid - near), qm=TO[s["unit"]] * max(d["iso"][x][:, 1].max() for x in tr)))

def heat(x, m, cs):
    z = x["r"] if m is None else x["r"]["r"][m]; dn = z["swing"] * x["qm"]
    return np.inf if dn <= 0 or z.get("Q") is None else cs * x["dT"] / dn + z["Q"]
miss = lambda x, m, cs, tol: float(not abs(heat(x, m, cs) / heat(x, None, cs) - 1) <= tol)
def share(S, f): d = v.groups([(x["group"], *x["id"], f(x)) for x in S]); return [float(d.mean()), *map(float, v.interval(d, .95))]
M = ("off-off", "off-pen", "off-hard", "hard-hard", "classical"); O = dict(tasks=len(T), groups=len({x["group"] for x in T}), far=sum(x["far"] for x in T))
h = [heat(x, None, 1.0) for x in T]; O["measured median"] = float(np.median(h)); O["sensible share median"] = float(np.median([1 - x["r"]["Q"] / y for x, y in zip(T, h)]))
for name, S in (("all", T), ("far", [x for x in T if x["far"]]), ("near", [x for x in T if not x["far"]])):
    for cs in (1.0, .6, 1.4, .4):
        for tol in (.2, .1, .5):
            if name != "all" and (cs, tol) != (1.0, .2): continue
            O[f"{name} cs{cs} tol{tol}"] = dict(tasks=len(S), groups=len({x["group"] for x in S}), share={m: share(S, lambda x: miss(x, m, cs, tol))[0] for m in M},
                **{f"{a} minus {b}": share(S, lambda x: miss(x, a, cs, tol) - miss(x, b, cs, tol)) for a, b in (("off-hard", "off-off"), ("hard-hard", "off-off"), ("off-hard", "off-pen"), ("off-hard", "classical"), ("hard-hard", "classical"), ("off-off", "classical"))})
json.dump(O, open("results/cycle_heat.json", "w"), indent=1)
for k, x in O.items(): print(k, json.dumps(x) if not isinstance(x, dict) else "\n   " + "\n   ".join(f"{a}: " + (", ".join(f"{m} {y:.3f}" for m, y in b.items()) if isinstance(b, dict) else str(np.round(b, 3).tolist() if isinstance(b, list) else b)) for a, b in x.items()))
