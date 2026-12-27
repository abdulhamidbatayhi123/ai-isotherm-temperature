"""Added after the results: the sets judged faulty in the database, with reasons, and two files that had no script before.
Input: results/record_audit.json (automatic) plus three sets found by reading the curves. A copied curve is charged to the set it does not
fit; the set it was copied from stays. python scripts/record_errors.py -> results/record_errors.json; it also recomputes
results/rule_breaking_sets.json, results/violation_shares.json and the raw-data hash, and stops if they differ from the stored values."""
import collections, glob, hashlib, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(R / "src")); os.chdir(R)
import numpy as np, study, verdict as v
E = [("10.1007/s10450-019-00162-x|NIST-MATDB-31605b288bc8e7bd41b9097396702439|Carbon Dioxide", "copied", "263 K curve is the nitrogen curve of the same solid"),
     ("10.1007/s10450-016-9821-x|NIST-MATDB-ed378ba79d73d835787346e39b9002d6|Methane", "copied", "313 and 333 K curves are carbon dioxide on another solid"),
     ("10.1016/j.micromeso.2014.03.022|NIST-MATDB-1ce14eb3e9cae7c5664342ced717c6d0|N-Butane", "copied", "273 K curve is the propane curve"),
     ("10.1021/je400517c|NIST-MATDB-3bbd678da7e3b737c4373ac0e2a4e18b|Water", "copied", "393 and 413 K curves are identical"),
     ("10.1016/j.cej.2012.04.071|NIST-MATDB-e23e0f3921a269533d74caae8c5a12bf|Carbon Dioxide", "jump", "288 K curve more than 100 times the 303 K curve"),
     ("10.1016/j.cej.2012.04.071|NIST-MATDB-e23e0f3921a269533d74caae8c5a12bf|Carbon monoxide", "jump", "288 K curve more than 100 times the 303 K curve"),
     ("10.1016/j.cej.2012.04.071|NIST-MATDB-e23e0f3921a269533d74caae8c5a12bf|Methane", "jump", "288 K curve more than 100 times the 303 K curve"),
     ("10.1021/ic9002115|NIST-MATDB-8b172de5717b1e1b857c475da2a14a80|P-Xylene", "jump", "393 K curve about 60 times the 388 K curve"),
     ("10.1021/jp048323v|NIST-MATDB-a82b9efbfe9fa7e7e7280ef2f624e8ba|Water", "jump", "303 K curve on a scale of 0 to 1, the others up to 1000"),
     ("10.1021/acs.jpcc.7b04405|NIST-MATDB-d8a7a0be0ece93c3c4f34ded58c6ff4b|Water", "flat", "total pressure stored in place of the partial pressure"),
     ("10.1021/am5028346|NIST-MATDB-b2dc02871a66ac38e4b195796cf3e00b|Nitrogen", "nitrogen", "uptake possible only near 77 K"),
     ("10.1039/c2jm15860d|NIST-MATDB-c13650734eb64829309037d71e280fc3|Nitrogen", "nitrogen", "uptake possible only near 77 K"),
     ("10.1038/nchem.1003|NIST-MATDB-3af2b8d03277489c91ea92ac602cc2ae|Water", "saturated", "pressures above saturation; order of temperatures probably reversed"),
     ("10.1007/s10450-018-9943-4|NIST-MATDB-bff87d06dcce85c062ef399d9ff45d4c|Carbon Dioxide", "read", "273 K curve on another scale (109 mmol/g at 0.035 bar)"),
     ("10.1021/am404952z|NIST-MATDB-416c6a5472c887712eda9008c47df1d5|Carbon Dioxide", "read", "277 and 298 K curves agree within 1 %"),
     ("10.1021/am404952z|NIST-MATDB-ca1e1d6eb427abb04a6e3ed19af8f5d8|Carbon Dioxide", "read", "277 and 298 K curves agree within 1 %")]
A = json.load(open("results/record_audit.json")); D = {d["key"]: d for d in study.load("data_raw/all", "results/screen_all.json")}
for k, why, _ in E: assert k in D and (why == "read" or why in {x[0] for x in A[k]}), k
at = lambda k, a, b, q=.5: float(np.median(np.abs(np.interp(D[k]["iso"][b][:, 0], *D[k]["iso"][a].T) - D[k]["iso"][b][:, 1])) / D[k]["iso"][a][:, 1].max())
assert D[E[13][0]]["iso"][273][-1, 1] > 100 and all(at(E[i][0], 277, 298) < .01 for i in (14, 15))
flagged = [k for k in A if k not in {e[0] for e in E}]; json.dump(dict(sets=[dict(key=k, check=c, reason=r) for k, c, r in E], flagged_but_kept=flagged), open("results/record_errors.json", "w"), indent=1); print(len(E), "faulty; flagged but kept:", *flagged, sep="\n ")
# rule-breaking sets: neighbouring temperatures, points of the hotter curve inside the pressure range of the colder one; a point breaks
# the rule if it lies above 1.02 times the colder curve plus 1 % of that curve's maximum; a set is listed above 10 % of such points
b = []
for d in study.load("data_raw/all", "results/screen_all.json"):
    x = d["iso"]; T = sorted(x); r = []
    for a, c in zip(T, T[1:]):
        m = (x[c][:, 0] >= x[a][0, 0]) & (x[c][:, 0] <= x[a][-1, 0]); r += list(x[c][m, 1] > np.interp(x[c][m, 0], x[a][:, 0], x[a][:, 1]) * 1.02 + .01 * x[a][:, 1].max())
    if r and np.mean(r) > .1: b.append(d["key"])
stored = json.load(open("results/rule_breaking_sets.json", encoding="utf-8")); assert b == stored; print("rule-breaking sets reproduced:", len(b), "| faulty among them", len(set(b) & {e[0] for e in E}))
L = [json.loads(l) for f in sorted(glob.glob("results/violations_*.jsonl")) for l in open(f, encoding="utf-8")]; S = json.load(open("results/violation_shares.json"))
for c in S:
    for r in "PT": x = float(v.groups([(l["group"], *l["id"], float(l["r"][c][r] > .01)) for l in L]).mean()); assert abs(x - S[c][r]) < 1e-12, (c, r, x)
print("violation shares reproduced")
fs = sorted(glob.glob("data_raw/all/*.json")); h = hashlib.sha256("".join(hashlib.sha256(open(f, "rb").read()).hexdigest() for f in fs).encode()).hexdigest(); print("raw-data hash matches the frozen one:", h == json.load(open("FREEZE.json"))["raw_data_sha256"], len(fs))
