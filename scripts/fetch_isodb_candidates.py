"""Fetch the isotherms of the candidate sets (single gas, >= 3 temperatures) from the NIST/ARPA-E ISODB API.

    python research/fetch_isodb_candidates.py INDEX.json OUT_DIR [SECONDS [SHARD N_SHARDS]]

Resumable: a file already in OUT_DIR is not fetched again; stops after SECONDS (default 55). NIST data are not licensed for
redistribution, so OUT_DIR must stay outside the repository. Sequential requests with a pause; no personal data sent.
"""
import collections, json, os, sys, time, urllib.parse, urllib.request
idx, out = sys.argv[1], sys.argv[2]
limit = float(sys.argv[3]) if len(sys.argv) > 3 else 55
os.makedirs(out, exist_ok=True)
G = collections.defaultdict(lambda: collections.defaultdict(list))
for r in json.load(open(idx, encoding="utf-8")):
    a = r.get("adsorbates") or []
    if len(a) != 1 or r.get("category") != "exp":
        continue
    try:
        T = round(float(r["temperature"]))
    except (TypeError, ValueError):
        continue
    G[(r["DOI"].lower(), r["adsorbent"]["hashkey"], a[0]["InChIKey"])][T].append(r["filename"])
names = [f for t in G.values() if len(t) >= 3 and max(t) - min(t) >= 20 and min(t) >= 250
         and max(map(len, t.values())) == 1 for fs in t.values() for f in fs]
k, m = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 1)
todo = [n for n in names[k::m] if not os.path.exists(os.path.join(out, n + ".json"))]
print("isotherms in candidate sets", len(names), "still to fetch", len(todo), flush=True)
t0, ok, bad = time.time(), 0, []
for n in todo:
    if time.time() - t0 > limit:
        break
    try:
        q = urllib.request.Request("https://adsorption.nist.gov/isodb/api/isotherm/" + urllib.parse.quote(n) + ".json",
                                   headers={"User-Agent": "adsorption-data-check/1.0"})
        d = json.load(urllib.request.urlopen(q, timeout=20))
        with open(os.path.join(out, n + ".json"), "w", encoding="utf-8") as f:
            json.dump(d, f)
        ok += 1
    except Exception as e:
        bad.append((n, repr(e)[:80]))
    time.sleep(0.05)
print("fetched", ok, "failed", len(bad), bad[:3], "seconds", round(time.time() - t0))
