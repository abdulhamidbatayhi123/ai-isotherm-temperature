"""python -I scripts/fetch_list.py LIST.json OUT_DIR SHARD N: fetch the ISODB files named in LIST["files"]; resumable."""
import json, os, sys, time, urllib.parse, urllib.request
names, out, k, n = json.load(open(sys.argv[1], encoding="utf-8"))["files"], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
os.makedirs(out, exist_ok=True)
for f in names[k::n]:
    p = os.path.join(out, f + ".json")
    if os.path.exists(p): continue
    for _ in range(3):
        try:
            r = urllib.request.Request("https://adsorption.nist.gov/isodb/api/isotherm/" + urllib.parse.quote(f) + ".json", headers={"User-Agent": "adsorption-data-check/1.0"})
            d = json.load(urllib.request.urlopen(r, timeout=20)); open(p, "w", encoding="utf-8").write(json.dumps(d)); break
        except Exception as e: print(f, repr(e)[:80]); time.sleep(1)
