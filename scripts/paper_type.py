"""Titles and abstracts of the uncategorised papers from Crossref, with a first keyword label. The label is a guess, to be checked.
python -I scripts/paper_type.py SHARD N   (resumable, no personal data sent)"""
import html, json, os, re, sys, time, urllib.parse, urllib.request
k, n = int(sys.argv[1]), int(sys.argv[2]); out = f"results/paper_type_{k}.jsonl"
P = json.load(open("results/extra_selection.json", encoding="utf-8"))["papers"][k::n]
done = {json.loads(l)["doi"] for l in open(out, encoding="utf-8")} if os.path.exists(out) else set()
SIM = r"simulat|monte carlo|gcmc|molecular dynamics|ab initio|\bdft\b|force field|in silico|computational"
EXP = r"synthes|prepar|measur|experiment|volumetric|gravimetric|characteri[sz]|breakthrough|equilibri|activated carbon"
with open(out, "a", encoding="utf-8") as f:
    for d in P:
        if d in done: continue
        try:
            r = urllib.request.Request("https://api.crossref.org/works/" + urllib.parse.quote(d, safe=""), headers={"User-Agent": "adsorption-data-check/1.0"})
            m = json.load(urllib.request.urlopen(r, timeout=20))["message"]
            t = " ".join(m.get("title") or []); a = html.unescape(re.sub(r"<[^>]+>", " ", m.get("abstract", ""))); x = (t + " " + a).lower()
            s, e = bool(re.search(SIM, x)), bool(re.search(EXP, x))
            f.write(json.dumps(dict(doi=d, title=t, journal=(m.get("container-title") or [""])[0], abstract=a[:1500], label="both" if s and e else "sim?" if s else "exp?" if e else "unclear"), ensure_ascii=False) + "\n")
        except Exception as ex: print(d, repr(ex)[:80])
        time.sleep(1.0)
