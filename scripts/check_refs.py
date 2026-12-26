"""Print the Crossref record of every DOI in paper/refs.txt (no personal data sent). python -X utf8 -I scripts/check_refs.py"""
import concurrent.futures as cf, json, re, sys, time, urllib.parse, urllib.request
def get(d):
    for k in range(4):
        try:
            r = urllib.request.Request("https://api.crossref.org/works/" + urllib.parse.quote(d, safe=""), headers={"User-Agent": "reference-check/1.0"})
            return d, json.load(urllib.request.urlopen(r, timeout=20))["message"]
        except Exception as e: err = repr(e)[:60]; time.sleep(2 + 2 * k)
    return d, err
D = [l.split()[0] for l in open("paper/refs.txt", encoding="utf-8") if l.strip()]
out = {}
with cf.ThreadPoolExecutor(2) as ex:
    for d, m in ex.map(get, D):
        if isinstance(m, str): print("FAIL", d, m); continue
        out[d] = dict(title=re.sub(r"<[^>]+>|\s+", " ", " ".join(m.get("title") or [])).strip(), authors=[(a.get("family") or a.get("name", ""), a.get("given", "")) for a in m.get("author", [])],
                      journal=(m.get("short-container-title") or m.get("container-title") or [""])[0], full=(m.get("container-title") or [""])[0], volume=m.get("volume"), issue=m.get("issue"),
                      page=m.get("page") or m.get("article-number"), year=(m.get("published-print") or m.get("issued") or {}).get("date-parts", [[None]])[0][0], type=m.get("type"))
        x = out[d]; print(d, "|", x["authors"][0][0] if x["authors"] else "-", len(x["authors"]), "|", x["year"], x["journal"], x["volume"], x["page"], "|", x["title"][:110])
json.dump(out, open("paper/refs_crossref.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
