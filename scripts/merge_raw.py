"""Combine the category-exp files and the checked extra files into data_raw/all. python -I scripts/merge_raw.py"""
import glob, json, os, shutil
ex = set(json.load(open("results/extra_excluded.json", encoding="utf-8"))["excluded"]); os.makedirs("data_raw/all", exist_ok=True); n = [0, 0]
for i, d in enumerate(("iso", "extra")):
    for f in glob.glob(f"data_raw/{d}/*.json"):
        if i == 0 or json.load(open(f, encoding="utf-8"))["DOI"].lower() not in ex:
            shutil.copy(f, "data_raw/all"); n[i] += 1
print("exp files", n[0], "extra files", n[1])
