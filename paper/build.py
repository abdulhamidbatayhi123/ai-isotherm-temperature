"""Fill src.tex from result files, write refs.bib from the Crossref records, compile, run gates. python paper/build.py"""
import glob, json, os, pathlib, re, subprocess, sys, unicodedata
import numpy as np
os.chdir(pathlib.Path(__file__).resolve().parents[1]); J = lambda p: json.load(open(p, encoding="utf-8"))
A, S, B, W, G, U = J("results/analysis.json"), J("paper/summary.json"), J("results/baselines.json"), J("results/violation_shares.json"), J("paper/subgroups.json"), J("results/duplicates.json")
Z = {k: x for f in glob.glob("results/secondary_[0-9].json") for k, x in J(f).items()}; H1, H2, H3, H4 = (A["tests"][f"H{i}"] for i in (1, 2, 3, 4)); H5 = Z["H5"]
th = lambda n: f"{n:,}".replace(",", "\\," if n >= 10000 else ""); ci = lambda x: f"{x['R']:.2f}\\;[{x['R95'][0]:.2f}, {x['R95'][1]:.2f}]"; pc = lambda x: f"{100 * (1 - x['R']):.0f}"
P = lambda n, w: Z[f"primary | {n} | {w}"]; X = lambda n, w: Z[f"{n} | rule T guaranteed / off | {w}"]; N = lambda n, w: B[f"{n} | {w}"]
pv = lambda p: "$<0.001$" if p < .001 else f"{p:.3f}"
row = lambda x: f"{x['groups']} & {ci(x)} & {x['R_median']:.2f} & {pv(x.get('p_holm', x['p']))} & {x['words'].replace('%', chr(92) + '%')}"
cut = lambda c, far: "$" + ci(Z[f"cut {c} | T | {bool(far)}"]) + "$"
def rob(w): v = [x["R"] for k, x in Z.items() if "| rule T guaranteed / off |" in k and k.endswith(w) and x["groups"] > 10]; return min(v), max(v)
def dupmax():
    m = max(abs(U[h]["R"] - A["tests"][h]["R"]) for h in ("H1", "H2", "H3", "H4")); assert m < .001; return "0.001"
def errors():
    n = {"off": "off", "pen": "penalised", "hard": "guaranteed"}; o = ""
    f = lambda c: " & ".join(f"{S['error'][w][c]['E']:.3f} & {100 * S['error'][w][c]['over']:.0f}\\,\\%" for w in ("far", "near"))
    for a in n:
        for b in n: o += f"{n[a]} & {n[b]} & {f(a + '-' + b)}\\\\\n"
    return o + f"\\midrule\n\\multicolumn{{2}}{{l}}{{Two-site Sips formula}} & {f('classical')}\\\\\n"
D = J("results/added.json"); Y = J("results/cycle_heat.json"); YM = Y["all cs1.0 tol0.2"]; ych = lambda k, d="off-hard minus off-off": (lambda x: f"{-100 * x[0]:.0f} points ({-100 * x[2]:.0f} to {-100 * x[1]:.0f})")(Y[k][d]); K = lambda n, w: D[f"{n} | {w}"]; RE = J("results/record_errors.json")["sets"]; RB = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"][len({x["key"] for x in RE} & set(J("results/rule_breaking_sets.json")))]
ci3 = lambda x: f"{x['R']:.3f}\\;[{x['R95'][0]:.3f}, {x['R95'][1]:.3f}]"
def synmax():
    m = max(abs(K(f"synonyms merged {n}", w)["R"] - A["tests"][h]["R"]) for h, n, w in (("H1", "T / off", "far"), ("H2", "T / off", "near"), ("H3", "pen / T", "far"), ("H4", "P / off", "far"))); return f"{np.ceil(100 * m) / 100:.2f}"
def itmax():
    m = max(abs(K(f"{c} both / same at base", w)["R"] - 1) for c in ("it50", "it200", "it400") for w in ("far", "near")); assert m < .01; return "1"
def setrange():
    v = [K(f"{c} T / off", w)["R"] for c in ("k2", "k8", "no_offset", "random_sign") for w in ("far", "near")]; return f"{100 * (1 - max(v)):.0f} to {100 * (1 - min(v)):.0f}"
def addgain():   # both rules / temperature rule under the ten other settings: only where the interval lies below 1
    v = [x["R"] for c in ("k2", "k8", "l2_1e5", "l2_1e3", "l2_1e2", "it50", "it200", "it400", "no_offset", "random_sign") for w in ("far", "near") for x in [K(f"{c} both / T", w)] if x["R95"][1] < 1]; return f"{100 * (1 - max(v)):.0f} to {100 * (1 - min(v)):.0f}"
def records():
    m = {"NIST-MATDB-416c6a5472c887712eda9008c47df1d5": "Graphite oxide Cu-BTC: ", "NIST-MATDB-ca1e1d6eb427abb04a6e3ed19af8f5d8": "Graphite oxide/urea Cu-BTC 2: "}
    n = {"N-Butane": "Butane", "Carbon Dioxide": "Carbon dioxide", "P-Xylene": "p-Xylene"}
    return "".join(f"{n.get(k[2], k[2])} & \\url{{{k[0]}}} & {m.get(k[1], '')}{x['reason'][0].upper() + x['reason'][1:].replace(' %', '%').replace('%', chr(92) + ',' + chr(92) + '%')}\\\\\n" for x in sorted(RE, key=lambda x: x["key"]) for k in [x["key"].split("|")])
SPLIT = J("paper/split.json")["share_broken"]
src = open("paper/src.tex", encoding="utf-8").read(); used = []
def sub(m):
    e = m[1]; f = re.match(r"(.*):(\.\df)$", e); v = eval(f[1] if f else e); used.append(e); return format(v, f[2]) if f else str(v)
tex = re.sub(r"<<(.+?)>>", sub, src); assert "<<" not in tex

KEY = {"langmuir": "10.1021/ja02242a004", "sips": "10.1063/1.1746922", "nuhnen": "10.1039/D0DT01784A", "siderius": "10.1021/acs.jpcb.2c04583", "blankenship": "10.1021/acs.langmuir.5c01081", "moubarak": "10.1021/acs.iecr.3c01358",
       "pavsekcace": "10.1016/j.compchemeng.2026.109678", "raissi": "10.1016/j.jcp.2018.10.045", "karniadakis": "10.1038/s42254-021-00314-5", "daniels": "10.1109/TNN.2010.2044803", "park": "10.1021/acs.chemmater.7b04287", "myers": "10.1021/la026399h",
       "suh": "10.1021/cr200274s", "dong": "10.1021/acs.jpcb.5c05384", "toth": "10.1016/0001-8686(94)00226-3", "aicc": "10.1093/biomet/76.2.297", "hanna": "10.1039/d4sc05115g", "rittigmitsos": "10.1039/d4sc04554h", "han": "10.1021/acs.iecr.5b01305", "schneemann": "10.1039/C4CS00101J", "marquardt": "10.1137/0111030", "sumida": "10.1021/cr2003272", "cao": "10.1016/j.cej.2023.146553", "yu": "10.1021/acs.jpcc.1c05266", "lakens": "10.1177/2515245918770963", "nosek": "10.1073/pnas.1708274114",
       "lin": "10.1038/s41524-025-01819-8", "mayer": "10.1021/acs.iecr.4c01395", "farmahini": "10.1021/acs.chemrev.0c01266", "nooraiepour": "10.1021/acsomega.6c08678", "rittig": "10.1039/d3dd00103b", "lu": "10.1137/21m1397908", "mason": "10.1039/c1ee01720a", "hanikel": "10.1038/s41565-020-0673-x",
       "sun": "10.1039/c8sc05340e", "moosavi": "10.1038/s41563-022-01374-3", "exa": "10.1021/acs.langmuir.5b02390", "exb": "10.1039/c3sc52348a", "exc": "10.1021/la4004998", "exd": "10.1007/s10450-020-00206-7"}
TODO_OK = "--draft" in sys.argv
ABB = {"The Journal of Chemical Physics": "J. Chem. Phys.", "Computers &amp; Chemical Engineering": "Comput. Chem. Eng.", "Journal of Computational Physics": "J. Comput. Phys.", "Nat Rev Phys": "Nat. Rev. Phys.", "Journal of the Society for Industrial and Applied Mathematics": "J. Soc. Ind. Appl. Math.",
       "Advances in Methods and Practices in Psychological Science": "Adv. Methods Pract. Psychol. Sci.", "npj Comput Mater": "npj Comput. Mater.", "Advances in Colloid and Interface Science": "Adv. Colloid Interface Sci.", "Chemical Engineering Journal": "Chem. Eng. J."}
C = {k.lower(): x for k, x in J("paper/refs_crossref.json").items()}; bib = ""; ini = lambda b: re.sub(r"\.(?=[A-Z])", ". ", b).replace("Jeffrey. R.", "Jeffrey R.")
fix = lambda t: re.sub(r"\b([A-Z]*[a-z]*[A-Z][A-Za-z]*(?:-[A-Z]+)?)\b", r"{\1}", t).replace("&amp;", "&").replace("&", "\\&").replace("CO2", "CO$_2$").replace("N2 ", "N$_2$ ")
for k, d in KEY.items():
    x = C[d.lower()]; t = x["title"] if not x["title"].isupper() else x["title"].capitalize(); t = re.sub(r"\s+", " ", t).rstrip("."); t = re.sub(r"\b(CO|CH) +(\d)\b", r"\1\2", t)
    bib += "@article{%s,\n author={%s},\n title={{%s}},\n journal={%s},\n volume={%s},\n pages={%s},\n year={%s},\n doi={%s}\n}\n" % (k, " and ".join(f"{a.title() if a.isupper() else a}, {ini(b.title() if b.isupper() and len(b) > 5 else b.replace("Meng-en", "Meng-En"))}" if b else "{" + a + "}" for a, b in x["authors"]), fix(t).replace("{", "").replace("}", "").replace("CH4", "CH$_4$"), ABB.get(x["journal"], x["journal"]), x["volume"], {"mason": "3030--3040"}.get(k, (x["page"] or "").replace("-", "--")), {"pavsekcace": "2026b"}.get(k, x["year"]), d)
bib += """@misc{pavsekhard, author={Pav{\\v s}ek, Jan and Rittig, Jan G. and Mitsos, Alexander}, title={{A systematic comparison of hard- and soft-constrained physics-informed molecular machine learning with the Clapeyron equation}}, year={2026a}, note={{arXiv}:2609.36947 [preprint]}, url={https://arxiv.org/abs/2609.36947}}
@misc{kokonda, author={Kokonda, Satya and Mukherjee, Krishnendu and Colon, Yamil}, title={{AIB-21: Adsorption Isotherm Benchmark [dataset]}}, year={2026}, howpublished={Zenodo}, doi={10.5281/zenodo.21894623}}
@misc{code, author={Batayhi, Abdulhamid}, title={{Code, frozen protocol and results for: Do physical rules help a neural network predict adsorption isotherms at unmeasured temperatures? [software]}}, year={2026}, howpublished={Zenodo, version 1.0.0}, doi={10.5281/zenodo.25673531}}
@misc{isodb, author={Siderius, Daniel}, title={{NIST/ARPA-E Database of Novel and Emerging Adsorbent Materials [dataset]}}, year={2020}, howpublished={National Institute of Standards and Technology, version 1.0.4}, doi={10.18434/T43882}}
"""
def ascii_tex(t):   # plain ASCII with LaTeX accents: BibTeX cuts multi-byte letters when it makes initials
    acc = {"\u0300": "`", "\u0301": "'", "\u0302": "^", "\u0303": "~", "\u0308": '"', "\u030c": "v ", "\u0327": "c "}; o = ""
    for c in t.replace("\u2013", "--").replace("\u2019", "'"):
        d = unicodedata.normalize("NFD", c); o += c if ord(c) < 128 else "{" + chr(92) + acc[d[1]] + d[0] + "}"
    return o
bib = ascii_tex(bib); assert bib.isascii()
open("paper/refs.bib", "w", encoding="utf-8").write(bib); open("paper/main.tex", "w", encoding="utf-8").write(tex)
# gates
cited = {k for g in re.findall(r"\\cite[pt](?:\[[^\]]*\])*\{([^}]+)\}", tex) for k in g.split(",")}; have = set(re.findall(r"@\w+\{(\w+),", bib)); assert cited == have, (cited - have, have - cited)
abs_ = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S)[1]; nw = len(re.sub(r"\\,|\\", "", abs_).split()); body = re.sub(r"\\begin\{(table|figure|equation|tabular)\*?\}.*?\\end\{\1\}", "", tex.split("\\section{Introduction}")[1].split("\\section*{CRediT")[0], flags=re.S)
lab, ref = set(re.findall(r"\\label\{([^}]+)\}", tex)), set(re.findall(r"\\ref\{([^}]+)\}", tex)); print("unreferenced labels", lab - ref, "| missing", ref - lab)
print("abstract words", nw, "| body words", len(body.split()), "| numbers bound", len(used), "| references", len(have), "| em dashes", tex.count("---"), "| TODO", tex.count("TODO"))
bad = [w for w in ("delve", "pivotal", "seamless", "robust", "novel", "worth noting", " we ", " our ", "the first ") if w in re.sub(r"\\\w+\{[^}]*\}", "", body.lower())]; print("words to look at", bad)
print("long sentences", [s.strip()[:90] for s in re.split(r"(?<=[.?!])\s", re.sub(r"\\cite\w\{[^}]*\}", "", body)) if len(s.split()) > 36]); assert nw <= 250, "abstract too long"; assert TODO_OK or "TODO" not in tex, "placeholder left: use --draft"
r = subprocess.run([os.environ.get("TECTONIC", "tectonic"), "--keep-logs", "main.tex"], cwd="paper", capture_output=True, text=True, encoding="utf-8", errors="replace"); print("\n".join(l for l in r.stderr.splitlines() if "error" in l.lower() or "undefined" in l.lower() or "Overfull" in l)[:3000]); sys.exit(r.returncode)
