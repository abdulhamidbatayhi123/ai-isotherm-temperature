"""All data figures of the paper, from result files only. python paper/figs.py"""
import collections, glob, json, os, pathlib, sys
R = pathlib.Path(__file__).resolve().parents[1]; os.chdir(R); sys.path[:0] = [str(R / "src"), str(R / "scripts")]
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
import study, net, verdict as v
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.linewidth": .7, "legend.frameon": False, "savefig.dpi": 200})
FREE, PEN, HARD, CLA, GREY = "#D55E00", "#E69F00", "#0072B2", "#000000", "#8A8A8A"
L = lambda g: [json.loads(l) for f in sorted(glob.glob(g)) for l in open(f, encoding="utf-8")]
A = json.load(open("results/analysis.json"))["tests"]; S = {k: x for f in glob.glob("results/secondary_*.json") for k, x in json.load(open(f)).items()}
M, V = L("results/confirmatory_main_*.jsonl"), {tuple(r["id"]): r for r in L("results/violations_*.jsonl")}
D = {d["key"]: d for d in study.load("data_raw/all", "results/screen_all.json")}
def save(f, n):
    f.savefig(f"paper/figures/{n}.pdf", bbox_inches="tight"); f.savefig(f"paper/figures/{n}.png", bbox_inches="tight"); plt.close(f)
def tag(ax, s, x=-.14): ax.text(x, 1.04, s, transform=ax.transAxes, fontweight="bold", fontsize=10)

# data
f, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw=dict(wspace=.42, width_ratios=[1.25, 1, 1]))
c = collections.Counter(d["gas"] for d in D.values()); top = c.most_common(8); name = {"Carbon Dioxide": "CO$_2$", "Methane": "Methane", "N-propane": "Propane", "Carbon monoxide": "CO"}
lab = [name.get(a, a) for a, _ in top] + [f"{len(c) - 8} others"]; val = [n for _, n in top] + [sum(c.values()) - sum(n for _, n in top)]
ax[0].barh(lab[::-1], val[::-1], color=HARD); ax[0].set_xlabel("Data sets"); [ax[0].text(n + 1.5, i, str(n), va="center", fontsize=7) for i, n in enumerate(val[::-1])]; ax[0].set_xlim(0, max(val) * 1.15)
nT = collections.Counter(min(len(d["iso"]), 7) for d in D.values()); k = sorted(nT); ax[1].bar([str(i) if i < 7 else "7+" for i in k], [nT[i] for i in k], color=HARD); ax[1].set_xlabel("Measured temperatures"); ax[1].set_ylabel("Data sets")
st = {t: np.array([r["step"] for r in M if r["id"][1] == t]) for t in ("low", "high")}; ax[2].hist([st["low"], st["high"]], bins=np.logspace(np.log10(.02), np.log10(5), 22), color=[HARD, PEN], stacked=True, label=["coldest hidden", "hottest hidden"]); ax[2].legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0, .92), handlelength=1); ax[2].set_xscale("log"); ax[2].axvline(1, color="k", lw=.8, ls="--"); ax[2].set_xlabel("Step length"); ax[2].set_ylabel("Tasks")
y = ax[2].get_ylim()[1]; ax[2].text(.85, y * .97, "near", ha="right", fontsize=7.5); ax[2].text(1.2, y * .97, "far", fontsize=7.5); [tag(a, s, x) for a, s, x in zip(ax, "abc", (-.35, -.2, -.24))]; save(f, "fig_data")

# examples: the median-gain task among those where the free model breaks the rule, and among those where it does not
G = lambda r: np.log10(r["r"]["off-hard"]["E"] / r["r"]["off-off"]["E"]); rows = {tuple(r["id"]): r for r in M}
def pick(cond, at):
    q = sorted((k for k in rows if cond(k)), key=lambda k: G(rows[k])); return q[int(at * len(q))]   # sorted from the largest gain
brk = lambda k: V[k]["r"]["off-off"]["T"] > .01
ex = [pick(lambda k: not brk(k), .5), pick(brk, .5), pick(lambda k: brk(k) and rows[k]["step"] >= 1, .5)]
unit = {(s["doi"], s["material"], s["gas"]): s["unit"] for s in json.load(open("results/screen_all.json", encoding="utf-8"))["sets"]}
import re
chem = lambda x: re.sub(r"(?<=[A-Za-z)])(\d+)", r"$_{\1}$", x) if re.match(r"^[A-Z][a-z]?\d?\(", x) else x
names = {(s["doi"], s["material"]): s["material_name"] for s in json.load(open("results/screen_all.json", encoding="utf-8"))["sets"]}
f, ax = plt.subplots(1, 3, figsize=(7.4, 2.9), gridspec_kw=dict(wspace=.38)); info = []
for a, k in zip(ax, ex):
    iso = D[k[0]]["iso"]; T = max(iso) if k[1] == "high" else min(iso); x, q, col, xt, qt = study.problem(iso, T); qm = max(p[1] for t, w in iso.items() if t != T for p in w)
    P, _ = net.fit_cells(*x, q, study.CELLS, width=4, lam=1.0, l2=1e-4, iters=100, colloc=col); tr = [t for t in sorted(iso) if t != T]
    pr = np.exp(np.linspace(np.log(min(iso[t][0, 0] for t in tr)), np.log(max(iso[t][-1, 0] for t in tr)), 150)); sc = [np.array([w[0] for t in tr for w in iso[t]]), np.array([t for t in tr for _ in iso[t]], float)]
    lp = np.log(sc[0]); s = (np.log(pr) - lp.mean()) / max(lp.std(), .5); b = np.full(150, (1 / T - (1 / sc[1]).mean()) / (1 / sc[1]).std())
    for t, col_, m in zip(tr, plt.cm.Greys(np.linspace(.35, .7, len(tr))), "s^Dv<>ph*" * 3): a.plot(*iso[t].T, m, ms=3, mfc="none", mew=.7, color=col_, label=f"{t} K, training")
    a.plot(*iso[T].T, "o", ms=4, color="k", label=f"{T} K, held out")
    for c_, col_, ls, n in (("off-off", FREE, "--", "no rule"), ("off-hard", HARD, "-", "temperature rule guaranteed")): i = study.CELLS.index(tuple(c_.split("-"))); a.plot(pr, np.median(study.predict(net.cell_params(P, i), (s, b), *c_.split("-")), 0) * qm, ls, color=col_, lw=1.5, label=n)
    doi, mat, gas = k[0].split("|"); info.append((names[doi, mat], gas, doi, k[1], T, {z: round(rows[k]["r"][z]["E"], 3) for z in ("off-off", "off-hard")}, round(rows[k]["step"], 2)))
    a.set_xlabel("Pressure (bar)"); a.set_ylabel(f"Uptake ({unit[doi, mat, gas]})"); a.set_ylim(top=a.get_ylim()[1] * 1.45); a.legend(fontsize=6, loc="upper left", handlelength=1.6); a.set_title(f"{chem(names[doi, mat])}, {name.get(gas, gas)}", fontsize=8)
[tag(a, s, -.2) for a, s in zip(ax, "abc")]; save(f, "fig_examples"); json.dump(info, open("paper/examples.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)

def forest(ax, rows, xl=(.55, 1.45)):
    ax.axvspan(.8, 1.25, color="#EEEEEE", zorder=0); ax.axvline(1, color="k", lw=.7)
    for i, (lab, x, col, m) in enumerate(rows[::-1]):
        lo, hi = x["R95"]; ax.plot([max(lo, xl[0]), min(hi, xl[1])], [i, i], color=col, lw=1.4); lo < xl[0] and ax.plot(xl[0], i, "<", color=col, ms=4, clip_on=False); ax.plot(x["R"], i, m, color=col, ms=5.5); ax.plot(x["R_median"], i, "|", color=col, ms=8, mew=1.2)
        ax.text(1.02, i, f"{x['R']:.2f} [{lo:.2f}, {hi:.2f}]", transform=ax.get_yaxis_transform(), va="center", fontsize=7)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1]); ax.set_xscale("log"); ax.set_xlim(*xl); t = [.6, .7, .8, 1, 1.25]; ax.set_xticks(t); ax.set_xticklabels([str(x) for x in t]); ax.minorticks_off(); ax.set_xlabel("Error ratio $R$")
P_ = lambda n, w: S[f"primary | {n} | {w}"]
f, ax = plt.subplots(figsize=(4.6, 3.3)); rowsF = []
for n, l, col in (("rule T guaranteed / off", "temperature rule / no rule", HARD), ("rule P guaranteed / off", "pressure rule / no rule", "#009E73"), ("both / T alone", "both rules / temperature rule", GREY), ("T penalised / guaranteed", "penalised / guaranteed", PEN), ("both / classical", "both rules / classical", CLA)):
    for w, m in (("far", "o"), ("near", "s")): rowsF.append((f"{l}, {w}", P_(n, w), col, m))
forest(ax, rowsF); save(f, "fig_main")

f, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw=dict(wspace=.5, width_ratios=[1, 1.15, 1]))
W = json.load(open("results/violation_shares.json")); ax[0].bar(["none", "pena-\nlised", "guaran-\nteed"], [100 * W[c]["T"] for c in ("off-off", "off-pen", "off-hard")], color=[FREE, PEN, HARD]); ax[0].set_ylabel("Predicted curves breaking\nthe temperature rule (%)"); ax[0].tick_params(axis="x", labelsize=7); [ax[0].text(i, 100 * W[c]["T"] + .5, f"{100 * W[c]['T']:.0f}", ha="center", fontsize=7.5) for i, c in enumerate(("off-off", "off-pen", "off-hard"))]
def sub(cond, a="off-hard", b="off-off"):
    d = v.groups([(r["group"], *r["id"], np.log10(r["r"][a]["E"] / r["r"][b]["E"])) for r in M if cond(r)]); lo, hi = v.interval(d, .95); return dict(R=10 ** d.mean(), R95=[10 ** lo, 10 ** hi], n=len(d))
bars = [("breaks\nthe rule", sub(lambda r: V[tuple(r["id"])]["r"]["off-off"]["T"] > .01)), ("obeys\nthe rule", sub(lambda r: V[tuple(r["id"])]["r"]["off-off"]["T"] <= .01)), ("3 tempe-\nratures", sub(lambda r: r["n_T"] == 3 and r["step"] < 1)), ("more\nthan 3", sub(lambda r: r["n_T"] > 3 and r["step"] < 1))]
for i, (l, x) in enumerate(bars): ax[1].errorbar(i + .3 * (i > 1), x["R"], yerr=[[x["R"] - x["R95"][0]], [x["R95"][1] - x["R"]]], fmt="o", color=HARD, ms=5, capsize=2, lw=1.2)
ax[1].axhline(1, color="k", lw=.7); ax[1].set_xticks([0, 1, 2.3, 3.3]); ax[1].set_xticklabels([b[0] for b in bars], fontsize=6.6); ax[1].set_ylabel("Error ratio R,\nguaranteed / no rule"); ax[1].set_ylim(.45, 1.22); ax[1].text(.5, 1.13, "free network", ha="center", fontsize=7); ax[1].text(2.8, 1.13, "measured, near", ha="center", fontsize=7)
for c, col, ls, l in (("off-off", FREE, "--", "no rule"), ("off-pen", PEN, "-.", "penalised"), ("off-hard", HARD, "-", "guaranteed"), ("classical", CLA, ":", "classical")):
    e = np.sort([r["r"][c]["E"] for r in M]); ax[2].plot(e, 100 * (1 - np.arange(len(e)) / len(e)), ls, color=col, lw=1.3, label=l)
ax[2].set_xscale("log"); ax[2].set_xlim(.1, 1); ax[2].set_ylim(0, 32); ax[2].set_xticks([.1, .2, .5, 1]); ax[2].set_xticklabels(["0.1", "0.2", "0.5", "1"]); ax[2].minorticks_off(); ax[2].set_xlabel("Error E"); ax[2].set_ylabel("Tasks with a larger error (%)"); ax[2].legend(fontsize=6.5); [tag(a, s, -.3) for a, s in zip(ax, "abc")]; save(f, "fig_why")
json.dump({l.replace("\n", " "): x for l, x in bars}, open("paper/subgroups.json", "w"), indent=1)

f, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw=dict(wspace=.62)); vs = ["primary", "single seeds", "category exp only", "without rule-breaking sets", "CO2 only", "one group = one paper", "no pressure limit", "predict hottest", "predict coldest", "3 temperatures", "more than 3"]
nm = {"primary": "main analysis", "single seeds": "single starts, no median", "category exp only": "marked experimental only", "without rule-breaking sets": "without 18 rule-breaking sets", "CO2 only": "CO$_2$ only", "one group = one paper": "each paper one group", "no pressure limit": "all pressures", "predict hottest": "hottest held out", "predict coldest": "coldest held out", "3 temperatures": "3 temperatures", "more than 3": "more than 3"}
for a, w in zip(ax, ("far", "near")): forest(a, [((nm[k] + " " if w == "far" else "") + f"({S[f'{k} | rule T guaranteed / off | {w}']['groups']})", S[f"{k} | rule T guaranteed / off | {w}"], HARD, "o") for k in vs], (.5, 1.3)); a.set_title(w, fontsize=8.5, fontweight="bold")
save(f, "fig_robust"); print(info); print({k: (round(x["R"], 2), np.round(x["R95"], 2).tolist(), x["n"]) for k, x in bars})
B, K = json.load(open("results/baselines.json")), json.load(open("results/added.json")); W2 = (("far", "o"), ("near", "s"))
f, ax = plt.subplots(1, 2, figsize=(7.2, 4.6), gridspec_kw=dict(wspace=.5))
fm = [("sips2_r0", "two-site Sips, $\\mu=0$"), ("sips2_r4", "two-site Sips, $\\mu=10^{-4}$"), ("lang2_r0", "dual-site Langmuir, $\\mu=0$"), ("lang2_r4", "dual-site Langmuir, $\\mu=10^{-4}$"), ("sips1_r4", "one-site Sips, $\\mu=10^{-4}$"), ("toth_r4", "Toth, $\\mu=10^{-4}$"), ("lang1_r4", "one-site Langmuir, $\\mu=10^{-4}$"), ("aicc", "chosen by AICc, $\\mu=0$")]
for a, c, l, k in ((ax[0], "off", "Network without rules", FREE), (ax[1], "both", "Network with both rules", HARD)):
    r = [(f"{n}, {w}" if c == "off" else "", K[f"{c} / {q} | {w}"] if q != "classical" else P_(f"{c} / classical", w), k, m) for q, n in [("classical", "two-site Sips, planned fit")] + fm for w, m in W2]
    forest(a, r, (.55, 1.45)); a.set_title(l, fontsize=8.5, fontweight="bold"); a.set_xlabel("Error ratio $R$, network / formula")
save(f, "fig_formulas")
f, ax = plt.subplots(figsize=(4.6, 2.2)); forest(ax, [(f"{l}, {w}", B[f"{c} / clausius | {w}"], col, m) for c, l, col in (("off-off", "network, no rule", FREE), ("off-hard", "network, temperature rule", HARD), ("classical", "two-site Sips formula", CLA)) for w, m in W2], (.75, 1.5)); save(f, "fig_textbook")
# settings (added): only complete runs are drawn
sn = [("base", "main settings"), ("k2", "2 units"), ("k8", "8 units"), ("l2_1e5", "$\\mu=10^{-5}$"), ("l2_1e3", "$\\mu=10^{-3}$"), ("l2_1e2", "$\\mu=10^{-2}$"), ("it50", "50 iterations"), ("it200", "200 iterations"), ("it400", "400 iterations"), ("no_offset", "no offset $c$"), ("random_sign", "random signs at the start")]
f, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw=dict(wspace=.62)); sn = [x for x in sn if f"{x[0]} T / off | far" in K]
for a, w in zip(ax, ("far", "near")): forest(a, [(n if w == "far" else "", K[f"{c} T / off | {w}"], HARD, "o") for c, n in sn], (.45, 1.3)); a.set_title(w, fontsize=8.5, fontweight="bold")
save(f, "fig_settings")
f, ax = plt.subplots(1, 2, figsize=(5.8, 2.5), sharey=True, gridspec_kw=dict(wspace=.12)); N_ = (50, 100, 200, 400)
for a, w in zip(ax, ("far", "near")):
    a.axhline(1, color="k", lw=.7)
    for c, l, k, m, dx in (("off", "no rule", FREE, "o--", .97), ("both", "both rules guaranteed", HARD, "s-", 1.03)):
        x = [K[f"{'base' if i == 100 else f'it{i}'} {c} / classical | {w}"] for i in N_]; y = np.array([z["R"] for z in x]); e = np.array([z["R95"] for z in x]).T
        a.errorbar(np.array(N_) * dx, y, yerr=[y - e[0], e[1] - y], fmt=m, color=k, ms=4.5, capsize=2, lw=1.3, label=l)
    a.set_xscale("log"); a.set_xticks(N_); a.set_xticklabels(map(str, N_)); a.minorticks_off(); a.set_xlabel("Training iterations"); a.set_title(w, fontsize=8.5, fontweight="bold")
ax[0].set_ylabel("Error relative to\nthe two-site Sips formula"); ax[0].legend(fontsize=7, loc="upper left"); save(f, "fig_iterations")
# process quantities (added)
if "swing" in K:
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.4), gridspec_kw=dict(wspace=.5)); cs = [("off-off", "no\nrule", FREE), ("off-pen", "pena-\nlised", PEN), ("off-hard", "guaran-\nteed", HARD), ("classical", "two-site\nSips", CLA)]
    for a, (q, z, t) in zip(ax, (("Q", "off10", "Heat of adsorption off by more\nthan 10 kJ/mol (% of tasks)"), ("swing", "wrong_sign", "Swing capacity with\nthe wrong sign (% of tasks)"), ("swing", "within20", "Swing capacity within\n20 % of measured (% of tasks)"))):
        v_ = [100 * K[q][c][z] for c, *_ in cs]; a.bar(range(4), v_, color=[c[2] for c in cs]); a.set_xticks(range(4)); a.set_xticklabels([c[1] for c in cs], fontsize=6.6); a.set_ylabel(t, fontsize=7.5); [a.text(i, x + max(v_) * .02, f"{x:.0f}", ha="center", fontsize=7.5) for i, x in enumerate(v_)]
    [tag(a, s_, -.34) for a, s_ in zip(ax, "abc")]; save(f, "fig_process")
