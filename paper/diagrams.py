"""Fig. 1 (question and models) and Fig. 2 (work flow), graphical abstract. Drawn in code; curves in Fig. 1 are illustrative."""
import json, os, pathlib
os.chdir(pathlib.Path(__file__).resolve().parents[1])
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": .7, "savefig.dpi": 400})
FREE, PEN, HARD, GREY = "#D55E00", "#E69F00", "#0072B2", "#8A8A8A"; S = json.load(open("paper/summary.json"))
def save(f, n, **k):
    f.canvas.draw(); f.savefig(f"paper/figures/{n}.pdf", bbox_inches="tight"); f.savefig(f"paper/figures/{n}.png", bbox_inches="tight", **k); plt.close(f)
def box(ax, x, y, w, h, s, fc="#F4F4F4", ec="#555555", fs=7.5, **k):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=.012", fc=fc, ec=ec, lw=.9)); t = ax.text(x + w / 2, y + h / 2, s, ha="center", va="center", fontsize=fs, linespacing=1.35, **k)
    b = t.get_window_extent(ax.figure.canvas.get_renderer()).transformed(ax.transData.inverted()); assert b.x0 >= x and b.x1 <= x + w and b.y0 >= y and b.y1 <= y + h, ("text leaves box", s)
def arrow(ax, a, b, **k): ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", lw=1, color="#333333", shrinkA=0, shrinkB=0, **k))
lang = lambda p, T, b0=1.6: (lambda k: k * p / (1 + k * p))(b0 * np.exp(2600 * (1 / T - 1 / 298)))
p = np.linspace(0, 4, 200); clean = lambda a: (a.spines[["top", "right"]].set_visible(False), a.set_xticks([]), a.set_yticks([]))

f, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=.16, width_ratios=[1, 1, 1.5]))
a = ax[0]; clean(a)
for T, c, l in ((283, "#444444", "cold, measured"), (298, "#999999", "warm, measured")): a.plot(p, lang(p, T), color=c, lw=1.5)
a.plot(p[::12], lang(p, 283)[::12], "s", ms=3.5, color="#444444", label="cold, measured"); a.plot(p[::12], lang(p, 298)[::12], "^", ms=3.5, color="#999999", label="warm, measured"); a.plot(p, lang(p, 333), "k:", lw=1.8, label="hot, not measured")
a.set_ylim(0, 1.32); a.legend(fontsize=7, loc="upper left", frameon=False); a.set_xlabel("Pressure"); a.set_ylabel("Uptake"); a.set_title("a  The task", loc="left", fontsize=8.5, fontweight="bold")
a = ax[1]; clean(a); a.plot(p, lang(p, 298), color="#999999", lw=1.5, label="warm, measured"); a.plot(p, lang(p, 333), color=HARD, lw=1.8, label="hot, obeys both rules")
y = .36 + .30 * lang(p, 333) + .16 * np.exp(-((p - 1.9) / .75) ** 2); a.plot(p, y, "--", color=FREE, lw=1.6, label="hot, breaks both rules")
a.annotate("hotter but more uptake:\ntemperature rule broken", (.12, y[6]), (.75, .04), fontsize=6.5, arrowprops=dict(arrowstyle="-", lw=.6)); a.set_ylim(0, 1.32)
a.annotate("falls with pressure:\npressure rule broken", (2.75, np.interp(2.75, p, y)), (2.05, .20), fontsize=6.5, arrowprops=dict(arrowstyle="-", lw=.6)); a.legend(fontsize=7, loc="upper left", frameon=False); a.set_xlabel("Pressure"); a.set_title("b  The two rules", loc="left", fontsize=8.5, fontweight="bold")
a = ax[2]; a.axis("off"); a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_title("c  The nine networks", loc="left", fontsize=8.5, fontweight="bold")
col = {"off": "#F3D3BF", "penalised": "#F8E3B5", "guaranteed": "#BFDCEE"}; n = list(col)
for j, t in enumerate(n): a.text(.40 + .22 * j, .80, t, ha="center", fontsize=6.6)
a.text(.62, .91, "Temperature rule", ha="center", fontsize=7.5, fontweight="bold"); a.text(.015, .42, "Pressure rule", rotation=90, va="center", ha="center", fontsize=7.5, fontweight="bold")
tx = {(0, 0): "free\nnetwork", (0, 2): "main\ntest", (2, 2): "Sips form\nplus offset", (0, 1): "usual\npenalty"}
for i, t in enumerate(n):
    a.text(.27, .65 - .23 * i, t, ha="right", va="center", fontsize=7)
    for j, u in enumerate(n): a.add_patch(plt.Rectangle((.295 + .22 * j, .545 - .23 * i), .21, .215, fc=col[u], ec="white")); a.text(.40 + .22 * j, .652 - .23 * i, tx.get((i, j), ""), ha="center", va="center", fontsize=6.5)
save(f, "fig_question")

f, ax = plt.subplots(figsize=(7.2, 3.35)); ax.axis("off"); ax.set_xlim(-.005, 1); ax.set_ylim(0, 1); f.canvas.draw()
box(ax, .00, .74, .21, .24, "Public database\nmeasured isotherms,\nthree or more\ntemperatures"); box(ax, .27, .74, .21, .24, "Written screening rules\nno model fitted")
box(ax, .56, .83, .42, .15, "Practice data\n31 sets, 30 groups", "#F8E3B5"); box(ax, .56, .62, .42, .15, f"Test data, no shared paper or material\n{S['sets']} sets, {S['groups']} groups, {S['tasks']} tasks", "#BFDCEE")
box(ax, .00, .40, .29, .16, "Settings, hypotheses, wording\nand analysis code frozen", "#E9E9E9"); box(ax, .36, .40, .27, .16, "Hide the hottest or the\ncoldest isotherm"); box(ax, .70, .40, .28, .16, "Fit nine networks and the\nclassical formula, five starts")
box(ax, .70, .08, .28, .19, "Error at the hidden\ntemperature, near and\nfar tasks apart"); box(ax, .36, .08, .27, .19, "Average within a group,\ncompare groups,\ntwo scoring programs"); box(ax, .00, .08, .29, .19, "Verdict in the words\nfixed beforehand", "#BFDCEE")
for u, w in (((.21, .86), (.27, .86)), ((.48, .94), (.56, .94)), ((.48, .78), (.56, .70)), ((.29, .48), (.36, .48)), ((.63, .48), (.70, .48)), ((.84, .40), (.84, .27)), ((.70, .175), (.63, .175)), ((.36, .175), (.29, .175)), ((.60, .62), (.55, .56))): arrow(ax, u, w)
ax.plot([.52, .52, .145], [.875, .595, .595], color="#333333", lw=1); arrow(ax, (.145, .595), (.145, .56)); ax.plot([.56, .52], [.875, .875], color="#333333", lw=1)
save(f, "fig_flow")
# graphical abstract: problem, method, result
f, ax = plt.subplots(1, 3, figsize=(7.4, 2.9), gridspec_kw=dict(wspace=.42, width_ratios=[1, 1.05, 1])); A = json.load(open("results/analysis.json"))["tests"]; B = json.load(open("results/baselines.json"))
a = ax[0]; clean(a); a.plot(p, lang(p, 283), color="#444444", lw=2); a.plot(p, lang(p, 298), color="#999999", lw=2); a.plot(p, lang(p, 333), ":", color="k", lw=2.4); a.set_ylim(0, 1.0); a.set_xlim(0, 4.1); a.text(1.3, .86, "measured", ha="center", fontsize=9); a.text(2.7, .36, "hotter,\nnot measured", ha="center", fontsize=9); a.set_xlabel("Pressure", fontsize=9); a.set_ylabel("Gas uptake", fontsize=9); a.set_title("Isotherms are needed at\ntemperatures not measured", fontsize=10, fontweight="bold")
a = ax[1]; a.axis("off"); a.set_xlim(0, 1); a.set_ylim(0, 1); f.canvas.draw(); a.set_title("One rule built into\na small network", fontsize=10, fontweight="bold")
box(a, .02, .60, .96, .34, "Uptake must not rise\nwith temperature", "#BFDCEE", fs=9); box(a, .02, .08, .96, .34, f"Pre-specified test on\n{S['sets']} measured data sets", fs=9); arrow(a, (.5, .60), (.5, .42))
a = ax[2]; a.spines[["top", "right"]].set_visible(False); v = [B["off-off / clausius | near"]["R"], B["off-hard / clausius | near"]["R"]]; e = [B["off-off / clausius | near"]["R95"], B["off-hard / clausius | near"]["R95"]]
for i, c in enumerate((FREE, HARD)): a.errorbar(i, v[i], yerr=[[v[i] - e[i][0]], [e[i][1] - v[i]]], fmt="o", color=c, ms=9, capsize=4, lw=2)
a.axhline(1, color="k", lw=1); a.set_xlim(-.5, 1.5); a.set_ylim(.8, 1.35); a.set_xticks([0, 1]); a.set_xticklabels(["free\nnetwork", "network\nwith rule"], fontsize=9); a.set_ylabel("Error relative to the\nClausius–Clapeyron method", fontsize=9); a.set_title("The rule closes the gap to a\ntextbook method (short steps)", fontsize=10, fontweight="bold")
save(f, "graphical_abstract")
