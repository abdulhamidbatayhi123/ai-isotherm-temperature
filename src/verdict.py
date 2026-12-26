"""Verdict words and intervals fixed in PREREG_DRAFT.md. d = log10(E_A / E_B), one value per independent group."""
import numpy as np
M = np.log10(1.25)


def groups(rows):
    """rows: (group, set, task, d). Tasks are averaged within a set, sets within a group."""
    s, g = {}, {}
    for gr, key, _, d in rows: s.setdefault((gr, key), []).append(d)
    for (gr, _), v in sorted(s.items()): g.setdefault(gr, []).append(np.mean(v))
    return np.array([np.mean(g[k]) for k in sorted(g)])


def interval(d, conf, n=20000, seed=20261227):
    """Studentised bootstrap interval of the mean over groups."""
    d = np.asarray(d, float); r = np.random.default_rng(seed); m, se = d.mean(), d.std(ddof=1) / len(d) ** .5
    if se == 0: return m, m
    x = r.choice(d, (n, len(d))); s = x.std(1, ddof=1) / len(d) ** .5; ok = s > 0
    lo, hi = np.quantile((x.mean(1)[ok] - m) / s[ok], [(1 - conf) / 2, (1 + conf) / 2])
    return m - hi * se, m - lo * se


def signflip(d, n=100000, seed=20261227):
    d = np.asarray(d, float); r = np.random.default_rng(seed)
    x = np.concatenate([(r.choice([-1.0, 1.0], (10000, len(d))) * d).mean(1) for _ in range(n // 10000)])
    return (1 + np.sum(np.abs(x) >= abs(d.mean()) - 1e-15)) / (n + 1)


def words(lo95, hi95, lo90, hi90):
    small = lo90 > -M and hi90 < M
    if hi95 < 0: return "lowers the error" + (", by less than 25 %" if small else "")
    if lo95 > 0: return "raises the error" + (", by less than 25 %" if small else "")
    return "no difference larger than 25 %" if small else "not resolved"
