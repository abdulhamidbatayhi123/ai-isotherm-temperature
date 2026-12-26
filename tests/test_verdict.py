import itertools, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import verdict as v

def test_every_reachable_combination_gets_exactly_one_true_sentence():
    g = np.array([-.3, -.15, -.05, .05, .15, .3]); seen = set()
    for lo95, lo90, hi90, hi95 in itertools.combinations_with_replacement(g, 4):
        w = v.words(lo95, hi95, lo90, hi90); seen.add(w)
        assert ("lowers" in w) == (hi95 < 0) and ("raises" in w) == (lo95 > 0)
        assert ("25 %" in w) == (lo90 > -v.M and hi90 < v.M) and (w == "not resolved") == (lo95 <= 0 <= hi95 and "25 %" not in w)
    assert len(seen) == 6

def test_a_big_group_or_a_set_with_two_tasks_counts_once():
    assert np.allclose(v.groups([(1, "a", "high", 0.0), (1, "a", "low", 2.0), (1, "b", "high", 3.0), (2, "c", "high", -1.0)]), [2.0, -1.0])

def test_interval_covers_and_size_holds_with_rare_large_failures():
    """Skewed data like the development set: most groups near 0, a few large."""
    r = np.random.default_rng(0); T = 300; mean = -0.1; cov = rej = 0
    for k in range(T):
        d = r.normal(0, .06, 51) + np.where(r.random(51) < .2, -r.exponential(.5, 51), 0); lo, hi = v.interval(d, .95, n=1500, seed=k); cov += lo <= mean <= hi
        lo, hi = v.interval(d - mean, .95, n=1500, seed=k); rej += hi < 0 or lo > 0
    print("coverage", cov / T, "false alarms", rej / T); assert cov / T > .90 and rej / T < .10

def test_signflip_known_values():
    assert v.signflip(np.ones(20)) < 1e-3 and v.signflip(np.array([1., -1.] * 10)) > .9
