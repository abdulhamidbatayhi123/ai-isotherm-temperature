# Which physical rule makes learned adsorption isotherms extrapolate in temperature, and must it be guaranteed?
Pre-registration, DRAFT 2 (2026-12-27). Not frozen. No model has been fitted to a confirmatory set. Items marked [dev] are
filled from the development set before the freeze.

## Question
Two rules hold for a gas on a rigid adsorbent at moderate pressure: uptake does not fall with pressure (P), and does not rise
with temperature (T; the same as an isosteric heat >= 0). WHEN does each rule lower the error at a temperature that was not
measured, and is encouraging it by a penalty as good as guaranteeing it?

## Data
NIST/ARPA-E ISODB, category "exp", rules in docs/SCREENING_RULES.md, points <= 10 bar (above that, measured excess uptake can fall
with pressure for physical reasons): 252 sets, 79 independent groups. The limit was chosen from the pressure ranges and the raw
curves, before any fit. Raw data break rule T at > 10 % of the comparable points in 7 of 252 sets; these stay in.
Development set: 45 papers drawn at random from entries without a category, sharing no paper or material with the 79 groups.

## Models (src/net.py)
One sigmoid layer. Each rule is off, penalised, or guaranteed by the sign of the input weights, in the same parametrisation, from the
same starting functions, with the same solver: 3 x 3 = 9 cells. With both rules guaranteed and no offset the network is a
multi-site Sips isotherm with van't Hoff affinities; the two-site version is the classical reference.
Settings common to all cells: width 4, l2 1e-4, penalty weight 1 (best or close to best for nearly every cell on the
development set; final check when the tuning is complete [dev]).

## Tasks and score
Train on all temperatures but the highest (E-high) or the lowest (E-low); predict the one left out, at pressures inside the
training range. Prediction = pointwise median over 5 seeds. E = RMSE / largest training uptake. For two models A and B,
d = log10(E_A / E_B), averaged over the tasks and sets of a group. The group is the unit. R = 10^(median d over the 79 groups).

## Hypotheses (draft 2, reshaped on the development set only, 2026-12-27)
Step length = distance from the held-out temperature to the nearest training temperature, divided by the training range, both in
1/T. FAR: step >= 1, i.e. at least as long as the whole measured range (51 confirmatory groups have such a task). NEAR: below 1
(79 groups). The cut 1 was taken for its meaning; cuts 0.5 and 0.75 are reported.

The primary statistic is the group mean of d (R = 10^mean), with a group bootstrap interval and a sign-flip test, because the
development set shows the typical error unchanged and the difference in a minority of large failures, which a median ignores by
construction. The median is reported beside it.

- H1 (primary) FAR: rule T guaranteed vs off, P off. Predicted R < 1. (Development: 0.64, 21 groups; probably too optimistic,
  since the hypothesis was found there.)
- H2 NEAR: the same comparison. Predicted: no difference larger than 25 %.
- H3 FAR: rule T penalised vs guaranteed. Predicted: no difference larger than 25 %; may stay unresolved.
- H4 FAR: rule P guaranteed vs off, T off. No direction predicted.
- H5 (secondary) share of tasks with E > 0.2, rule T guaranteed vs off, groups resampled together.
- H6 (secondary) both rules guaranteed vs the classical two-site reference, FAR and NEAR.
H1 is tested alone at a two-sided 5 %; H2 to H4 follow with Holm.

Power (normal approximation, development SDs): FAR, n = 51, SD 0.34 decades; NEAR, n = 79, SD 0.13. See results/power.txt.

## Words fixed in advance
Interval below 1: "lowers the error"; above 1: "raises the error"; 90 % interval inside 0.8 to 1.25: "no difference larger than
25 %"; otherwise "not resolved". An interval below 1 and inside the margin is reported as "lowers the error, by less than 25 %".

## Reported whatever the result
Per-seed selection instead of the median; per-material instead of per-group; no pressure limit; without the 7 sets; CO2 only;
share of predictions that break each rule; five random draws of one set per group.

## Must be done before the freeze
Tuning [dev]; power from the development spread; brute-force test of the verdict words; an independent second scorer; reading of
the open items in docs/NOVELTY.md; merging of synonyms; check of the 7 sets against their papers.
