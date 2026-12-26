# Which physical rule makes learned adsorption isotherms extrapolate in temperature, and must it be guaranteed?
Pre-registration, version 1, frozen 2026-12-27 (hashes in FREEZE.json). No model had been fitted to a confirmatory set.
Time stamp: push to a private GitHub repository, to be made public with the paper.

## Question
Two rules hold for a gas on a rigid adsorbent at moderate pressure: uptake does not fall with pressure (P), and does not rise
with temperature (T; the same as an isosteric heat >= 0). WHEN does each rule lower the error at a temperature that was not
measured, and is encouraging it by a penalty as good as guaranteeing it?

## Data
NIST/ARPA-E ISODB, rules in docs/SCREENING_RULES.md, points <= 10 bar (above that, measured excess uptake can fall with pressure
for physical reasons). Two sources: category "exp" (252 sets, 79 groups before the merge) and entries without a category whose
paper, read by title and where available abstract, reports synthesis or measurement (12 of 57 papers excluded,
results/extra_excluded.json). Together 338 sets, 96 independent groups, 45 gases and vapours, 676 tasks. Neither the pressure
limit nor the merge used any fit. Raw data break rule T at > 10 % of the comparable points in 18 sets (flexible and amine-bearing
materials among them); they stay in.
Development set: 45 papers drawn at random from entries without a category; 31 usable sets in 30 groups; it shares no paper and no
material with the confirmatory set.

## Models (src/net.py)
One sigmoid layer. Each rule is off, penalised, or guaranteed by the sign of the input weights, in the same parametrisation, from the
same starting functions, with the same solver: 3 x 3 = 9 cells. With both rules guaranteed and no offset the network is a
multi-site Sips isotherm with van't Hoff affinities; the two-site version is the classical reference.
Settings common to all cells: width 4, l2 1e-4, penalty weight 1, 5 seeds, 100 iterations; classical reference l2 1e-6 (its best on
the development set, at the edge of the grid). Source: results/dev_summary.txt.

## Tasks and score
Train on all temperatures but the highest (E-high) or the lowest (E-low); predict the one left out, at pressures inside the
training range. Prediction = pointwise median over 5 seeds. E = RMSE / largest training uptake. For two models A and B,
d = log10(E_A / E_B), averaged over the tasks and sets of a group. The group is the unit. R = 10^(mean d over the groups).

## Hypotheses (reshaped on the development set only, 2026-12-27)
Step length = distance from the held-out temperature to the nearest training temperature, divided by the training range, both in
1/T. FAR: step >= 1, i.e. at least as long as the whole measured range (61 confirmatory groups have such a task). NEAR: below 1
(96 groups). The cut 1 was taken for its meaning; cuts 0.5 and 0.75 are reported.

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

Power at the development SDs (0.34 decades FAR, 0.13 NEAR; normal approximation, for the smaller 51 and 79 groups before the merge, so
slightly low): FAR resolves a true R of 0.64 with 98 %, 0.75 with 74 %, 0.80 with 52 %; NEAR shows "no difference larger than
25 %" with 100 % if the models are equal. H3 has little power (29 % if equal), so "not resolved" is its most likely outcome.

## Words fixed in advance
Interval below 1: "lowers the error"; above 1: "raises the error"; 90 % interval inside 0.8 to 1.25: "no difference larger than
25 %"; otherwise "not resolved". An interval below 1 and inside the margin is reported as "lowers the error, by less than 25 %".

## Reported whatever the result (secondary, code written after the freeze where marked *)
Median beside every mean; cuts 0.5 and 0.75*; per-seed errors instead of the median prediction*; category "exp" only*; no pressure
limit; without the 18 sets*; CO2 only*; one group = one paper*; share of predictions that break each rule*.
A second scorer (scripts/second_scorer.py), written separately, must reproduce every R, group count and p value.

## Known limits at the freeze
One item of docs/NOVELTY.md is unread (IsothermODE, site down). Names of materials were not merged beyond the ISODB identifiers and
the paper links. The 18 sets were not checked against their papers. H1 was suggested by the development set.
