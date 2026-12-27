# Results, 2026-12-27 (confirmatory unless marked)

R < 1 means the first model has the smaller error. Files: results/analysis.json, results/secondary_*.json, results/violation_shares.json.

| Test | R [95 %] | Verdict | Prediction |
|---|---|---|---|
| H1 rule T guaranteed vs off, FAR (61 groups) | 0.82 [0.71, 0.93] | lowers the error | confirmed |
| H2 same, NEAR (96) | 0.82 [0.75, 0.90] | lowers the error | wrong: no difference was predicted |
| H3 rule T penalised vs guaranteed, FAR | 1.11 [1.00, 1.30] | not resolved | - |
| H4 rule P guaranteed vs off, FAR | 0.87 [0.78, 0.96] | lowers the error | none made |
| H5 share of E > 0.2, rule T guaranteed minus off | -0.046 [-0.082, -0.007] | fewer | secondary |
| H6 both guaranteed vs classical, NEAR / FAR | 1.00 [0.95, 1.06] / 0.87 [0.61, 0.99] | equal / lower by bootstrap, sign-flip p = 0.08 | secondary |

Must be said in the paper:
- The free network is worse than the classical two-site form NEAR (1.24 [1.12, 1.38]); the rule brings it level, not clearly above.
- Sets with more than 3 temperatures: NEAR 0.92 [0.80, 1.05], no gain shown; with exactly 3 (two for training): 0.74 [0.64, 0.83].
- Adding rule P to rule T: 0.99 FAR, 0.98 NEAR.
- The FAR/NEAR contrast that shaped the hypotheses did not appear at the frozen cut 1 (0.82 both); at 0.5 and 0.75 it leans that way.
- Medians are nearer 1 (0.90, 0.92): part of the gain is in large failures.
Exploratory, found after the results: where the free model breaks rule T (162 of 676 tasks) R = 0.64 [0.53, 0.78], elsewhere 0.90
[0.83, 0.97]. The free model breaks rule T in 26 % of tasks (group mean), the penalised one in 8 %.

## Added after the results, 2026-12-27
- Baselines (results/baselines.json): against Clausius-Clapeyron, on the points it covers, the free network is worse NEAR (1.14 [1.03, 1.27]), not resolved FAR
  (1.17 [1.00, 1.40]); with rule T there is no difference larger than 25 % (0.97 NEAR, 0.94 FAR). All models are far better than copying the nearest isotherm.
- One water set carries identical points at 393 and 413 K (results/duplicates.json); without it no confirmatory ratio changes by more than 0.001.
- Tasks in which the free network breaks rule T carry 54 % of the total gain (paper/split.py), so "mostly" would be too strong.

## Added after a review round, 2026-12-27 (results/added.json, all from scripts/added.py)
- Records (scripts/audit_records.py, record_errors.py): 16 of 338 sets carry likely database errors. Without them H1 0.81 [0.70, 0.93], H2 0.81 [0.73, 0.88], H4 0.86 [0.77, 0.95].
- Rule T against rule P directly: 0.95 [0.84, 1.04] FAR, 0.94 [0.88, 1.02] NEAR: not separated.
- Settings (scripts/sensitivity.py): gain FAR 9 % at 50 iterations, 18 % at 100 (frozen), 30 % at 200, 39 % at 400; none at mu = 1e-2. With both rules the error changes by less than 1 % from 50 to 400.
- Penalty weight: violations 21 % (0.01), 8 % (1, frozen), 1 % (100); at 100 the FAR error against the guarantee is 1.13 [1.03, 1.36].
- Formulas (scripts/formulas_same.py): both rules / dual-site Langmuir 0.71 FAR, 0.83 NEAR without regularisation of the formula, 0.84 [0.72, 0.92] and 0.91 [0.83, 0.98] with the network's own.
- Two-site Sips: level NEAR in every fit. FAR 0.87 [0.61, 0.99] planned fit (one group decides, not claimed), 0.76 [0.54, 0.88] without and 0.80 [0.63, 0.92] with regularisation.
- Free network choosing its own setting on a hidden training temperature (scripts/validate_free.py, 126 sets, 49 groups): no better than the frozen setting; guaranteed / self-tuned 0.87 [0.75, 1.02], not resolved.
- Swing with the wrong sign: 8 -> 2 % where the measured swing exceeds 2 % of the largest uptake; over all tasks 11 -> 8 %, not resolved.
- Process quantities (scripts/process.py, low_pressure.py): heat off by > 10 kJ/mol 36 -> 20 % of tasks; below 10 % uptake the offset c costs accuracy.
- FAR and NEAR are confounded with the number of temperatures (212 of 219 FAR tasks have three) and with the hidden side (177 hide the coldest).
