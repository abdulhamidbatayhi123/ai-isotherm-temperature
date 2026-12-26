# Novelty check, state of 2026-12-26 (not complete)

Question: which constraints make isotherm models extrapolate correctly to unmeasured temperatures, tested on many materials?

Read directly or through a page reader (quotes checked there, not re-read by a second reader):
- arXiv 2609.36947 (Pavsek, Rittig, Mitsos): hard vs soft Clapeyron constraint, vapour-liquid data of 879 molecules. Split by
  molecule, no held-out temperature, no unconstrained model, no adsorption. CLOSEST; must be cited and discussed. Their soft
  model was as accurate or better and the hard one more seed-sensitive.
- arXiv 2605.16837 (Masi): hard thermodynamic constraints for constitutive laws, synthetic data; not temperature.
- 10.1021/acs.langmuir.5c01081 (Blankenship, Iacomi): one isotherm to other temperatures, 2 sorbents, CO2 and N2, no ML.
- 10.1021/acs.jpcb.2c04583 (Siderius et al.): Henry constants, simulated data.
- arXiv 2604.13992, 2509.00049 (penalty networks for CH4 and H2 in rocks): keyword search of the full text found no
  held-out-temperature test. arXiv 2504.20713 (AIM): fitting tool.

- 10.1021/acs.iecr.3c01358 (Moubarak et al.): Clausius-Clapeyron from one reference isotherm, GCMC-simulated CO2/N2; errors up
  to 25 % at 125 C and growing with distance; no constraint comparison. (Passages found by keyword search, not a full read.)
- 10.26434/chemrxiv.9490526 (Iacomi, Llewellyn): 28 000 ISODB isotherms for separation screening near ambient; no temperature
  prediction found (keyword search).

Not yet read, must be before the freeze: Yu et al. 2021 (temperature-dependent Henry constants in MOFs); 10.1021/acs.energyfuels.6c02221 (CO2 isotherm review).
Citation tracking of these still to do.

## Added 2026-12-26 late: a direct competitor
Kokonda, Mukherjee, Colon: AIB-21 (doi:10.5281/zenodo.21894623, 2026-08-11; github SatyaK-0/AIB21-AdsorptionBenchmark), code for
"Interpolation Is Not Understanding: A Benchmark Revealing the Thermodynamic Limits of Symbolic Regression for Adsorption
Extrapolation Compared to Classical Models" (Kokonda et al., 2026; README: "manuscript revision"). The paper itself was not found
in one web search, Crossref, arXiv or OpenAlex. ISODB data, 21 gas/material pairs, held-out temperature range, unconstrained
symbolic regression vs thermodynamics-informed symbolic regression vs best of five classical forms.
Consequence: "constrained vs free vs classical models for temperature extrapolation on ISODB" is NOT new. What it does not cover,
by its README: neural models, constraints that hold exactly, shape constraints, the sign of the heat, many independent materials
(4 locked pairs + 17), a pre-registered margin. Our question must be narrowed to that, and this work cited prominently.
Also unread (site refused): S1385894723052841 (Gaussian process, H2 in MOFs, "extended temperatures"), IsothermODE
(10.1038/s41524-025-01819-8, extrapolation in pressure per the search summary).

## Added 2026-12-27
S1385894723052841 (Cao, Wu, Tang, Cai 2023): Gaussian processes on H2 isotherms COMPUTED by classical DFT; search summary only, no
comparison of physical rules seen. Yu et al. 2021: ML on computed Henry constants, abstract only. energyfuels.6c02221: review of
isotherm models for CO2 capture, abstract only. IsothermODE: still unread (503). Works citing acs.langmuir.5c01081 (2) and
acs.jpcb.2c04583 (21): titles read, none asks our question.
