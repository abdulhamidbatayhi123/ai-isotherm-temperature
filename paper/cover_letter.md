Dear Editor,

Please consider the manuscript "Do physical rules help a neural network predict adsorption isotherms at unmeasured temperatures? A pre-specified test against classical formulas on measured data" for Computers & Chemical Engineering.

Physical rules are often added to neural networks so that they extrapolate better. This work tests that expectation for adsorption isotherms at temperatures that were not measured. Nine networks differ only in how they treat two rules, and they are compared on 338 sets of measured isotherms. The hypotheses, the settings and the main analysis were fixed before the test data were used.

Guaranteeing one rule, that uptake does not rise with temperature, lowered the error by 18 % on average. The constrained network also became insensitive to the length of the training, while the free network got worse the longer it was trained. This matters in practice, because the right moment to stop is hard to find without data at the temperature of interest. With both rules, the network was level with a two-site Sips formula over short temperature steps and more accurate than dual-site Langmuir. Over long steps the comparison with the Sips formula depended on how the formula was fitted, and the manuscript says so plainly.

The protocol was frozen in a version-controlled repository, not in a public registry. Analyses added after the main results are marked as such, including an audit that found likely errors in 16 of the 338 database records.

The work continues a discussion in the journal: Clapeyron neural networks for vapour-liquid equilibria were published there in 2026 (doi:10.1016/j.compchemeng.2026.109678). It adds measured adsorption data, a held-out temperature, and a comparison with both an unconstrained network and classical formulas.

The manuscript is original and is not under consideration elsewhere. The author has no competing interests.

Sincerely,
Abdulhamid Batayhi
Department of Mechatronics Engineering, Yildiz Technical University, Istanbul
