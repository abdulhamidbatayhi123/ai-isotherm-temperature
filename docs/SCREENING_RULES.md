# Data screening rules, version 3 (2026-12-26)

Written after looking at the raw data only (units, number of points, order of the curves in 227 partly fetched sets).
No model has been fitted. A set = one paper (DOI), one material (ISODB hashkey), one gas. Applied in this order:

1. Single gas, category "exp", all temperatures >= 250 K, span >= 20 K, one isotherm per rounded temperature, >= 3 temperatures.
1b. (added in version 2) Gas phase only: entries whose compositionType is "concentration" are removed. A partial screen under
   version 1 had let in metal ions and dyes in water. A few vapours stored this way (benzene, cyclohexane) go too, because
   the record does not say which phase was measured. Still no model fitted.
2. Units: one adsorption unit and one pressure unit within the set. Units per mass are converted to mmol/g; sets in units
   that need a density or a cell mass are kept in their own unit, because errors are scored relative to the set's own scale.
3. A temperature is kept if it has >= 8 distinct points with pressure > 0 and uptake > 0.
4. After rule 3 the set must still have >= 3 temperatures and a span >= 20 K.
5. Overlap: at the highest and at the lowest temperature, >= 5 points lie inside the pressure range covered by the other
   temperatures together. Otherwise the test would mix pressure and temperature extrapolation.

NOT a reason for exclusion: uptake that rises with temperature. Removing such sets would favour the models that assume the
sign of the heat, which is one of the questions. They are flagged, checked against the source paper for label or digitising
errors, and reported with and without.

6. (added in version 3) Refrigerant blends (R-4xx, R-5xx) are removed: they are mixtures.

Unit of analysis (changed in version 3): the independent group, not the material. Materials that share a paper, and papers that
share a material, are linked into one group, whose sets are averaged. Reason: one paper gives 19 Cu-BTC variants, most of them the
same sample after reuse cycles; counted singly they would overstate the evidence. Full download, 2026-12-26: 1456 of 1457
isotherms fetched, 309 sets, 170 materials, 116 papers, 94 groups. The per-material analysis is reported as secondary. Stop rule: fewer than 60 groups after screening and the study does not go ahead in this form.
