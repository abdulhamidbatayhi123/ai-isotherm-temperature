# Do physical rules help a neural network predict adsorption isotherms at unmeasured temperatures?

Code, frozen protocol and results of a pre-specified comparison on 338 sets of measured isotherms.

- `PREREG.md`, `docs/SCREENING_RULES.md`, `FREEZE.json`: the protocol and the hashes of everything frozen (tag `prereg-v1`).
  The protocol is not in a public registry; the tagged commit was pushed while this repository was private. Hashes are SHA-256 with
  Windows line ends turned into `\n`; the raw-data hash is that of the joined per-file hashes in sorted order (`scripts/record_errors.py`)
- `src/`: network and fitting (`net.py`), tasks and errors (`study.py`), intervals and wording (`verdict.py`)
- `scripts/run_confirmatory.py`, `analyse.py`, `second_scorer.py`: the pre-specified run and its two scorings
- `scripts/secondary.py`, `violations.py`: analyses named in the protocol, coded after the main results
- Added after the results: `scripts/baselines.py`, `duplicates.py`, `formulas.py` (more formulas), `formulas_same.py` (all formulas fitted alike), `sensitivity.py` (other settings), `validate_free.py` (a free network that chooses its own setting), `process.py`
  and `low_pressure.py` (heat, swing, low uptake), `audit_records.py` and `record_errors.py` (errors in the database), `added.py` (scores them all)
- `results/`: every result file; `RESULTS.md` is a summary; `paper/`: figures and manuscript, numbers filled in from `results/`

## Data
The isotherms belong to the NIST/ARPA-E Database of Novel and Emerging Adsorbent Materials (doi:10.18434/T43882) and are not
copied here. `scripts/fetch_isodb_candidates.py` and `fetch_list.py` download them; `merge_raw.py` and `screen.py` rebuild the data sets.

## Run
Python 3 with the packages in `requirements.txt`. `python -m pytest tests`, then the scripts above from the repository root, then
`paper/summary.py`, `paper/split.py`, `paper/figs.py`, `paper/diagrams.py`, `paper/build.py` (LaTeX by Tectonic).

Without the raw isotherms these still run from the stored results: the tests, `scripts/analyse.py`, `scripts/second_scorer.py`,
`scripts/added.py`, `paper/split.py`, `paper/summary.py` and `paper/build.py`. The fits and `paper/figs.py` need the raw data.

Licence: MIT for the code and result files. Cite as in `CITATION.cff` (doi:10.5281/zenodo.25673531).
