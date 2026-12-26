# Which physical rule helps a neural network predict adsorption isotherms at unmeasured temperatures?

Code, frozen protocol and results of a pre-registered comparison on 338 sets of measured isotherms.

- `PREREG.md`, `docs/SCREENING_RULES.md`, `FREEZE.json`: the protocol and the hashes of everything frozen (tag `prereg-v1`)
- `src/`: network and fitting (`net.py`), tasks and errors (`study.py`), intervals and wording (`verdict.py`)
- `scripts/run_confirmatory.py`, `analyse.py`, `second_scorer.py`: the pre-registered run and its two scorings
- `scripts/secondary.py`, `violations.py`: analyses named in the protocol, coded after the main results
- `scripts/baselines.py`, `duplicates.py`: added after the results
- `results/`: every result file; `RESULTS.md` is a summary; `paper/`: figures and manuscript, numbers filled in from `results/`

## Data
The isotherms belong to the NIST/ARPA-E Database of Novel and Emerging Adsorbent Materials (doi:10.18434/T43882) and are not
copied here. `scripts/fetch_isodb_candidates.py` and `fetch_list.py` download them; `merge_raw.py` and `screen.py` rebuild the data sets.

## Run
Python with numpy, torch and matplotlib. `python -m pytest tests`, then the scripts above from the repository root, then
`paper/summary.py`, `paper/split.py`, `paper/figs.py`, `paper/diagrams.py`, `paper/build.py` (LaTeX by Tectonic).
