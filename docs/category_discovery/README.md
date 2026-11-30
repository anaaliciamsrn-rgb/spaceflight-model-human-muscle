# Category discovery (Part 3 of the manuscript)

**Exploratory and post hoc.** The plan was written and hashed before the analysis was run, but the category
medians of the original model were already known. Nothing here is pre-registered.

| File | What it is |
|---|---|
| `PLAN.md` | The plan, unchanged |
| `exploratory_as_run.py` | The first script, unchanged, kept so that its hash can be checked |
| `HASHES_before_run.txt` | SHA-256 of both files, recorded before the first run (the script was then named `exploratory.py`) |
| `../../scripts/exploratory/category_discovery.py` | The same analysis with repository paths; also saves the label-shuffle null and the frozen coefficients |
| `../../results/category_discovery/` | Result tables |

Run from the repository root: `python scripts/exploratory/category_discovery.py`

Results, all reported as the plan required:

- **A. Reference or cohort:** inconclusive. Cohort 20.9%, reference 17.7%, residual 61.4% of the variance.
- **B. Label shuffle:** overall score 0.653 against a null mean of 0.502 (one-sided p = 0.008; two-sided p = 0.016,
  added after the plan). The null has two peaks: 25% of the shuffled models score 0.60 or more, so the labels mostly
  set the direction of a pattern that the components already carry. No single category has p < 0.05 after Holm correction.
- **C. Aging and disease against sarcopenia:** median AUC 0.79 (aging), 0.80 (disease-related weakness), 0.56
  (sarcopenia). Differences 0.23 [0.12, 0.41], p = 0.012, and 0.23 [0.08, 0.44], p = 0.016 (Holm p = 0.024 for both).
  Without GSE174106: 0.22, p = 0.034 and p = 0.032. Young vs old is an easier contrast than sarcopenia vs older controls.
