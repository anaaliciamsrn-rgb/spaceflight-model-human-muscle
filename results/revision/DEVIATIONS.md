# Deviations from docs/revision_2026-11/PLAN.md

1. Reproducibility fix before the run. `scripts/preregistered/translator_arena.py` imports
   `multitissue_spaceflight` and `reference_sensitivity`, which were missing from this repository (they exist in
   the original working repository `EMG-Transfer-Learning-Small-Data`, branch `feat/robustness-table`). The arena
   could therefore not run from this repository. These two modules, their dependency
   `download_osdr_multitissue.py` and the audit script `arena_audit.py` (which produced
   `results/preregistered/translator_arena/audit/`) were copied unchanged into `scripts/exploratory/`. After the
   copy, every rebuilt reference reproduced `auc_matrix.csv` to 1e-16, and the audit bootstrap reproduced
   `audit/bootstrap_uncertainty.csv` to 1e-16.
2. Experiment 2: the pooled AUC (all cross-cohort pairs) is recomputed only for comparison with the stratified AUC.
   Its point estimate is identical (0.552), but its bootstrap draws samples in a different order from
   `bootstrap_auc_ci`, so its CI (0.453–0.652) differs slightly from the published one (0.454–0.643). The manuscript
   keeps the published CI.
3. Experiment 1c: the two three-component human-only references (T6_3B, T6_3A) were scored after the 500 random
   references. This does not change the random stream: the original audit numbers are reproduced exactly.
4. Experiment 5: the frailty mean change is −0.0502, which meets the pre-specified "≥ 0.05" rule by a hair. It is
   reported as meeting the rule.
5. The leave-one-cohort-out range quoted earlier (71–77th percentile) covered only the four
   sarcopenia cohorts. The full analysis over all 31 cohorts gives 65.4–83.8. The manuscript uses the full range.

No hypothesis, metric, cohort set or threshold was changed after the run.

## Additions after the plan (reporting only; no new model was fitted)

6. Some additional items need only existing results. `scripts/revision/extra_reporting_checks.py`
   computes them, and they were added to the manuscript:
   - the correlation of the three component scores in GSE111016 and their univariate tests (collinearity);
   - the rank of the original model under four other ways to combine the 31 cohort AUCs;
   - the number of people behind the 1,282 samples (1,130; the 152 paired participants are counted once).
7. Three earlier pre-specified analyses were not reported in the manuscript, and they are now in its Appendix:
   - analysis A of `docs/category_discovery/PLAN.md` (variance split, `results/category_discovery/A_variance.csv`);
   - the PC2 test in GSE144304;
   - the pathway-translation test.

   Their plans, scripts and results were copied unchanged from the original working repository into
   `docs/earlier_preregistrations/`, `scripts/preregistered/` and `results/preregistered/`. These two scripts were
   not re-run here.
