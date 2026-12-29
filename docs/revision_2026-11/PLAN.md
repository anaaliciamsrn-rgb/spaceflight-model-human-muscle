# Revision analyses: plan written before the run

> Note, 29 December 2026: background wording was removed from this public copy after the run. No analysis, metric,
> threshold or interpretation rule was changed. The hash in `HASHES_before_run.txt` is that of the original file,
> so it does not match this copy. The authors keep the original.

Date: 30 November 2026. Written before any of the analyses below was run. Its SHA-256 hash is recorded in
`HASHES_before_run.txt` next to this file, together with the hashes of every original result, script and
configuration file (`MANIFEST_before_run.txt`).

Repository state: commit `d3a2e62019727c382964e5ba3c0c76218b1ae800` (branch `main`), clean working tree.
Configuration: `configs/analysis.yaml` (sha256 `187225a6…cef`) and `configs/datasets.yaml` (sha256 `2d88fe3a…ab6`).
Environment: Python of `EMG-Transfer-Learning-Small-Data/.venv`, with `PYTHONPATH=src` of this repository.

## Status of every new analysis

All five experiments are **exploratory robustness analyses**. They were designed after the original results
were known. None of them is confirmatory. The confirmatory analyses of the
paper remain:
- the pre-specified tests of Part 2 (B1–B4 in `src/transcomp_r/experiments/extension.py`);
- the pre-registered comparisons P1–P4 of Part 4 (`docs/preregistration_translator_arena.md`).

New outputs go only to `results/revision/`. No original result file is overwritten. After the run, a second
manifest is made and compared with `MANIFEST_before_run.txt`.

## Findings already known before this plan (not new)

- The AUC of the frozen model (T0) in each of the 31 evaluation cohorts, with sample-level stratified bootstrap
  CIs (`results/transfer_panel/table2_transfer.csv`).
- The pooled AUC in the four sarcopenia cohorts: 0.55 (0.45–0.64). Its sensitivity without GSE226151: 0.59
  (`results/robustness/robustness_table.csv`).
- Category medians, the category tests and their sensitivity without Zuo or LeanMass.
- The arena: overall scores of 47 references, the T5 random null, the bootstrap CIs, the duplicate check and the
  leave-one-cohort-out analysis (`results/preregistered/translator_arena/` and `audit/`).
- From earlier checks of the results:
  - median AUC of paired cohorts 0.61, against 0.74 for unpaired cohorts;
  - the platform confound (RNA-seq only: p = 0.095);
  - 40 of 47 references rank aging above sarcopenia;
  - the rank of T0 depends on the aggregation (4th–11th);
  - nested-CV AUC in Zuo 0.82.
- Gene coverage of each cohort (Perez/GSE167186 67.8%).
- Mean ages by group in the two new sarcopenia cohorts (cases older by about 4 years).

## Not known before the run

- Participant-level CIs and within-person statistics.
- The study-cluster sensitivity.
- The stratified AUC and the meta-analysis.
- The retained loading energy and score fidelity.
- The matched-dimensionality arena.
- The age-adjusted AUCs.

## Definitions used throughout

- Frozen model: logistic model on PC3+PC4+PC6 fitted on GSE111016 only, scores standardized with the GSE111016
  mean and SD (`transfer_scores`), applied unchanged. Gene-level z-scoring is done within each cohort (as in
  the paper).
- Seeds: bootstrap seed 2026, 2,000 resamples, percentile intervals, unless stated otherwise.
- Study cluster (fixed now, from the GEO series records only): cohorts whose GEO record has the same contact
  person **or** the same contact institute form one cluster. Clusters with more than one cohort:

  | Cluster | Cohorts |
  |---|---|
  | Nestlé (MEMOSA) | GSE111016 (training), GSE111006, GSE111010 |
  | Wageningen | GSE117525, GSE144304, GSE159217 |
  | INRA | GSE136344, GSE174106 |
  | AbbVie contact | GSE157585, GSE157712 |
  | Buck Institute | GSE14901, GSE167186 (Perez), GSE8479 |
  | Mayo Clinic | GSE249921, GSE97084, GSE9103 |

  Every other cohort is its own cluster. A shared cluster means *possible* dependence (shared lab, protocol or
  participants). It does not prove participant overlap.

## Experiment 1: dependency-aware uncertainty

**Question.** Do the CIs and tests change when the bootstrap respects (a) the pairing of the 10 before/after
cohorts and (b) cohorts that come from the same source?

**Inclusion.** The 10 paired cohorts: GSE113165, GSE14901, GSE157585, GSE186045, GSE21496, GSE224900, GSE24215,
GSE277819, GSE310858, GSE5110. In each, every `pair_id` has exactly one case and one control (checked).

**1a. Participant bootstrap.**
- For each paired cohort, compute the unpaired AUC of the frozen model (unchanged point estimate).
- Give its 95% CI under (i) the original stratified sample bootstrap and (ii) a participant bootstrap that
  resamples `pair_id` with replacement and keeps both samples.

**1b. Within-person statistic.**
- Paired concordance: the share of participants whose case-sample probability exceeds their control-sample
  probability (ties count 0.5).
- 95% CI from the participant bootstrap.
- Exact two-sided sign test against 0.5 (ties dropped). Wilcoxon signed-rank on the paired differences as
  secondary.

**1c. Arena with participant resampling.**
- Repeat the arena audit bootstrap (1,000 draws, seed 26 stream as in `arena_audit.py`), with participants
  resampled in the paired cohorts and cases/controls resampled within the other cohorts.
- Report the CIs of T0, T6, T0 − T6, T0 − T5 mean and the percentile of T0 in the T5 null.

**1d. Study clusters.**
- Recompute the two category tests of the paper (Mann–Whitney, aging vs sarcopenia and disease-related
  weakness vs sarcopenia, Holm over the two) after collapsing cohorts of the same cluster *within the same
  category* into one unit (mean AUC).
- Separately, for the generalization question, report the frozen model's stratified AUC (Experiment 2 method)
  in the cohorts outside the training cohort's cluster (GSE226151, GSE167186).

**Interpretation rule.** A conclusion changes if:
- a CI that excluded 0.5 (or 0) now includes it, or the reverse;
- a Holm-adjusted category p crosses 0.05;
- the T0 − T6 CI or the T0 percentile CI changes side of the stated thresholds (0; the 95th percentile).

Otherwise the conclusion is unchanged.

## Experiment 2: stratified external validation

**Cohorts.** Primary: the four cohorts of the paper's pooled AUC (GSE111006, GSE111010, GSE226151,
GSE167186). Sensitivity: the same plus GSE174106 (the fifth sarcopenia cohort of the panel).

**2a. Stratified AUC.**
- The AUC counted over case–control pairs from the same cohort only: Σ_c n1c·n0c·AUC_c / Σ_c n1c·n0c.
- 95% CI by bootstrap of cases and controls within each cohort.

**2b. Random-effects meta-analysis.**
- Per-cohort logit(AUC), with variance from the Hanley–McNeil (1982) standard error by the delta method.
- DerSimonian–Laird τ², and a Hartung–Knapp–Sidik–Jonkman CI (t with k − 1 df), because k is 4–5.
- Also: the fixed-effect estimate, Cochran's Q and its p, I², τ², and the 95% prediction interval.
- Results are back-transformed to the AUC scale.

**2c.** Leave-one-cohort-out of the stratified AUC.

**Assumptions to state.**
- Cohorts are exchangeable and independent. This is violated for GSE111006/GSE111010, which share the training
  study.
- logit(AUC) is approximately normal.
- The Hanley–McNeil variance assumes a binormal-like shape.
- With k = 4, τ² is poorly estimated. Heterogeneity tests have low power.

**Interpretation rule.** The current conclusion (no reliable discrimination of sarcopenia in new cohorts) is
kept if the stratified AUC CI and the random-effects CI both include 0.5. It is revised to "weak
discrimination" if both lower limits exceed 0.5.

## Experiment 3: retained component loading

**3a. Retained loading energy.**
- For every cohort c (32, including training) and component k = 1…7:
  R_kc = Σ_{j ∈ G_c} q_jk² / Σ_{j ∈ G_ref} q_jk².
- G_c is the set of genes actually used in that cohort's projection.
- A component is called materially reduced if R_kc < 0.80 (threshold fixed now).

**3b. Score fidelity.**
- In the training cohort (full gene set), correlate each PC_k score computed with all genes with the same score
  computed only on G_c.
- Do the same for the frozen model's linear predictor. Material effect if r < 0.90.

**3c. Gene-restricted retraining.**
- For GSE167186 (Perez) and every other evaluation cohort with coverage below 90%: refit the training-cohort
  model on PC3+PC4+PC6 computed on G_c only (training labels only).
- Apply it to cohort c. Compare its AUC with the frozen model's AUC. Bootstrap CI of the difference (paired, same
  resamples).

**3d.**
- Spearman correlation across the 31 evaluation cohorts between min_k∈{3,4,6} R_kc and (i) AUC and (ii) |AUC − 0.5|.
- Also within RNA-seq cohorts only.
- Descriptive. No causal reading: coverage is confounded with platform and gene filtering.

**Interpretation rule.** Missing genes are judged not to affect the conclusions if PC3/PC4/PC6 keep R ≥ 0.80 and
score fidelity r ≥ 0.90 in Perez, and the gene-restricted model gives an AUC whose CI overlaps the frozen one.

## Experiment 4: matched-dimensionality arena

**References.**
- Re-run with exactly three components: every trainable reference (T1, T2, T3, T4, T6).
- T0 already has three; T5 random references already have three; both are unchanged.
- T7 (GTEx aging axis) and T8 (OXPHOS score) are fixed, untrained scores. They are reported as a separate category,
  unchanged.

**Candidate components.** Those of the original arena (80%-variance rule; seven PCs of GSE111016 for T6). If a
reference has fewer than three, the leading three PCs of the same fit are used.

**Rule B (primary): the authors' selection procedure, forced to three.**
- On GSE111016 only, run the repeated LASSO of the paper (20 repeats × 5 folds, `c_grid_log10` and seed 12345 from
  `configs/analysis.yaml`) on the candidate components.
- Rank components by LASSO selection frequency.
- Break ties by the p-value in a logistic GLM fitted on GSE111016 on all components whose frequency is at least
  that of the third-ranked component. Break further ties by the lower component index.
- Take the top three.
- Check of the rule: on T1 (all seven OSD-103 PCs) it should return PC3, PC4 and PC6 (the paper's selection). If
  it does not, this is reported and Rule B is still used.

**Rule A (secondary): label-free.** The first three components by explained variance.

**Evaluation.**
- Identical to the arena: same 31 cohorts, same logistic model (C = 1e6, training-cohort standardization),
  overall score = mean of eight category medians.
- No evaluation-cohort outcome is used to choose components.

**Report.**
- All overall scores.
- T0's rank among trained references.
- T0 − T6(3) with the arena-audit bootstrap CI.
- Group medians (P3 analogue) for spaceflight muscle, spaceflight non-muscle and Earth muscle.
- The T5 null, unchanged.

**Interpretation rule.** The conclusion "no detectable advantage of the paper's spaceflight model" is weakened if,
under matched dimensionality (Rule B):
- T0 ranks first among trained references; or
- the T0 − T6(3) CI excludes 0 in T0's favour.

It is otherwise unchanged. If matched spaceflight references improve as a group over Earth references, this is
reported as a change in P3.

## Experiment 5: age-related confounding feasibility

**5a. Inventory.**
- For each of the 31 cohorts, record: whether individual age is available (as parsed from GEO / the
  authors' sheets), its completeness, whether age defines the outcome (aging category), and whether the design is
  paired (age constant within the comparison).

**Eligibility for adjustment** (fixed now):
- unpaired;
- not in the aging category;
- age known for ≥ 90% of samples;
- at least 4 per group.

No imputation.

**5b. For eligible cohorts.**
- Age gap (case − control mean, and Hedges' g).
- AUC of age alone.
- Covariate-adjusted AUC of the frozen model (Janes & Pepe): regress the model's linear predictor on age in the
  controls (linear), take residuals for all samples, then AUC of the residuals.
- Bootstrap CI (stratified, 2,000, seed 2026) and the change from the unadjusted AUC.

**5c.** Ineligible cohorts are listed with the reason. The aging category is not age-adjusted, because age is its
outcome.

**Interpretation rule.**
- If adjusted AUCs in the disease or frailty cohorts fall by ≥ 0.05 on average, the text says that part of the
  signal in those categories may reflect age.
- If they stay within 0.05, the text says age adjustment, where possible, did not change them.
- Either way, this covers only the eligible cohorts.

## Manuscript corrections planned (text, no new data)

- Frozen coefficients versus within-cohort gene standardization: cohort-level, not single-patient, evaluation.
- Statements proportional to the evidence: "did not show reliable discrimination", "no detectable advantage",
  "reproduced".
- Report the duplicate audit: identical sample IDs (none) and near-identical profiles within platform (none above
  r = 0.90). Neither proves participant independence across studies from the same lab.
- Report the leave-one-cohort-out analysis.
- Secondary-data ethics statement based on the data sources (public, de-identified GEO/OSDR/GTEx-derived data). No
  claim of a formal IRB exemption.

## Reporting rules

- Every result above is reported, favourable or not.
- Hypotheses, metrics and thresholds above are not changed after the run.
- Any deviation (a bug fix, a cohort that fails to load) is logged in `results/revision/DEVIATIONS.md` with the
  reason.
