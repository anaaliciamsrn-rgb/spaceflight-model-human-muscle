# Pre-registration: PC2 in an independent cohort (GSE144304)

**Written on 2026-10-13, before the expression data of GSE144304 were
downloaded or inspected.** Only the GEO series matrix (sample metadata:
group, sex, age, physical-performance measures) had been read, to define the
groups below. The SHA-256 of this file and of the analysis script are recorded
in `results/preregistered/pc2_GSE144304/run_info.txt` at run time.

**Hash record.** Before the counts were downloaded (2026-10-13 15:41 UTC) the
two files hashed to:

```
77e8f4bc6b31e73f971564c840371555b0422cac004869f067b96832089ce811  docs/preregistration_pc2_GSE144304.md
63a96e3001972e6406ce06dbc24d43e795377b13ea09ce4b8684e3c8e3257f6b  scripts/preregistered/pc2_preregistered_test.py
```

After the analysis had been run, both files were edited once, to move the
output from `results/exploratory/` to `results/preregistered/` (the test is
confirmatory, not exploratory). No analysis choice, group definition,
threshold or hypothesis was changed, and re-running after the edit reproduced
the results exactly (coefficient 0.1340, one-sided p = 0.6715). The hashes in
`run_info.txt` are therefore the post-edit ones; the pre-data hashes above are
what fix the plan.

## Background

In the five sarcopenia cohorts analysed in this repository, mouse component
PC2 (published Q_mouse, Ball et al. 2026) was lower in sarcopenia in every
cohort:

- pooled Hedges' g = −0.44 (random effects), p = 0.004, I² = 0 %;
- age/sex-adjusted OR per SD = 0.65, p = 0.018.

PC2 is also the mouse axis that separates spaceflight from ground animals
(lower in flight). Its high end is enriched for oxidative phosphorylation and
fatty-acid metabolism, and its low end for interferon response.

This hypothesis was generated post hoc. Corrected for choosing the best of 7
components, PC2 is not better than random axes (p ≈ 0.08–0.22). It therefore
needs an independent test.

## Cohort

GSE144304, *Muscle function in fit and (pre-)frail males and females*.

- Tissue: vastus lateralis.
- Assay: RNA-seq (NextSeq 500), author-supplied htseq counts
  (`GSE144304_JoinedCounts.txt.gz`).
- Groups in GEO (`group:`):
  - Fit: 30 (15 F / 15 M);
  - Frail: 24 (11 F / 13 M), i.e. (pre-)frail by Fried criteria;
  - Young: 26.
- This cohort was not used in any earlier analysis.

Frailty is related to, but not the same as, sarcopenia. A null result may
therefore reflect the phenotype difference as well as a false hypothesis.

## Analysis plan (fixed before seeing expression data)

**Samples.** Old participants only: `group: Frail` (case) vs `group: Fit`
(control). The 26 young participants are removed **before** preprocessing,
following the same rule as Experiment B. No other exclusion. The `logitgroup`
field is not used.

**Preprocessing.** Identical to the repository pipeline:

1. Drop htseq summary rows (`__*`).
2. Map Ensembl gene IDs (version suffix removed) to symbols with
   `data/raw/human_ensembl_to_symbol.csv` (NCBI gene_info), upper-casing
   symbols.
3. Low-count filter: ≥ 10 reads in ≥ 2 samples.
4. log2(x+1).
5. Per-gene z-score over the 54 retained samples.
6. Average duplicate symbols.

**Projection.** PC2 score = expression × published Q_mouse PC2, on shared genes.

**Primary hypothesis.** PC2 is lower in Frail than in Fit.

- **Primary test:** logistic regression `frail ~ PC2 (standardised) + age + sex`; one-sided Wald test of a negative PC2 coefficient, α = 0.05.
- **Success** = coefficient < 0 and one-sided p < 0.05.
- **Expected effect:** Hedges' g ≈ −0.4.
- **Power:** about 0.48 for g = −0.44 with 24 vs 30. A non-significant result is therefore **inconclusive**, not evidence against PC2. Effect size and 95 % CI will be reported either way.

**Secondary analyses.** Reported regardless of outcome, with Holm correction
across the three correlations:

- **S1:** unadjusted Hedges' g (Frail − Fit) and Mann–Whitney p.
- **S2:** Spearman correlation of PC2 with physical performance in the 54 old participants. Predicted signs: positive with SPPB and mean grip strength, negative with 400-m walk time.
- **S3:** sex-stratified Hedges' g.
- **S4:** the paper's fixed PC3+PC4+PC6 GLM, Frail vs Fit (no directional prediction; for comparison).

**Interpretation rules.**

- **Primary success:** the result supports PC2 as a component that translates across cohorts and phenotypes. It still requires confirmation in a cohort with diagnosed sarcopenia.
- **Primary failure with g in the predicted direction:** inconclusive (underpowered).
- **g in the opposite direction:** counts against the PC2 hypothesis.

No change to this plan will be made after the data are seen. Any additional
analysis will be labelled as exploratory.
