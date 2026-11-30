# Pre-registration: translator arena

**Written on 2026-10-26, before any of the translators below (other than the
paper's own model) were evaluated on the transfer panel.** The analysis script
is written together with this plan; both are hashed before the first run and
the hashes are recorded in `results/preregistered/translator_arena/run_info.txt`.

## Question

The transfer panel (README section 5f; 31 human vastus lateralis evaluation
cohorts plus the GSE111016 training cohort) showed that the paper's model,
built from **spaceflight mouse quadriceps** components, ranks cases above
controls well for ageing (median AUC 0.79) and disease-related weakness (0.80)
but not for sarcopenia vs age-matched controls (0.56).

The cross-species literature that uses TransComp-R (Brubaker and colleagues,
2020-2026) never asks the decisive question: **does the mouse reference add
anything that a simpler or non-spaceflight reference would not?** If random
mouse axes, a mouse ageing/disuse reference, or a purely human signature
transfer as well, the translation result is generic. If the spaceflight
reference beats them, spaceflight carries human-relevant information that is
not available otherwise.

## Translators (each produces one score per human sample)

Trained translators: a logistic model on the translator's axes, fitted on
**GSE111016 only** (sarcopenia vs control; the paper's discovery cohort),
then applied unchanged to every other cohort. Untrained translators: a fixed
score with a fixed sign set from the literature.

| ID | Translator | Source | Type |
|---|---|---|---|
| T0 | Paper model: published Q_mouse PC3+PC4+PC6 | Ball et al. 2026 (OSD-103 quadriceps, spaceflight) | trained |
| T1 | Published Q_mouse, all 7 PCs | Ball et al. 2026 | trained |
| T2 | Other **spaceflight muscle** references (each muscle's own PCA, 80 % rule, all PCs) | NASA OSDR muscle datasets used in `scripts/exploratory/reference_sensitivity.py` | trained, one per dataset |
| T3 | **Spaceflight non-muscle** references (liver, kidney, spleen, thymus, skin, ...) | NASA OSDR panel (`scripts/exploratory/download_osdr_multitissue.py`) | trained, one per dataset |
| T4 | **Earth mouse muscle** references: hindlimb unloading (GSE237099), denervation time course (GSE312514), aged-mouse diet model (GSE305875) | GEO | trained, one per dataset |
| T5 | **Random mouse-like axes**: 3 random directions in the span of OSD-103 (same construction as the authors' gene scores), 500 draws | null for T0 | trained, one per draw |
| T6 | **Human-only baseline**: the 7 leading PCs of GSE111016 itself (no mouse) | GSE111016 | trained |
| T7 | **Human muscle ageing axis** from GTEx v8 (age effect per gene adjusted for sex, Hardy scale, ischaemic time, RIN; ~800 donors; none of them in the panel) | GTEx | untrained, sign: higher = older |
| T8 | Oxidative-phosphorylation score (Hallmark), sign: lower = case | MSigDB; MEMOSA (Migliavacca 2019) | untrained |

Every translator is evaluated with the same metric on the same samples: the
AUC of its score for case vs control in each cohort (case = more impaired /
older / disused / diseased; before training for exercise), with the case/control
definitions already fixed in the panel. GSE111016 is excluded from evaluation
for every translator, because it is the training cohort of the trained ones.

## Pre-specified comparisons (primary)

For each translator, the **category score** is the median AUC over the
cohorts of a category (categories as in Table 2 of the panel). The
**overall score** is the mean of the category scores (each category weighted
equally, so the many ageing cohorts do not dominate).

- **P1 — Is the spaceflight model better than random mouse axes?** Percentile
  of T0's overall score within the 500 T5 draws. Spaceflight-specific signal
  is supported if T0 exceeds the 95th percentile.
- **P2 — Is OSD-103 special among spaceflight muscles?** Rank of T1 among
  T1 + T2 by overall score.
- **P3 — Spaceflight vs Earth vs non-muscle.** Median overall score of T2
  (spaceflight muscle) vs T4 (Earth muscle) vs T3 (spaceflight non-muscle).
  Prediction: spaceflight muscle > non-muscle.
- **P4 — Does the mouse beat human-only references?** Overall score of
  T0/T1 vs T6 (human sarcopenia PCs) and T7 (human ageing axis).
  Prediction from the panel: for ageing cohorts, T7 will be at least as good as
  T0; the interesting question is whether T0 beats T7 for **disease-related
  weakness** and **disuse**, i.e. whether the mouse spaceflight response
  contains something that human ageing does not.

## Exploratory (labelled as such)

- **Cohort taxonomy.** For each evaluation cohort, the case − control
  direction in the 7-dimensional published mouse space (Hedges' g per PC).
  Cosine similarity between cohorts and hierarchical clustering: which human
  muscle states look alike in the spaceflight coordinate system? In particular,
  does sarcopenia cluster with ageing, with disuse or with disease?
- Category-level heat map of all translators.

## Interpretation rules

- **T0 does not exceed the T5 95th percentile (P1):** the paper's transfer
  pattern is generic to any model trained on GSE111016 in the mouse span;
  spaceflight-specific translation is not supported. Report prominently.
- **T7 ≥ T0 in every category (P4):** a human ageing axis explains the
  transfer; the mouse adds nothing measurable here.
- **T0 > T5 95th percentile and T0 > T7 in disease or disuse:** the spaceflight
  reference carries human-relevant information beyond generic and ageing
  signal, in those categories. This would be the substantive finding.

**Known limitations, stated in advance.**

- AUCs within one cohort are not independent across translators.
- Cohort-level AUCs have wide intervals for small cohorts.
- Categories contain 1–9 cohorts.
- T2–T4 references differ in size, mission and preprocessing.
- T7 and T8 are untrained, the others are trained on a single 40-sample cohort; that asymmetry favours untrained human axes and is reported, not corrected.

No translator definition, metric or comparison above will be changed after
results are seen. Anything added later is labelled exploratory.
