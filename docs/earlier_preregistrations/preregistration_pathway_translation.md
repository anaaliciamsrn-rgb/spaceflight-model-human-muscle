# Pre-registration: does translation work better at pathway level than at component level?

**Written on 2026-10-13, before any pathway score was computed.** The
analysis script is written together with this plan and both are hashed before
the first run; the hashes are recorded in
`results/preregistered/pathway_translation/run_info.txt`.

## Motivation

Three results in this repository, and the published literature, point the same
way.

**From this repository.** The mouse components do not transfer. Which
component is associated with human muscle decline changes with the cohort
(GSE111016 → PC4/PC6; GSE226151 → PC3, reversed; GSE167186 → PC2/PC5;
GSE144304 → PC1/PC3), with the phenotype, and with the gene set used
(re-deriving the mouse PCA on the five-cohort gene intersection removes the
significance of PC3 and PC6 even in the discovery cohort). A component is a
vector of ~12,000 gene weights; this is exactly the kind of object that is
unstable across cohorts and platforms.

**From the literature.** Gene-level signatures of muscle ageing transfer
poorly between mouse and human (fewer than 5 % of significant GO/KEGG terms
shared in a direct comparison, Aging 2024, doi:10.18632/aging.206382), while
*pathway*-level signals do transfer: suppressed mitochondrial gene expression
and electron-transport complex I are reported as common to rat, mouse and
human sarcopenia (Int J Mol Sci 2024, PMC11477305), and reduced mitochondrial
oxidative capacity is the strongest molecular signature of sarcopenia across
the three MEMOSA populations, which are exactly the three original cohorts
used here (Nat Commun 2019, PMC6925228). Rodent models are reported to
reproduce human mitochondrial changes, with inflammation conserved at pathway
but not gene level (PMC7881157).

**Hypothesis.** The translatable unit between mouse spaceflight and human
muscle decline is a *pathway programme*, not a principal component. If so,
pathway scores should (i) be associated with case status more consistently
across cohorts than any component, and (ii) carry the association that the
components carry, rather than the reverse.

This is a methodological claim about TransComp-R, and it is falsifiable: if
pathway scores are no more consistent than components, the hypothesis is
wrong.

## Data

No new data. The cohorts already in the repository, each compared as
sarcopenia (or frailty) vs healthy older controls, preprocessed exactly as in
Experiment B (extra groups removed before preprocessing):

| Cohort | Case vs control | n |
|---|---|---|
| GSE111016 | sarcopenia vs control | 20 / 20 |
| GSE111006 | sarcopenia vs control | 4 / 28 |
| GSE111010 | sarcopenia vs control | 9 / 14 |
| GSE226151 | sarcopenia vs healthy aged | 20 / 20 |
| GSE167186 | sarcopenia vs old healthy | 24 / 29 |
| GSE144304 | (pre-)frail vs fit | 24 / 30 |

GSE144304 is a different phenotype (frailty) and is analysed separately
throughout, never pooled with the five sarcopenia cohorts.

Mouse reference: OSD-103, 6 flight vs 6 ground, as in the paper.

## Pathways (fixed in advance)

Five programmes, chosen from the literature cited above **before** looking at
any score, with MSigDB Hallmark as the source so that the sets are not tuned
here:

| Programme | Gene set | Predicted direction in cases |
|---|---|---|
| Oxidative phosphorylation | HALLMARK_OXIDATIVE_PHOSPHORYLATION | **down** |
| Fatty-acid metabolism | HALLMARK_FATTY_ACID_METABOLISM | down |
| Inflammatory response | HALLMARK_INFLAMMATORY_RESPONSE | **up** |
| Interferon gamma response | HALLMARK_INTERFERON_GAMMA_RESPONSE | up |
| Proteolysis (UPR/degradation proxy) | HALLMARK_UNFOLDED_PROTEIN_RESPONSE | up |

Primary programme: **oxidative phosphorylation**, the one with the strongest
prior support. The other four are secondary and carry a Holm correction
across the four.

If a gene set cannot be retrieved online, the run aborts rather than
substituting another set.

**Pathway score** of a sample = mean z-scored expression of the genes of that
set present in the cohort (the cohort-wise per-gene z-score already computed
by the repository pipeline). This is the simplest possible definition and is
fixed here.

## Analyses

**H-A (primary). Consistency of the pathway score vs the components.**
For the five sarcopenia cohorts, random-effects meta-analysis of Hedges' g
(case − control) for the OXPHOS score, and for each of PC1–PC7.
- **Prediction:** the OXPHOS score has a pooled effect with p < 0.05 **and**
  I² lower than that of the component with the largest |pooled g|.
- Secondary: the same for the other four programmes, Holm-corrected.

**H-B. Does the pathway score survive where components fail?**
Logistic regression per cohort, case ~ OXPHOS score (standardised) + age +
sex where recorded, pooled by random effects; leave-one-cohort-out.
- **Prediction:** pooled OR per SD < 1 with p < 0.05, and the direction is
  negative in at least 4 of the 5 cohorts.

**H-C. Independent phenotype.** The same OXPHOS test in GSE144304
((pre-)frail vs fit), one-sided for a negative effect, α = 0.05. This cohort
contributed nothing to the choice of pathways.
- **Prediction:** negative coefficient, one-sided p < 0.05.
- Power for g = −0.5 with 24 vs 30 is about 0.57, so a null here is
  inconclusive and will be reported as such.

**H-D. Does the mouse carry the same programme?** In OSD-103, the same five
pathway scores, flight vs ground (two-sided t-test, n = 6 vs 6).
- **Prediction:** OXPHOS lower in flight.
- This is the step that makes the translation claim: a programme that moves in
  the mouse perturbation *and* in human disease is translatable in a sense
  that a principal component is not.

**H-E. Pathway-restricted TransComp-R (the methodological test).**
Re-derive the mouse components using **only** the genes of the five
programmes (authors' transposed-PCA convention, 80 % variance rule), project
every human cohort onto those components, and run the repository's standard
nested cross-validation and fixed-component GLM.
- **Prediction:** the pathway-restricted components transfer better than the
  published full-gene components, measured as the transfer AUC from
  GSE111016 to the pooled independent cohorts (point estimate higher, and the
  bootstrap difference reported with its 95 % CI).
- This is the weakest-powered prediction and is labelled exploratory-confirmatory:
  a difference in AUC of this size will not be decisively resolved with these
  sample sizes, and the CI will be reported whatever it shows.

## Interpretation rules

- **H-A and H-B both succeed:** evidence that the translatable unit is the pathway, not the component. Report as the main finding, with the caveat that the pathways were chosen from literature that includes three of these cohorts (MEMOSA), so the five-cohort result is not fully independent; **H-C in GSE144304 is the independent check**.
- **H-C succeeds as well:** the programme transfers to a different phenotype and an unused cohort. This would be the substantial result.
- **H-A succeeds but H-C fails:** the programme tracks sarcopenia but not frailty, or the test is underpowered. Report as partial.
- **H-A fails:** the pathway hypothesis is wrong; the instability is not solved by moving to pathways. Report as a negative result and stop.
- **H-D fails (OXPHOS not lower in flight):** the mouse perturbation does not carry the programme, which would undercut the whole translation premise regardless of the human results. Report prominently.

**Known confound, stated in advance.** The MEMOSA paper that motivates the
OXPHOS prediction analysed GSE111016, GSE111006 and GSE111010. A positive
result in those three cohorts is therefore partly expected by construction and
is **not** independent evidence. The independent parts of this plan are
GSE226151, GSE167186 (H-A, H-B) and GSE144304 (H-C), and the mouse (H-D).

No analysis choice above will be changed after the results are seen. Anything
added later will be labelled exploratory.
