# Exploratory analyses for the manuscript

Written on 2026-11-25, before running exploratory.py. These analyses are POST HOC: the 47 x 31 AUC
matrix and the category medians of the original model were already known. They cannot be called
pre-registered. All three are reported, whatever the result.

A. Reference or cohort? In the 47 x 31 AUC matrix, how much of the variance (two-way additive
   decomposition of sums of squares) is explained by the evaluation cohort and how much by the
   reference? Repeat for muscle references only (T0, T1, T2, T4). No prediction about the exact share.

B. Do the Singapore labels matter? Shuffle the sarcopenia labels of GSE111016 1000 times, refit the
   original model (T0: PC3+PC4+PC6) and recompute the overall score and each category median.
   Compare the real model with this null (one-sided p, +1 correction). Same for the human-only model (T6).
   Holm correction over the 8 categories.

C. Does the model detect aging better than sarcopenia? Difference between category medians of T0
   (aging - sarcopenia, disease weakness - sarcopenia), with a stratified bootstrap over samples
   (2000 draws) and, because cohorts are the real unit, an exact Mann-Whitney test over cohorts.
   Sarcopenia = all 5 cohorts; sensitivity without GSE174106 (different definition).

Seed 2026.
