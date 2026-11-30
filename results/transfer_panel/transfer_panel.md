# Transfer panel: the paper's fixed PC3+PC4+PC6 model across vastus lateralis cohorts

Model trained on GSE111016 only and applied unchanged. Case = more impaired / older / disused / diseased state. AUC > 0.5 = the model ranks cases above controls in the discovery direction. Exploratory; endpoints other than sarcopenia are different tasks and must not be pooled.

## Table 1. Datasets

| Dataset | Category | Role | Contrast | Case / control | Sex | Muscle | Assay | Q_mouse coverage |
|---|---|---|---|---|---|---|---|---|
| GSE111016 | sarcopenia | discovery (training cohort) | sarcopenia vs non-sarcopenic older adults | 20 / 20 | male | vastus lateralis (GEO) | RNA-seq | 100.0% |
| GSE111006 | sarcopenia | original validation | sarcopenia vs non-sarcopenic older adults | 4 / 28 | male | vastus lateralis (GEO) | RNA-seq | 100.0% |
| GSE111010 | sarcopenia | original validation | sarcopenia vs non-sarcopenic older adults | 9 / 14 | male | vastus lateralis (GEO) | RNA-seq | 100.0% |
| GSE167186 | sarcopenia | Experiment B extension | sarcopenia vs non-sarcopenic older adults | 24 / 29 | male | vastus lateralis (Perez 2022) | RNA-seq | 67.8% |
| GSE226151 | sarcopenia | Experiment B extension | sarcopenia vs non-sarcopenic older adults | 20 / 20 | 50% female | skeletal muscle; vastus lateralis per secondary sources, not in GEO record | RNA-seq | 95.4% |
| GSE100281 | disease_related_weakness | transfer panel (new) | stable COPD patients (case) vs healthy age- and gender-matched controls (control), unpaired | 79 / 16 | not recorded | vastus lateralis | microarray | 86.0% |
| GSE113165 | disuse_bed_rest | transfer panel (new) | post 5-day bed rest (case) vs pre bed rest (control), paired, young + old adults | 28 / 28 | 26 M / 30 F | vastus lateralis | RNA-seq | 96.7% |
| GSE117525 | frailty | transfer panel (new) | (pre-)frail older adults vs healthy older adults, baseline (pre-training) biopsies | 61 / 73 | 88 M / 46 F | vastus lateralis | microarray | 97.6% |
| GSE136344 | ageing | transfer panel (new) | healthy old men vs healthy young men (metabolic-syndrome group excluded) | 12 / 11 | male | vastus lateralis | microarray | 76.5% |
| GSE1428 | ageing | transfer panel (new) | older (70-80 y) vs young (18-25 y) healthy men | 12 / 10 | male | vastus lateralis | microarray | 72.4% |
| GSE144304 | frailty | transfer panel (new) | (pre-)frail older adults vs fit older adults | 24 / 30 | 28 M / 26 F | vastus lateralis | RNA-seq | 92.3% |
| GSE14901 | disuse_immobilization | transfer panel (new) | 14 days unilateral leg immobilization (case) vs pre-immobilization baseline (control), paired | 24 / 24 | 24 M / 24 F | vastus lateralis | microarray | 93.1% |
| GSE157585 | exercise_training | transfer panel (new) | before 14-week progressive resistance training (case) vs after training (control), placebo arm (plaPRT) only, paired, older adults >= 65 y | 24 / 24 | not recorded | vastus lateralis | RNA-seq | 97.1% |
| GSE157712 | disease_related_weakness | transfer panel (new) | non-dialysis CKD (eGFR < 30) patients (case) vs healthy controls (control), unpaired | 7 / 7 | 11 M / 3 F | vastus lateralis | RNA-seq | 96.5% |
| GSE159217 | ageing | transfer panel (new) | older vs young healthy men | 18 / 20 | male | vastus lateralis | RNA-seq | 92.3% |
| GSE164471 | ageing | transfer panel (new) | older (age >= 60) vs young (age <= 40) healthy adults; ages 41-59 dropped | 22 / 17 | 24 M / 15 F | vastus lateralis | RNA-seq | 97.9% |
| GSE174106 | sarcopenia | transfer panel (new) | sarcopenic (ALM loss) vs ALM gain + stable high ALM, ~80-year-old adults | 22 / 40 | 33 M / 29 F | vastus lateralis | RNA-seq | 96.2% |
| GSE175495 | ageing | transfer panel (new) | older (60-85 y) vs young (20-35 y) healthy active men, skeletal muscle only | 12 / 12 | male | vastus lateralis | RNA-seq | 96.3% |
| GSE186045 | disuse_bed_rest | transfer panel (new) | post 35-day head-down-tilt bed rest (case) vs pre bed rest (control), paired, bed-rest-only arm | 6 / 6 | 10 M / 2 F | vastus lateralis | RNA-seq | 93.4% |
| GSE21496 | disuse_unloading | transfer panel (new) | 48 h unilateral lower limb suspension (case) vs baseline (control), paired | 7 / 7 | male | vastus lateralis | microarray | 93.1% |
| GSE224900 | disuse_bed_rest | transfer panel (new) | post 5-day bed rest (case) vs pre bed rest (control), fasted pre-clamp biopsies, placebo arm, paired | 9 / 9 | 8 M / 10 F | vastus lateralis | RNA-seq | 94.2% |
| GSE24215 | disuse_bed_rest | transfer panel (new) | basal vastus lateralis after bed rest (case) vs basal before bed rest (control), paired | 10 / 10 | male | vastus lateralis | microarray | 94.1% |
| GSE249921 | ageing | transfer panel (new) | older (65-85 y) vs young (20-35 y) healthy adults, resting pre-exercise biopsies | 50 / 30 | 41 M / 39 F | vastus lateralis | RNA-seq | 97.7% |
| GSE262824 | disease_related_weakness | transfer panel (new) | severe heart failure patients (case) vs healthy controls (control), unpaired | 58 / 20 | 55 M / 23 F | vastus lateralis | RNA-seq | 96.4% |
| GSE27536 | disease_related_weakness | transfer panel (new) | COPD patients before training (case) vs healthy sedentary subjects before training (control), unpaired | 15 / 12 | not recorded | vastus lateralis | microarray | 96.1% |
| GSE277819 | exercise_training | transfer panel (new) | before 10-week resistance training (case) vs after training, 4-set leg (control); paired, older men and women (~69 y) | 27 / 27 | not recorded | vastus lateralis | RNA-seq | 95.8% |
| GSE310858 | disuse_bed_rest | transfer panel (new) | vastus lateralis after 20-21 days head-down bed rest (case) vs before bed rest (control), paired | 12 / 12 | male | vastus lateralis | RNA-seq | 95.2% |
| GSE5110 | disuse_immobilization | transfer panel (new) | 48 h knee immobilization (case) vs pre-immobilization (control), paired (inferred) | 5 / 5 | male | vastus lateralis | microarray | 93.1% |
| GSE78929 | disease_related_weakness | transfer panel (new) | ICU-acquired weakness survivors at month 6 post-ICU (case) vs healthy controls (control), unpaired | 10 / 8 | 8 M / 10 F | vastus lateralis | microarray | 97.6% |
| GSE8479 | ageing | transfer panel (new) | baseline healthy older adults vs young adults (post-training samples excluded) | 25 / 26 | 25 M / 26 F | vastus lateralis | microarray | 91.8% |
| GSE9103 | ageing | transfer panel (new) | older (59-76 y) vs young (18-30 y) healthy sedentary adults | 10 / 9 | 12 M / 7 F | vastus lateralis | microarray | 95.3% |
| GSE97084 | ageing | transfer panel (new) | older (65-80 y) vs young (18-30 y) sedentary healthy adults at baseline (pre-training) | 23 / 29 | 28 M / 24 F | vastus lateralis | RNA-seq | 97.0% |

## Table 2. Transfer of the discovery model

| Dataset | Category | Stratum | Case / control | Transfer AUC [95% CI] | AUC p (BH) | PC3 g [95% CI] | PC4 g [95% CI] | PC6 g [95% CI] | GLM signs = discovery |
|---|---|---|---|---|---|---|---|---|---|
| GSE111006 | sarcopenia | all | 4 / 28 | 0.72 [0.46, 0.93] | 0.285 | +0.17 [-0.87, +1.22] | +0.28 [-0.77, +1.33] | +0.01 [-1.03, +1.06] | 3/3 |
| GSE111010 | sarcopenia | all | 9 / 14 | 0.56 [0.32, 0.79] | 0.722 | -0.20 [-1.04, +0.64] | +0.04 [-0.80, +0.88] | -0.40 [-1.24, +0.45] | 3/3 |
| GSE167186 | sarcopenia | all | 24 / 29 | 0.59 [0.43, 0.74] | 0.413 | +0.07 [-0.47, +0.61] | +0.27 [-0.27, +0.82] | +0.00 [-0.54, +0.54] | 3/3 |
| GSE174106 | sarcopenia | all | 22 / 40 | 0.44 [0.29, 0.59] | 0.602 | +0.01 [-0.51, +0.53] | -0.15 [-0.67, +0.37] | +0.19 [-0.33, +0.71] | 0/3 |
| GSE174106 | sarcopenia | men only | 11 / 22 | 0.44 [0.25, 0.67] | 0.715 | -0.17 [-0.90, +0.55] | -0.21 [-0.93, +0.52] | -0.12 [-0.84, +0.61] | 0/3 |
| GSE174106 | sarcopenia | women only | 11 / 18 | 0.46 [0.23, 0.68] | 0.790 | +0.21 [-0.55, +0.96] | -0.17 [-0.93, +0.58] | +0.52 [-0.25, +1.28] | 0/3 |
| GSE226151 | sarcopenia | all | 20 / 20 | 0.46 [0.28, 0.64] | 0.774 | -0.93 [-1.58, -0.28] | +0.59 [-0.04, +1.22] | +0.26 [-0.36, +0.88] | 0/3 |
| GSE226151 | sarcopenia | men only | 10 / 10 | 0.36 [0.14, 0.62] | 0.432 | -0.55 [-1.45, +0.34] | +0.20 [-0.67, +1.08] | +0.07 [-0.81, +0.95] | 0/3 |
| GSE226151 | sarcopenia | women only | 10 / 10 | 0.55 [0.28, 0.81] | 0.790 | -1.33 [-2.30, -0.36] | +0.82 [-0.10, +1.73] | +0.38 [-0.51, +1.26] | 0/3 |
| GSE117525 | frailty | all | 61 / 73 | 0.58 [0.48, 0.67] | 0.200 | -0.11 [-0.45, +0.23] | +0.48 [+0.14, +0.82] | +0.05 [-0.29, +0.39] | 3/3 |
| GSE117525 | frailty | men only | 35 / 53 | 0.52 [0.39, 0.65] | 0.792 | +0.05 [-0.38, +0.48] | +0.31 [-0.12, +0.74] | +0.24 [-0.19, +0.67] | 2/3 |
| GSE117525 | frailty | women only | 26 / 20 | 0.67 [0.51, 0.83] | 0.113 | -0.53 [-1.12, +0.06] | +0.79 [+0.19, +1.40] | -0.37 [-0.95, +0.22] | 2/3 |
| GSE144304 | frailty | all | 24 / 30 | 0.67 [0.52, 0.82] | 0.089 | +0.58 [+0.03, +1.12] | +0.14 [-0.40, +0.67] | +0.13 [-0.40, +0.67] | 3/3 |
| GSE144304 | frailty | men only | 13 / 15 | 0.72 [0.51, 0.90] | 0.112 | +0.86 [+0.09, +1.64] | +0.20 [-0.55, +0.94] | +0.37 [-0.38, +1.11] | 3/3 |
| GSE144304 | frailty | women only | 11 / 15 | 0.64 [0.41, 0.84] | 0.394 | +0.22 [-0.56, +1.00] | +0.15 [-0.63, +0.93] | -0.09 [-0.87, +0.69] | 3/3 |
| GSE136344 | ageing | all | 12 / 11 | 0.76 [0.54, 0.94] | 0.101 | -0.18 [-1.00, +0.64] | +0.81 [-0.04, +1.66] | -0.51 [-1.34, +0.32] | 3/3 |
| GSE1428 | ageing | all | 12 / 10 | 0.94 [0.83, 1.00] | 0.005 | -0.00 [-0.84, +0.84] | +1.24 [+0.32, +2.15] | -0.42 [-1.27, +0.43] | 3/3 |
| GSE159217 | ageing | all | 18 / 20 | 0.87 [0.75, 0.97] | 0.001 | -0.20 [-0.83, +0.44] | +0.70 [+0.04, +1.35] | -0.59 [-1.24, +0.06] | 3/3 |
| GSE164471 | ageing | all | 22 / 17 | 0.61 [0.42, 0.79] | 0.398 | -0.03 [-0.66, +0.60] | +0.30 [-0.33, +0.94] | -0.08 [-0.71, +0.55] | 3/3 |
| GSE164471 | ageing | men only | 14 / 10 | 0.61 [0.35, 0.86] | 0.500 | +0.15 [-0.66, +0.96] | -0.02 [-0.83, +0.79] | -0.01 [-0.83, +0.80] | 3/3 |
| GSE164471 | ageing | women only | 8 / 7 | 0.61 [0.29, 0.91] | 0.659 | -0.26 [-1.28, +0.76] | +0.73 [-0.32, +1.78] | -0.12 [-1.14, +0.89] | 1/3 |
| GSE175495 | ageing | all | 12 / 12 | 0.56 [0.33, 0.80] | 0.721 | +0.58 [-0.23, +1.40] | -0.40 [-1.20, +0.41] | -0.10 [-0.90, +0.70] | 3/3 |
| GSE249921 | ageing | all | 50 / 30 | 0.79 [0.68, 0.89] | 0.000 | -0.11 [-0.56, +0.35] | +0.72 [+0.25, +1.18] | -0.44 [-0.90, +0.01] | 3/3 |
| GSE249921 | ageing | men only | 26 / 15 | 0.75 [0.58, 0.90] | 0.032 | +0.38 [-0.26, +1.02] | +0.47 [-0.18, +1.11] | -0.06 [-0.69, +0.58] | 3/3 |
| GSE249921 | ageing | women only | 24 / 15 | 0.83 [0.69, 0.95] | 0.005 | -0.69 [-1.35, -0.03] | +0.96 [+0.28, +1.64] | -0.83 [-1.50, -0.16] | 3/3 |
| GSE8479 | ageing | all | 25 / 26 | 0.89 [0.79, 0.97] | 0.000 | -0.85 [-1.42, -0.28] | +1.66 [+1.03, +2.30] | -0.94 [-1.51, -0.36] | 3/3 |
| GSE8479 | ageing | men only | 13 / 12 | 0.92 [0.78, 1.00] | 0.005 | -0.96 [-1.79, -0.13] | +1.61 [+0.71, +2.51] | -1.25 [-2.11, -0.39] | 2/3 |
| GSE8479 | ageing | women only | 12 / 14 | 0.87 [0.72, 0.99] | 0.008 | -0.71 [-1.50, +0.09] | +1.62 [+0.73, +2.51] | -0.75 [-1.54, +0.05] | 3/3 |
| GSE9103 | ageing | all | 10 / 9 | 0.93 [0.77, 1.00] | 0.009 | +1.03 [+0.08, +1.99] | +0.66 [-0.26, +1.59] | +0.30 [-0.60, +1.21] | 3/3 |
| GSE9103 | ageing | men only | 6 / 6 | 0.86 [0.58, 1.00] | 0.101 | +1.69 [+0.37, +3.01] | +0.37 [-0.77, +1.51] | +0.69 [-0.48, +1.85] | 3/3 |
| GSE97084 | ageing | all | 23 / 29 | 0.74 [0.59, 0.87] | 0.018 | -0.40 [-0.96, +0.15] | +0.80 [+0.24, +1.37] | -0.38 [-0.93, +0.17] | 3/3 |
| GSE97084 | ageing | men only | 12 / 16 | 0.74 [0.54, 0.92] | 0.089 | -0.76 [-1.53, +0.01] | +0.59 [-0.17, +1.36] | -1.02 [-1.81, -0.22] | 3/3 |
| GSE97084 | ageing | women only | 11 / 13 | 0.73 [0.51, 0.92] | 0.122 | +0.14 [-0.67, +0.94] | +1.06 [+0.20, +1.92] | +0.37 [-0.43, +1.18] | 2/3 |
| GSE157585 | exercise_training | all (paired) | 24 / 24 | 0.69 [0.54, 0.83] | 0.074 | +0.81 [+0.22, +1.40] | +0.00 [-0.56, +0.57] | +0.17 [-0.39, +0.74] | 3/3 |
| GSE277819 | exercise_training | all (paired) | 27 / 27 | 0.70 [0.56, 0.84] | 0.038 | +0.02 [-0.51, +0.55] | +0.36 [-0.18, +0.89] | -0.25 [-0.79, +0.28] | 3/3 |
| GSE100281 | disease_related_weakness | all | 79 / 16 | 0.88 [0.79, 0.94] | 0.000 | -0.36 [-0.90, +0.18] | +1.29 [+0.72, +1.86] | -0.28 [-0.82, +0.26] | 3/3 |
| GSE157712 | disease_related_weakness | all | 7 / 7 | 0.80 [0.51, 1.00] | 0.153 | +1.27 [+0.12, +2.42] | -0.71 [-1.79, +0.37] | -1.67 [-2.89, -0.45] | 3/3 |
| GSE157712 | disease_related_weakness | men only | 5 / 6 | 0.97 [0.80, 1.00] | 0.032 | +1.53 [+0.19, +2.88] | -0.54 [-1.74, +0.67] | -1.90 [-3.33, -0.47] | 3/3 |
| GSE262824 | disease_related_weakness | all | 58 / 20 | 0.63 [0.46, 0.78] | 0.184 | -0.05 [-0.56, +0.45] | -0.05 [-0.56, +0.46] | -0.45 [-0.96, +0.06] | 3/3 |
| GSE262824 | disease_related_weakness | men only | 47 / 8 | 0.66 [0.38, 0.89] | 0.262 | -0.26 [-1.01, +0.49] | -0.28 [-1.03, +0.47] | -0.89 [-1.66, -0.12] | 3/3 |
| GSE262824 | disease_related_weakness | women only | 11 / 12 | 0.69 [0.44, 0.89] | 0.235 | -0.01 [-0.82, +0.81] | +0.45 [-0.38, +1.28] | -0.29 [-1.11, +0.53] | 3/3 |
| GSE27536 | disease_related_weakness | all | 15 / 12 | 0.74 [0.50, 0.93] | 0.101 | +0.57 [-0.20, +1.35] | +0.57 [-0.20, +1.35] | +0.62 [-0.16, +1.40] | 3/3 |
| GSE78929 | disease_related_weakness | all | 10 / 8 | 0.94 [0.80, 1.00] | 0.006 | -0.48 [-1.42, +0.46] | +1.18 [+0.17, +2.19] | -0.67 [-1.63, +0.28] | 3/3 |
| GSE78929 | disease_related_weakness | women only | 5 / 5 | 1.00 [1.00, 1.00] | 0.032 | -1.16 [-2.50, +0.18] | +2.40 [+0.77, +4.03] | -0.58 [-1.84, +0.69] | n/a |
| GSE113165 | disuse_bed_rest | all (paired) | 28 / 28 | 0.42 [0.27, 0.57] | 0.418 | -0.05 [-0.58, +0.47] | -0.42 [-0.94, +0.11] | -0.13 [-0.65, +0.39] | 1/3 |
| GSE113165 | disuse_bed_rest | men only (paired) | 13 / 13 | 0.46 [0.24, 0.69] | 0.792 | +0.13 [-0.64, +0.90] | -0.59 [-1.38, +0.19] | -0.10 [-0.86, +0.67] | 2/3 |
| GSE113165 | disuse_bed_rest | women only (paired) | 15 / 15 | 0.37 [0.18, 0.58] | 0.391 | -0.20 [-0.92, +0.51] | -0.39 [-1.11, +0.34] | -0.17 [-0.88, +0.55] | 0/3 |
| GSE186045 | disuse_bed_rest | all (paired) | 6 / 6 | 0.56 [0.22, 0.86] | 0.832 | -0.39 [-1.53, +0.76] | +1.13 [-0.09, +2.35] | +0.09 [-1.04, +1.23] | 3/3 |
| GSE186045 | disuse_bed_rest | men only (paired) | 5 / 5 | 0.52 [0.16, 0.92] | 1.000 | -0.74 [-2.02, +0.54] | +0.99 [-0.32, +2.30] | +0.27 [-0.98, +1.51] | 2/3 |
| GSE224900 | disuse_bed_rest | all (paired) | 9 / 9 | 0.74 [0.47, 0.95] | 0.184 | -0.53 [-1.47, +0.41] | +0.93 [-0.04, +1.90] | +0.35 [-0.59, +1.28] | 1/3 |
| GSE224900 | disuse_bed_rest | men only (paired) | 4 / 4 | 0.88 [0.50, 1.00] | 0.211 | -1.87 [-3.53, -0.21] | +0.95 [-0.51, +2.41] | -0.80 [-2.24, +0.64] | 0/3 |
| GSE224900 | disuse_bed_rest | women only (paired) | 5 / 5 | 0.64 [0.24, 1.00] | 0.659 | -0.01 [-1.25, +1.23] | +0.81 [-0.48, +2.10] | +0.77 [-0.52, +2.05] | 1/3 |
| GSE24215 | disuse_bed_rest | all (paired) | 10 / 10 | 0.60 [0.33, 0.83] | 0.620 | -0.90 [-1.82, +0.02] | +0.95 [+0.03, +1.88] | -0.29 [-1.17, +0.59] | 1/3 |
| GSE310858 | disuse_bed_rest | all (paired) | 12 / 12 | 0.35 [0.14, 0.60] | 0.352 | +0.28 [-0.52, +1.09] | -0.05 [-0.85, +0.75] | +0.78 [-0.05, +1.61] | 0/3 |
| GSE14901 | disuse_immobilization | all (paired) | 24 / 24 | 0.79 [0.66, 0.91] | 0.005 | -0.26 [-0.82, +0.31] | +1.35 [+0.72, +1.97] | +0.35 [-0.22, +0.92] | 3/3 |
| GSE14901 | disuse_immobilization | men only (paired) | 12 / 12 | 0.84 [0.65, 0.97] | 0.023 | -0.68 [-1.51, +0.14] | +1.32 [+0.44, +2.20] | -0.06 [-0.86, +0.74] | 3/3 |
| GSE14901 | disuse_immobilization | women only (paired) | 12 / 12 | 0.79 [0.59, 0.94] | 0.054 | +0.24 [-0.56, +1.04] | +1.30 [+0.42, +2.18] | +0.69 [-0.13, +1.51] | 1/3 |
| GSE5110 | disuse_immobilization | all (paired) | 5 / 5 | 0.36 [0.00, 0.76] | 0.659 | +0.70 [-0.58, +1.98] | -1.32 [-2.69, +0.05] | -0.28 [-1.53, +0.96] | 2/3 |
| GSE21496 | disuse_unloading | all (paired) | 7 / 7 | 0.61 [0.27, 0.90] | 0.659 | -0.32 [-1.37, +0.73] | +0.58 [-0.49, +1.65] | +0.05 [-1.00, +1.10] | 1/3 |

Discovery reference (GSE111016, training cohort): Hedges' g PC3 −0.18, PC4 +0.65, PC6 −0.56; GLM signs +, +, −.

Notes: paired before/after designs are scored as two groups (pairing ignored in the AUC). Hedges' g is univariate; GLM signs are conditional on the other two components, so they can differ. BH adjustment is across all rows of Table 2.
