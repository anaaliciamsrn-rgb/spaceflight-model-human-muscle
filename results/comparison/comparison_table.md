| Metric | Original | Extended | Difference | Note |
|---|---|---|---|---|
| Human cohorts analysed | 3 | 5 | 2 |  |
| Human subjects analysed (primary comparisons) | 95 | 188 | 93 |  |
| Sarcopenia cases analysed | 33 | 77 | 44 |  |
| Controls analysed | 62 | 111 | 49 |  |
| Independent validation subjects | 55 | 148 | 93 | validation = all cohorts except the discovery cohort GSE111016 |
| Independent validation cases | 13 | 57 | 44 |  |
| Mouse PCs retained (80% variance) | 7 | 7 | 0 | unchanged by design: the PCA is fitted on mouse data only |
| Cumulative mouse variance explained by retained PCs | 0.8316 | 0.8316 | 0 | unchanged by design |
| Components selected by the discovery procedure (LASSO, >=10/20 repeats) | PC2+PC3+PC4+PC6 | PC1+PC2+PC3+PC4+PC5+PC6+PC7 |  | Original = GSE111016 only; Extended = all five cohorts pooled (B4) |
| Discovery-procedure GLM p-value, PC3 | 0.02865 | 0.3598 | 0.3311 | selection and test on the same samples (selective inference) |
| Discovery-procedure GLM p-value, PC4 | 0.03709 | 0.1534 | 0.1163 | selection and test on the same samples (selective inference) |
| Discovery-procedure GLM p-value, PC6 | 0.02533 | 0.09463 | 0.0693 | selection and test on the same samples (selective inference) |
| Validation GLM coefficient, PC3 (fixed PC3+PC4+PC6) | 0.001038 | -7.1e-05 | -0.001109 | per unit of projected score |
| Validation GLM p-value, PC3 | 0.1246 | 0.8232 | 0.6986 | Wald test, no re-selection |
| Validation Hedges' g (SA - C), PC3 | 0.01128 | -0.1673 | -0.1786 | univariate effect size |
| Validation Mann-Whitney p-value, PC3 | 0.8819 | 0.1449 | -0.737 |  |
| Power to detect the discovery effect size, PC3 | 0.08826 | 0.1926 | 0.1044 | two-sample t-test, alpha 0.05, d = -0.18 |
| Validation GLM coefficient, PC4 (fixed PC3+PC4+PC6) | 0.001132 | 0.000506 | -0.000626 | per unit of projected score |
| Validation GLM p-value, PC4 | 0.2177 | 0.2778 | 0.06011 | Wald test, no re-selection |
| Validation Hedges' g (SA - C), PC4 | 0.0677 | 0.2871 | 0.2194 | univariate effect size |
| Validation Mann-Whitney p-value, PC4 | 0.8975 | 0.1438 | -0.7538 |  |
| Power to detect the discovery effect size, PC4 | 0.525 | 0.9703 | 0.4453 | two-sample t-test, alpha 0.05, d = 0.65 |
| Validation GLM coefficient, PC6 (fixed PC3+PC4+PC6) | -0.001631 | 2.3e-05 | 0.001654 | per unit of projected score |
| Validation GLM p-value, PC6 | 0.1095 | 0.9595 | 0.8501 | Wald test, no re-selection |
| Validation Hedges' g (SA - C), PC6 | -0.2075 | -0.00974 | 0.1977 | univariate effect size |
| Validation Mann-Whitney p-value, PC6 | 0.3076 | 0.4102 | 0.1026 |  |
| Power to detect the discovery effect size, PC6 | 0.4132 | 0.9112 | 0.4981 | two-sample t-test, alpha 0.05, d = -0.56 |
| Sign concordance with discovery (cohort x component) | 6/6 | 9/12 |  | sign of each cohort's fixed-component GLM coefficient |
| Transfer AUC (discovery model -> pooled validation) | 0.6007 | 0.552 | -0.04878 | 95% bootstrap CI original [0.430, 0.764], extended [0.454, 0.643] |
| Transfer AUC p-value (Mann-Whitney) | 0.2803 | 0.2892 | 0.008877 |  |
| Nested cross-validated AUC of the discovery procedure | 0.6062 | 0.5957 | -0.01056 | Original = GSE111016 only; Extended = all five cohorts pooled |
| Naive (same-data) AUC of the discovery procedure | 0.7175 | 0.6516 | -0.06593 |  |
