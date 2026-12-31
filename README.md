# What does a spaceflight-derived machine learning model detect in human muscle?

Code and results of the manuscript *What Does a Spaceflight-Derived Machine Learning Model Detect in Human Muscle?*
(Medina and Patacchiola). Preprint on bioRxiv: [doi:10.64898/2026.12.29.777373](https://doi.org/10.64898/2026.12.29.777373).
Also submitted to the American Journal of Undergraduate Research; not yet peer reviewed.

The study re-analyses Ball et al. (2026, *npj Microgravity*, [doi:10.1038/s41526-025-00557-x](https://doi.org/10.1038/s41526-025-00557-x)).
Ball et al. used TransComp-R to project human muscle onto gene patterns (principal components) of mice flown on the
International Space Station, and found that three components, PC3, PC4, and PC6, were associated with sarcopenia in
40 older men from Singapore (GSE111016).

## Main results

| Part | Question | Answer |
|---|---|---|
| 1. Replication | Can the published result be repeated? | Yes. Python and the authors' R code give the published p-values (0.0286, 0.0371, 0.0253) to four decimal places. |
| 2. Generalization | Does the frozen model find sarcopenia in new people? | No. Pooled AUC 0.55 (95% CI 0.45–0.64) in four sarcopenia cohorts not used for training. |
| 3. Discovery | What does the model detect? | Aging (median AUC 0.79) and disease-related weakness (0.80) better than sarcopenia (0.56), in 31 cohorts and 1,282 samples. Its components are dominated by mitochondrial energy, inflammation, and extracellular matrix genes. |
| 4. Spaceflight | Does the signal come from spaceflight? | No overall advantage. Overall score 0.653, 11th of 47 references; human data only 0.655; mouse muscle from Earth 0.675–0.692. |

## Repository layout

| Part of the paper | Script | Results | Used in the paper |
|---|---|---|---|
| 1. Replication | `scripts/run_replication.py` | `results/replication/` | Table 4, Figure A2, nested cross-validation |
| 1. Authors' R code | `r/reproduce_original.R`, `r/Dockerfile` | `results/r_original/` | Table 4 |
| 2. Generalization | `scripts/run_extension.py` | `results/extension/` | Figure 1 |
| 2. Robustness | `scripts/exploratory/robustness_table.py` | `results/robustness/` | Table 2 |
| 3. Panel of 31 cohorts | `scripts/transfer_panel/prepare_*.py`, then `scripts/run_transfer_panel.py` | `results/transfer_panel/` | Table A2, Figure 2a |
| 3. Category discovery | `scripts/exploratory/category_discovery.py` | `results/category_discovery/` | Figure 2b, category tests |
| 3. Component biology | `scripts/exploratory/gsea_pc_interpretation.py`, `gtex_aging_test.py`, then `component_biology.py` | `results/component_biology/` | Table A4 |
| 4. 47 references | `scripts/preregistered/translator_arena.py` | `results/preregistered/translator_arena/` | Figure 3, Tables A3 and A5 |
| Figures | `scripts/manuscript/make_figures.py` | `results/figures/manuscript/` | Figures 1–3, A1, and A2 |
| Number check | `scripts/manuscript/verify_numbers.py main.tex` | printed | every number of the text |

`src/transcomp_r/` is the Python package (data loading, preprocessing, TransComp-R projection, statistics).
`configs/` holds the dataset registry and the analysis parameters, `tests/` the automatic tests.

## How to reproduce

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # Windows: .venv\Scripts\pip
pip install -e ".[exploratory]"
python scripts/download_data.py --all      # public data from NASA OSDR, GEO and the authors' GitHub
python scripts/run_full_analysis.py        # Parts 1 and 2
python scripts/run_transfer_panel.py       # Part 3 panel (after the prepare_*.py scripts)
python scripts/exploratory/category_discovery.py
python scripts/preregistered/translator_arena.py
python scripts/manuscript/make_figures.py
pytest -q
```

Data are never committed. `data/README.md` and `configs/datasets.yaml` list every accession and source.
The authors' R code runs in Docker: `docker build -t transcomp-r-original r`, then the command at the top of
`r/reproduce_original.R`.

## Plans saved before the analyses

The plans of Parts 3 and 4 were written, and their SHA-256 hashes recorded, before the analyses were run.

| Plan | Hash recorded in | Files to check |
|---|---|---|
| Part 4, 47 references | `results/preregistered/translator_arena/run_info.txt` | `docs/preregistration_translator_arena.md`, `docs/translator_arena_as_run.py` |
| Part 3, category discovery | `docs/category_discovery/HASHES_before_run.txt` | `docs/category_discovery/PLAN.md`, `docs/category_discovery/exploratory_as_run.py` (then named `exploratory.py`) |

```bash
sha256sum docs/preregistration_translator_arena.md docs/translator_arena_as_run.py \
          docs/category_discovery/PLAN.md docs/category_discovery/exploratory_as_run.py
```

The as-run scripts are kept unchanged, so their hashes match. The script used today,
`scripts/preregistered/translator_arena.py`, differs from the as-run version only by added docstrings. Part 3 was
planned after the category medians were known, so it is reported as exploratory.

## Revision analyses (30 November 2026)

After the original results were known, five exploratory robustness analyses were added. Their plan, with the interpretation rules,
was hashed before the run: `docs/revision_2026-11/PLAN.md` and `HASHES_before_run.txt`. The analyses were:
dependence-aware bootstrap, within-cohort AUC and meta-analysis, retained loading energy, three components per
reference, and age adjustment.

The scripts are in `scripts/revision/` and the outputs in `results/revision/`. Deviations from the plan are in
`results/revision/DEVIATIONS.md`. `MANIFEST_before_run.txt` and `MANIFEST_after_run.txt` show that no original
result changed.

```bash
cd scripts/revision && export PYTHONPATH=../../src
python check_reproduction.py && python exp1_dependency.py && python exp2_stratified.py
python exp3_loading.py && python exp4_matched.py && python exp1c_arena_bootstrap.py && python exp5_age.py
python extra_reporting_checks.py && python make_revised_figure.py
python verify_revision_numbers.py path/to/main.tex
```

Earlier pre-registered tests of this project (PC2 in GSE144304; pathway translation) are in
`docs/earlier_preregistrations/` and `results/preregistered/`.

## How to cite

If you use this code or these results, please cite the preprint and this repository:

> Medina, A. A. & Patacchiola, M. What does a spaceflight-derived machine learning model detect in human
> muscle? *bioRxiv* 2026.12.29.777373 (2026). https://doi.org/10.64898/2026.12.29.777373. Code and results:
> https://github.com/anaaliciamsrn-rgb/spaceflight-model-human-muscle

```bibtex
@article{medina2026spaceflight,
  author  = {Medina, Ana Al{\'i}cia and Patacchiola, Massimiliano},
  title   = {What Does a Spaceflight-Derived Machine Learning Model Detect in Human Muscle?},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.12.29.777373},
  note    = {Preprint. Code: https://github.com/anaaliciamsrn-rgb/spaceflight-model-human-muscle}
}
```

Please also cite the original study that this work re-analyses:

> Ball, B. K., Khan, H. F., Park, J. H., Jayant, K., Chan, D. D. & Brubaker, D. K. Integrated cross-species
> translation and biophysical multi-scale modeling links molecular signatures and locomotory phenotypes in
> spaceflight-induced sarcopenia. *npj Microgravity* **12**, 13 (2026). https://doi.org/10.1038/s41526-025-00557-x

```bibtex
@article{ball2026integrated,
  author  = {Ball, Brendan K. and Khan, Hammad F. and Park, Jee Hyun and Jayant, Krishna and Chan, Deva D. and Brubaker, Douglas K.},
  title   = {Integrated cross-species translation and biophysical multi-scale modeling links molecular signatures and locomotory phenotypes in spaceflight-induced sarcopenia},
  journal = {npj Microgravity},
  year    = {2026},
  volume  = {12},
  pages   = {13},
  doi     = {10.1038/s41526-025-00557-x}
}
```

GitHub also reads `CITATION.cff` and shows a "Cite this repository" button on the repository page.

## License

MIT license.

## Checks added on 4 December 2026

Four exploratory checks were added after all main results were known, without a hashed plan
(scripts in `scripts/revision/`, results in `results/revision/`):

| Script | Question | Result |
|---|---|---|
| `exp6_control_standardization.py` | Do the results depend on standardizing genes with all people of a cohort? Retrospective: uses test labels. | Pooled AUC 0.56 (0.46-0.65); category ordering unchanged |
| `exp7_net_weight_gsea.py` | What does the frozen classifier weight, gene by gene? | Net weights reproduce the model exactly; higher OXPHOS lowers predicted risk (NES -2.02) |
| `exp8_precision.py` | What could the external test detect? No success threshold was fixed in advance. | 80% power for AUC 0.64 (four cohorts), 0.67 (two new cohorts) |
| `exp9_zuo_provenance.py` | Were the Zuo counts made from a mouse or a human genome? | Human annotation (HLA genes counted, no mouse-only genes); muscle still unnamed |

`results/revision/demographics_by_group.csv` gives age and sex by group for every cohort.
