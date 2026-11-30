# What does a spaceflight-derived machine learning model detect in human muscle?

Code and results of the manuscript *What Does a Spaceflight-Derived Machine Learning Model Detect in Human Muscle?*
(Nunes and Patacchiola, submitted to the American Journal of Undergraduate Research).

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
| 1. Replication | `scripts/run_replication.py` | `results/replication/` | Table 4, Figure A1, nested cross-validation |
| 1. Authors' R code | `r/reproduce_original.R`, `r/Dockerfile` | `results/r_original/` | Table 4 |
| 2. Generalization | `scripts/run_extension.py` | `results/extension/` | Figure 2 |
| 2. Robustness | `scripts/exploratory/robustness_table.py` | `results/robustness/` | Table 2 |
| 3. Panel of 31 cohorts | `scripts/transfer_panel/prepare_*.py`, then `scripts/run_transfer_panel.py` | `results/transfer_panel/` | Table A1, Figure 3a |
| 3. Category discovery | `scripts/exploratory/category_discovery.py` | `results/category_discovery/` | Figure 3b, category tests |
| 3. Component biology | `scripts/exploratory/gsea_pc_interpretation.py`, `gtex_aging_test.py`, then `component_biology.py` | `results/component_biology/` | Table A3 |
| 4. 47 references | `scripts/preregistered/translator_arena.py` | `results/preregistered/translator_arena/` | Figure 4, Tables A2 and A4 |
| Figures | `scripts/manuscript/make_figures.py` | `results/figures/manuscript/` | Figures 1–4 and A1 |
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

## How to cite

If you use this code or these results, please cite the manuscript and this repository:

> Nunes, A. A. M. S. R. & Patacchiola, M. What does a spaceflight-derived machine learning model detect in human
> muscle? *American Journal of Undergraduate Research* (submitted). Code and results:
> https://github.com/anaaliciamsrn-rgb/spaceflight-model-human-muscle

```bibtex
@misc{nunes2026spaceflight,
  author = {Nunes, Ana Al{\'i}cia Medina Santos da Rocha and Patacchiola, Massimiliano},
  title  = {What Does a Spaceflight-Derived Machine Learning Model Detect in Human Muscle? Code and results},
  year   = {2026},
  note   = {Manuscript submitted to the American Journal of Undergraduate Research},
  url    = {https://github.com/anaaliciamsrn-rgb/spaceflight-model-human-muscle}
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
