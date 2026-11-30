"""What do PC3, PC4 and PC6 contain? Summary of the pathway and ageing analyses for the manuscript.

Exploratory, post hoc. It adds no new model; it gathers three facts used in the manuscript:

1. Pathways. The pre-ranked gene set enrichment results of `gsea_pc_interpretation.py`
   (Hallmark and KEGG, FDR < 0.05), summarized as the top terms on each side of each component.
2. Oxidative phosphorylation (OXPHOS). In Singapore (GSE111016), the Pearson correlation between
   each component score and an OXPHOS score (mean z-score of the leading-edge OXPHOS genes of PC3),
   and between that score and the frozen model (Equation 2 of the manuscript: 1.534 z3 + 1.230 z4 - 1.299 z6).
3. Ageing in GTEx. The rows of `gtex_aging_test.csv` for PC3, PC4, PC6 and the OXPHOS score.

Inputs:  results/exploratory/gsea/gsea_all_results.csv, results/exploratory/gtex_aging_test.csv,
         published Q_mouse and the processed GSE111016 cohort (via transcomp_r).
Outputs: results/component_biology/top_terms.csv,
         results/component_biology/oxphos_correlation.csv
Run:     python scripts/exploratory/component_biology.py   (a few seconds)
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.data.human import load_binary_cohort
from transcomp_r.utils.paths import EXPLORATORY_DIR, RESULTS_DIR

OUT = RESULTS_DIR / "component_biology"  # committed, because the manuscript cites these numbers
PCS = ["PC3", "PC4", "PC6"]
COEF = {"PC3": 1.534, "PC4": 1.230, "PC6": -1.299}  # frozen model, Equation 2


def top_terms(gsea: pd.DataFrame, n: int = 5) -> pd.DataFrame:
    rows = []
    for pc in PCS:
        for lib in ("Hallmark", "KEGG"):
            s = gsea[(gsea.PC == pc) & (gsea.library == lib) & (gsea["FDR q-val"] < 0.05)]
            for side, part in (("positive", s[s.NES > 0].nlargest(n, "NES")), ("negative", s[s.NES < 0].nsmallest(n, "NES"))):
                for r in part.itertuples():
                    rows.append({"component": pc, "library": lib, "side": side, "term": r.Term,
                                 "NES": r.NES, "FDR": r._6, "n_significant_terms": len(s)})
    return pd.DataFrame(rows)


def oxphos_correlation(gsea: pd.DataFrame) -> pd.DataFrame:
    q = load_published_mouse_loadings()
    x, y = load_binary_cohort("GSE111016")
    genes = x.columns.intersection(q.index)
    scores = x[genes] @ q.loc[genes, PCS]
    lead = gsea[(gsea.PC == "PC3") & gsea.Term.str.contains("Oxidative", case=False)].sort_values("NES").iloc[-1]
    ox_genes = [g for g in str(lead.Lead_genes).split(";") if g in x.columns]
    ox = x[ox_genes].mean(axis=1)
    z = scores / scores.std(ddof=1)
    model = sum(COEF[pc] * z[pc] for pc in PCS)
    rows = []
    for name, s in [*((pc, scores[pc]) for pc in PCS), ("frozen model", model)]:
        r, p = pearsonr(s, ox)
        rows.append({"score": name, "pearson_r_with_oxphos": r, "p": p, "n_people": len(s),
                     "n_oxphos_genes": len(ox_genes), "mean_case_minus_control_oxphos": np.nan})
    rows.append({"score": "OXPHOS score (sarcopenia minus control, in SD)",
                 "pearson_r_with_oxphos": np.nan, "p": np.nan, "n_people": len(ox), "n_oxphos_genes": len(ox_genes),
                 "mean_case_minus_control_oxphos": (ox[y == "SA"].mean() - ox[y == "C"].mean()) / ox.std(ddof=1)})
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gsea = pd.read_csv(EXPLORATORY_DIR / "gsea" / "gsea_all_results.csv")
    terms = top_terms(gsea)
    terms.to_csv(OUT / "top_terms.csv", index=False)
    ox = oxphos_correlation(gsea)
    ox.to_csv(OUT / "oxphos_correlation.csv", index=False)
    gtex = pd.read_csv(EXPLORATORY_DIR / "gtex_aging_test.csv")
    pd.set_option("display.width", 200)
    print(terms.groupby(["component", "library", "side"]).term.apply(lambda s: "; ".join(s)).to_string())
    print(ox.round(4).to_string(index=False))
    print(gtex[gtex.axis.isin(PCS + ["OXPHOS_lead_genes"])].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
