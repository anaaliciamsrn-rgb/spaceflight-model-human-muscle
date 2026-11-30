"""GSEA on the PC loadings: what do PC3, PC4 and PC6 mean BIOLOGICALLY,
and do we recover the same pathways the paper reports?

EXPLORATORY analysis -- not part of Experiment A (replication) or
Experiment B (extension).

Method (as in the paper, Methods "Gene set enrichment analysis"): pre-rank
each significant PC by its gene loadings and run pre-ranked GSEA against the
KEGG and Hallmark collections. The paper uses fgsea/clusterProfiler in R;
here we use gseapy (Python implementation of the same algorithm by
Subramanian et al. 2005, doi:10.1073/pnas.0506580102).

Pathways the paper reports, for direct checking:
    PC3 -- neuroactive ligand receptor interaction; immune pathways;
           complement and coagulation cascades; NK cell mediated cytotoxicity
    PC4 -- immune signaling; cellular structure; focal adhesion
    PC6 -- neuroactive ligand receptor interaction; PPAR signaling (sarcopenia);
           regulation of actin cytoskeleton; adherens junction;
           leukocyte transendothelial migration (control)
    all -- oxidative phosphorylation enriched in the control group

Inputs:
    Published mouse loadings Q_mouse (via load_published_mouse_loadings);
    gene-set libraries downloaded by gseapy from Enrichr (needs internet).

Outputs:
    results/exploratory/gsea/gsea_all_results.csv

How to run:
    python scripts/exploratory/gsea_pc_interpretation.py
"""

from __future__ import annotations

import gseapy as gp
import pandas as pd

from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.utils.paths import EXPLORATORY_DIR, PROJECT_ROOT

GSEA_DIR = EXPLORATORY_DIR / "gsea"

SIGNIFICANT_PCS = ["PC3", "PC4", "PC6"]
GENE_SET_LIBRARIES = {
    "KEGG": "KEGG_2021_Human",
    "Hallmark": "MSigDB_Hallmark_2020",
}
TOP_N = 10


def main() -> None:
    GSEA_DIR.mkdir(parents=True, exist_ok=True)

    q_mouse = load_published_mouse_loadings()
    print(f"Published Q_mouse: {q_mouse.shape[0]:,} genes x {q_mouse.shape[1]} PCs\n")

    all_results = []

    for pc in SIGNIFICANT_PCS:
        ranking = q_mouse[pc].sort_values(ascending=False)
        ranking = ranking[~ranking.index.duplicated(keep="first")]

        for lib_label, lib_name in GENE_SET_LIBRARIES.items():
            print("=" * 74)
            print(f"{pc} -- {lib_label} ({lib_name})")
            print("=" * 74)
            try:
                res = gp.prerank(
                    rnk=ranking,
                    gene_sets=lib_name,
                    permutation_num=1000,
                    min_size=5,
                    max_size=500,
                    seed=42,
                    threads=4,
                    outdir=None,
                    verbose=False,
                )
            except Exception as exc:  # noqa: BLE001
                print(f"  [failed] {type(exc).__name__}: {exc}")
                continue

            df = res.res2d.copy()
            for col in ("NES", "FDR q-val", "NOM p-val"):
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors="coerce")
            df = df.sort_values("NES", ascending=False)
            df["PC"] = pc
            df["library"] = lib_label
            all_results.append(df)

            sig = df[df["FDR q-val"] < 0.25]
            print(f"  pathways with FDR q < 0.25: {len(sig)} of {len(df)}")

            print(f"\n  Top {TOP_N} positive NES (enriched on the positive side of the PC):")
            for _, row in df.head(TOP_N).iterrows():
                print(f"    NES={row['NES']:+.2f}  q={row['FDR q-val']:.3f}  {row['Term']}")

            print(f"\n  Top {TOP_N} negative NES (enriched on the negative side of the PC):")
            for _, row in df.tail(TOP_N).iloc[::-1].iterrows():
                print(f"    NES={row['NES']:+.2f}  q={row['FDR q-val']:.3f}  {row['Term']}")
            print()

    if not all_results:
        print("No results -- check the internet connection (gene sets are downloaded online).")
        return

    combined = pd.concat(all_results, ignore_index=True)
    out = GSEA_DIR / "gsea_all_results.csv"
    combined.to_csv(out, index=False)
    print("=" * 74)
    print(f"[saved] {out.relative_to(PROJECT_ROOT)} ({len(combined):,} rows)")

    # direct check against the pathways the paper names
    print()
    print("=" * 74)
    print("CHECK -- do the specific pathways cited in the paper appear?")
    print("=" * 74)
    paper_terms = [
        "Neuroactive ligand-receptor interaction",
        "PPAR signaling pathway",
        "Oxidative Phosphorylation",
        "Complement and coagulation cascades",
        "Natural killer cell mediated cytotoxicity",
        "Focal adhesion",
        "Regulation of actin cytoskeleton",
        "Adherens junction",
        "Leukocyte transendothelial migration",
    ]
    for term in paper_terms:
        hits = combined[combined["Term"].str.contains(term, case=False, na=False)]
        if hits.empty:
            print(f"  [absent] {term}")
            continue
        best = hits.loc[hits["NES"].abs().idxmax()]
        flag = "*" if best["FDR q-val"] < 0.25 else " "
        print(f"  [{flag}] {term}: best NES={best['NES']:+.2f} "
              f"(q={best['FDR q-val']:.3f}) in {best['PC']}/{best['library']}")


if __name__ == "__main__":
    main()
