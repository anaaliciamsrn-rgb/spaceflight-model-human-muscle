"""Mouse -> human one-to-one ortholog mapping in pure Python.

Why this module exists: the authors' R code maps orthologs with
`orthogene::convert_orthologs(..., non121_strategy = "drop_both_species")`,
a Bioconductor package with no direct Python equivalent. Without this step
the mouse loadings (Q_mouse) cannot be re-derived from the raw OSD-103
counts, which is needed to (a) check that the published Q_mouse is
reproducible and (b) run any analysis that changes the mouse reference.

Strategy (functionally equivalent, not bit-identical):
    1. Ensembl mouse gene ID (ENSMUSG) -> MGI mouse symbol, from
       MGI_Gene_Model_Coord.rpt.
    2. Mouse symbol -> human symbol, from HOM_MouseHumanSequence.rpt, where
       mouse and human rows sharing a "DB Class Key" are orthologous.
    3. Strict one-to-one filter: keep only homology classes with exactly one
       mouse and one human gene, mirroring `drop_both_species`.

Known limitation: orthogene uses the gprofiler homology database by default,
not MGI. The two disagree on a minority of genes, so the final gene list is
not identical to the authors'. Experiment A quantifies the consequence by
correlating the re-derived loadings with the published Q_mouse.
"""

from __future__ import annotations

import pandas as pd

from transcomp_r.utils.paths import RAW_DIR

ORTHOLOG_DIR = RAW_DIR / "ortholog"


def load_ensembl_to_mouse_symbol() -> pd.Series:
    """ENSMUSG identifier -> MGI mouse gene symbol.

    MGI_Gene_Model_Coord.rpt is irregular: the header has 15 columns but data
    rows have 16, so reading it with the header shifts every column by one.
    We therefore read it without a header and select columns by position
    (2 = marker symbol, 10 = Ensembl gene id).
    """
    path = ORTHOLOG_DIR / "MGI_Gene_Model_Coord.rpt"
    table = pd.read_csv(
        path, sep="\t", skiprows=1, header=None, usecols=[2, 10],
        names=["symbol", "ensembl"], low_memory=False, index_col=False,
    ).dropna()
    table = table[table["ensembl"].astype(str).str.startswith("ENSMUSG")]
    table = table.drop_duplicates(subset="ensembl")
    return table.set_index("ensembl")["symbol"]


def load_mouse_to_human_symbol(strict_one_to_one: bool = True) -> pd.Series:
    """Mouse symbol -> human symbol (upper case).

    With `strict_one_to_one=True` only homology classes containing exactly one
    gene per species are kept, as with orthogene's `drop_both_species`.
    """
    path = ORTHOLOG_DIR / "HOM_MouseHumanSequence.rpt"
    homology = pd.read_csv(path, sep="\t", low_memory=False)
    homology = homology[["DB Class Key", "Common Organism Name", "Symbol"]].dropna()

    mouse = homology[homology["Common Organism Name"].str.startswith("mouse")]
    human = homology[homology["Common Organism Name"] == "human"]

    if strict_one_to_one:
        mouse_counts = mouse["DB Class Key"].value_counts()
        human_counts = human["DB Class Key"].value_counts()
        one_to_one = set(mouse_counts[mouse_counts == 1].index) & set(
            human_counts[human_counts == 1].index
        )
        mouse = mouse[mouse["DB Class Key"].isin(one_to_one)]
        human = human[human["DB Class Key"].isin(one_to_one)]

    merged = mouse.merge(human, on="DB Class Key", suffixes=("_mouse", "_human"))
    merged["Symbol_human"] = merged["Symbol_human"].str.upper()
    return merged.set_index("Symbol_mouse")["Symbol_human"]


def convert_mouse_ensembl_to_human_symbol(
    ensembl_ids: pd.Index, strict_one_to_one: bool = True
) -> pd.Series:
    """Full chain ENSMUSG -> mouse symbol -> human symbol.

    Returns a Series indexed by the ENSMUSG identifiers that could be mapped.
    Identifiers without a (one-to-one) ortholog are absent from the result.
    """
    ensembl_to_mouse = load_ensembl_to_mouse_symbol()
    mouse_to_human = load_mouse_to_human_symbol(strict_one_to_one=strict_one_to_one)

    mouse_symbols = pd.Series(ensembl_ids, index=ensembl_ids).map(ensembl_to_mouse)
    human_symbols = mouse_symbols.map(mouse_to_human)
    return human_symbols.dropna()
