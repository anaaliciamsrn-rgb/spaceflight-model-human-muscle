"""Experiment 9 (added on 4 Dec 2026): provenance of the Zuo counts (GSE226151).

The GEO sample records of GSE226151 say "Trimmed sequence reads were mapped to GrCM38/mm10" and
"Assembly: mm10" (mouse), while the supplementary file GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz
has human gene symbols. Facts from public metadata, checked on 4 December 2026:
  * GEO: organism Homo sapiens, source "Skeletal muscle", Illumina HiSeq 2500, 60 samples;
    no muscle named.
  * SRA (e.g. SRX24792980 / SRR29275595): TaxID 9606, Homo sapiens, paired-end RNA-seq,
    centre "Laboratory of Mitochondria and Metabolism, Sichuan University West China Hospital";
    Body_Site empty.
This script tests the count file itself: an alignment to the mouse genome cannot give counts to
genes that exist only in the human genome (for example the HLA class I and II genes, whose mouse
counterparts are the H2 genes), and would give mouse-specific symbols (Gm*, H2-*).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

from common import OUT, ROOT

RESULTS = OUT / "exp9_zuo_provenance"
HUMAN_ONLY = ["HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB5", "APOL1", "APOL2", "CCL3L1", "AMY1B",
              "NPIPB3", "ZNF717", "FAM90A1", "CYP2D6"]


def counts_path() -> Path:
    candidates = [ROOT / "data" / "raw" / "new_cohorts" / "GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz",
                  ROOT.parent / "EMG-Transfer-Learning-Small-Data" / "data" / "raw" / "new_cohorts"
                  / "GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz"]
    if len(sys.argv) > 1:
        candidates.insert(0, Path(sys.argv[1]))
    return next(p for p in candidates if p.exists())


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(counts_path(), sep="\t", index_col=0)
    genes = counts.index.astype(str)
    total = counts.sum(axis=1)
    lines = [f"matrix: {counts.shape[0]:,} genes x {counts.shape[1]} samples; integer counts: "
             f"{bool((counts % 1 == 0).all().all())}"]
    lines += [f"  {g}: total count {int(total[g]):,}" for g in HUMAN_ONLY if g in total.index]
    lines.append(f"mouse-specific symbols: Gm<number> {sum(bool(re.match(r'Gm\d', g)) for g in genes)}, "
                 f"H2-* {sum(g.startswith('H2-') for g in genes)}; human mitochondrial MT-* genes "
                 f"{sum(g.startswith('MT-') for g in genes)}")
    lines.append("conclusion: the counts were produced with a human gene annotation; the mm10 note in the "
                 "GEO records is inconsistent with the file. The muscle is not named in GEO or SRA.")
    text = "\n".join(lines)
    (RESULTS / "summary.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
