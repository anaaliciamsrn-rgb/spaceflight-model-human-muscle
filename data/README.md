# Data

Nothing under `data/` is committed except this file. Every input can be
re-created from public sources. The full list of accessions, URLs, group labels
and caveats is in [`configs/datasets.yaml`](../configs/datasets.yaml).

```
data/
├── raw/          downloaded inputs (scripts/download_data.py)
│   ├── Q_mouse.csv                         published mouse loadings (authors' GitHub)
│   ├── GeneAnnotation_slim.csv             Entrez GeneID -> symbol (authors' GitHub)
│   ├── GLDS-103_rna_seq_Unnormalized_Counts.csv   OSD-103 mouse counts
│   ├── GSE1110{16,06,10}_SubjectID.csv     subject sheets (authors' GitHub)
│   ├── GSE1110{16,06,10}_raw_counts_GRCh38.p13_NCBI.tsv.gz   NCBI-generated counts
│   ├── new_cohorts/                        GSE226151 and GSE167186 (GEO FTP)
│   ├── geo_series_matrix/                  series matrices of the original cohorts (provenance only)
│   ├── ortholog/                           MGI homology tables
│   └── ...                                 exploratory inputs (gtex/, osdr_multitissue/, mouse_disease/, immobilization/)
└── processed/    optional intermediates (not used by Experiments A/B)
```

## Download

```bash
python scripts/download_data.py          # inputs of Experiments A and B
python scripts/download_data.py --all    # plus registry-listed exploratory inputs
```

### Manual step that may be required

The three original human cohorts (GSE111016, GSE111006, GSE111010) use count
tables that NCBI generates on request
(`https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=...`), as in
the authors' code. Since 2026 NCBI may answer scripted requests with a
reCAPTCHA page. If so, `download_data.py` prints each URL; open it in a browser
and save the file in `data/raw/` under the printed name
(e.g. `GSE111016_raw_counts_GRCh38.p13_NCBI.tsv.gz`). The two new cohorts come
from the GEO FTP server and download without this step.

Exploratory-only inputs that are not in the registry downloads (GTEx v8 muscle
counts and annotations, the OSDR panel) are fetched by
`scripts/exploratory/download_osdr_multitissue.py` or manually from the GTEx
Portal; see `scripts/exploratory/README.md`.
