# GEO dataset search (candidate muscle-atrophy datasets)

These CSV files record an earlier search of NCBI GEO for public skeletal-muscle
transcriptomic datasets that could serve as additional cohorts or reference
conditions (sarcopenia/aging and other muscle-atrophy conditions). They are a
record of that search, not inputs to the pipeline.

| File | Rows | Content |
|---|---|---|
| `geo_search_raw.csv` | 185 (174 unique accessions) | All GEO series returned by the queries, before screening. |
| `candidates_included.csv` | 112 (105 unique) | Series kept after screening: all bulk RNA-seq ("Expression profiling by high throughput sequencing"), n_samples between 6 and 229; mouse 85, human 21, rat 6. |
| `candidates_excluded.csv` | 73 (69 unique) | Series rejected, with an `exclusion_reason`: microarray (different modality, secondary analysis only) 33, not expression profiling 22, insufficient n (n = 2 to 5) 14, species out of scope 3, other 1. |

Columns (shared): `condition_query` (search term group: spaceflight,
hindlimb_unloading, immobilization_cast, bed_rest, dry_immersion, denervation,
cancer_cachexia, sarcopenia_aging, sepsis_icu, burn_injury, glucocorticoid),
`accession`, `title`, `taxon`, `n_samples`, `gdstype`, `pubmed_ids`, `geo_url`.
An accession can appear under more than one `condition_query`, so row counts
exceed the number of unique accessions. Metadata (titles, taxa, sample counts)
are as returned by GEO at the time of the search.
