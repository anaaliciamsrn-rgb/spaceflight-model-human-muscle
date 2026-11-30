# R environment for running the authors' original TransComp-R code
# (Brubaker-Lab/MouseFLTandHumanSA, released under CC0) and its extension.
#
# Build (from the repository root):
#   docker build -t transcomp-r-original r
FROM bioconductor/bioconductor_docker:RELEASE_3_20

# Only the packages needed by the analysis chunks we execute (data import,
# ortholog mapping, PCA, LASSO, GLM). The authors' Rmd also loads GSEA,
# PLS-DA and plotting packages for figures that are not re-run here.
RUN R -q -e "BiocManager::install(c('orthogene', 'glmnet', 'data.table', 'dplyr', 'tibble', 'ggplot2', 'R.utils', 'jsonlite'), ask = FALSE, update = FALSE)" \
 && R -q -e "for (p in c('orthogene','glmnet','data.table','dplyr','tibble')) stopifnot(requireNamespace(p))"

# The authors' code at a fixed commit, so every run uses identical code.
ARG AUTHORS_COMMIT=f1eaf34ab974aaa8863dce06ab66c1d5baf7bc96
RUN git clone https://github.com/Brubaker-Lab/MouseFLTandHumanSA.git /authors \
 && cd /authors && git checkout ${AUTHORS_COMMIT}

WORKDIR /work
