# Helpers to execute selected chunks of the authors' R Markdown file
# (Brubaker-Lab/MouseFLTandHumanSA, TranslationalModelingCode/
# MouseHuman_SpaceExploration.Rmd) VERBATIM, inside this R session.
#
# The only modification applied to the authors' code is the source of the
# NCBI-generated human count tables: the Rmd downloads them from
#   https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts...
# which can answer scripted requests with a reCAPTCHA page. The same files,
# downloaded earlier from that URL, are read from DATA_DIR instead. Their
# checksums are written next to the results.

AUTHORS_DIR <- "/authors/TranslationalModelingCode"
RMD_PATH <- file.path(AUTHORS_DIR, "MouseHuman_SpaceExploration.Rmd")
DATA_DIR <- Sys.getenv("DATA_DIR", "/data")
OUT_DIR <- Sys.getenv("OUT_DIR", "/out")

# Chunks of the authors' analysis needed to go from raw counts to the
# published GLM (in the order they appear in the Rmd). Plot-only chunks and the
# GSEA / PLS-DA sections are not executed.
ORIGINAL_CHUNKS <- c(
  "Z-Score Calculation Function",
  "Human Caucasian Cohort from GEO - GSE111006",
  "Human Afro-Carribbean Cohort from GEO - GSE111010",
  "Human Chinese Cohort from GEO - GSE111016",
  "OSD-103 Mouse Dataset from NASA",
  "Match Gene Pairs of Mouse and Human",
  "Attaching Subject Information for GSE111006",
  "Attaching Subject Information for GSE111010",
  "Attaching Subject Information for GSE111016",
  "Conditions for OSD-103 Mouse Dataset from NASA",
  "Filtering AD PCs to 80% Explained Variance",
  "TransComp-R Model",
  "Cross Validaition",          # (sic) label as written by the authors
  "Linear Modeling Results"
)

read_rmd_chunks <- function(path = RMD_PATH) {
  lines <- readLines(path, warn = FALSE)
  starts <- grep("^```\\{r", lines)
  fences <- grep("^```\\s*$", lines)
  chunks <- list()
  for (s in starts) {
    e <- fences[fences > s][1]
    label <- trimws(sub("^```\\{r\\s*([^,}]*).*$", "\\1", lines[s]))
    chunks[[label]] <- lines[(s + 1):(e - 1)]
  }
  chunks
}

# Replace the NCBI download URL with the identical local file.
patch_local_counts <- function(code) {
  pattern <- 'path <- paste\\(urld, "acc=(GSE[0-9]+)", "file=([^"]+)", sep="&"\\);?'
  hits <- grepl(pattern, code)
  code[hits] <- sub(pattern, sprintf('path <- file.path("%s", "\\2")', DATA_DIR), code[hits])
  attr(code, "patched_lines") <- sum(hits)
  code
}

run_original_chunks <- function(labels = ORIGINAL_CHUNKS, env = globalenv()) {
  chunks <- read_rmd_chunks()
  missing <- setdiff(labels, names(chunks))
  if (length(missing)) stop("Chunks not found in the authors' Rmd: ", paste(missing, collapse = ", "))
  old <- setwd(AUTHORS_DIR)
  on.exit(setwd(old))
  grDevices::pdf(NULL)  # discard figures drawn by the chunks
  on.exit(grDevices::dev.off(), add = TRUE)
  for (label in labels) {
    code <- patch_local_counts(chunks[[label]])
    message(sprintf("[authors' chunk] %s%s", label,
                    if (attr(code, "patched_lines") > 0) "  (NCBI URL -> local file)" else ""))
    eval(parse(text = code), envir = env)
  }
  invisible(TRUE)
}

load_packages <- function() {
  suppressPackageStartupMessages({
    library(data.table); library(dplyr); library(tibble)
    library(glmnet); library(ggplot2); library(orthogene)
  })
}

write_session_info <- function(file) {
  writeLines(c(capture.output(sessionInfo()),
               "", paste("orthogene", as.character(packageVersion("orthogene"))),
               paste("glmnet", as.character(packageVersion("glmnet")))), file)
}
