# Step 2b of the supervisor's request: once the authors' code reproduces the
# publication (reproduce_original.R), extend THE SAME CODE to the two new
# cohorts (GSE226151, GSE167186).
#
# New cohorts keep only the two compared groups (sarcopenia vs healthy older
# controls) before preprocessing, as requested (step 1). Their preprocessing
# copies the authors' chunk code: >=10 counts in >=2 samples, log2(x+1),
# per-gene z-score with calc_z_score(), upper-case symbols.
#
# Two ways of extending the authors' code are run, because the code ties the
# mouse PCA to the human cohorts through a gene intersection:
#
#   R1  "fixed loadings": keep the authors' Q_mouse (4-way gene intersection
#       of mouse + their three cohorts) and project the new cohorts on the
#       genes they share with it. Same design as the Python Experiment B.
#   R2  "authors' intersection rule applied to all cohorts": intersect genes
#       across mouse + all FIVE human cohorts (as the authors' code does for
#       its three), re-run the authors' mouse PCA on that gene set, and repeat
#       projection, LASSO and GLM. This shows whether adding cohorts changes
#       the components themselves.
#
# In every cohort: the authors' repeated LASSO (cv.glmnet, 20 repeats,
# set.seed(12345), type.measure = "class", selected if non_zero_count > 9)
# and a logistic GLM on the selected components; plus the paper's fixed
# model (PC3 + PC4 + PC6, no re-selection).
#
# Run (from the repository root):
#   docker run --rm -v "$PWD/data/raw:/data:ro" -v "$PWD/r:/code:ro" \
#     -v "$PWD/results/r_original:/out" transcomp-r-original Rscript /code/extend_new_cohorts.R

source("/code/authors_chunks.R")
load_packages()
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
run_original_chunks()
NEW_DIR <- file.path(DATA_DIR, "new_cohorts")

# ---- Preprocessing copied from the authors' cohort chunks ------------------
preprocess_like_authors <- function(tbl) {
  keep <- rowSums(tbl >= 10) >= 2
  tbl <- tbl[keep, ]
  norm <- as.matrix(log2(tbl + 1))
  for (i in 1:nrow(norm)) norm[i, ] <- calc_z_score(norm[i, ])
  rownames(norm) <- toupper(rownames(norm))
  # Upper-casing can make two symbols identical (e.g. C1orf112 / C1ORF112);
  # the authors' Entrez-based tables never hit this, so duplicates are averaged.
  norm <- rowsum(norm, rownames(norm)) / as.vector(table(rownames(norm))[unique(sort(rownames(norm)))])
  out <- as.data.frame(t(norm))
  out[, colSums(is.na(out)) == 0]
}

series_matrix_groups <- function(path, key) {
  lines <- readLines(gzfile(path), warn = FALSE)
  field <- function(tag) gsub('"', "", strsplit(lines[startsWith(lines, tag)][1], "\t")[[1]][-1])
  titles <- field("!Sample_title")
  chars <- lines[startsWith(lines, "!Sample_characteristics_ch1")]
  values <- rep(NA_character_, length(titles))
  for (row in chars) {
    cells <- gsub('"', "", strsplit(row, "\t")[[1]][-1])
    hit <- startsWith(cells, paste0(key, ": "))
    values[hit] <- sub(paste0("^", key, ": "), "", cells[hit])
  }
  setNames(values, titles)
}

# GSE226151: columns HA_* (healthy aged), PS_* (pre-sarcopenia), S_* (sarcopenia);
# the prefixes match the GEO "disease state" field (checked in the Python tests).
gse226151 <- as.matrix(data.table::fread(file.path(NEW_DIR, "GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz"),
                                         header = TRUE), rownames = 1)
label226 <- ifelse(startsWith(colnames(gse226151), "HA_"), "C",
                   ifelse(startsWith(colnames(gse226151), "S_"), "SA", "other"))
gse226151 <- gse226151[, label226 %in% c("SA", "C")]
label226 <- setNames(label226[label226 %in% c("SA", "C")], colnames(gse226151))

gse167186 <- as.matrix(data.table::fread(file.path(NEW_DIR, "GSE167186_counts.csv.gz"), header = TRUE),
                       rownames = 1)
group167 <- series_matrix_groups(file.path(NEW_DIR, "GSE167186-GPL20301_series_matrix.txt.gz"), "group")
group167 <- group167[colnames(gse167186)]
keep167 <- group167 %in% c("Sarcopenia", "Old Healthy")
gse167186 <- gse167186[, keep167]
label167 <- setNames(ifelse(group167[keep167] == "Sarcopenia", "SA", "C"), colnames(gse167186))

NEW <- list(
  GSE226151 = list(expr = preprocess_like_authors(gse226151), label = label226),
  GSE167186 = list(expr = preprocess_like_authors(gse167186), label = label167)
)

# ---- The authors' LASSO + GLM, as functions ---------------------------------
authors_lasso <- function(scores, condition) {
  set.seed(12345)
  coefs_list <- list()
  for (i in 1:20) {
    y <- condition
    x <- data.matrix(scores)
    cv_model <- cv.glmnet(x, y, alpha = 1, grouped = FALSE, family = "binomial",
                          type.measure = "class", nfolds = 5, maxit = 1000000)
    best_model <- glmnet(x, y, alpha = 1, lambda = cv_model$lambda.min, nfolds = 5,
                         family = "binomial", type.measure = "class", maxit = 1000000)
    coefs_list[[i]] <- as.vector(coef(best_model))
  }
  coefs <- as.data.frame(do.call(cbind, coefs_list))
  rownames(coefs) <- c("Intercept", colnames(x))
  data.frame(component = colnames(x), non_zero_count = rowSums(coefs != 0)[-1],
             selected = rowSums(coefs != 0)[-1] > 9, row.names = NULL)
}

fit_glm <- function(scores, condition, components, cohort, model) {
  if (length(components) == 0) {
    return(data.frame(cohort = cohort, model = model, term = NA, estimate = NA, p_value = NA))
  }
  data <- data.frame(Condition = condition, scores[, components, drop = FALSE])
  fit <- glm(reformulate(components, "Condition"), data = data, family = binomial, maxit = 100)
  coefs <- summary(fit)$coefficients[-1, , drop = FALSE]
  data.frame(cohort = cohort, model = model, term = rownames(coefs), estimate = coefs[, 1],
             p_value = coefs[, 4], n_case = sum(condition == 1), n_control = sum(condition == 0),
             row.names = NULL)
}

analyse <- function(expr, label, q, cohort, variant) {
  genes <- intersect(colnames(expr), rownames(q))
  scores <- as.matrix(expr[names(label), genes]) %*% q[genes, ]
  condition <- ifelse(label == "SA", 1, 0)
  lasso <- authors_lasso(as.data.frame(scores), condition)
  fixed <- intersect(c("PC3", "PC4", "PC6"), colnames(q))
  list(
    lasso = cbind(variant = variant, cohort = cohort, genes_used = length(genes), lasso),
    glm = rbind(fit_glm(scores, condition, lasso$component[lasso$selected], cohort, "LASSO-selected"),
                fit_glm(scores, condition, fixed, cohort, "fixed PC3+PC4+PC6")) |>
      cbind(variant = variant, genes_used = length(genes))
  )
}

chinese_expr <- X_GSE111016[, 5:ncol(X_GSE111016)]
rownames(chinese_expr) <- X_GSE111016$SampleID
chinese_label <- setNames(X_GSE111016$Condition, X_GSE111016$SampleID)

results <- list()
# ---- R1: fixed authors' loadings --------------------------------------------
for (cohort in names(NEW)) {
  results[[paste("R1", cohort)]] <- analyse(NEW[[cohort]]$expr, NEW[[cohort]]$label, Q_mouse, cohort,
                                            "R1 fixed authors' Q_mouse")
}

# ---- R2: authors' gene-intersection rule over all five cohorts --------------
col_extracted5 <- Reduce(intersect, list(colnames(mousedat_proc_t), colnames(GSE111006_proc_t),
                                         colnames(GSE111010_proc_t), colnames(GSE111016_proc_t),
                                         colnames(NEW$GSE226151$expr), colnames(NEW$GSE167186$expr)))
mouse5 <- mousedat_proc_t[, col_extracted5]
mouse5_pr <- prcomp(t(mouse5), center = TRUE, scale = FALSE)       # authors' transposed PCA
cumVar5 <- cumsum(mouse5_pr$sdev^2 / sum(mouse5_pr$sdev^2))
PC_80_val5 <- as.numeric(which(cumVar5 >= 0.80)[1])
Q_mouse5 <- mouse5_pr$x[, 1:PC_80_val5]
rownames(Q_mouse5) <- col_extracted5
colnames(Q_mouse5) <- paste0("PC", seq_len(PC_80_val5))
shared_q <- intersect(rownames(Q_mouse5), rownames(Q_mouse))
q5_check <- data.frame(component = colnames(Q_mouse5),
                       abs_r_with_authors_q = sapply(colnames(Q_mouse5), function(pc)
                         if (pc %in% colnames(Q_mouse)) abs(cor(Q_mouse5[shared_q, pc], Q_mouse[shared_q, pc])) else NA),
                       cumulative_variance = cumVar5[seq_len(PC_80_val5)], genes = length(col_extracted5))

results[["R2 GSE111016"]] <- analyse(chinese_expr, chinese_label, Q_mouse5, "GSE111016",
                                     "R2 five-cohort gene intersection")
for (cohort in names(NEW)) {
  results[[paste("R2", cohort)]] <- analyse(NEW[[cohort]]$expr, NEW[[cohort]]$label, Q_mouse5, cohort,
                                            "R2 five-cohort gene intersection")
}
paper_model_r2 <- fit_glm(as.matrix(chinese_expr[names(chinese_label), col_extracted5]) %*% Q_mouse5,
                          ifelse(chinese_label == "SA", 1, 0), c("PC2", "PC3", "PC4", "PC6"),
                          "GSE111016", "authors' model PC2+PC3+PC4+PC6")

lasso_all <- do.call(rbind, lapply(results, `[[`, "lasso"))
glm_all <- do.call(rbind, lapply(results, `[[`, "glm"))
write.csv(lasso_all, file.path(OUT_DIR, "extension_lasso_counts.csv"), row.names = FALSE)
write.csv(glm_all, file.path(OUT_DIR, "extension_glm.csv"), row.names = FALSE)
write.csv(q5_check, file.path(OUT_DIR, "extension_r2_q_mouse_check.csv"), row.names = FALSE)
write.csv(paper_model_r2, file.path(OUT_DIR, "extension_r2_paper_model_in_gse111016.csv"), row.names = FALSE)
writeLines(c(
  sprintf("GSE226151 analysed: %d SA / %d C, %d genes after filtering",
          sum(label226 == "SA"), sum(label226 == "C"), ncol(NEW$GSE226151$expr)),
  sprintf("GSE167186 analysed: %d SA / %d C, %d genes after filtering",
          sum(label167 == "SA"), sum(label167 == "C"), ncol(NEW$GSE167186$expr)),
  sprintf("R1 genes shared with authors' Q_mouse: GSE226151 %d, GSE167186 %d (of %d)",
          length(intersect(colnames(NEW$GSE226151$expr), rownames(Q_mouse))),
          length(intersect(colnames(NEW$GSE167186$expr), rownames(Q_mouse))), nrow(Q_mouse)),
  sprintf("R2 five-cohort gene intersection: %d genes; PCs at 80%% variance: %d", length(col_extracted5), PC_80_val5)
), file.path(OUT_DIR, "extension_run_info.txt"))

cat("\n==== LASSO counts ====\n"); print(lasso_all, row.names = FALSE)
cat("\n==== GLMs ====\n"); print(glm_all, digits = 4, row.names = FALSE)
cat("\n==== R2 loadings vs authors' Q_mouse ====\n"); print(q5_check, digits = 3, row.names = FALSE)
cat("\n==== R2: authors' published model in GSE111016 ====\n"); print(paper_model_r2, digits = 4, row.names = FALSE)
