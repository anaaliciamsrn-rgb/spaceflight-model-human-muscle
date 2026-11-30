# Step 2a of the supervisor's request: run the authors' ORIGINAL R code and
# check that it reproduces their published results.
#
# What is compared with the publication:
#   - Q_mouse re-computed by the authors' code vs the published Q_mouse.csv
#   - LASSO selection counts (20 repeats) and selected components
#   - GLM p-values for PC3, PC4, PC6 (paper: 0.0286, 0.0371, 0.0253)
#
# Run (from the repository root):
#   docker run --rm -v "$PWD/data/raw:/data:ro" -v "$PWD/r:/code:ro" \
#     -v "$PWD/results/r_original:/out" transcomp-r-original Rscript /code/reproduce_original.R

source("/code/authors_chunks.R")
load_packages()
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

run_original_chunks()

# ---- Compare with the publication ----------------------------------------
published_q <- read.csv(file.path("/authors/SupplementaryData/Q_mouse.csv"), row.names = 1, check.names = FALSE)
rownames(published_q) <- toupper(rownames(published_q))
shared <- intersect(rownames(Q_mouse), rownames(published_q))
q_check <- data.frame(
  component = colnames(Q_mouse),
  abs_r_with_published = sapply(colnames(Q_mouse), function(pc)
    abs(cor(Q_mouse[shared, pc], published_q[shared, pc]))),
  max_abs_difference = sapply(colnames(Q_mouse), function(pc)
    max(abs(abs(Q_mouse[shared, pc]) - abs(published_q[shared, pc])))),
  cumulative_variance = cumVar[seq_len(ncol(Q_mouse))]
)
q_check$genes_rerun <- nrow(Q_mouse)
q_check$genes_published <- nrow(published_q)
q_check$genes_shared <- length(shared)

glm_table <- as.data.frame(summary(model_list)$coefficients)
glm_table$term <- rownames(glm_table)
paper <- c(PC3 = 0.0286, PC4 = 0.0371, PC6 = 0.0253)
glm_table$paper_p_value <- paper[glm_table$term]
glm_table$p_rounded_4 <- round(glm_table[["Pr(>|z|)"]], 4)
glm_table$matches_paper <- ifelse(is.na(glm_table$paper_p_value), NA,
                                  glm_table$p_rounded_4 == glm_table$paper_p_value)

write.csv(q_check, file.path(OUT_DIR, "original_q_mouse_check.csv"), row.names = FALSE)
write.csv(count_lasso, file.path(OUT_DIR, "original_lasso_counts.csv"), row.names = FALSE)
write.csv(glm_table, file.path(OUT_DIR, "original_glm.csv"), row.names = FALSE)
write.csv(as.data.frame(Q_mouse), file.path(OUT_DIR, "original_q_mouse_rerun.csv"))
writeLines(c(
  sprintf("genes after authors' 4-way intersection: %d", length(col_extracted3)),
  sprintf("PCs at 80%% variance: %d", PC_80_val),
  sprintf("GSE111016 samples: %d (SA=%d, C=%d)", nrow(Mouse_Human_TCR_reg),
          sum(Mouse_Human_TCR_reg$Condition == 1), sum(Mouse_Human_TCR_reg$Condition == 0)),
  paste("md5 of local NCBI count files:",
        paste(sprintf("%s=%s", list.files(DATA_DIR, "raw_counts_GRCh38"),
                      tools::md5sum(list.files(DATA_DIR, "raw_counts_GRCh38", full.names = TRUE))),
              collapse = "; "))
), file.path(OUT_DIR, "original_run_info.txt"))
write_session_info(file.path(OUT_DIR, "sessionInfo.txt"))

cat("\n==== Q_mouse check ====\n"); print(q_check, digits = 4, row.names = FALSE)
cat("\n==== LASSO counts ====\n"); print(count_lasso, row.names = FALSE)
cat("\n==== GLM (authors' model: PC2 + PC3 + PC4 + PC6) ====\n")
print(glm_table[, c("term", "Estimate", "Pr(>|z|)", "paper_p_value", "matches_paper")], row.names = FALSE)

# ---- Diagnostic: the authors' downstream code with the PUBLISHED Q_mouse ----
# If the only difference is the ortholog database used today by orthogene,
# projecting onto the published loadings must reproduce the published p-values.
published_q_mat <- as.matrix(published_q)
# Use every GSE111016 gene (before today's 4-way intersection), as the
# published loadings were built on the authors' own intersection.
human_all <- GSE111016_proc_t[X_GSE111016$SampleID, ]
human_genes <- intersect(colnames(human_all), rownames(published_q_mat))
Pm_h_pub <- as.matrix(human_all[, human_genes]) %*% published_q_mat[human_genes, ]
reg_pub <- data.frame(Condition = ifelse(X_GSE111016$Condition == "SA", 1, 0), Pm_h_pub)
glm_pub <- summary(glm(Condition ~ PC2 + PC3 + PC4 + PC6, data = reg_pub, family = binomial, maxit = 100))$coefficients
glm_pub <- data.frame(term = rownames(glm_pub), estimate = glm_pub[, 1], p_value = glm_pub[, 4],
                      paper_p_value = paper[rownames(glm_pub)], genes_used = length(human_genes), row.names = NULL)
glm_pub$matches_paper_4dp <- ifelse(is.na(glm_pub$paper_p_value), NA, round(glm_pub$p_value, 4) == glm_pub$paper_p_value)
write.csv(glm_pub, file.path(OUT_DIR, "original_glm_with_published_q.csv"), row.names = FALSE)
cat("\n==== Authors' GLM using the PUBLISHED Q_mouse ====\n"); print(glm_pub, digits = 4, row.names = FALSE)

# Ortholog-set difference between today's orthogene output and the published loadings
writeLines(c(
  sprintf("genes only in today's rerun: %d", length(setdiff(rownames(Q_mouse), rownames(published_q)))),
  sprintf("genes only in published Q_mouse: %d", length(setdiff(rownames(published_q), rownames(Q_mouse))))
), file.path(OUT_DIR, "original_gene_set_difference.txt"))
