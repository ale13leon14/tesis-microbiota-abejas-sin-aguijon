# Joins the Tax4Fun2 outputs, keeps prokaryote-relevant KEGG pathways (D7) and the functional sample set (D2).
# Outputs: pathway_matrix.rds (samples x pathways), pathways_kept.csv, dist_function.rds (Bray-Curtis)
source("config/config.R"); source("R/helpers.R"); source("R/srr_to_sample.R")
step_title("6.3  Pathway matrix")
meta <- read_out("dataset_meta.rds"); ids <- rownames(meta)

read_study <- function(s) {
  f <- file.path(TAX4FUN2_OUTPUT, s, "pathway_prediction.txt")
  if (!file.exists(f)) stop("Missing Tax4Fun2 output: ", f, "\nRun 6_function/01 and 02 in WSL first.")
  read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
}
tabs <- lapply(STUDIES, read_study)
info_cols <- c("pathway", "level1", "level2", "level3")
info <- unique(do.call(rbind, lapply(tabs, function(t) t[, info_cols])))
info <- info[!duplicated(info$pathway), ]
pw <- info$pathway
mat <- do.call(cbind, lapply(tabs, function(t) {
  x <- as.matrix(t[, setdiff(names(t), info_cols), drop = FALSE]); rownames(x) <- t$pathway
  out <- matrix(0, length(pw), ncol(x), dimnames = list(pw, colnames(x))); out[rownames(x), ] <- x; out
}))
colnames(mat) <- ifelse(colnames(mat) %in% names(SRR_TO_SAMPLE), unname(SRR_TO_SAMPLE[colnames(mat)]), colnames(mat))
missing <- setdiff(ids, colnames(mat))
if (length(missing)) message("  QC samples without Tax4Fun2 output: ", paste(missing, collapse = ", "))
mat <- t(mat[, intersect(ids, colnames(mat)), drop = FALSE])

# --- D7: pathway filter
kept <- info[!info$level2 %in% KEGG_LEVEL2_EXCLUDED, ]
cat(sprintf("KEGG pathways: %d predicted | %d level-2 categories excluded | %d kept (manuscript: %d)\n",
            nrow(info), length(intersect(KEGG_LEVEL2_EXCLUDED, info$level2)), nrow(kept), EXPECTED_N_PATHWAYS))
mat <- mat[, kept$pathway, drop = FALSE]
write_out(kept, "pathways_kept.csv")

# --- D2: samples with predicted pathways
empty <- c(missing, rownames(mat)[rowSums(mat) == 0])
cat("Samples without predicted pathways:", if (length(empty)) paste(empty, collapse = ", ") else "none", "\n")
if (!setequal(empty, EXPECTED_NO_PATHWAYS)) message("  note: expected without pathways: ", paste(EXPECTED_NO_PATHWAYS, collapse = ", "))
mat <- mat[rowSums(mat) > 0, , drop = FALSE]
check_n("samples in functional analyses", nrow(mat), EXPECTED_N_FUNCTION)
save_out(mat, "pathway_matrix.rds")
save_out(vegdist(mat, "bray"), "dist_function.rds")
record_number("Function", "KEGG pathways predicted", nrow(info), "6_function/03")
record_number("Function", "KEGG pathways kept", nrow(kept), "6_function/03", EXPECTED_N_PATHWAYS)
record_number("Function", "samples in functional analyses", nrow(mat), "6_function/03")
