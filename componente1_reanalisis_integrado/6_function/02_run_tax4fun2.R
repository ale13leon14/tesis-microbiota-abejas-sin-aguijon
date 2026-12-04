# Tax4Fun2 1.1.5 functional prediction, one study at a time (run in WSL, R 4.3 with BLAST+ in the PATH).
#   Rscript 6_function/02_run_tax4fun2.R
# Parameters as in the original run: Ref99NR, identity >= 0.97, copy-number and pathway normalization.
# Studies already predicted are skipped.
library(Tax4Fun2)
PROJECT  <- path.expand(Sys.getenv("BEE_PROJECT", unset = "~/stingless_bee_core_microbiome"))
T4F      <- file.path(PROJECT, "tax4fun2_bacterial")
REF_DATA <- normalizePath(file.path(PROJECT, "classifier", "tax4fun2", "Tax4Fun2_ReferenceData_v2"))
STUDIES  <- c("S1", "S2", "S4", "S5", "S6", "S7", "S8", "S9", "S10_KWONG_A", "S10_KWONG_WK", "S11")
THREADS  <- 6
cat("Tax4Fun2", as.character(packageVersion("Tax4Fun2")), "| blastn:", Sys.which("blastn"), "\n")

status <- sapply(STUDIES, function(s) {
  input <- file.path(T4F, "input", s); output <- file.path(T4F, "output", s)
  fasta <- file.path(input, paste0(s, "_OTU.fasta")); table <- file.path(input, paste0(s, "_OTU_table.csv"))
  if (!file.exists(fasta) || !file.exists(table)) return("missing input")
  if (file.exists(file.path(output, "pathway_prediction.txt"))) return("already done")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  cat("\n==", s, format(Sys.time(), "%H:%M"), "==\n")
  tryCatch({
    runRefBlast(path_to_otus = fasta, path_to_reference_data = REF_DATA, path_to_temp_folder = output,
                database_mode = "Ref99NR", use_force = TRUE, num_threads = THREADS)
    makeFunctionalPrediction(path_to_otu_table = table, path_to_reference_data = REF_DATA, path_to_temp_folder = output,
                             database_mode = "Ref99NR", normalize_by_copy_number = TRUE,
                             min_identity_to_reference = 0.97, normalize_pathways = TRUE)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
})
print(data.frame(study = STUDIES, status = status), row.names = FALSE)
