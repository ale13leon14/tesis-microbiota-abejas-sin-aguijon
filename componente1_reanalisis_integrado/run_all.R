# Master script for the R part of the pipeline (steps 3-7). See RUN_GUIDE.md.
#   Rscript run_all.R            # steps 3-5; then 6-7 if the Tax4Fun2 outputs already exist
#   Rscript run_all.R function   # only steps 6.3-7 (after running Tax4Fun2 in WSL)
# From RStudio: setwd("<this folder>"); source("run_all.R")   (part 2: RUN_PART <- "function" before source)
args <- if (exists("RUN_PART")) RUN_PART else commandArgs(trailingOnly = TRUE)
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(self)) setwd(dirname(normalizePath(self)))
source("config/config.R")

part_a <- c("3_dataset/02_build_dataset.R", "4_community/community_ecology.R",
            "5_evolution/01_phylosymbiosis_and_signal.R", "5_evolution/02_gains_losses.R")
part_b <- c("6_function/03_pathway_matrix.R", "6_function/04_function_vs_taxonomy.R",
            "6_function/05_biogeographic_barriers.R", "7_figures/make_figures.R")
tax4fun2_ready <- all(file.exists(file.path(TAX4FUN2_OUTPUT, STUDIES, "pathway_prediction.txt")))

steps <- if (identical(args, "function")) part_b else c(part_a, if (tax4fun2_ready) part_b)
if (!identical(args, "function")) unlink(file.path(OUT_DIR, "final_numbers.tsv"))
t0 <- Sys.time()
for (s in steps) {
  t1 <- Sys.time()
  source(s, local = new.env())
  message(sprintf("  done: %s (%.1f min)", s, as.numeric(difftime(Sys.time(), t1, units = "mins"))))
}
writeLines(c(capture.output(sessionInfo()), "", paste("Total time:", format(Sys.time() - t0))),
           file.path(OUT_DIR, "sessionInfo.txt"))

if (!tax4fun2_ready && !identical(args, "function")) {
  cat("\nSteps 3-5 finished. Next: run Tax4Fun2 in WSL (RUN_GUIDE.md, step B), then:  Rscript run_all.R function\n")
} else {
  cat("\nPipeline finished. Results:", OUT_DIR, "\n  final_numbers.tsv = every number for the manuscript\n")
  print(read.delim(file.path(OUT_DIR, "final_numbers.tsv")), row.names = FALSE)
}
