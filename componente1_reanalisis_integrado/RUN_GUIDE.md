# How to run the pipeline

Steps 1–2 (download → genus tables) are already done and verified; you do not need to repeat them.
A full re-run starts at step A.

## Before the first run

1. Put this folder anywhere on your computer (for example `Documents/stingless_bee_16S_meta`).
2. Check that these files are in your results folder (`~/stingless_bee_core_microbiome/results` in WSL):
   - `<study>_genus_table_merged.tsv` and `metadata_<study>.tsv` for the 11 studies
   - `meta_df_511_with_realm_FINAL.rds` and `tree_dated_FINAL_20genera_Grafen.rds`
3. In R (Windows), install the packages once:
   ```r
   install.packages(c("vegan", "ape", "phytools", "phangorn", "geosphere", "dplyr", "tidyr", "tibble",
                      "ggplot2", "patchwork", "hexbin", "readxl", "permute", "FSA", "flextable", "officer"))
   ```

## A. R, part 1 — dataset, community, evolution (Windows)

Open a terminal in this folder and run:
```
Rscript run_all.R
```
From RStudio instead: `setwd("<this folder>"); source("run_all.R")`.
It prints the sample count after each step and stops if one is not the expected value
(509 after QC, 465 with coordinates). It takes about 30–60 min (9999 permutations).

## B. Tax4Fun2 (WSL)

```bash
cd /mnt/c/Users/<you>/Documents/stingless_bee_16S_meta
bash 6_function/01_export_tax4fun2_inputs.sh      # bacterial ASVs of the QC samples, per study
Rscript 6_function/02_run_tax4fun2.R              # BLAST + prediction; hours; skips finished studies
```

## C. R, part 2 — function, barriers, figures (Windows)

```
Rscript run_all.R function
```
From RStudio: `RUN_PART <- "function"; source("run_all.R")`.

## Where the results are

`results/rerun_2026/` (your old files in `results/` are not touched):
- `final_numbers.tsv` — every number for the manuscript, its source script and the value in the current draft
- `figures/` — Figures 1–6, supplementary figures, `Tables.docx`
- one `.csv` / `.rds` per analysis

## Useful options

| Want to | Do |
|---|---|
| Use another results folder | `Sys.setenv(BEE_RESULTS = "path")` in R, or set the environment variable |
| Re-run one step only | `Rscript -e 'source("4_community/community_ecology.R")'` from this folder |
| Quick test (not for the paper) | set `BEE_NPERM=99`, `BEE_NSIM=99`, `BEE_BOOT_ITER=10` before running |
| Change a decision | edit `config/config.R` and run again |
| Update coordinates after editing an Excel | `Rscript 3_dataset/01_build_coordinates.R`, then step A |
