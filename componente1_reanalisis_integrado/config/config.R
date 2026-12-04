# Configuration for the R part of the pipeline (steps 3-7).
# Every analysis decision (D1-D12, see README.md) is set here and nowhere else.

# --- Paths
# IN_DIR:  folder with the inputs (genus tables, metadata TSVs, curated metadata, host tree).
# OUT_DIR: everything this pipeline writes. Old results in IN_DIR are never overwritten.
IN_DIR      <- Sys.getenv("BEE_RESULTS", unset = "//wsl$/Ubuntu/home/alejandra/stingless_bee_core_microbiome/results")
OUT_DIR     <- Sys.getenv("BEE_OUT", unset = file.path(IN_DIR, "rerun_2026"))
PROJECT_DIR <- Sys.getenv("BEE_PROJECT", unset = dirname(IN_DIR))
if (!dir.exists(IN_DIR)) stop("IN_DIR not found: ", IN_DIR, "\nSet it with Sys.setenv(BEE_RESULTS = '<path to results>').")
dir.create(file.path(OUT_DIR, "figures"), recursive = TRUE, showWarnings = FALSE)

STUDIES <- c("S1", "S2", "S4", "S5", "S6", "S7", "S8", "S9", "S10_KWONG_A", "S10_KWONG_WK", "S11")

# Inputs
GENUS_TABLE    <- function(study) file.path(IN_DIR, paste0(study, "_genus_table_merged.tsv"))
METADATA_TSV   <- function(study) file.path(IN_DIR, paste0("metadata_", study, ".tsv"))
CURATED_META   <- file.path(IN_DIR, "meta_df_511_with_realm_FINAL.rds")   # curated host taxonomy, continent, realm
HOST_TREE_RDS  <- file.path(IN_DIR, "tree_dated_FINAL_20genera_Grafen.rds")
HOST_TREE_NWK  <- file.path(IN_DIR, "meliponini_tree_final.nwk")           # Rasmussen & Cameron (2010) topology
COORD_OVERRIDES <- file.path("3_dataset", "coordinates", "coords_manual_overrides.csv")
TAX4FUN2_OUTPUT <- file.path(PROJECT_DIR, "tax4fun2_bacterial", "output")  # written by step 6 (WSL)

# Metadata TSV column names
COLS <- c(sample_id = "Run", species = "Host_species", Host_genus = "Host_genus", study = "Study_id",
          country = "geo_loc_name_country", continent = "geo_loc_name_country_continent", lat_lon = "lat_lon")

# --- D1: sample QC
MIN_GENUS_READS   <- 1000                                     # reads assigned to a bacterial genus
MANUAL_EXCLUSIONS <- c(S7_81 = "100% Brucella reads (contamination)")
EXPECTED_N        <- 509

# --- D2: samples in functional analyses
EXPECTED_NO_PATHWAYS <- character(0)   # the 2026 run (bacterial ASVs) predicts pathways for every QC sample
EXPECTED_N_FUNCTION  <- 509            # (the original run had S10_KWONG_WK_1 empty: 508)

# --- D3: coordinates
# No approximate coordinates in geographic analyses, unless the study is the only one from its region.
# S4 (only African study) is kept; S5 (centre of a ~167 x 198 km prefecture) is excluded;
# the 11 Australian samples have no coordinates. Composition, core and function use all samples.
GEO_EXCLUDED_STUDIES <- c("S5")
EXPECTED_N_GEO       <- 465

# --- D4: biogeographic barriers
REALM_COLUMN <- "biogeographic_realm"                          # assigned by country in the curated metadata

# --- D6-D7: functional inference
# Tax4Fun2 input: bacterial ASVs of the QC samples only (6_function/01_export_tax4fun2_inputs.sh).
# Pathways kept: all KEGG pathways except these level-2 categories (eukaryote/human specific).
KEGG_LEVEL2_EXCLUDED <- c(
  "Cancers: Overview", "Cancers: Specific types", "Cardiovascular diseases", "Endocrine and metabolic diseases",
  "Endocrine system", "Immune diseases", "Immune system", "Infectious diseases: Bacterial",
  "Infectious diseases: Parasitic", "Infectious diseases: Viral", "Nervous system", "Neurodegenerative diseases",
  "Substance dependence", "Drug resistance: Antineoplastic", "Aging", "Circulatory system", "Digestive system",
  "Excretory system", "Development", "Cell growth and death", "Cellular community - eukaryotes",
  "Signaling molecules and interaction", "Signal transduction")
EXPECTED_N_PATHWAYS <- 204

# --- Composition and core
ABUNDANCE_DETECTION      <- 0.001     # genus "present" in a sample if relative abundance > 0.1 %
MIN_SAMPLES_SPECIES      <- 2         # host species with >= 2 samples enter the core
CORE_WITHIN_SPECIES_PREV <- 0.50      # genus present in a host species if present in >= 50 % of its samples
CORE_TIERS               <- c(Universal = 0.75, Extended = 0.50, Accessory = 0.25)   # share of host species
CORE_GENERA <- c("Lactobacillus", "Bifidobacterium", "Bombella", "Acetilactobacillus", "Bombilactobacillus")
GAINS_LOSSES_GENERA <- c(CORE_GENERA, "Fructobacillus", "Snodgrassella", "Gilliamella")

# --- Host-genus analyses
# Host genera with fewer samples are left out of genus-level analyses (Oxytrigona, n = 1).
# Both sets are reported; the primary one goes into final_numbers.tsv.
HOST_GENUS_MIN_N <- 2

# --- D9: sample-level bootstrap
BOOT_ITER          <- as.integer(Sys.getenv("BEE_BOOT_ITER", 999))
BOOT_MAX_PER_GENUS <- 15
BOOT_PERM          <- 99

# --- D12: randomness
SEED         <- 123
N_PERM       <- as.integer(Sys.getenv("BEE_NPERM", 9999))   # PERMANOVA and Mantel
N_SIM        <- as.integer(Sys.getenv("BEE_NSIM", 9999))    # Blomberg's K randomizations
NMDS_TRYMAX  <- 100
STRICT_N     <- Sys.getenv("BEE_STRICT", "TRUE") == "TRUE"   # stop when a sample count differs from the expected one
# (BEE_NPERM, BEE_NSIM and BEE_BOOT_ITER can be lowered for a quick test run; never for the final run.)

# --- Colours
PAL_BY_GENUS <- c(Lactobacillus = "#537CB9", Bifidobacterium = "#56B4C7", Bombella = "#61A386",
                  Acetilactobacillus = "#E0A84C", Bombilactobacillus = "#A5CD89", Fructobacillus = "#D08A6A",
                  Snodgrassella = "#8C7BAE", Gilliamella = "#BC87CC")

# --- Manuscript values (only for the comparison column of final_numbers.tsv)
MANUSCRIPT <- list(
  n_samples = 511, permanova_R2_host_genus = 0.350, permanova_R2_continent = 0.124,
  mantel_phylo_given_geo = -0.109, mantel_geo_given_phylo = 0.215,
  core_Lactobacillus = 89.1, core_Bifidobacterium = 89.1, core_Bombella = 72.7,
  core_Acetilactobacillus = 61.8, core_Bombilactobacillus = 56.4,
  R2_continent_taxonomic = 0.219, R2_continent_functional = 0.070, spearman_tax_func = 0.226,
  barrier_tax = 0.077, distance_tax = 0.116, barrier_func = -0.104, distance_func = 0.077,
  boot_tax_pct_sig = 35.7, boot_func_pct_sig = 100)
