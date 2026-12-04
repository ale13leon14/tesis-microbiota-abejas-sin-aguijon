# Genus tables (BEExact + SILVA) + metadata -> final dataset after QC (D1) with coordinates (D3).
# Outputs: dataset_counts.rds, dataset_relabund.rds, dataset_meta.rds, coordinates_used.csv,
#          qc_reads_per_sample.csv, qc_excluded_samples.csv, qc_kept_samples.tsv (input for Tax4Fun2 export)
source("config/config.R"); source("R/helpers.R"); source("R/srr_to_sample.R")
suppressPackageStartupMessages(library(dplyr))
step_title("3.2  Build dataset")
to_sample_id <- function(v) ifelse(v %in% names(SRR_TO_SAMPLE), unname(SRR_TO_SAMPLE[v]), v)

# --- Genus tables
read_genus_table <- function(f) {
  lines <- readLines(f, warn = FALSE)
  header <- sub("^#OTU ID", "taxonomy", lines[grepl("^#OTU ID", lines)])
  df <- read.delim(text = paste(c(header, lines[!grepl("^#", lines)]), collapse = "\n"),
                   check.names = FALSE, quote = "")
  df$genus <- vapply(strsplit(as.character(df$taxonomy), ";"), function(p) {
    g <- sub("^g__", "", trimws(p)[grepl("^g__", trimws(p))][1])
    if (is.na(g) || g %in% c("", "__", "uncultured") || grepl("^__", g)) NA_character_ else g
  }, character(1))
  samples <- setdiff(names(df), c("taxonomy", "genus"))
  total <- colSums(df[, samples, drop = FALSE])
  df <- df[!is.na(df$genus), ]
  agg <- rowsum(as.matrix(df[, samples, drop = FALSE]), group = df$genus)
  colnames(agg) <- to_sample_id(colnames(agg))
  list(table = agg, reads_total = setNames(total, to_sample_id(names(total))))
}
gt <- lapply(setNames(STUDIES, STUDIES), function(s) read_genus_table(GENUS_TABLE(s)))
genera <- Reduce(union, lapply(gt, function(x) rownames(x$table)))
merged <- do.call(cbind, lapply(gt, function(x) {
  m <- matrix(0, length(genera), ncol(x$table), dimnames = list(genera, colnames(x$table)))
  m[rownames(x$table), ] <- x$table; m }))
stopifnot(!anyDuplicated(colnames(merged)))
reads <- data.frame(sample_id = colnames(merged),
                    reads_total = unlist(lapply(gt, function(x) x$reads_total[colnames(x$table)]), use.names = FALSE),
                    reads_genus = colSums(merged), row.names = NULL)
cat(sprintf("Genus tables: %d genera x %d samples\n", nrow(merged), ncol(merged)))

# --- Metadata
tsv <- bind_rows(lapply(STUDIES, function(s) {
  m <- read.delim(METADATA_TSV(s), check.names = FALSE, colClasses = "character")
  for (k in names(COLS)) if (COLS[[k]] %in% names(m)) names(m)[names(m) == COLS[[k]]] <- k
  m$sample_id <- to_sample_id(m$sample_id); m
}))
stopifnot(!anyDuplicated(tsv$sample_id))
tsv <- as.data.frame(tsv); rownames(tsv) <- tsv$sample_id
curated <- as.data.frame(readRDS(CURATED_META))
if (!all(grepl("[A-Za-z]", rownames(curated)))) rownames(curated) <- curated$sample_id
both <- intersect(colnames(merged), rownames(tsv))
cat(sprintf("Samples with genus table and metadata: %d\n", length(both)))

# --- D1: QC
reads <- reads[reads$sample_id %in% both, ]
reads$excluded <- ifelse(reads$sample_id %in% names(MANUAL_EXCLUSIONS), MANUAL_EXCLUSIONS[reads$sample_id],
                  ifelse(reads$reads_genus < MIN_GENUS_READS, paste0("< ", MIN_GENUS_READS, " reads assigned to a genus"), ""))
write_out(reads, "qc_reads_per_sample.csv")
excl <- reads[reads$excluded != "", ]
excl$study <- tsv[excl$sample_id, "study"]; excl$Host_genus <- tsv[excl$sample_id, "Host_genus"]
write_out(excl, "qc_excluded_samples.csv")
cat(sprintf("Excluded: %d\n", nrow(excl))); print(excl[, c("sample_id", "study", "reads_total", "reads_genus", "excluded")], row.names = FALSE)
ids <- sort(reads$sample_id[reads$excluded == ""])
check_n("samples after QC", length(ids), EXPECTED_N)
missing <- setdiff(ids, rownames(curated))
if (length(missing)) stop("Samples kept by QC but absent from the curated metadata: ", paste(missing, collapse = ", "))

# --- Working metadata (host taxonomy, continent and realm from the curated table)
meta <- tsv[ids, c("sample_id", "study", "country", intersect("lat_lon", names(tsv))), drop = FALSE]
for (v in c("Host_genus", "species", "continent", REALM_COLUMN)) meta[[v]] <- as.character(curated[ids, v])
diff_tsv <- bind_rows(lapply(c("Host_genus", "species", "continent"), function(v) {
  a <- meta[[v]]; b <- tsv[ids, v]; k <- which(!is.na(b) & a != b)
  if (length(k)) data.frame(variable = v, sample_id = ids[k], curated = a[k], tsv = b[k]) }))
if (nrow(diff_tsv)) { message("  metadata TSV differs from the curated table in ", nrow(diff_tsv), " values (curated kept)")
                      write_out(diff_tsv, "qc_metadata_differences.csv") }

# --- D3: coordinates
meta$lat <- NA_real_; meta$lon <- NA_real_; meta$coord_source <- NA_character_; meta$coord_resolution <- NA_character_
for (src in list(curated[ids, , drop = FALSE], tsv[ids, , drop = FALSE])) {
  for (cl in grep("lat.*lon|coord", names(src), value = TRUE, ignore.case = TRUE)) {
    ll <- parse_latlon(src[[cl]]); new <- is.na(meta$lat) & !is.na(ll$lat)
    meta$lat[new] <- ll$lat[new]; meta$lon[new] <- ll$lon[new]
    meta$coord_source[new] <- "SRA"; meta$coord_resolution[new] <- "sample lat_lon (SRA)"
  }
}
ov <- read.csv(COORD_OVERRIDES, stringsAsFactors = FALSE)
k <- match(ov$sample_id, meta$sample_id); ok <- !is.na(k)
meta$lat[k[ok]] <- ov$lat[ok]; meta$lon[k[ok]] <- ov$lon[ok]
meta$coord_source[k[ok]] <- "paper (manual)"; meta$coord_resolution[k[ok]] <- ov$resolution[ok]
cat(sprintf("Coordinates: %d from SRA, %d from papers, %d missing\n", sum(meta$coord_source == "SRA", na.rm = TRUE),
            sum(meta$coord_source == "paper (manual)", na.rm = TRUE), sum(is.na(meta$lat))))
meta <- apply_coordinate_policy(meta)
check_n("samples in geographic analyses", sum(meta$use_in_geography), EXPECTED_N_GEO)
write_out(meta[, c("sample_id", "study", "Host_genus", "lat_original", "lon_original", "coord_source",
                   "coord_resolution", "use_in_geography")], "coordinates_used.csv")

# --- Matrices
counts <- t(merged[, ids]); counts <- counts[, colSums(counts) > 0, drop = FALSE]
rel <- counts / rowSums(counts)
cat(sprintf("Final dataset: %d samples x %d bacterial genera | %d host genera, %d host species\n",
            nrow(counts), ncol(counts), n_distinct(meta$Host_genus), n_distinct(meta$species)))
print(sort(table(meta$Host_genus), decreasing = TRUE))
save_out(counts, "dataset_counts.rds"); save_out(rel, "dataset_relabund.rds"); save_out(meta, "dataset_meta.rds")
srr <- setNames(names(SRR_TO_SAMPLE), SRR_TO_SAMPLE)
write.table(data.frame(`sample-id` = unname(srr[ids]), pipeline_id = ids, study = meta$study, check.names = FALSE),
            out_path("qc_kept_samples.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

record_number("Dataset", "samples after QC", length(ids), "3_dataset/02", ms("n_samples"))
record_number("Dataset", "samples excluded by QC", nrow(excl), "3_dataset/02")
record_number("Dataset", "host genera", n_distinct(meta$Host_genus), "3_dataset/02")
record_number("Dataset", "host species", n_distinct(meta$species), "3_dataset/02")
record_number("Dataset", "bacterial genera", ncol(counts), "3_dataset/02")
record_number("Dataset", "samples in geographic analyses", sum(meta$use_in_geography), "3_dataset/02")
