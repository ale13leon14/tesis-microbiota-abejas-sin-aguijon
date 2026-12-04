# Shared functions for steps 3-7. Source after config/config.R.
suppressPackageStartupMessages({ library(vegan); library(ape) })

# --- Input / output
out_path  <- function(f) file.path(OUT_DIR, f)
fig_path  <- function(f) file.path(OUT_DIR, "figures", f)
read_out  <- function(f) readRDS(out_path(f))
save_out  <- function(x, f) { saveRDS(x, out_path(f)); message("  saved: ", f); invisible(f) }
write_out <- function(x, f) { write.csv(x, out_path(f), row.names = FALSE); message("  saved: ", f); invisible(f) }
step_title <- function(x) cat("\n", strrep("=", 70), "\n", x, "\n", strrep("=", 70), "\n", sep = "")
fmt_p <- function(p) ifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))

check_n <- function(label, observed, expected) {
  ok <- observed == expected
  message(sprintf("  [%s] %s: n = %d (expected %d)", if (ok) "OK" else "MISMATCH", label, observed, expected))
  if (!ok && STRICT_N) stop(label, ": n = ", observed, ", expected ", expected,
                            ". Check the input, or update the expected value in config/config.R.")
  invisible(ok)
}

# One row per number reported in the manuscript; re-running a step replaces its rows.
record_number <- function(section, quantity, value, source, manuscript = NA) {
  f <- out_path("final_numbers.tsv")
  new <- data.frame(section = section, quantity = quantity, value = signif(as.numeric(value), 4),
                    manuscript = as.numeric(manuscript), source = source, stringsAsFactors = FALSE)
  old <- if (file.exists(f)) read.delim(f, stringsAsFactors = FALSE) else new[0, ]
  old <- old[!(old$section == section & old$quantity %in% quantity), , drop = FALSE]
  write.table(rbind(old, new), f, sep = "\t", row.names = FALSE, quote = FALSE)
}
ms <- function(key) if (!is.null(MANUSCRIPT[[key]])) MANUSCRIPT[[key]] else NA

# --- Coordinates
# Accepts "10.5 N 75.3 W", "-10.5 -75.3", "10,5 -75,3", "75.3 W 10.5 N".
parse_latlon <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""
  x <- gsub(",", " ", gsub("(?<=\\d),(?=\\d)", ".", x, perl = TRUE))
  out <- lapply(x, function(s) {
    tok <- regmatches(s, gregexpr("-?[0-9]+(?:\\.[0-9]+)?|[NSEWnsew]", s, perl = TRUE))[[1]]
    num <- suppressWarnings(as.numeric(tok[grepl("^-?[0-9]", tok)]))
    let <- toupper(tok[grepl("^[NSEWnsew]$", tok)])
    if (length(num) != 2) return(c(NA_real_, NA_real_))
    if (length(let) == 2) {
      if (let[1] %in% c("E", "W")) { num <- rev(num); let <- rev(let) }
      num <- num * ifelse(let %in% c("S", "W"), -1, 1)
    }
    if (abs(num[1]) > 90 || abs(num[2]) > 180) return(c(NA_real_, NA_real_))
    num
  })
  m <- do.call(rbind, out)
  list(lat = m[, 1], lon = m[, 2])
}

# D3: samples outside the geographic analyses keep their coordinates in lat_original/lon_original
# and get lat/lon = NA, so every geographic function ignores them.
apply_coordinate_policy <- function(meta, excluded = GEO_EXCLUDED_STUDIES) {
  if (!"lat_original" %in% names(meta)) { meta$lat_original <- meta$lat; meta$lon_original <- meta$lon }
  has <- !is.na(meta$lat_original) & !is.na(meta$lon_original)
  meta$use_in_geography <- has & !(meta$study %in% excluded)
  meta$lat <- ifelse(meta$use_in_geography, meta$lat_original, NA_real_)
  meta$lon <- ifelse(meta$use_in_geography, meta$lon_original, NA_real_)
  n_genus <- tapply(meta$use_in_geography, meta$Host_genus, sum)
  message(sprintf("  coordinates: %d of %d samples in geographic analyses | no coordinates: %d | excluded studies (%s): %d",
                  sum(meta$use_in_geography), nrow(meta), sum(!has), paste(excluded, collapse = ", "),
                  sum(has & meta$study %in% excluded)))
  if (any(n_genus == 0)) message("  host genera without geographic data: ", paste(names(n_genus)[n_genus == 0], collapse = ", "))
  meta
}

haversine_km <- function(meta) {
  m <- meta[!is.na(meta$lat) & !is.na(meta$lon), , drop = FALSE]
  d <- geosphere::distm(cbind(m$lon, m$lat), fun = geosphere::distHaversine) / 1000
  dimnames(d) <- list(m$sample_id, m$sample_id)
  as.dist(d)
}

# --- Dataset
load_dataset <- function() {
  meta <- read_out("dataset_meta.rds"); rel <- read_out("dataset_relabund.rds"); counts <- read_out("dataset_counts.rds")
  stopifnot(identical(rownames(meta), rownames(rel)), identical(rownames(meta), rownames(counts)),
            all(abs(rowSums(rel) - 1) < 1e-8))
  expected_geo <- !is.na(meta$lat_original) & !(meta$study %in% GEO_EXCLUDED_STUDIES)
  if (!identical(meta$use_in_geography, expected_geo))
    stop("dataset_meta.rds was built with another coordinate policy. Re-run 3_dataset/02_build_dataset.R.")
  list(meta = meta, rel = rel, counts = counts)
}

host_genera_min_n <- function(meta, min_n = HOST_GENUS_MIN_N) {
  tb <- table(meta$Host_genus); sort(names(tb)[tb >= min_n])
}

shannon_H <- function(m) {                 # natural log; same as vegan::diversity(m, "shannon")
  m <- as.matrix(m); p <- m / rowSums(m)
  H <- -rowSums(ifelse(p > 0, p * log(p), 0)); H[rowSums(m) == 0] <- NA; H
}

genus_profiles <- function(rel, meta, genera = NULL) {   # mean relative abundance per host genus
  g <- meta$Host_genus
  if (!is.null(genera)) { k <- g %in% genera; rel <- rel[k, , drop = FALSE]; g <- g[k] }
  pr <- rowsum(rel, group = g)
  pr / as.vector(table(g)[rownames(pr)])
}

genus_centroids <- function(meta, genera = NULL) {        # mean lat/lon of samples with coordinates
  m <- meta[!is.na(meta$lat) & !is.na(meta$lon), , drop = FALSE]
  if (!is.null(genera)) m <- m[m$Host_genus %in% genera, , drop = FALSE]
  tb <- aggregate(cbind(lat, lon) ~ Host_genus, data = m, FUN = mean)
  tb[order(tb$Host_genus), ]
}

align_dist <- function(d, ids) {
  m <- as.matrix(d)
  if (!all(ids %in% rownames(m))) stop("Distance matrix lacks samples: ", paste(head(setdiff(ids, rownames(m)), 5), collapse = ", "))
  as.dist(m[ids, ids])
}

sorensen <- function(rel, thr = ABUNDANCE_DETECTION) vegdist((rel > thr) * 1, method = "bray", binary = TRUE)

permanova_r2 <- function(d, groups, perm = N_PERM, seed = SEED) {
  set.seed(seed)
  a <- adonis2(d ~ g, data = data.frame(g = factor(groups)), permutations = perm, by = "margin")
  c(R2 = a$R2[1], F = a$F[1], P = a$`Pr(>F)`[1])
}

# --- Core (host-species level)
core_by_species <- function(rel, meta, detection = ABUNDANCE_DETECTION, min_samples = MIN_SAMPLES_SPECIES,
                            prev_within = CORE_WITHIN_SPECIES_PREV, exclude_genera = character(0),
                            exclude_studies = character(0)) {
  m <- meta[!(meta$Host_genus %in% exclude_genera) & !(meta$study %in% exclude_studies), , drop = FALSE]
  n_sp <- table(m$species); sp <- names(n_sp)[n_sp >= min_samples]
  prev <- sapply(sp, function(s) colMeans(rel[rownames(m)[m$species == s], , drop = FALSE] > detection))
  cons <- rowMeans(prev >= prev_within - 1e-12)
  tier <- cut(cons + 1e-9, c(-Inf, CORE_TIERS["Accessory"], CORE_TIERS["Extended"], CORE_TIERS["Universal"], Inf),
              labels = c("Rare", "Accessory", "Extended", "Universal"), right = FALSE)
  list(prev = prev, consistency = cons, tier = as.character(tier), n_species = length(sp), n_samples = nrow(m))
}

# --- Host tree
# One tree for every analysis: the curated .rds (Grafen branch lengths) or, if missing,
# the .nwk topology with Grafen branch lengths (power = 1).
build_host_tree <- function(genera) {
  tidy <- function(tr) { tr$tip.label <- gsub("^'|'$|[\r\n]", "", tr$tip.label); tr }
  if (file.exists(HOST_TREE_RDS)) tr <- tidy(readRDS(HOST_TREE_RDS))
  else if (file.exists(HOST_TREE_NWK)) tr <- compute.brlen(tidy(read.tree(HOST_TREE_NWK)), method = "Grafen", power = 1)
  else stop("No host tree: ", HOST_TREE_RDS, " or ", HOST_TREE_NWK)
  missing <- setdiff(genera, tr$tip.label)
  if (length(missing)) stop("Host genera missing from the tree: ", paste(missing, collapse = ", "))
  keep.tip(tr, genera)
}

nodal_distance <- function(tree) { tree$edge.length <- rep(1, nrow(tree$edge)); cophenetic.phylo(tree) }

# Sample-level host distance = cophenetic (Grafen) distance between the samples' host genera.
sample_phylo_dist <- function(tree, host_genus) {
  coph <- cophenetic(tree)
  d <- coph[host_genus, host_genus]; dimnames(d) <- list(names(host_genus), names(host_genus))
  as.dist(d)
}

# MPR reconstruction of a 0/1 trait; ties count as absent.
mpr_gains_losses <- function(trait, tree) {
  trait <- trait[!is.na(trait)]
  tr <- keep.tip(tree, names(trait))
  if (length(unique(trait)) == 1)
    return(list(root = if (trait[1] == 1) "present" else "absent", gains = 0, losses = 0, ties = 0,
                states = rep(as.character(trait[1]), length(tr$tip.label) + tr$Nnode), tree = tr))
  dat <- phangorn::phyDat(matrix(as.character(trait[tr$tip.label]), ncol = 1, dimnames = list(tr$tip.label, NULL)),
                          type = "USER", levels = c("0", "1"))
  anc <- phangorn::ancestral.pars(tr, dat, type = "MPR")
  n <- length(tr$tip.label) + tr$Nnode
  p <- t(sapply(seq_len(n), function(j) anc[[j]][1, ]))
  states <- ifelse(p[, 2] > p[, 1], "1", "0")
  ties <- sum(p[, 1] == p[, 2])
  pe <- states[tr$edge[, 1]]; ch <- states[tr$edge[, 2]]
  rp <- p[length(tr$tip.label) + 1, ]
  list(root = if (rp[2] > rp[1]) "present" else if (rp[1] > rp[2]) "absent" else "tie",
       gains = sum(pe == "0" & ch == "1"), losses = sum(pe == "1" & ch == "0"), ties = ties, states = states, tree = tr)
}
