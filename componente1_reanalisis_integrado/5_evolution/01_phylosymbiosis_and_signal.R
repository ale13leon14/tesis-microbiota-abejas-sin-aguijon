# Host-genus level: partial Mantel (phylosymbiosis), phylogenetic signal (Blomberg's K, Pagel's lambda)
# and continuous ancestral-state maps of the core genera.
source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(phytools) })
step_title("5.1  Phylosymbiosis and phylogenetic signal")
dat <- load_dataset(); meta <- dat$meta; rel <- dat$rel; counts <- dat$counts

all_genera <- sort(unique(meta$Host_genus))
tree <- build_host_tree(all_genera); save_out(tree, "host_tree_grafen.rds")
sets <- list(all = all_genera, min_n2 = host_genera_min_n(meta))
cat("Left out of the min_n2 set:", paste(setdiff(sets$all, sets$min_n2), collapse = ", "), "\n")

# --- Partial Mantel (Kwong et al. 2017 design)
# Microbiome: Sorensen between host-genus mean profiles; phylogeny: nodal distance; geography: Haversine
# between host-genus centroids (only samples with usable coordinates, D3). Genera without coordinates drop out.
nod <- nodal_distance(tree)
mantel_set <- function(genera, label) {
  cen <- genus_centroids(meta, genera); g <- cen$Host_genus
  if (length(setdiff(genera, g))) message("  [", label, "] no coordinates, left out: ", paste(setdiff(genera, g), collapse = ", "))
  sor <- vegdist(genus_profiles(rel, meta, g)[g, ], "bray", binary = TRUE)
  phy <- as.dist(nod[g, g])
  geo <- as.dist(geosphere::distm(cbind(cen$lon, cen$lat), fun = geosphere::distHaversine))
  run <- function(f) { set.seed(SEED); f }
  m <- list(run(mantel(phy, sor, permutations = N_PERM)), run(mantel(geo, sor, permutations = N_PERM)),
            run(mantel.partial(phy, sor, geo, permutations = N_PERM)), run(mantel.partial(geo, sor, phy, permutations = N_PERM)))
  data.frame(set = label, n_host_genera = length(g),
             test = c("phylogeny", "geography", "phylogeny | geography", "geography | phylogeny"),
             r = sapply(m, `[[`, "statistic"), P = sapply(m, `[[`, "signif"))
}
mt <- bind_rows(lapply(names(sets), function(s) mantel_set(sets[[s]], s)))
print(mt, digits = 3, row.names = FALSE); write_out(mt, "mantel_host_genus.csv")
p <- mt[mt$set == "min_n2", ]
record_number("Phylosymbiosis", "partial Mantel r, phylogeny | geography", p$r[3], "5_evolution/01", ms("mantel_phylo_given_geo"))
record_number("Phylosymbiosis", "partial Mantel P, phylogeny | geography", p$P[3], "5_evolution/01")
record_number("Phylosymbiosis", "partial Mantel r, geography | phylogeny", p$r[4], "5_evolution/01", ms("mantel_geo_given_phylo"))
record_number("Phylosymbiosis", "partial Mantel P, geography | phylogeny", p$P[4], "5_evolution/01")
record_number("Phylosymbiosis", "host genera in partial Mantel", p$n_host_genera[1], "5_evolution/01")

# --- Phylogenetic signal: trait = mean relative abundance (x100) per host genus
E <- shannon_H(counts) / log(rowSums(counts > 0)); E[!is.finite(E)] <- NA
sig <- bind_rows(lapply(names(sets), function(s) {
  prof <- genus_profiles(rel, meta, sets[[s]]) * 100
  traits <- c(lapply(setNames(CORE_GENERA, CORE_GENERA), function(tx) setNames(prof[, tx], rownames(prof))),
              list("Shannon evenness" = sapply(rownames(prof), function(g) mean(E[meta$Host_genus == g], na.rm = TRUE))))
  bind_rows(lapply(names(traits), function(v) {
    x <- traits[[v]]; x <- x[is.finite(x)]; tr <- keep.tip(tree, names(x))
    set.seed(SEED); K <- phylosig(tr, x, method = "K", test = TRUE, nsim = N_SIM)
    set.seed(SEED); L <- phylosig(tr, x, method = "lambda", test = TRUE)
    data.frame(set = s, trait = v, n_host_genera = length(x), K = unname(K$K), P_K = K$P, lambda = unname(L$lambda), P_lambda = L$P)
  }))
}))
print(sig, digits = 3, row.names = FALSE); write_out(sig, "phylogenetic_signal.csv")
core_sig <- sig[sig$set == "min_n2" & sig$trait %in% CORE_GENERA, ]
record_number("Phylogenetic signal", "max Blomberg's K (core genera)", max(core_sig$K), "5_evolution/01")
record_number("Phylogenetic signal", "min P of K (core genera)", min(core_sig$P_K), "5_evolution/01")
record_number("Phylogenetic signal", "max Pagel's lambda (core genera)", max(core_sig$lambda), "5_evolution/01")
record_number("Phylogenetic signal", "min P of lambda (core genera)", min(core_sig$P_lambda), "5_evolution/01")

# --- Ancestral-state maps (supplementary; min_n2 set)
prof <- genus_profiles(rel, meta, sets$min_n2) * 100
panel <- function(x, title, colour) {
  tr <- keep.tip(tree, names(x))
  obj <- setMap(contMap(tr, x, plot = FALSE, res = 200), colors = colorRampPalette(c("#F7F7F0", colour))(200))
  plot(obj, fsize = 0.9, lwd = 5, outline = FALSE, legend = 0.5, ftype = "i")
  title(main = title, sub = sprintf("Range: %.1f-%.1f%%", min(x), max(x)), font.main = 3)
}
draw <- function() { par(mfrow = c(3, 2), mar = c(3, 2, 4, 2))
  for (tx in CORE_GENERA) panel(setNames(prof[, tx], rownames(prof)), tx, PAL_BY_GENUS[[tx]]) }
pdf(fig_path("FigS_ancestral_states_core.pdf"), width = 14, height = 18); draw(); invisible(dev.off())
