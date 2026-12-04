# Beta diversity (Bray-Curtis PERMANOVA, betadisper, PCoA/NMDS), alpha diversity and the core microbiome.
source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
step_title("4  Community ecology")
dat <- load_dataset(); meta <- dat$meta; rel <- dat$rel; counts <- dat$counts

# --- Distances and PERMANOVA (D12: 9999 permutations, by = "margin")
bray <- vegdist(rel, method = "bray"); save_out(bray, "dist_bray.rds")
save_out(sorensen(rel), "dist_sorensen.rds")
perm <- bind_rows(lapply(c("Host_genus", "continent"), function(v) {
  a <- permanova_r2(bray, meta[[v]])
  b <- { set.seed(SEED); x <- adonis2(bray ~ g, data = data.frame(g = factor(meta[[v]])), by = "margin",
                                      permutations = permute::how(nperm = N_PERM, blocks = factor(meta$study))); x }
  data.frame(factor = v, R2 = a["R2"], F = a["F"], P = a["P"], P_within_study = b$`Pr(>F)`[1], row.names = NULL)
}))
print(perm, digits = 3, row.names = FALSE); write_out(perm, "permanova_bray.csv")
record_number("Community", "PERMANOVA R2 host genus", perm$R2[1], "4_community", ms("permanova_R2_host_genus"))
record_number("Community", "PERMANOVA R2 continent", perm$R2[2], "4_community", ms("permanova_R2_continent"))

set.seed(SEED)
bd <- bind_rows(lapply(c("Host_genus", "continent"), function(v) {
  t <- permutest(betadisper(bray, factor(meta[[v]])), permutations = N_PERM)$tab
  data.frame(factor = v, F = t$F[1], P = t$`Pr(>F)`[1])
}))
print(bd, digits = 3, row.names = FALSE); write_out(bd, "betadisper.csv")

# --- Ordination (D5: PCoA in the main figure, NMDS in the supplement)
pc <- cmdscale(bray, k = 2, eig = TRUE)
write_out(data.frame(sample_id = rownames(pc$points), PCo1 = pc$points[, 1], PCo2 = pc$points[, 2]), "pcoa_scores.csv")
write_out(data.frame(axis = c("PCo1", "PCo2"), pct = 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])), "pcoa_axes.csv")
for (k in 2:3) {
  set.seed(SEED)
  nm <- metaMDS(bray, k = k, trymax = NMDS_TRYMAX, autotransform = FALSE, trace = 0)
  cat(sprintf("NMDS k = %d: stress = %.3f (converged: %s)\n", k, nm$stress, nm$converged))
  save_out(nm, sprintf("nmds_k%d.rds", k))
  if (k == 2) record_number("Community", "NMDS stress (k = 2)", nm$stress, "4_community")
}

# --- Alpha diversity (genus counts, no rarefaction)
H <- shannon_H(counts); S <- rowSums(counts > 0); E <- H / log(S); E[!is.finite(E)] <- NA
alpha <- data.frame(sample_id = rownames(counts), shannon_H = H, richness = S, shannon_E = E,
                    continent = meta$continent, Host_genus = meta$Host_genus, species = meta$species)
write_out(alpha, "alpha_diversity.csv")
print(alpha %>% group_by(continent) %>% summarise(n = n(), H = mean(shannon_H), E = mean(shannon_E, na.rm = TRUE), .groups = "drop") %>%
        as.data.frame(), digits = 3)
kw <- kruskal.test(shannon_E ~ continent, data = alpha); print(kw)
record_number("Community", "Kruskal-Wallis evenness ~ continent, P", kw$p.value, "4_community")
if (requireNamespace("FSA", quietly = TRUE))
  write_out(FSA::dunnTest(shannon_E ~ factor(continent), data = alpha, method = "bonferroni")$res, "alpha_dunn_evenness.csv")

# --- Core microbiome (host-species level)
co <- core_by_species(rel, meta)
cat(sprintf("Host species with >= %d samples: %d (%d samples)\n", MIN_SAMPLES_SPECIES, co$n_species, co$n_samples))
core <- data.frame(taxon = names(co$consistency), pct_species = round(100 * co$consistency, 1),
                   tier = co$tier, n_species = co$n_species) %>% arrange(desc(pct_species)) %>% filter(pct_species >= 25)
print(core, row.names = FALSE); write_out(core, "core_table.csv")
save_out(co, "core_by_species.rds")
record_number("Core", "host species in the core analysis", co$n_species, "4_community")
for (tx in CORE_GENERA) record_number("Core", paste0(tx, " (% host species)"), 100 * co$consistency[tx], "4_community", ms(paste0("core_", tx)))

scenarios <- list("All samples" = list(), "Without S6 and S9" = list(exclude_studies = c("S6", "S9")),
                  "Without Melipona" = list(exclude_genera = "Melipona"), "Without Trigona" = list(exclude_genera = "Trigona"),
                  "Without Melipona and Trigona" = list(exclude_genera = c("Melipona", "Trigona")))
sens <- bind_rows(lapply(names(scenarios), function(s) {
  r <- do.call(core_by_species, c(list(rel = rel, meta = meta), scenarios[[s]]))
  data.frame(scenario = s, n_species = r$n_species, taxon = names(r$consistency),
             pct_species = round(100 * r$consistency, 1), tier = r$tier)
}))
write_out(sens, "core_sensitivity.csv")
print(sens %>% filter(taxon %in% CORE_GENERA) %>% select(scenario, taxon, pct_species) %>%
        pivot_wider(names_from = scenario, values_from = pct_species) %>% as.data.frame(), row.names = FALSE)
