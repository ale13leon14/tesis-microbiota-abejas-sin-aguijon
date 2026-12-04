# Taxonomic vs functional composition on the same samples (D2):
#   PERMANOVA R2, Spearman decoupling, sample-level (partial) Mantel and the bootstrap (D9).
source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
step_title("6.4  Function vs taxonomy")
meta <- read_out("dataset_meta.rds"); tree <- read_out("host_tree_grafen.rds")
fun  <- read_out("dist_function.rds"); fids <- labels(fun)
tax_sor  <- align_dist(read_out("dist_sorensen.rds"), fids)
tax_bray <- align_dist(read_out("dist_bray.rds"), fids)
m <- meta[fids, ]

# --- PERMANOVA R2: how much less does continent/host explain function than taxonomy?
doms <- list("Taxonomic (Sorensen)" = tax_sor, "Taxonomic (Bray-Curtis)" = tax_bray, "Functional (Bray-Curtis)" = fun)
r2 <- bind_rows(lapply(c("continent", "Host_genus", REALM_COLUMN), function(v) bind_rows(lapply(names(doms), function(d) {
  x <- permanova_r2(doms[[d]], m[[v]]); data.frame(factor = v, domain = d, R2 = x["R2"], F = x["F"], P = x["P"], row.names = NULL) }))))
red <- r2 %>% select(factor, domain, R2) %>% pivot_wider(names_from = domain, values_from = R2) %>%
  mutate(reduction_vs_sorensen_pct = 100 * (1 - `Functional (Bray-Curtis)` / `Taxonomic (Sorensen)`),
         reduction_vs_bray_pct = 100 * (1 - `Functional (Bray-Curtis)` / `Taxonomic (Bray-Curtis)`))
print(as.data.frame(red), digits = 3)
write_out(left_join(r2, red %>% select(factor, starts_with("reduction")), by = "factor"), "r2_function_vs_taxonomy.csv")
rc <- red[red$factor == "continent", ]
record_number("Function vs taxonomy", "R2 continent, taxonomic (Sorensen)", rc$`Taxonomic (Sorensen)`, "6_function/04", ms("R2_continent_taxonomic"))
record_number("Function vs taxonomy", "R2 continent, functional", rc$`Functional (Bray-Curtis)`, "6_function/04", ms("R2_continent_functional"))
record_number("Function vs taxonomy", "R2 reduction vs Sorensen (%)", rc$reduction_vs_sorensen_pct, "6_function/04")

# --- Decoupling: Spearman between taxonomic and functional dissimilarity
sp <- cor.test(as.vector(tax_sor), as.vector(fun), method = "spearman", exact = FALSE)
write_out(data.frame(rho = unname(sp$estimate), P = sp$p.value, n_pairs = length(fun), n_samples = length(fids)), "decoupling_spearman.csv")
record_number("Function vs taxonomy", "Spearman rho, taxonomic vs functional", sp$estimate, "6_function/04", ms("spearman_tax_func"))

# --- Sample-level Mantel (samples with function and usable coordinates)
gids <- fids[m$use_in_geography]
geo  <- haversine_km(m[gids, ])
phy  <- sample_phylo_dist(tree, setNames(m[gids, "Host_genus"], gids))
resp <- list(taxonomic = align_dist(tax_sor, gids), functional = align_dist(fun, gids))
cat(sprintf("Samples with function and coordinates: %d\n", length(gids)))
ml <- bind_rows(lapply(names(resp), function(d) {
  y <- resp[[d]]; run <- function(f) { set.seed(SEED); f }
  t <- list(run(mantel(phy, y, permutations = N_PERM)), run(mantel(geo, y, permutations = N_PERM)),
            run(mantel.partial(phy, y, geo, permutations = N_PERM)), run(mantel.partial(geo, y, phy, permutations = N_PERM)))
  data.frame(domain = d, n_samples = length(gids), test = c("phylogeny", "geography", "phylogeny | geography", "geography | phylogeny"),
             r = sapply(t, `[[`, "statistic"), P = sapply(t, `[[`, "signif"))
}))
print(ml, digits = 3, row.names = FALSE); write_out(ml, "mantel_sample_level.csv")

# --- D9: bootstrap, both domains on the same subsamples (<= 15 samples per host genus)
genus <- setNames(m[gids, "Host_genus"], gids)
geo_m <- as.matrix(geo); phy_m <- as.matrix(phy); resp_m <- lapply(resp, as.matrix)
sub <- function(x, k) as.dist(x[k, k])
set.seed(SEED)
boot <- bind_rows(lapply(seq_len(BOOT_ITER), function(i) {
  k <- unlist(lapply(split(names(genus), genus), function(s) s[sample.int(length(s), min(length(s), BOOT_MAX_PER_GENUS))]))
  bind_rows(lapply(names(resp_m), function(d) {
    a <- mantel.partial(sub(phy_m, k), sub(resp_m[[d]], k), sub(geo_m, k), permutations = BOOT_PERM)
    b <- mantel.partial(sub(geo_m, k), sub(resp_m[[d]], k), sub(phy_m, k), permutations = BOOT_PERM)
    data.frame(iteration = i, n = length(k), domain = d, test = c("phylogeny | geography", "geography | phylogeny"),
               r = c(a$statistic, b$statistic), P = c(a$signif, b$signif))
  }))
}))
write_out(boot, "bootstrap_iterations.csv")
bs <- boot %>% group_by(domain, test) %>%
  summarise(mean_r = mean(r), min_r = min(r), max_r = max(r), pct_P_below_0.05 = 100 * mean(P < 0.05), .groups = "drop")
print(as.data.frame(bs), digits = 3); write_out(bs, "bootstrap_summary.csv")
g <- function(d) bs$pct_P_below_0.05[bs$domain == d & bs$test == "geography | phylogeny"]
record_number("Bootstrap", "taxonomic: % iterations with P < 0.05 (geography | phylogeny)", g("taxonomic"), "6_function/04", ms("boot_tax_pct_sig"))
record_number("Bootstrap", "functional: % iterations with P < 0.05 (geography | phylogeny)", g("functional"), "6_function/04", ms("boot_func_pct_sig"))
