# 1. Host-genus Mantel tests without centroids: (a) geographic distance = mean distance between all
#    samples of each pair of genera; (b) genera split by continent (e.g. Melipona-South America).
# 2. Phylogenetic signal (Blomberg's K, Pagel's lambda) with Benjamini-Hochberg and with CLR (logit for Pielou).
# 3. Alpha diversity by continent after rarefying to 1000 reads (100 repetitions).
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/05_filosimbiosis_y_alfa.R")
# About 10-20 min with 9999 permutations.

source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(vegan); library(dplyr); library(tidyr); library(phytools) })
step_title("Revisión: filosimbiosis, señal filogenética y diversidad alfa")
dir.create(out_path("revision_jurado"), showWarnings = FALSE)
ds <- load_dataset(); meta <- ds$meta; rel <- ds$rel; counts <- ds$counts
check_n("muestras", nrow(rel), EXPECTED_N)
tree <- build_host_tree(sort(unique(meta$Host_genus))); nod <- nodal_distance(tree)
generos <- host_genera_min_n(meta)                     # 19 genera with >= 2 samples (no Oxytrigona)

mantel4 <- function(sor, phy, geo, etiqueta) {
  f <- list(mantel(phy, sor, permutations = N_PERM), mantel(geo, sor, permutations = N_PERM),
            mantel.partial(phy, sor, geo, permutations = N_PERM), mantel.partial(geo, sor, phy, permutations = N_PERM))
  data.frame(analisis = etiqueta, unidades = attr(sor, "Size"),
             prueba = c("filogenia", "geografía", "filogenia | geografía", "geografía | filogenia"),
             r = round(sapply(f, `[[`, "statistic"), 3), P = round(sapply(f, `[[`, "signif"), 4))
}

# --- 1a. Mean distance between samples
cg <- meta[!is.na(meta$lat) & meta$Host_genus %in% generos, ]
g <- sort(unique(cg$Host_genus))
dkm <- as.matrix(haversine_km(cg))
geo_media <- matrix(0, length(g), length(g), dimnames = list(g, g))
for (a in g) for (b in g) if (a != b)
  geo_media[a, b] <- mean(dkm[cg$sample_id[cg$Host_genus == a], cg$sample_id[cg$Host_genus == b]])
cen <- genus_centroids(meta, g)
geo_cen <- as.dist(geosphere::distm(cbind(cen$lon, cen$lat), fun = geosphere::distHaversine) / 1000)
sor_g <- vegdist(genus_profiles(rel, meta, g)[g, ], "bray", binary = TRUE)
phy_g <- as.dist(nod[g, g])
set.seed(SEED); m_cen <- mantel4(sor_g, phy_g, geo_cen, "Por género, centroides (análisis original)")
set.seed(SEED); m_med <- mantel4(sor_g, phy_g, as.dist(geo_media), "Por género, distancia media entre muestras")

# --- 1b. Genera split by continent
cg$unidad <- paste(cg$Host_genus, cg$continent, sep = " | ")
uni <- names(which(table(cg$unidad) >= 2)); cu <- cg[cg$unidad %in% uni, ]
prof_u <- rowsum(rel[cu$sample_id, ], cu$unidad); prof_u <- prof_u / as.vector(table(cu$unidad)[rownames(prof_u)])
gen_u <- sub(" \\| .*", "", rownames(prof_u))
cen_u <- aggregate(cbind(lat, lon) ~ unidad, data = cu, FUN = mean); cen_u <- cen_u[match(rownames(prof_u), cen_u$unidad), ]
sor_u <- vegdist(prof_u, "bray", binary = TRUE)
phy_u <- as.dist(nod[gen_u, gen_u])
geo_u <- as.dist(geosphere::distm(cbind(cen_u$lon, cen_u$lat), fun = geosphere::distHaversine) / 1000)
set.seed(SEED); m_uni <- mantel4(sor_u, phy_u, geo_u, "Género por continente")
divididos <- names(which(table(gen_u) > 1))
cat("\nUnidades género-continente con 2 o más muestras:", length(uni), "| géneros divididos:", paste(divididos, collapse = ", "), "\n")

t1 <- bind_rows(m_cen, m_med, m_uni)
cat("\n1. Mantel y Mantel parcial (Sørensen de los perfiles medios; Pearson; ", N_PERM, " permutaciones)\n", sep = "")
print(t1, row.names = FALSE); write_out(t1, "revision_jurado/mantel_sin_centroides.csv")

# --- 2. Phylogenetic signal
E <- shannon_H(counts) / log(rowSums(counts > 0)); E[!is.finite(E)] <- NA
clr <- function(x) { x <- as.matrix(x); ps <- min(x[x > 0]) / 2; lx <- log(x + ps); lx - rowMeans(lx) }
C <- clr(counts)                                       # CLR per sample (pseudocount = half the smallest non-zero value)
logit <- function(p) log(p / (1 - p))
prof <- genus_profiles(rel, meta, generos) * 100
media_por_genero <- function(v) sapply(generos, function(h) mean(v[meta$Host_genus == h], na.rm = TRUE))
rasgos <- list(original = c(lapply(setNames(CORE_GENERA, CORE_GENERA), function(tx) setNames(prof[generos, tx], generos)),
                            list("Equitatividad de Pielou" = media_por_genero(E))),
               transformado = c(lapply(setNames(CORE_GENERA, CORE_GENERA), function(tx) media_por_genero(C[, tx])),
                                list("Equitatividad de Pielou" = media_por_genero(logit(pmin(pmax(E, 1e-6), 1 - 1e-6))))))
t2 <- bind_rows(lapply(names(rasgos), function(esc) bind_rows(lapply(names(rasgos[[esc]]), function(v) {
  x <- rasgos[[esc]][[v]]; x <- x[is.finite(x)]; tr <- keep.tip(tree, names(x))
  set.seed(SEED); K <- phylosig(tr, x, method = "K", test = TRUE, nsim = N_SIM)
  set.seed(SEED); L <- phylosig(tr, x, method = "lambda", test = TRUE)
  data.frame(escala = esc, rasgo = v, K = round(unname(K$K), 3), P_K = round(K$P, 4),
             lambda = round(unname(L$lambda), 3), P_lambda = round(L$P, 4))
})))) %>% group_by(escala) %>%
  mutate(P_K_BH = round(p.adjust(P_K, "BH"), 4), P_lambda_BH = round(p.adjust(P_lambda, "BH"), 4)) %>% ungroup()
cat("\n2. Señal filogenética (19 géneros hospederos). 'original' = abundancia relativa media (%);",
    "'transformado' = media del CLR (núcleo) y logit (Pielou). P_BH = corregido por Benjamini-Hochberg dentro de cada escala.\n")
print(as.data.frame(t2), row.names = FALSE); write_out(t2, "revision_jurado/senal_filogenetica_BH_CLR.csv")

# --- 3. Rarefied alpha diversity
PROF <- 1000; REP <- 100
cat(sprintf("\n3. Diversidad alfa tras rarefaccionar a %d lecturas (%d repeticiones; se promedia cada muestra)\n", PROF, REP))
acum <- matrix(0, nrow(counts), 3, dimnames = list(rownames(counts), c("riqueza", "shannon", "pielou")))
for (i in seq_len(REP)) {
  set.seed(SEED + i); r <- rrarefy(round(as.matrix(counts)), PROF)
  S <- rowSums(r > 0); H <- diversity(r, "shannon")
  acum <- acum + cbind(S, H, ifelse(S > 1, H / log(S), NA))
}
alfa <- data.frame(acum / REP, continente = meta$continent)
t3 <- alfa %>% group_by(continente) %>%
  summarise(n = n(), riqueza = sprintf("%.0f (%.0f-%.0f)", median(riqueza), quantile(riqueza, .25), quantile(riqueza, .75)),
            shannon = sprintf("%.2f (%.2f-%.2f)", median(shannon), quantile(shannon, .25), quantile(shannon, .75)),
            pielou = sprintf("%.2f (%.2f-%.2f)", median(pielou, na.rm = TRUE), quantile(pielou, .25, na.rm = TRUE), quantile(pielou, .75, na.rm = TRUE)))
print(as.data.frame(t3), row.names = FALSE); write_out(t3, "revision_jurado/alfa_rarefaccionada.csv")
for (v in c("riqueza", "shannon", "pielou")) {
  k <- kruskal.test(alfa[[v]] ~ factor(alfa$continente))
  cat(sprintf("   Kruskal-Wallis %s: chi2 = %.1f; P = %.2g\n", v, k$statistic, k$p.value))
}
dn <- FSA::dunnTest(pielou ~ factor(continente), data = alfa, method = "bonferroni")$res
cat("   Dunn (Bonferroni) para Pielou:\n"); print(dn[, c("Comparison", "Z", "P.adj")], row.names = FALSE, digits = 3)
write_out(dn, "revision_jurado/alfa_rarefaccionada_dunn.csv")
