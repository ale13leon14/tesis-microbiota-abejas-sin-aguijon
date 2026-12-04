# Host genus effect vs study effect. Many host genera come from a single study, and each study
# had its own lab, primers, 16S region and depth.
#   1. PERMANOVA of each factor alone (host, continent, study, 16S region), with adjusted R2.
#   2. Sequential models: host after study and study after host; repeated with host genera found in >= 2 studies.
#   3. Dissimilarity between samples of the same genus in different studies vs different genera in the same study.
#   4. PERMANOVA with Aitchison distance (CLR).
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/04_hospedero_vs_estudio.R")
# About 15-30 min with 9999 permutations.

source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(vegan); library(dplyr); library(tidyr) })
step_title("Revisión: hospedero frente a estudio")
dir.create(out_path("revision_jurado"), showWarnings = FALSE)

ds <- load_dataset(); meta <- ds$meta; rel <- ds$rel; counts <- ds$counts
check_n("muestras", nrow(rel), EXPECTED_N)
REGION <- c(S1 = "V4", S2 = "V3-V4", S4 = "V3-V4", S5 = "V3-V4", S6 = "V4-V5", S7 = "V5-V6", S8 = "V3-V4",
            S9 = "V3-V4", S10_KWONG_A = "V4", S10_KWONG_WK = "V4", S11 = "V3-V4")
meta$region16S <- unname(REGION[meta$study]); stopifnot(!anyNA(meta$region16S))
d <- vegdist(rel, "bray"); n <- nrow(meta)
r2adj <- function(R2, k, n) 1 - (1 - R2) * (n - 1) / (n - k - 1)
tabla_adonis <- function(a) {      # drop Residual and Total rows
  k <- seq_len(nrow(a) - 2)
  data.frame(termino = rownames(a)[k], gl = a$Df[k], R2 = round(a$R2[k], 3), F = round(a$F[k], 2), P = a$`Pr(>F)`[k])
}

# --- 1. Each factor alone
cat("\n1. PERMANOVA de cada factor por separado (Bray-Curtis, n = ", n, ")\n", sep = "")
t1 <- bind_rows(lapply(c(Host_genus = "Host_genus", continente = "continent", estudio = "study", region_16S = "region16S"),
  function(v) {
    set.seed(SEED)
    a <- adonis2(d ~ g, data = data.frame(g = factor(meta[[v]])), permutations = N_PERM)
    data.frame(factor = v, grupos = a$Df[1] + 1, R2 = round(a$R2[1], 3),
               R2_ajustado = round(r2adj(a$R2[1], a$Df[1], n), 3), F = round(a$F[1], 2), P = a$`Pr(>F)`[1])
  }))
print(t1, row.names = FALSE); write_out(t1, "revision_jurado/permanova_factores.csv")

# --- 2. Sequential models
dat <- data.frame(study = factor(meta$study), Host_genus = factor(meta$Host_genus), continent = factor(meta$continent))
cat("\n2a. Todas las muestras. El orden importa: cada término explica lo que queda después de los anteriores.\n")
set.seed(SEED); s1 <- tabla_adonis(adonis2(d ~ study + Host_genus, data = dat, permutations = N_PERM, by = "terms"))
set.seed(SEED); s2 <- tabla_adonis(adonis2(d ~ Host_genus + study, data = dat, permutations = N_PERM, by = "terms"))
set.seed(SEED); s3 <- tabla_adonis(adonis2(d ~ study + continent, data = dat, permutations = N_PERM, by = "terms"))
sec <- bind_rows(cbind(modelo = "estudio + hospedero", s1), cbind(modelo = "hospedero + estudio", s2),
                 cbind(modelo = "estudio + continente", s3))
print(sec, row.names = FALSE)

multi <- meta %>% distinct(Host_genus, study) %>% count(Host_genus, name = "n_estudios") %>%
  filter(n_estudios >= 2) %>% pull(Host_genus)
k <- meta$Host_genus %in% multi
d2 <- as.dist(as.matrix(d)[k, k]); dat2 <- droplevels(dat[k, ])
cat(sprintf("\n2b. Solo géneros hospederos presentes en dos o más estudios (%d géneros, %d muestras): %s\n",
            length(multi), sum(k), paste(multi, collapse = ", ")))
set.seed(SEED); s4 <- tabla_adonis(adonis2(d2 ~ study + Host_genus, data = dat2, permutations = N_PERM, by = "terms"))
set.seed(SEED); s5 <- tabla_adonis(adonis2(d2 ~ Host_genus + study, data = dat2, permutations = N_PERM, by = "terms"))
sec2 <- bind_rows(cbind(modelo = "estudio + hospedero (géneros en 2+ estudios)", s4),
                  cbind(modelo = "hospedero + estudio (géneros en 2+ estudios)", s5))
print(sec2, row.names = FALSE)
write_out(bind_rows(sec, sec2), "revision_jurado/permanova_secuencial.csv")

# --- 3. Sample pairs: same genus / same study
m <- as.matrix(d); ij <- which(upper.tri(m), arr.ind = TRUE)
pares <- data.frame(bc = m[ij], g1 = meta$Host_genus[ij[, 1]], g2 = meta$Host_genus[ij[, 2]],
                    e1 = meta$study[ij[, 1]], e2 = meta$study[ij[, 2]])
pares$tipo <- with(pares, ifelse(g1 == g2, ifelse(e1 == e2, "mismo género, mismo estudio", "mismo género, distinto estudio"),
                                 ifelse(e1 == e2, "distinto género, mismo estudio", "distinto género, distinto estudio")))
t3 <- pares %>% group_by(tipo) %>% summarise(pares = n(), mediana_BC = round(median(bc), 3), media_BC = round(mean(bc), 3))
cat("\n3. Disimilitud de Bray-Curtis entre pares de muestras (0 = iguales, 1 = sin nada en común)\n")
print(as.data.frame(t3), row.names = FALSE); write_out(t3, "revision_jurado/pares_genero_estudio.csv")

t3g <- bind_rows(lapply(multi, function(g) {
  a <- pares$bc[pares$g1 == g & pares$g2 == g & pares$e1 != pares$e2]
  b <- pares$bc[xor(pares$g1 == g, pares$g2 == g) & pares$e1 == pares$e2]
  data.frame(genero = g, n_estudios = length(unique(meta$study[meta$Host_genus == g])),
             mismo_genero_distinto_estudio = round(median(a), 3), con_otros_generos_mismo_estudio = round(median(b), 3),
             mas_parecido_a_su_genero = median(a) < median(b))
}))
cat("\n   Por género hospedero (medianas de Bray-Curtis):\n"); print(t3g, row.names = FALSE)
write_out(t3g, "revision_jurado/pares_por_genero.csv")

# --- 4. Aitchison (CLR)
clr <- function(x) { lx <- log(as.matrix(x) + 1); lx - rowMeans(lx) }
da <- dist(clr(counts))
t4 <- bind_rows(lapply(c(Host_genus = "Host_genus", continente = "continent", estudio = "study"), function(v) {
  set.seed(SEED); a <- adonis2(da ~ g, data = data.frame(g = factor(meta[[v]])), permutations = N_PERM)
  data.frame(factor = v, R2 = round(a$R2[1], 3), R2_ajustado = round(r2adj(a$R2[1], a$Df[1], n), 3), F = round(a$F[1], 2), P = a$`Pr(>F)`[1])
}))
cat("\n4. PERMANOVA con distancia de Aitchison (CLR de los conteos, pseudoconteo 1)\n")
print(t4, row.names = FALSE); write_out(t4, "revision_jurado/permanova_aitchison.csv")
