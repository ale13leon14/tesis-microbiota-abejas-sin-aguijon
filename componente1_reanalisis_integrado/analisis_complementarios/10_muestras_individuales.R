# Does mixing single-gut and pooled samples change the core or alpha diversity?
# Only S7 reports single bees; the other studies used pools or do not say.
#   1. Core (core_by_species) with all samples, without S7 and with S7 only.
#   2. Alpha diversity (1000 reads, 100 rarefactions) by continent with and without S7,
#      and S7 vs other samples from the same continent and host genera.
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/10_muestras_individuales.R")

source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(vegan); library(dplyr); library(tidyr) })
step_title("Revisión: intestinos individuales (S7) frente a grupos de intestinos")
dir.create(out_path("revision_jurado"), showWarnings = FALSE)
ds <- load_dataset(); meta <- ds$meta; rel <- ds$rel; counts <- ds$counts
indiv <- meta$study == "S7"
cat(sprintf("Muestras de S7 (individuales): %d de %d; continente: %s; géneros hospederos: %s\n", sum(indiv), nrow(meta),
            paste(unique(meta$continent[indiv]), collapse = ", "), paste(sort(unique(meta$Host_genus[indiv])), collapse = ", ")))

# --- 1. Core
nivel_es <- c(Universal = "universal", Extended = "extendido", Accessory = "accesorio", Rare = "raro")
esc <- list("Todas las muestras" = rep(TRUE, nrow(meta)), "Sin S7 (grupos o sin dato)" = !indiv, "Solo S7 (individuales)" = indiv)
tab <- bind_rows(lapply(names(esc), function(n) {
  s <- esc[[n]]; x <- core_by_species(rel = rel[s, , drop = FALSE], meta = meta[s, ])
  data.frame(escenario = n, n_especies = x$n_species, genero = names(x$consistency),
             pct_especies = round(100 * x$consistency, 1), nivel = unname(nivel_es[x$tier]))
}))
res1 <- tab %>% filter(genero %in% CORE_GENERA) %>%
  mutate(valor = paste0(format(pct_especies, nsmall = 1), " (", nivel, ")")) %>%
  select(escenario, n_especies, genero, valor) %>% pivot_wider(names_from = genero, values_from = valor)
cat("\n1. % de especies hospederas en que está cada género del núcleo (nivel)\n"); print(as.data.frame(res1), row.names = FALSE)
write_out(res1, "revision_jurado/nucleo_individuales.csv")
otros <- tab %>% filter(escenario == "Solo S7 (individuales)", !genero %in% CORE_GENERA, pct_especies >= 50)
if (nrow(otros)) { cat("   Otros géneros en 50 % o más de las especies de S7:\n"); print(otros[, c("genero", "pct_especies", "nivel")], row.names = FALSE) }

# --- 2. Alpha diversity
PROF <- 1000; REP <- 100
acum <- matrix(0, nrow(counts), 3, dimnames = list(rownames(counts), c("riqueza", "shannon", "pielou")))
for (i in seq_len(REP)) {
  set.seed(SEED + i); r <- rrarefy(round(as.matrix(counts)), PROF)
  S <- rowSums(r > 0); H <- diversity(r, "shannon")
  acum <- acum + cbind(S, H, ifelse(S > 1, H / log(S), NA))
}
alfa <- data.frame(acum / REP, continente = meta$continent, genero = meta$Host_genus, s7 = indiv)
med <- function(d) d %>% group_by(continente) %>%
  summarise(n = n(), riqueza = round(median(riqueza)), shannon = round(median(shannon), 2), pielou = round(median(pielou, na.rm = TRUE), 2), .groups = "drop")
t2 <- full_join(med(alfa), med(filter(alfa, !s7)), by = "continente", suffix = c("_todas", "_sin_S7"))
cat(sprintf("\n2a. Mediana de la diversidad alfa por continente (rarefacción a %d lecturas, %d repeticiones), con y sin S7\n", PROF, REP))
print(as.data.frame(t2), row.names = FALSE); write_out(t2, "revision_jurado/alfa_con_sin_S7.csv")
k1 <- kruskal.test(pielou ~ factor(continente), data = alfa); k2 <- kruskal.test(pielou ~ factor(continente), data = filter(alfa, !s7))
cat(sprintf("   Kruskal-Wallis de Pielou entre continentes: con S7 chi2 = %.1f, P = %.2g; sin S7 chi2 = %.1f, P = %.2g\n",
            k1$statistic, k1$p.value, k2$statistic, k2$p.value))

cont <- unique(meta$continent[indiv]); gen <- intersect(unique(alfa$genero[alfa$s7]), unique(alfa$genero[!alfa$s7 & alfa$continente %in% cont]))
sub <- filter(alfa, continente %in% cont, genero %in% gen)
cat(sprintf("\n2b. S7 frente a las otras muestras de %s de los mismos géneros (%s)\n", paste(cont, collapse = ", "), paste(gen, collapse = ", ")))
if (length(gen) && any(!sub$s7)) {
  for (v in c("riqueza", "shannon", "pielou")) {
    w <- wilcox.test(sub[[v]][sub$s7], sub[[v]][!sub$s7])
    cat(sprintf("   %-8s S7 (n = %d): %.2f | otras (n = %d): %.2f | Wilcoxon P = %.3g\n", v, sum(sub$s7), median(sub[[v]][sub$s7], na.rm = TRUE),
                sum(!sub$s7), median(sub[[v]][!sub$s7], na.rm = TRUE), w$p.value))
  }
} else cat("   No hay muestras de otros estudios con los mismos géneros en ese continente.\n")
