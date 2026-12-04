# 1. Reads per study at each DADA2 step (input, filtered, merged, non-chimeric) for the 524 Meliponini
#    samples (509 kept + 15 excluded).
# 2. Genus rarefaction curves per study, with a line at the 1000-read threshold (Figure S5).
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/07_dada2_y_rarefaccion.R")

source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(vegan); library(dplyr); library(tidyr); library(ggplot2) })
step_title("Revisión: DADA2 por estudio y curvas de rarefacción")
dir.create(out_path("revision_jurado"), showWarnings = FALSE)
ds <- load_dataset(); meta <- ds$meta; counts <- ds$counts

# --- 1. DADA2
st <- read.delim("1_download_qc/denoising_stats_all_studies.tsv", check.names = FALSE)
excl <- read.csv(out_path("qc_excluded_samples.csv"))
ids <- union(meta$sample_id, excl$sample_id)
st <- st[st$sample_id %in% ids, ]
cat(sprintf("Muestras con estadísticas de DADA2: %d de %d (509 retenidas + %d excluidas)\n", nrow(st), length(ids), nrow(excl)))
if (length(setdiff(ids, st$sample_id))) cat("  Sin estadísticas:", paste(setdiff(ids, st$sample_id), collapse = ", "), "\n")
t1 <- st %>% group_by(estudio = study) %>%
  summarise(muestras = n(), entrada = sum(input), filtradas = sum(filtered), fusionadas = sum(merged), sin_quimeras = sum(non_chimeric),
            mediana_retencion_muestra = round(median(100 * non_chimeric / input), 1)) %>%
  mutate(pct_filtradas = round(100 * filtradas / entrada, 1), pct_fusionadas = round(100 * fusionadas / entrada, 1),
         pct_sin_quimeras = round(100 * sin_quimeras / entrada, 1)) %>%
  arrange(match(estudio, STUDIES))
cat("\n1. Lecturas por estudio en cada paso de DADA2 (% respecto a la entrada)\n")
print(as.data.frame(t1), row.names = FALSE); write_out(t1, "revision_jurado/dada2_por_estudio.csv")

# --- 2. Rarefaction curves per study
m <- round(as.matrix(counts))
tope <- 20000
curvas <- bind_rows(lapply(rownames(m), function(s) {
  x <- m[s, m[s, ] > 0]; n <- sum(x)
  prof <- unique(c(seq(100, min(n, tope), by = 200), min(n, tope)))
  data.frame(sample_id = s, lecturas = prof, generos = as.numeric(rarefy(x, prof)))
}))
curvas$estudio <- factor(meta$study[match(curvas$sample_id, meta$sample_id)], levels = STUDIES)
p <- ggplot(curvas, aes(lecturas, generos, group = sample_id)) +
  geom_line(linewidth = 0.25, alpha = 0.5, colour = "#2E5E73") +
  geom_vline(xintercept = MIN_GENUS_READS, linetype = "dashed", colour = "#B5442C") +
  facet_wrap(~estudio, ncol = 4, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 10000, 20000), labels = c("0", "10 000", "20 000")) +
  labs(x = "Lecturas asignadas a un género (submuestreo)", y = "Géneros bacterianos detectados") +
  theme_bw(base_size = 9) + theme(strip.background = element_rect(fill = "grey92"), panel.grid.minor = element_blank())
ggsave(fig_path("FiguraS5_rarefaccion_estudios.png"), p, width = 155, height = 150, units = "mm", dpi = 300, bg = "white")
cat("\n2. Figura guardada:", fig_path("FiguraS5_rarefaccion_estudios.png"), "\n")

# Reads needed to reach 90 % of each sample's genera (median per study)
t2 <- curvas %>% group_by(estudio, sample_id) %>% mutate(fraccion = generos / max(generos)) %>%
  summarise(lecturas_90 = min(lecturas[fraccion >= 0.9]), .groups = "drop") %>%
  group_by(estudio) %>% summarise(mediana_lecturas_90pct = median(lecturas_90), muestras_que_llegan_antes_de_1000 = mean(lecturas_90 <= 1000) * 100)
cat("   Lecturas a las que cada muestra alcanza el 90 % de los géneros que detecta (mediana por estudio)\n")
print(as.data.frame(t2), row.names = FALSE); write_out(t2, "revision_jurado/rarefaccion_por_estudio.csv")
