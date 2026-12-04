# Does the core change with other criteria? Same core_by_species() as the pipeline, with:
#   host species with >= 3 samples; detection 0.01 % and 1 %; within-species prevalence 30 % and 75 %;
#   Lactobacillus counted only when assigned by BEExact (needs 01_lactobacillus_por_base.py).
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/02_nucleo_sensibilidad.R")

source("config/config.R"); source("R/helpers.R"); source("R/srr_to_sample.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
step_title("Revisión: sensibilidad del núcleo")
dir.create(out_path("revision_jurado"), showWarnings = FALSE)
to_sample_id <- function(v) ifelse(v %in% names(SRR_TO_SAMPLE), unname(SRR_TO_SAMPLE[v]), v)

ds <- load_dataset(); meta <- ds$meta; rel <- ds$rel
check_n("muestras", nrow(rel), EXPECTED_N)

# Same matrix, but Lactobacillus keeps only the BEExact part
rel_bx <- NULL
f <- out_path("revision_jurado/lacto_por_muestra.csv")
if (file.exists(f)) {
  lp <- read.csv(f); lp$sample_id <- to_sample_id(lp$sample)
  lp <- lp[match(rownames(rel), lp$sample_id), ]
  fr <- with(lp, ifelse(lacto_beexact + lacto_silva > 0, lacto_beexact / (lacto_beexact + lacto_silva), 0))
  if (any(is.na(fr))) message("  ", sum(is.na(fr)), " muestras sin dato por base: se dejan como estaban")
  fr[is.na(fr)] <- 1
  rel_bx <- rel; rel_bx[, "Lactobacillus"] <- rel[, "Lactobacillus"] * fr
} else message("  No encontré ", f, ": corre primero 01_lactobacillus_por_base.py en WSL")

esc <- list(
  "Base (0,1 %; 2 muestras; 50 %)" = list(m = rel, a = list()),
  "Especies con 3 o más muestras"  = list(m = rel, a = list(min_samples = 3)),
  "Detección 0,01 %"               = list(m = rel, a = list(detection = 1e-4)),
  "Detección 1 %"                  = list(m = rel, a = list(detection = 0.01)),
  "Prevalencia en especie 30 %"    = list(m = rel, a = list(prev_within = 0.30)),
  "Prevalencia en especie 75 %"    = list(m = rel, a = list(prev_within = 0.75)))
if (!is.null(rel_bx)) {
  esc[["Lactobacillus solo BEExact"]] <- list(m = rel_bx, a = list())
  esc[["Lactobacillus solo BEExact y 3 o más muestras"]] <- list(m = rel_bx, a = list(min_samples = 3))
}

nivel_es <- c(Universal = "universal", Extended = "extendido", Accessory = "accesorio", Rare = "raro")
tab <- bind_rows(lapply(names(esc), function(n) {
  x <- do.call(core_by_species, c(list(rel = esc[[n]]$m, meta = meta), esc[[n]]$a))
  data.frame(escenario = n, n_especies = x$n_species, genero = names(x$consistency),
             pct_especies = round(100 * x$consistency, 1), nivel = unname(nivel_es[x$tier]))
}))
write_out(tab, "revision_jurado/nucleo_sensibilidad.csv")

resumen <- tab %>% filter(genero %in% CORE_GENERA) %>%
  mutate(valor = paste0(format(pct_especies, nsmall = 1), " (", nivel, ")")) %>%
  select(escenario, n_especies, genero, valor) %>% pivot_wider(names_from = genero, values_from = valor)
write_out(resumen, "revision_jurado/nucleo_sensibilidad_resumen.csv")
cat("\n% de especies hospederas en que está cada género (nivel del núcleo)\n")
print(as.data.frame(resumen), row.names = FALSE)

otros <- tab %>% filter(!genero %in% CORE_GENERA, pct_especies >= 50) %>%
  group_by(genero) %>% summarise(max_pct = max(pct_especies), escenarios = paste(escenario, collapse = "; "))
cat("\nOtros géneros que llegan a 50 % o más en algún escenario:\n")
if (nrow(otros)) print(as.data.frame(otros), row.names = FALSE) else cat("  ninguno\n")
