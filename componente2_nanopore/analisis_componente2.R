# Component 2 analysis: gut bacteria (16S rRNA) and fungi (ITS) of Melipona eburnea,
# Melipona illota and Tetragonisca angustula, from the per-sample EMU output of 99_run_all.sh.
#
#   1. Read EMU output; drop species with < 10 estimated reads in a sample
#   2. Reads left after each step (Table S2)
#   3. Composition by genus, bee species and department (Gibberella merged into Fusarium)
#   4. 16S database comparison (EMU default, SILVA 138.1, BEExact)
#   5. Composition figure (Figure 6)
#   6. Alpha diversity: mean of 100 rarefactions, Kruskal-Wallis, Dunn test (Table 5, Figure 7)
#   7. Beta diversity: PERMANOVA with adjusted R2, betadisper, M. eburnea only, PCoA (Table 6, Figure 8)
#   8. ANCOM-BC2 at genus level (Table 7)
#   9. Rarefaction curves (Figure S4)
# Each part runs inside tryCatch, so one failure does not stop the rest.
#
# Usage: setwd("<project folder>"); source("<repo>/componente2_nanopore/analisis_componente2.R")
# (or set TESIS_PROJ). Needs metadata_muestras_ITS.csv (sample_id, especie, departamento) in the project folder.

library(tidyverse); library(vegan); library(ape); library(patchwork); library(ggrepel); library(phyloseq)
rename <- dplyr::rename; select <- dplyr::select; filter <- dplyr::filter; slice <- dplyr::slice
first <- dplyr::first; desc <- dplyr::desc; intersect <- base::intersect; setdiff <- base::setdiff

PROJ      <- Sys.getenv("TESIS_PROJ", getwd())   # same project folder as in 00_config.sh
EMU_OUT   <- file.path(PROJ, "03_emu_abundance")
DBS       <- file.path(PROJ, "04_taxonomy/databases")
# EMU output folders, named as in 99_run_all.sh. In the thesis run they were
# 03_emu_abundance_v2/16S_* and 03_emu_abundance_v3/ITS_unite-fungi.
EMU_DIR   <- c("16S_silva"       = file.path(EMU_OUT, "16S_silva"),
               "16S_emu_default" = file.path(EMU_OUT, "16S_emu-default"),
               "16S_beexact"     = file.path(EMU_OUT, "16S_beexact"),   # optional (comprobaciones/02_emu_beexact.sh)
               "ITS_unite-fungi" = file.path(EMU_OUT, "ITS_unite-fungi"))
TRIM_DIR  <- c("16S" = file.path(PROJ, "02_qc/trimmed/16S"), "ITS" = file.path(PROJ, "02_qc/trimmed/ITS"))
LOG_DIR   <- c("16S" = file.path(PROJ, "02_qc/logs"),        "ITS" = file.path(PROJ, "02_qc/logs"))   # without one log per sample, the fastq files are counted
# 16S database used for all analyses. The EMU default separates Acetilactobacillus;
# SILVA 138.1 merges it into Lactobacillus. Part 4 compares all available databases.
BASE_16S  <- "16S_emu_default"
DB_16S    <- c("16S_silva"       = file.path(DBS, "EMU_16S/silva"),
               "16S_emu_default" = file.path(DBS, "EMU_16S/emu_default"),
               "16S_beexact"     = file.path(DBS, "EMU_16S/beexact"))   # same paths as in 00_config.sh
TREE_16S  <- file.path(EMU_OUT, paste0("arbol_unifrac_", BASE_16S, ".nwk"))   # built on the first run
SALIDA    <- file.path(PROJ, "08_resultados/figuras"); TABLAS <- file.path(PROJ, "08_resultados/tablas")
SEMILLA   <- 2026; MIN_LECT <- 10; REPS <- 100
UMBRAL    <- 1000   # samples below this (after filtering) are flagged
EXCLUIR   <- c("J3ME1", "ZME1"); RENOMBRAR <- c("XTA2" = "ZTA2")
ANCHO_MM  <- 155; LETRA_PT <- 10
options(width = 200)
dir.create(SALIDA, showWarnings = FALSE, recursive = TRUE); dir.create(TABLAS, showWarnings = FALSE, recursive = TRUE)
seccion <- function(x) cat("\n", strrep("=", 70), "\n", x, "\n", strrep("=", 70), "\n", sep = "")
bloque <- function(nombre, expr) tryCatch(expr, error = function(e) message("  [FALLÓ] ", nombre, ": ", conditionMessage(e)))

col_especie <- c("Melipona eburnea" = "#0B6E58", "Melipona illota" = "#B08968", "Tetragonisca angustula" = "#6B7FA3")
col_depto   <- c("Amazonas" = "#D9A66B", "Loreto" = "#5A91C9", "Pasco" = "#A65D8F", "San Martín" = "#7A8C3A")
forma_depto <- c("Amazonas" = 16, "Loreto" = 17, "Pasco" = 15, "San Martín" = 18)
col_taxones <- c("#0B6E58", "#3FAC8A", "#6B7FA3", "#B08968", "#A65D8F", "#5A91C9", "#BCB876", "#CF8D92", "#6FCBAE", "#8878B0", "#D9A66B", "#4F8FA8")
tema <- function() theme_minimal(base_size = LETRA_PT) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "#333333"), strip.text = element_text(face = "bold"),
        legend.key.size = unit(3.5, "mm"), plot.title = element_text(face = "bold", size = rel(0.95)),
        plot.subtitle = element_text(colour = "#555555", size = rel(0.85)), plot.tag = element_text(face = "bold", size = LETRA_PT + 3),
        plot.background = element_rect(fill = "white", colour = NA))
coma <- function(x, d = 1) formatC(x, format = "f", digits = d, decimal.mark = ",")
fmt_p <- function(p) if (p < 0.001) "P < 0,001" else paste("P =", coma(p, 3))
guardar <- function(p, nombre, alto_mm) { ggsave(file.path(SALIDA, nombre), p, width = ANCHO_MM, height = alto_mm, units = "mm", dpi = 600, bg = "white"); message("  figura: ", nombre) }
escribir <- function(x, nombre) { write_csv(x, file.path(TABLAS, nombre)); invisible(x) }

# --- Metadata
meta <- read_csv(file.path(PROJ, "metadata_muestras_ITS.csv"), comment = "#", show_col_types = FALSE)
col_dep <- intersect(c("departamento", "Departamento", "region", "Region", "región", "Región"), names(meta))[1]
meta <- meta %>% rename(departamento = all_of(col_dep)) %>% filter(!is.na(sample_id)) %>%
  mutate(sample_id = recode(sample_id, !!!RENOMBRAR)) %>% filter(!sample_id %in% EXCLUIR) %>%
  mutate(especie = factor(especie, levels = names(col_especie)), departamento = factor(departamento, levels = names(col_depto))) %>%
  arrange(sample_id)
stopifnot(nrow(meta) == 20, !anyNA(meta$especie), !anyNA(meta$departamento))

# --- EMU output (one file per sample)
NO_TAX <- c("unassigned", "unmapped", "mapped_unclassified", "unclassified")
leer_emu <- function(carpeta, todas = FALSE) {
  fs <- list.files(EMU_DIR[[carpeta]], pattern = "_rel-abundance\\.tsv$", full.names = TRUE)
  nombres <- recode(sub("_rel-abundance\\.tsv$", "", basename(fs)), !!!RENOMBRAR)
  if (!length(fs)) stop("No hay archivos *_rel-abundance.tsv en ", EMU_DIR[[carpeta]])
  cab <- names(read_tsv(fs[1], n_max = 0, show_col_types = FALSE))
  message("  ", carpeta, ": ", length(fs), " archivos; columnas: ", paste(cab, collapse = " | "))
  # EMU databases differ in their taxonomy columns: some have species/genus/phylum,
  # SILVA has a single 'lineage' column. Use whatever is there.
  columna <- function(t, ...) { x <- intersect(c(...), names(t))[1]; if (is.na(x)) rep(NA_character_, nrow(t)) else t[[x]] }
  largo <- map2_dfr(fs, nombres, function(f, n) {
    t <- read_tsv(f, show_col_types = FALSE, col_types = cols(.default = "c")); names(t) <- trimws(names(t))
    cnt <- grep("estimated counts", names(t), value = TRUE)[1]
    if (is.na(cnt)) stop("No encuentro la columna 'estimated counts' en ", basename(f), " (¿se corrió EMU con --keep-counts?)")
    # SILVA lineage by position: domain;phylum;class;order;family;genus;epithet;
    # Shorter lineages lack the lower ranks.
    linaje <- map(strsplit(coalesce(columna(t, "lineage", "Lineage", "taxonomy"), ""), ";"), ~ trimws(.x[trimws(.x) != ""]))
    nivel <- function(k) map_chr(linaje, ~ if (length(.x) >= k) .x[k] else NA_character_)
    gen_l <- nivel(6); epi_l <- nivel(7); ult <- map_chr(linaje, ~ if (length(.x)) tail(.x, 1) else NA_character_)
    esp_l <- case_when(!is.na(epi_l) ~ paste(gen_l, epi_l), !is.na(gen_l) ~ paste(gen_l, "sp."), !is.na(ult) ~ paste(ult, "(sin género)"))
    tid <- columna(t, "tax_id", "taxid", "Tax_id")
    tibble(sample_id = n, tax_id = tid,
           species = coalesce(columna(t, "species", "Species"), esp_l, tid),
           genus   = coalesce(columna(t, "genus", "Genus"), gen_l),
           phylum  = coalesce(columna(t, "phylum", "Phylum"), nivel(2)),
           conteo  = as.numeric(t[[cnt]]))
  })
  clasif <- largo %>% group_by(sample_id) %>%
    summarise(total = sum(conteo, na.rm = TRUE), clasificadas = sum(conteo[!tax_id %in% NO_TAX], na.rm = TRUE), .groups = "drop") %>%
    mutate(pct_clasificado = 100 * clasificadas / total)
  largo <- largo %>% filter(!tax_id %in% NO_TAX, sample_id %in% meta$sample_id)
  faltan <- setdiff(meta$sample_id, unique(largo$sample_id))
  if (length(faltan)) stop("Faltan muestras en ", carpeta, ": ", paste(faltan, collapse = ", "))
  tax <- largo %>% distinct(tax_id, .keep_all = TRUE) %>% select(tax_id, species, genus, phylum)
  m <- largo %>% select(sample_id, tax_id, conteo) %>% pivot_wider(names_from = tax_id, values_from = conteo, values_fill = 0) %>%
    column_to_rownames("sample_id") %>% as.matrix()
  m <- round(m[meta$sample_id, , drop = FALSE])
  tax <- tax[match(colnames(m), tax$tax_id), ]
  colnames(m) <- make.unique(tax$species)
  list(m = m, tax = tax, clasif = clasif)
}
filtrar <- function(d, etiqueta) {
  antes <- rowSums(d$m > 0); total <- sum(d$m); m <- d$m; m[m < MIN_LECT] <- 0
  keep <- colSums(m) > 0; d$m <- m[, keep, drop = FALSE]; d$tax <- d$tax[keep, , drop = FALSE]
  despues <- rowSums(d$m > 0)
  message(sprintf("  %s: filtro de %d lecturas -> especies por muestra, mediana %g antes y %g después; lecturas eliminadas: %.2f %%",
                  etiqueta, MIN_LECT, median(antes), median(despues), 100 * (1 - sum(d$m) / total)))
  d
}
limpiar_genero <- function(g) {
  g <- as.character(g); g[is.na(g) | g == "" | tolower(g) %in% c("unidentified", "unassigned")] <- "Sin asignar"
  g <- sub("_[0-9]+$", "", g); g[g == "Gibberella"] <- "Fusarium"; g
}
seccion("1. Lectura de EMU y filtro de abundancia mínima")
d16_crudo <- leer_emu(BASE_16S); message("  Base de 16S para los análisis: ", BASE_16S); dits_crudo <- leer_emu("ITS_unite-fungi")
lect_quitadas <- function(d) { m <- d$m; 100 * sum(m[m < MIN_LECT]) / sum(m) }
cat(sprintf("Lecturas en especies con < %d lecturas: 16S %.2f %%, ITS %.2f %%\n", MIN_LECT, lect_quitadas(d16_crudo), lect_quitadas(dits_crudo)))
d16 <- filtrar(d16_crudo, "16S"); dits <- filtrar(dits_crudo, "ITS")
cat(sprintf("Especies (géneros) tras el filtro: 16S %d (%d); ITS %d (%d)\n",
            ncol(d16$m), n_distinct(limpiar_genero(d16$tax$genus)), ncol(dits$m), n_distinct(limpiar_genero(dits$tax$genus))))

# --- Table S2: reads left after each step
seccion("2. Tabla S2: lecturas que quedan en cada paso, por muestra")
bloque("Tabla S2", {
  contar <- function(f) if (file.exists(f)) length(readLines(f)) / 4 else NA_real_
  del_log <- function(log, patron) {        # number from a cutadapt log line
    if (!file.exists(log)) return(NA_real_)
    l <- grep(patron, readLines(log, warn = FALSE), value = TRUE)[1]
    if (is.na(l)) NA_real_ else as.numeric(gsub(",", "", sub("^[^:]*:\\s*([0-9,]+).*$", "\\1", l)))
  }
  pasos <- function(mk, d_crudo, d_filt) {
    archivos <- sub("_trimmed\\.fastq$", "", list.files(TRIM_DIR[[mk]], pattern = "_trimmed\\.fastq$"))
    tibble(archivo = archivos, sample_id = recode(archivos, !!!RENOMBRAR)) %>%
      mutate(log = file.path(LOG_DIR[[mk]], paste0(mk, "_", archivo, ".log")),
             antes_cutadapt = map2_dbl(log, archivo, ~ coalesce(del_log(.x, "Total reads processed"), contar(file.path(PROJ, "02_qc/filtered", mk, paste0(.y, "_filtered.fastq"))))),
             tras_cutadapt  = map2_dbl(log, archivo, ~ coalesce(del_log(.x, "Reads written"), contar(file.path(TRIM_DIR[[mk]], paste0(.y, "_trimmed.fastq")))))) %>%
      left_join(d_crudo$clasif %>% select(sample_id, clasificadas_EMU = clasificadas), by = "sample_id") %>%
      left_join(tibble(sample_id = rownames(d_filt$m), tras_filtro_10 = rowSums(d_filt$m)), by = "sample_id") %>%
      mutate(marcador = mk, clasificadas_EMU = round(clasificadas_EMU),
             pct_cutadapt = round(100 * tras_cutadapt / antes_cutadapt, 1),
             pct_EMU = round(100 * clasificadas_EMU / tras_cutadapt, 1),
             pct_final = round(100 * tras_filtro_10 / antes_cutadapt, 1),
             incluida = sample_id %in% meta$sample_id, bajo_umbral = incluida & tras_filtro_10 < UMBRAL) %>%
      select(marcador, sample_id, incluida, antes_cutadapt, tras_cutadapt, pct_cutadapt, clasificadas_EMU, pct_EMU, tras_filtro_10, pct_final, bajo_umbral) %>%
      arrange(desc(incluida), tras_filtro_10)
  }
  s2 <- bind_rows(pasos("16S", d16_crudo, d16), pasos("ITS", dits_crudo, dits))
  for (mk in c("16S", "ITS")) {
    cat("\n", mk, ": lecturas antes y después de cutadapt, clasificadas por EMU y tras el filtro de ", MIN_LECT,
        " lecturas (ordenadas de menos a más)\n", sep = "")
    print(as.data.frame(filter(s2, marcador == mk) %>% select(-marcador)), row.names = FALSE)
    inc <- filter(s2, marcador == mk, incluida)
    if (all(is.na(inc$pct_cutadapt))) cat("  (no encontré los logs de cutadapt ni los fastq filtrados: el porcentaje de cutadapt queda vacío)\n") else
    cat(sprintf("  Muestras incluidas: cutadapt conservó una mediana de %.1f %% (rango %.1f a %.1f %%); al final quedan de %s a %s lecturas (mediana %s)\n",
                median(inc$pct_cutadapt, na.rm = TRUE), min(inc$pct_cutadapt, na.rm = TRUE), max(inc$pct_cutadapt, na.rm = TRUE),
                min(inc$tras_filtro_10), max(inc$tras_filtro_10), median(inc$tras_filtro_10)))
    if (all(is.na(inc$pct_cutadapt))) cat(sprintf("  Al final quedan de %s a %s lecturas (mediana %s)\n", min(inc$tras_filtro_10), max(inc$tras_filtro_10), median(inc$tras_filtro_10)))
    bajas <- filter(inc, bajo_umbral)
    if (nrow(bajas)) cat(sprintf("  OJO: %d muestra(s) con menos de %d lecturas al final: %s\n", nrow(bajas), UMBRAL,
                                 paste0(bajas$sample_id, " (", bajas$tras_filtro_10, ")", collapse = ", ")))
    cat(sprintf("  La rarefacción usará %s lecturas, la profundidad de %s (la muestra con menos lecturas)\n",
                min(inc$tras_filtro_10), inc$sample_id[which.min(inc$tras_filtro_10)]))
  }
  escribir(s2, "tabla_S2.csv")
})

# --- Composition (numbers for the text)
por_genero <- function(d) {
  g <- limpiar_genero(d$tax$genus); rel <- d$m / rowSums(d$m)
  t(rowsum(t(rel), g))       # samples x genera
}
resumen_generos <- function(G, n = 15) {
  tibble(genero = colnames(G), media_pct = round(100 * colMeans(G), 2), muestras = colSums(G > 0)) %>% arrange(desc(media_pct)) %>% head(n)
}
por_grupo <- function(G, grupo, n = 4) {
  as_tibble(G, rownames = "sample_id") %>% pivot_longer(-sample_id, names_to = "genero", values_to = "a") %>%
    left_join(meta, by = "sample_id") %>% group_by(.data[[grupo]], genero) %>% summarise(media_pct = round(100 * mean(a), 1), .groups = "drop") %>%
    group_by(.data[[grupo]]) %>% slice_max(media_pct, n = n) %>% ungroup()
}
seccion("3. Composición (para el texto de resultados)")
bloque("composición", {
  G16 <- por_genero(d16); Gits <- por_genero(dits)
  NUEVO_FILO <- c(Firmicutes = "Bacillota", Proteobacteria = "Pseudomonadota", Actinobacteriota = "Actinomycetota", Bacteroidota = "Bacteroidota")
  filos <- function(d, renombrar = FALSE) {
    f <- d$tax$phylum; f[is.na(f)] <- "Sin asignar"; if (renombrar) f <- recode(f, !!!NUEVO_FILO)
    rel <- d$m / rowSums(d$m); x <- round(100 * colMeans(t(rowsum(t(rel), f))), 1); sort(x, decreasing = TRUE)
  }
  cat("Filos 16S (nombres actuales):\n"); print(head(filos(d16, TRUE), 6))
  cat("Filos ITS:\n"); print(head(filos(dits), 4))
  cat("\nGéneros bacterianos más abundantes (media % y muestras con el género):\n"); print(as.data.frame(resumen_generos(G16)), row.names = FALSE)
  nucleo <- c("Lactobacillus", "Bifidobacterium", "Bombella", "Acetilactobacillus", "Bombilactobacillus", "Snodgrassella", "Gilliamella", "Pectinatus")
  cat("\nGéneros del núcleo y Pectinatus:\n"); print(as.data.frame(resumen_generos(G16, Inf) %>% filter(genero %in% nucleo)), row.names = FALSE)
  cat("\nPor especie:\n"); print(as.data.frame(por_grupo(G16, "especie")), row.names = FALSE)
  cat("\nPor departamento:\n"); print(as.data.frame(por_grupo(G16, "departamento")), row.names = FALSE)
  cat("\nGéneros de hongos más abundantes (Gibberella ya unida a Fusarium):\n"); print(as.data.frame(resumen_generos(Gits)), row.names = FALSE)
  cat("\nHongos por especie:\n"); print(as.data.frame(por_grupo(Gits, "especie")), row.names = FALSE)
  cat("\nHongos por departamento:\n"); print(as.data.frame(por_grupo(Gits, "departamento")), row.names = FALSE)
  am <- as_tibble(G16[meta$departamento == "Amazonas", c("Enterobacter", "Pantoea"), drop = FALSE], rownames = "muestra")
  cat("\nEnterobacter y Pantoea en las tres muestras de Amazonas (fracción):\n"); print(as.data.frame(am), row.names = FALSE)
  escribir(resumen_generos(G16, Inf), "generos_16S.csv"); escribir(resumen_generos(Gits, Inf), "generos_ITS.csv")
})

# --- Database comparison
seccion("4. Comparación de bases para 16S: SILVA 138.1, base por defecto de EMU y BEExact")
bloque("comparación de bases", {
  bases <- c(SILVA = "16S_silva", EMU_defecto = "16S_emu_default", BEExact = "16S_beexact")
  bases <- bases[bases %in% names(EMU_DIR)[dir.exists(EMU_DIR)] & map_lgl(bases, ~ dir.exists(EMU_DIR[.x]) && length(list.files(EMU_DIR[.x], "_rel-abundance\\.tsv$")) >= 20)]
  G <- map(bases, ~ por_genero(filtrar(leer_emu(.x), .x)))
  interes <- c("Lactobacillus", "Acetilactobacillus", "Bombilactobacillus", "Apilactobacillus", "Bifidobacterium", "Bombella",
               "Snodgrassella", "Gilliamella", "Floricoccus", "Lactococcus", "Pectinatus", "Enterobacter", "Pantoea")
  f <- function(M, g) if (g %in% colnames(M)) c(round(100 * mean(M[, g]), 2), sum(M[, g] > 0)) else c(0, 0)
  comp <- map_dfr(interes, function(g) { fila <- tibble(genero = g)
    for (b in names(G)) { v <- f(G[[b]], g); fila[[paste0(b, "_media_pct")]] <- v[1]; fila[[paste0(b, "_muestras")]] <- v[2] }; fila })
  print(as.data.frame(comp), row.names = FALSE); escribir(comp, "comparacion_bases_16S.csv")
  for (b in setdiff(names(G), "SILVA")) { cat("\nGéneros más abundantes con ", b, ":\n", sep = ""); print(as.data.frame(resumen_generos(G[[b]], 10)), row.names = FALSE) }
})

# --- Composition figure
seccion("5. Figura de composición")
bloque("figura composición", {
  panel_composicion <- function(d, grupo, titulo_leyenda, n_top = 12) {
    rel <- d$m / rowSums(d$m)
    largo <- as_tibble(rel, rownames = "sample_id") %>% pivot_longer(-sample_id, names_to = "especie_taxon", values_to = "abund") %>%
      left_join(tibble(especie_taxon = colnames(d$m), genero = limpiar_genero(d$tax$genus)), by = "especie_taxon") %>% left_join(meta, by = "sample_id")
    orden <- largo %>% group_by(sample_id, genero) %>% summarise(a = sum(abund), .groups = "drop") %>% group_by(genero) %>% summarise(media = mean(a)) %>% arrange(desc(media))
    top <- head(setdiff(orden$genero, "Otros"), n_top)
    largo <- largo %>% mutate(genero = if_else(genero %in% top, genero, "Otros"))
    niveles <- c(setdiff(top, "Sin asignar"), intersect(top, "Sin asignar"), "Otros")
    pal <- c(setNames(col_taxones[seq_along(setdiff(top, "Sin asignar"))], setdiff(top, "Sin asignar")), "Sin asignar" = "#8C8C8C", "Otros" = "#D9D9D9")
    largo$genero <- factor(largo$genero, levels = niveles)
    ggplot(largo, aes(sample_id, abund, fill = genero)) + geom_col(width = 0.85, colour = "white", linewidth = 0.05) +
      facet_grid(~ .data[[grupo]], scales = "free_x", space = "free_x", labeller = labeller(.default = function(x) str_wrap(x, 14))) +
      scale_fill_manual(values = pal, name = titulo_leyenda, drop = FALSE) +
      scale_y_continuous(labels = scales::label_percent(suffix = " %"), expand = c(0, 0)) + labs(x = NULL, y = "Abundancia relativa") + tema() +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = rel(0.75)), legend.text = element_text(face = "italic"),
            strip.text = element_text(face = if (grupo == "especie") "bold.italic" else "bold"), panel.spacing = unit(1.5, "mm"),
            panel.grid.major.x = element_blank(), strip.clip = "off")
  }
  fig <- (panel_composicion(d16, "especie", "Género (16S rRNA)") / panel_composicion(d16, "departamento", "Género (16S rRNA)") /
          panel_composicion(dits, "especie", "Género (ITS)") / panel_composicion(dits, "departamento", "Género (ITS)")) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "A")
  guardar(fig, "Figura_composicion_16S_ITS.png", 225)
})

# --- Alpha diversity
seccion("6. Diversidad alfa (rarefacción repetida, Kruskal-Wallis y Dunn)")
alfa_rep <- function(d) {
  prof <- min(rowSums(d$m)); acum <- matrix(0, nrow(d$m), 3, dimnames = list(rownames(d$m), c("Riqueza", "Shannon", "Simpson")))
  for (i in seq_len(REPS)) {
    set.seed(SEMILLA + i); r <- suppressWarnings(rrarefy(d$m, prof))   # vegan warns because the filter removed low counts; harmless
    acum <- acum + cbind(rowSums(r > 0), diversity(r, "shannon"), diversity(r, "simpson"))
  }
  message(sprintf("  rarefacción a %d lecturas, %d repeticiones", prof, REPS))
  as_tibble(acum / REPS, rownames = "sample_id") %>% left_join(meta, by = "sample_id")
}
a16 <- alfa_rep(d16); ait <- alfa_rep(dits)
bloque("pruebas alfa", {
  filas <- list(); dunn <- list()
  for (mk in c("16S", "ITS")) for (g in c("especie", "departamento")) for (v in c("Riqueza", "Shannon", "Simpson")) {
    a <- if (mk == "16S") a16 else ait; k <- kruskal.test(a[[v]] ~ a[[g]])
    med <- a %>% group_by(.data[[g]]) %>% summarise(m = median(.data[[v]])) %>% mutate(t = paste0(.data[[g]], " ", coma(m, if (v == "Riqueza") 0 else 2)))
    filas[[length(filas) + 1]] <- tibble(marcador = mk, variable = g, metrica = v, chi2 = round(k$statistic, 2), gl = k$parameter,
                                         P = round(k$p.value, 3), medianas = paste(med$t, collapse = "; "))
    if (k$p.value < 0.05 && requireNamespace("FSA", quietly = TRUE)) {
      invisible(capture.output(dt <- FSA::dunnTest(a[[v]] ~ a[[g]], method = "bh")$res))
      dunn[[length(dunn) + 1]] <- tibble(marcador = mk, variable = g, metrica = v, comparacion = dt$Comparison, Z = round(dt$Z, 2), P_ajustado = round(dt$P.adj, 3))
    }
  }
  t5 <- bind_rows(filas); print(as.data.frame(t5), row.names = FALSE); escribir(t5, "tabla5_alfa.csv")
  if (length(dunn)) { cat("\nPruebas de Dunn (Benjamini-Hochberg) donde Kruskal-Wallis fue significativo:\n"); td <- bind_rows(dunn); print(as.data.frame(td), row.names = FALSE); escribir(td, "dunn_alfa.csv") }
  else cat("\n(Sin Kruskal-Wallis significativos, o falta el paquete FSA: install.packages('FSA'))\n")
  panel_alfa <- function(a, grupo, cols) {
    kw <- kruskal.test(a$Shannon ~ a[[grupo]])
    ggplot(a, aes(.data[[grupo]], Shannon, fill = .data[[grupo]])) +
      geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.85, colour = "#333333", linewidth = 0.35) +
      geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.6, alpha = 0.8) +
      scale_fill_manual(values = cols, guide = "none") + scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
      scale_y_continuous(labels = scales::label_number(decimal.mark = ",")) +
      labs(x = NULL, y = "Índice de Shannon", subtitle = paste("Kruskal–Wallis:", fmt_p(kw$p.value))) + tema() +
      theme(axis.text.x = element_text(face = if (grupo == "especie") "italic" else "plain"))
  }
  fig <- (panel_alfa(a16, "especie", col_especie) | panel_alfa(a16, "departamento", col_depto)) /
         (panel_alfa(ait, "especie", col_especie) | panel_alfa(ait, "departamento", col_depto)) + plot_annotation(tag_levels = "A")
  guardar(fig, "Figura_alfa_16S_ITS.png", 135)
})

# --- Beta diversity
seccion("7. Diversidad beta: PERMANOVA, R² ajustado, dispersión y M. eburnea")
r2adj <- function(R2, k, n) 1 - (1 - R2) * (n - 1) / (n - k - 1)
construir_arbol <- function(d, salida) {
  # One sequence per detected species from the EMU database (tips named by tax_id), then
  # DECIPHER alignment -> NJ -> GTR+Gamma (k = 4) -> midpoint root.
  fa <- file.path(DB_16S[[BASE_16S]], "species_taxid.fasta"); if (!file.exists(fa)) stop("no encuentro ", fa)
  for (p in c("Biostrings", "DECIPHER", "phangorn")) loadNamespace(p)
  message("  Construyendo el árbol de UniFrac (tarda varios minutos, solo la primera vez)...")
  todas <- Biostrings::readDNAStringSet(fa); ids <- sub(":.*$", "", sub(" .*$", "", names(todas)))
  quiero <- unique(d$tax$tax_id); pos <- match(quiero, ids)
  if (anyNA(pos)) message("  ", sum(is.na(pos)), " tax_id sin secuencia en la base; quedan fuera del árbol")
  seqs <- todas[pos[!is.na(pos)]]; names(seqs) <- quiero[!is.na(pos)]
  alin <- DECIPHER::AlignSeqs(seqs, anchor = NA, verbose = FALSE)
  phy <- phangorn::phyDat(as(alin, "matrix"), type = "DNA"); set.seed(SEMILLA)
  inicio <- phangorn::pml(phangorn::NJ(phangorn::dist.ml(phy)), data = phy, k = 4)
  ajuste <- phangorn::optim.pml(inicio, model = "GTR", optGamma = TRUE, rearrangement = "stochastic", control = phangorn::pml.control(trace = 0))
  arbol <- phangorn::midpoint(ajuste$tree); ape::write.tree(arbol, salida); message("  Árbol guardado en ", salida); arbol
}
unifrac_ponderado <- function(d) {
  arbol <- if (file.exists(TREE_16S)) ape::read.tree(TREE_16S) else construir_arbol(d, TREE_16S)
  m <- d$m; colnames(m) <- d$tax$tax_id; m <- t(rowsum(t(m), colnames(m)))   # columns = tax_id, as in the tree
  comunes <- intersect(colnames(m), arbol$tip.label)
  message(sprintf("  UniFrac: %d de %d especies en el árbol (%.1f %% de las lecturas)", length(comunes), ncol(m), 100 * sum(m[, comunes]) / sum(m)))
  UniFrac(phyloseq(otu_table(m[, comunes], taxa_are_rows = FALSE), phy_tree(ape::keep.tip(arbol, comunes))), weighted = TRUE)
}
dist16 <- list(bc = vegdist(d16$m / rowSums(d16$m), "bray")); distit <- vegdist(dits$m / rowSums(dits$m), "bray")
bloque("UniFrac", dist16$uf <- unifrac_ponderado(d16))
bloque("PERMANOVA", {
  prueba <- function(dd, etiqueta, ids = meta$sample_id) {
    mm <- meta[match(ids, meta$sample_id), ]; dd <- as.dist(as.matrix(dd)[ids, ids])
    map_dfr(c("especie", "departamento"), function(g) {
      gr <- droplevels(mm[[g]]); if (nlevels(gr) < 2) return(NULL)
      set.seed(SEMILLA); a <- adonis2(dd ~ gr, permutations = 9999)
      disp <- if (all(table(gr) >= 2)) { set.seed(SEMILLA); permutest(betadisper(dd, gr), permutations = 9999)$tab$`Pr(>F)`[1] } else NA
      tibble(analisis = etiqueta, variable = g, n = length(ids), R2 = round(a$R2[1], 3), R2_ajustado = round(r2adj(a$R2[1], a$Df[1], length(ids)), 3),
             F = round(a$F[1], 2), P = a$`Pr(>F)`[1], P_dispersion = round(disp, 3))
    })
  }
  meb <- meta$sample_id[meta$especie == "Melipona eburnea"]
  t6 <- bind_rows(prueba(dist16$bc, "16S Bray-Curtis"), if (!is.null(dist16$uf)) prueba(dist16$uf, "16S UniFrac ponderado"), prueba(distit, "ITS Bray-Curtis"),
                  prueba(dist16$bc, "16S Bray-Curtis, solo M. eburnea", meb) %>% filter(variable == "departamento"),
                  if (!is.null(dist16$uf)) prueba(dist16$uf, "16S UniFrac, solo M. eburnea", meb) %>% filter(variable == "departamento"),
                  prueba(distit, "ITS Bray-Curtis, solo M. eburnea", meb) %>% filter(variable == "departamento"))
  print(as.data.frame(t6), row.names = FALSE); escribir(t6, "tabla6_permanova.csv")
  cat("\nMuestras de M. eburnea por departamento:\n"); print(table(droplevels(meta$departamento[meta$especie == "Melipona eburnea"])))
})
bloque("figura PCoA", {
  panel_pcoa <- function(dd, grupo, titulo) {
    pc <- ape::pcoa(dd); ve <- pc$values$Relative_eig[1:2] * 100
    pts <- tibble(sample_id = rownames(pc$vectors), Eje1 = pc$vectors[, 1], Eje2 = pc$vectors[, 2]) %>% left_join(meta, by = "sample_id")
    set.seed(SEMILLA); ad <- adonis2(as.dist(as.matrix(dd)[pts$sample_id, pts$sample_id]) ~ pts[[grupo]], permutations = 9999)
    message(sprintf("  %s (%s): ejes %.1f %% y %.1f %%", titulo, grupo, ve[1], ve[2]))
    p <- ggplot(pts, aes(Eje1, Eje2)) + labs(x = sprintf("PCoA 1 (%s %%)", coma(ve[1])), y = sprintf("PCoA 2 (%s %%)", coma(ve[2])), title = titulo,
                                             subtitle = sprintf("R² = %s; %s", coma(ad$R2[1], 3), fmt_p(ad$`Pr(>F)`[1]))) +
      scale_x_continuous(labels = scales::label_number(decimal.mark = ",")) + scale_y_continuous(labels = scales::label_number(decimal.mark = ",")) + tema()
    if (grupo == "especie") p + geom_point(aes(colour = especie), size = 2, alpha = 0.85) + scale_colour_manual(values = col_especie, name = "Especie", drop = FALSE) +
      theme(legend.text = element_text(face = "italic"))
    else p + geom_point(aes(colour = departamento, shape = departamento), size = 2, alpha = 0.85) +
      scale_colour_manual(values = col_depto, name = "Departamento", drop = FALSE) + scale_shape_manual(values = forma_depto, name = "Departamento", drop = FALSE)
  }
  filas <- list(panel_pcoa(dist16$bc, "especie", "16S rRNA, Bray–Curtis") | panel_pcoa(dist16$bc, "departamento", "16S rRNA, Bray–Curtis"))
  if (!is.null(dist16$uf)) filas <- c(filas, list(panel_pcoa(dist16$uf, "especie", "16S rRNA, UniFrac ponderado") | panel_pcoa(dist16$uf, "departamento", "16S rRNA, UniFrac ponderado")))
  filas <- c(filas, list(panel_pcoa(distit, "especie", "ITS, Bray–Curtis") | panel_pcoa(distit, "departamento", "ITS, Bray–Curtis")))
  fig <- wrap_plots(filas, ncol = 1) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom", legend.box = "vertical")
  guardar(fig, "Figura_PCoA_16S_ITS.png", 75 * length(filas) - 10)
})

# --- ANCOM-BC2
seccion("8. ANCOM-BC2 a nivel de género (prevalencia mínima 20 %, ceros estructurales, sensibilidad)")
bloque("ANCOM-BC2", {
  if (!requireNamespace("ANCOMBC", quietly = TRUE)) stop("falta el paquete ANCOMBC")
  conteos_genero <- function(d) { g <- limpiar_genero(d$tax$genus); t(rowsum(t(d$m), g)) }
  correr <- function(d, marcador, g) {
    G <- conteos_genero(d)
    ps <- phyloseq(otu_table(t(G), taxa_are_rows = TRUE), sample_data(data.frame(meta %>% select(sample_id, especie, departamento), row.names = meta$sample_id)))
    args <- list(data = ps, fix_formula = g, group = g, p_adj_method = "BH", prv_cut = 0.20, lib_cut = 0, alpha = 0.05,
                 struc_zero = TRUE, neg_lb = FALSE, pseudo_sens = TRUE, global = FALSE, verbose = FALSE)
    set.seed(SEMILLA)
    r <- tryCatch(do.call(ANCOMBC::ancombc2, args), error = function(e) { message("   ", marcador, " ", g, ": ", conditionMessage(e), " -> se repite sin ceros estructurales")
                                                                          args$struc_zero <- FALSE; set.seed(SEMILLA); do.call(ANCOMBC::ancombc2, args) })
    res <- r$res; lfc <- grep("^lfc_", names(res), value = TRUE)[-1]
    out <- map_dfr(lfc, function(cn) { s <- sub("^lfc_", "", cn)
      tibble(marcador = marcador, variable = g, taxon = res$taxon, comparacion = s, LFC = round(res[[cn]], 2),
             q = round(res[[paste0("q_", s)]], 3), significativo = res[[paste0("diff_", s)]],
             supera_sensibilidad = if (paste0("passed_ss_", s) %in% names(res)) res[[paste0("passed_ss_", s)]] else NA) })
    ceros <- if (!is.null(r$zero_ind)) as_tibble(r$zero_ind) %>% mutate(marcador = marcador, variable = g) else NULL
    list(res = out, ceros = ceros, n_probados = nrow(res), prevalentes = setdiff(colnames(G)[colMeans(G > 0) >= 0.20], "Sin asignar"))
  }
  rs <- list(correr(d16, "16S", "especie"), correr(d16, "16S", "departamento"), correr(dits, "ITS", "especie"), correr(dits, "ITS", "departamento"))
  todos <- bind_rows(map(rs, "res")); escribir(todos, "ancombc2_todos.csv")
  cat("Taxones evaluados:", paste(map_int(rs, "n_probados"), collapse = ", "), "(16S especie, 16S depto, ITS especie, ITS depto)\n")
  cat("\nResultados con q < 0,10:\n"); print(as.data.frame(todos %>% filter(q < 0.10) %>% arrange(q)), row.names = FALSE)
  # Structural zeros: genera above the prevalence filter that are missing from every sample of a group
  cz <- map_dfr(rs, function(r) {
    z <- r$ceros; if (is.null(z)) return(NULL); nm <- grep("structural_zero", names(z), value = TRUE)
    z <- z %>% filter(taxon %in% r$prevalentes, if_any(all_of(nm), ~ .x) & !if_all(all_of(nm), ~ .x))
    if (!nrow(z)) return(NULL)
    tibble(marcador = z$marcador, variable = z$variable, taxon = z$taxon,
           ausente_en = apply(as.matrix(z[nm]), 1, function(x) paste(sub("^.*= (.*)\\)$", "\\1", nm[x]), collapse = ", ")))
  })
  cat("\nGéneros con ceros estructurales (en al menos 20 % de las muestras, pero ausentes en todas las de algún grupo):\n")
  if (nrow(cz)) { print(as.data.frame(cz), row.names = FALSE); escribir(cz, "ancombc2_ceros_estructurales.csv") } else cat("  ninguno\n")
})

# --- Figure S4
seccion("9. Figura S4 (curvas de rarefacción con el filtro)")
bloque("Figura S4", {
  panel_rare <- function(d, titulo_x) {
    prof <- min(rowSums(d$m)); cur <- suppressWarnings(rarecurve(d$m, step = 20, tidy = TRUE))
    fin <- cur %>% group_by(Site) %>% slice_max(Sample, n = 1, with_ties = FALSE) %>% ungroup()
    ggplot(cur, aes(Sample, Species, group = Site)) + geom_line(colour = "grey35", linewidth = 0.35) +
      geom_vline(xintercept = prof, linetype = "dashed", colour = "#B2182B") +
      geom_text_repel(data = fin, aes(label = Site), size = (LETRA_PT - 2.5) / .pt, hjust = 0, direction = "y", nudge_x = 0.03 * max(cur$Sample),
                      segment.size = 0.2, segment.colour = "grey60", min.segment.length = 0, box.padding = 0.1, max.overlaps = Inf) +
      scale_x_continuous(expand = expansion(mult = c(0.02, 0.2))) + labs(x = titulo_x, y = "Especies detectadas") + tema()
  }
  guardar((panel_rare(d16, "Lecturas (16S rRNA)") | panel_rare(dits, "Lecturas (ITS)")) + plot_annotation(tag_levels = "A"), "FiguraS4_rarefaccion.png", 95)
  cat(sprintf("Profundidad de rarefacción: 16S %d, ITS %d\n", min(rowSums(d16$m)), min(rowSums(dits$m))))
})
message("\nListo. Figuras en ", SALIDA, " y tablas en ", TABLAS)
