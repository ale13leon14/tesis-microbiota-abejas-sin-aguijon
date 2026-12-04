# Spanish versions of the thesis figures, with larger text. The English functions in figure_functions.R are not changed.
# Numbers use a decimal comma and a space as thousands separator, as in the thesis text.
source("7_figures/figure_functions.R")

TXT  <- 1.3                                   # multiplier for text drawn inside the plots (geom_text, annotate)
BASE <- 11                                    # base font size of the theme (English figures use 9)
theme_es <- function() theme_paper(base_size = BASE)

CONT_ES <- c(Africa = "África", Asia = "Asia", "North America" = "Norteamérica", Oceania = "Oceanía",
             "South America" = "Sudamérica", Europe = "Europa")
num_es  <- function(x, d = 3) gsub("-", "−", formatC(x, format = "f", digits = d, decimal.mark = ","))
p_es    <- function(p) ifelse(p < 0.001, "P < 0,001", paste0("P = ", num_es(p)))
mil_es  <- function(n) format(n, big.mark = " ", scientific = FALSE, trim = TRUE)
save_es <- function(p, name, w_mm, h_mm) save_fig(p, paste0(name, "_es"), w_mm, h_mm)

# --- Figure 1: composition
fig_composition_es <- function(d, n_show = 11) {
  m <- d$meta; m$cont_es <- unname(CONT_ES[m$continent])
  ab <- t(rowsum(t(d$abund), group = taxon_label(colnames(d$abund))))
  top <- names(sort(colMeans(ab), decreasing = TRUE))[seq_len(n_show)]
  ab <- cbind(ab[, top, drop = FALSE], Other = rowSums(ab[, setdiff(colnames(ab), top), drop = FALSE]))
  by_group <- function(g) { s <- rowsum(ab, group = g, reorder = FALSE); s / as.vector(table(factor(g, levels = rownames(s)))) }
  hg <- host_order(d); n_hg <- table(m$Host_genus)[hg]; n_ct <- sort(table(m$cont_es), decreasing = TRUE)
  long <- function(M, n) as_tibble(100 * M, rownames = "group") %>%
    pivot_longer(-group, names_to = "taxon", values_to = "mean_pct") %>% mutate(n = as.integer(n[group]))
  da <- long(by_group(m$Host_genus)[hg, , drop = FALSE], n_hg)
  db <- long(by_group(m$cont_es)[names(n_ct), , drop = FALSE], n_ct)
  lev <- c("Other", rev(top)); pal <- taxon_colours(lev)
  panel <- function(df, labels, italic) {
    df$taxon <- factor(df$taxon, levels = lev)
    ggplot(df, aes(factor(group, levels = unique(group)), mean_pct, fill = taxon)) +
      geom_col(width = 0.82, colour = "white", linewidth = 0.15) +
      scale_fill_manual(values = pal, name = "Taxón", drop = FALSE, labels = function(x) ifelse(x == "Other", "Otros", x),
                        guide = guide_legend(reverse = TRUE, ncol = 1)) +
      scale_x_discrete(labels = labels) + scale_y_continuous(limits = c(0, 100.01), expand = c(0, 0)) +
      labs(x = NULL, y = "Abundancia relativa media (%)") + theme_es() +
      theme(axis.text.x = element_text(angle = 55, hjust = 1, size = rel(0.9), face = if (italic) "italic" else "plain"),
            legend.text = element_text(face = "italic"), panel.grid.major.x = element_blank())
  }
  pA <- panel(da, setNames(sprintf("%s (%d)", hg, as.integer(n_hg)), hg), TRUE)
  pB <- panel(db, setNames(sprintf("%s (%d)", names(n_ct), as.integer(n_ct)), names(n_ct)), FALSE) + theme(axis.title.y = element_blank())
  (pA + pB) + plot_layout(widths = c(3.4, 1.35), guides = "collect") + plot_annotation(tag_levels = "A")
}

# --- Ordinations: Figure 2 (PCoA) and Figure S2 (3D NMDS)
axes_comma <- list(scale_x_continuous(labels = function(v) num_es(v, 1)), scale_y_continuous(labels = function(v) num_es(v, 1)))
legend_below <- function(ncol) list(theme(legend.position = "bottom", legend.direction = "vertical"),
                                     guides(colour = guide_legend(ncol = ncol, override.aes = list(size = 2.5))))
host_colours <- function(d, n_min = 15) {
  cnt <- count(d$meta, Host_genus, sort = TRUE); g <- head(cnt$Host_genus[cnt$n >= n_min], length(pal_groups))
  list(genera = g, pal = c(setNames(pal_groups[seq_along(g)], g), "Otros géneros" = "#C9C9C9"))
}
panel_host <- function(pts, hc, xlab, ylab, cap) {
  pts$group <- factor(ifelse(pts$Host_genus %in% hc$genera, pts$Host_genus, "Otros géneros"), levels = c(hc$genera, "Otros géneros"))
  ggplot(pts, aes(X, Y)) +
    geom_point(data = filter(pts, group == "Otros géneros"), colour = "#C9C9C9", size = 1.3, alpha = 0.7) +
    geom_point(data = filter(pts, group != "Otros géneros"), aes(colour = group), size = 1.5, alpha = 0.8) +
    stat_ellipse(data = filter(pts, group != "Otros géneros"), aes(colour = group), level = 0.68, linewidth = 0.45, show.legend = FALSE) +
    scale_colour_manual(values = hc$pal, name = "Género hospedero") + labs(x = xlab, y = ylab, caption = cap) +
    axes_comma + coord_equal() + theme_es() + legend_below(2) + theme(legend.text = element_text(face = "italic"))
}
panel_continent <- function(pts, xlab, ylab, cap) {
  pts$cont <- unname(CONT_ES[pts$continent]); lev <- names(sort(table(pts$cont), decreasing = TRUE))
  pts$cont <- factor(pts$cont, levels = lev)
  ggplot(pts, aes(X, Y, colour = cont)) + geom_point(size = 1.5, alpha = 0.75) +
    stat_ellipse(level = 0.68, linewidth = 0.45, show.legend = FALSE) +
    scale_colour_manual(values = setNames(pal_continent[seq_along(lev)], lev), name = "Continente") +
    labs(x = xlab, y = ylab, caption = cap) + axes_comma + coord_equal() + theme_es() + legend_below(3)
}
perm_cap <- function(v) { perm <- read_csv_out("permanova_bray.csv"); i <- perm$factor == v
  sprintf("PERMANOVA: R² = %s; %s", num_es(perm$R2[i]), p_es(perm$P[i])) }

fig_pcoa_es <- function(d) {
  sc <- read_csv_out("pcoa_scores.csv"); ax <- read_csv_out("pcoa_axes.csv")
  pts <- left_join(data.frame(sample_id = sc$sample_id, X = sc$PCo1, Y = sc$PCo2), d$meta[, c("sample_id", "Host_genus", "continent")], by = "sample_id")
  xl <- sprintf("PCo1 (%s %%)", num_es(ax$pct[1], 1)); yl <- sprintf("PCo2 (%s %%)", num_es(ax$pct[2], 1))
  (panel_host(pts, host_colours(d), xl, yl, perm_cap("Host_genus")) + panel_continent(pts, xl, yl, perm_cap("continent"))) +
    plot_annotation(tag_levels = "A")
}
fig_nmds3_es <- function(d) {
  nm <- read_out("nmds_k3.rds"); P <- nm$points
  message("  Estrés del NMDS con 3 dimensiones: ", round(nm$stress, 3))
  base <- left_join(data.frame(sample_id = rownames(P)), d$meta[, c("sample_id", "Host_genus", "continent")], by = "sample_id")
  cap <- sprintf("Estrés (3 dimensiones) = %s", num_es(nm$stress))
  hc <- host_colours(d)
  pA <- panel_host(transform(base, X = P[, 1], Y = P[, 2]), hc, "NMDS1", "NMDS2", cap)
  pB <- panel_host(transform(base, X = P[, 1], Y = P[, 3]), hc, "NMDS1", "NMDS3", cap)
  (pA + pB) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
}

# --- Figure 3: core heatmap
fig_core_heatmap_es <- function(d, prev_min = 25) {
  co <- read_out("core_by_species.rds")
  prev <- sort(100 * co$consistency, decreasing = TRUE); taxa <- names(prev)[prev >= prev_min]
  tier <- ifelse(prev[taxa] >= 75, "Universal", ifelse(prev[taxa] >= 50, "Extended", "Accessory"))
  tier_lab <- c(Universal = "Núcleo\nuniversal\n(≥75 %)", Extended = "Núcleo\nextendido\n(≥50 %)", Accessory = "Géneros\naccesorios\n(≥25 %)")
  tier_ink <- c(Universal = "white", Extended = "white", Accessory = "#085041")   # dark text on the light block
  gen <- host_order(d); gen <- gen[gen %in% host_genera_min_n(d$meta)]; G <- length(gen)
  pres <- (d$abund[, taxa, drop = FALSE] > ABUNDANCE_DETECTION) * 1
  cells <- as_tibble(pres, rownames = "sample_id") %>% left_join(d$meta[, c("sample_id", "Host_genus", "species")], by = "sample_id") %>%
    pivot_longer(all_of(taxa), names_to = "taxon", values_to = "p") %>% group_by(taxon, Host_genus, species) %>%
    summarise(p = mean(p), .groups = "drop_last") %>% summarise(pct = 100 * mean(p), .groups = "drop") %>% filter(Host_genus %in% gen)
  rows <- tibble(taxon = taxa, tier = factor(tier, levels = names(tier_lab))) %>%
    mutate(i = row_number(), y = -(i + (as.integer(tier) - 1) * 0.5))
  cells <- cells %>% left_join(rows, by = "taxon") %>%
    mutate(x = match(Host_genus, gen), lab = ifelse(pct <= 0, "", ifelse(pct < 1, "<1", sprintf("%.0f", pct))))
  blocks <- rows %>% group_by(tier) %>% summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop") %>%
    mutate(ymid = (ymin + ymax) / 2, lab = tier_lab[as.character(tier)], col = pal_tier_block[as.character(tier)],
           ink = tier_ink[as.character(tier)])
  x0 <- -11.2; xb <- x0 + 4.1; x1 <- G + 0.6          # x0..xb: tier block; xb..0.45: bacterial genus names
  n_gen <- count(d$meta, Host_genus) %>% filter(Host_genus %in% gen) %>% mutate(x = match(Host_genus, gen))
  no_lines <- theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.ticks = element_blank())
  main <- ggplot() +
    geom_rect(data = blocks, aes(xmin = x0, xmax = xb, ymin = ymin, ymax = ymax), fill = blocks$col) +
    geom_rect(data = blocks, aes(xmin = xb + 0.1, xmax = 0.45, ymin = ymin, ymax = ymax), fill = "#EDEDED") +
    geom_text(data = blocks, aes(x = (x0 + xb) / 2, y = ymid, label = lab), colour = blocks$ink, fontface = "bold",
              size = 2.6 * TXT, lineheight = 0.9) +
    geom_tile(data = cells, aes(x, y, fill = pct), width = 0.94, height = 0.94, colour = "white") +
    geom_text(data = cells, aes(x, y, label = lab), colour = ifelse(cells$pct >= 40, "white", "#1A1A1A"), size = 2 * TXT) +
    geom_text(data = rows, aes(x = 0.35, y = y, label = taxon_label(taxon)), hjust = 1, fontface = "italic", size = 2.6 * TXT) +
    scale_fill_gradientn(colours = pal_sequential, limits = c(0, 100), labels = function(x) paste0(x, " %"),
                         name = "Prevalencia\n(dentro del\ngénero\nhospedero)", guide = guide_colourbar(barheight = unit(30, "mm"), barwidth = unit(3.5, "mm"))) +
    scale_x_continuous(breaks = seq_len(G), labels = gen, limits = c(x0, x1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(min(rows$y) - 0.6, max(rows$y) + 0.6), expand = c(0, 0)) + labs(x = NULL, y = NULL) +
    theme_es() + no_lines + theme(axis.text.y = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))
  top <- ggplot(n_gen, aes(x, n)) + geom_col(width = 0.7, fill = "#9A9A9A", colour = "#4A4A4A", linewidth = 0.25) +
    geom_text(aes(label = n), vjust = -0.4, size = 2.2 * TXT, fontface = "bold") +
    annotate("text", x = (x0 + 0.45) / 2, y = max(n_gen$n) * 0.6, label = "Número de\nmuestras (n)", size = 2.7 * TXT, fontface = "bold", lineheight = 0.9) +
    scale_x_continuous(limits = c(x0, x1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, max(n_gen$n) * 1.25), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_es() + no_lines + theme(axis.text = element_blank())
  top / main + plot_layout(heights = c(1, 5))
}

# --- Figure 4: gains and losses (base R)
fig_gains_losses_es <- function(d, name = "Figura4_ganancias_perdidas_es", w_mm = 180, h_mm = 250) {
  pres <- read_csv_out("presence_by_host_genus.csv"); rownames(pres) <- pres$host_genus
  gl <- read_csv_out("gains_losses.csv"); gl <- gl[gl$set == "min_n2", ]
  tree <- keep.tip(d$tree, rownames(pres))
  plural <- function(n, s, p) if (n == 1) s else p
  draw <- function() {
    par(mfrow = c(4, 2), mar = c(1, 1, 3.2, 1), family = if (FONT == "sans") "" else FONT)
    for (b in GAINS_LOSSES_GENERA) {
      trait <- setNames(pres[[b]], rownames(pres)); r <- mpr_gains_losses(trait, tree); tr <- r$tree
      col <- if (!is.na(PAL_BY_GENUS[b])) PAL_BY_GENUS[[b]] else "#0B6E58"
      plot(tr, cex = 0.95, font = 3, label.offset = 0.02, no.margin = FALSE)
      tiplabels(pie = cbind(1 - trait[tr$tip.label], trait[tr$tip.label]), piecol = c("white", col), cex = 0.4)
      ns <- as.numeric(r$states[length(tr$tip.label) + seq_len(tr$Nnode)])
      nodelabels(pie = cbind(1 - ns, ns), piecol = c("white", col), cex = 0.55)
      x <- gl[gl$genus == b, ]
      txt <- sprintf("%d %s, %d %s", x$gains, plural(x$gains, "ganancia", "ganancias"), x$losses, plural(x$losses, "pérdida", "pérdidas"))
      title(main = bquote(italic(.(b)) * ":" ~ .(txt)), cex.main = 1.3)
    }
  }
  png(fig_path(paste0(name, ".png")), width = w_mm, height = h_mm, units = "mm", res = 600, bg = "white"); draw(); invisible(dev.off())
  pdf(fig_path(paste0(name, ".pdf")), width = w_mm / 25.4, height = h_mm / 25.4); draw(); invisible(dev.off())
  message("  figure: ", name, ".png")
}

# --- Figure 5: taxonomic-functional decoupling
fig_decoupling_es <- function(d, n_bins = 20) {
  ids <- labels(d$func_dist)
  x <- as.vector(align_dist(d$tax_dist, ids)); y <- as.vector(d$func_dist)
  sp <- read_csv_out("decoupling_spearman.csv")
  med <- tibble(x, y) %>% mutate(bin = cut(x, seq(min(x), max(x) + 1e-9, length.out = n_bins + 1), include.lowest = TRUE)) %>%
    group_by(bin) %>% summarise(xm = median(x), ym = median(y), n = n(), .groups = "drop") %>% filter(n >= 30)
  ggplot(data.frame(x, y), aes(x, y)) + geom_hex(bins = 60) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#6B6B6B", linewidth = 0.5) +
    geom_line(data = med, aes(xm, ym), inherit.aes = FALSE, colour = "#2B2B2B", linewidth = 0.8) +
    geom_point(data = med, aes(xm, ym), inherit.aes = FALSE, colour = "#2B2B2B", size = 1.3) +
    annotate("text", x = 0.02, y = 0.99, hjust = 0, vjust = 1, size = 2.5 * TXT, lineheight = 1.1,
             label = sprintf("ρ de Spearman = %s; %s\n%s pares de muestras (n = %d muestras)\nDiscontinua: línea 1:1; continua: mediana",
                             num_es(sp$rho), p_es(sp$P), mil_es(sp$n_pairs), sp$n_samples)) +
    scale_fill_gradientn(colours = pal_sequential[-1], trans = "log10", name = "Pares de\nmuestras") +
    scale_x_continuous(labels = function(v) num_es(v, 2)) + scale_y_continuous(labels = function(v) num_es(v, 2)) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(x = "Disimilitud taxonómica (Sørensen)", y = "Disimilitud funcional (Bray–Curtis)") + theme_es()
}

# --- Figure 6: biogeographic barriers
fig_barriers_es <- function(d) {
  ids <- labels(d$func_dist); ids <- ids[d$meta[ids, "use_in_geography"]]   # same 465 samples as the partial Mantel
  realm <- setNames(d$meta[ids, REALM_COLUMN], ids)
  Dt <- as.matrix(align_dist(d$tax_dist, ids)); Df <- as.matrix(d$func_dist)[ids, ids]; ut <- upper.tri(Dt)
  diff_realm <- outer(realm, realm, "!=")[ut]
  df <- tibble(domain = factor(rep(c("taxonomic", "functional"), each = sum(ut)), levels = c("taxonomic", "functional")),
               group = factor(ifelse(rep(diff_realm, 2), "diff", "same"), levels = c("same", "diff")), value = c(Dt[ut], Df[ut]))
  summ <- df %>% group_by(domain, group) %>% summarise(n_pairs = n(), .groups = "drop")
  man <- read_csv_out("barrier_mantel.csv")
  ann <- man %>% group_by(domain) %>% summarise(txt = sprintf("Mantel parcial (n = %d)\nBarrera | distancia: r = %s; %s\nDistancia | barrera: r = %s; %s",
    n_samples[1], num_es(r[test == "barrier | distance"]), p_es(P[test == "barrier | distance"]),
    num_es(r[test == "distance | barrier"]), p_es(P[test == "distance | barrier"])), .groups = "drop") %>%
    mutate(domain = factor(domain, levels = c("taxonomic", "functional")))
  n_same <- summ$n_pairs[summ$domain == "taxonomic" & summ$group == "same"]; n_diff <- summ$n_pairs[summ$domain == "taxonomic" & summ$group == "diff"]
  ggplot(df, aes(group, value, fill = domain)) +
    geom_violin(colour = "#2B2B2B", linewidth = 0.25, scale = "width", alpha = 0.9) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", colour = "#2B2B2B", linewidth = 0.3) +
    geom_text(data = ann, aes(x = 0.5, y = Inf, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1.15, size = 2.3 * TXT, lineheight = 1.05) +
    facet_wrap(~domain, scales = "free_y", labeller = as_labeller(c(taxonomic = "(A) Taxonómica (Sørensen)", functional = "(B) Funcional (Bray–Curtis)"))) +
    scale_fill_manual(values = c(taxonomic = col_tax, functional = col_func), guide = "none") +
    scale_x_discrete(labels = c(same = sprintf("Mismo reino\n(%s pares)", mil_es(n_same)), diff = sprintf("Distinto reino\n(%s pares)", mil_es(n_diff)))) +
    scale_y_continuous(labels = function(v) num_es(v, 2), expand = expansion(mult = c(0.02, 0.38))) +
    labs(x = NULL, y = "Disimilitud entre pares de muestras") +
    theme_es() + theme(strip.text = element_text(hjust = 0), panel.grid.major.x = element_blank())
}

# --- Supplementary figures
fig_core_robustness_es <- function(d) {
  s <- read_csv_out("core_sensitivity.csv")
  sc <- c("All samples" = "Todos los\ngéneros", "Without Melipona" = "Sin\nMelipona", "Without Trigona" = "Sin\nTrigona",
          "Without Melipona and Trigona" = "Sin\nambos")
  s <- s[s$scenario %in% names(sc), ]
  tiers <- c("Núcleo universal" = "#085041", "Núcleo extendido" = "#1D9E75", "Bajo el umbral" = "#DADADA")
  s$tier <- factor(ifelse(s$pct_species >= 75, names(tiers)[1], ifelse(s$pct_species >= 50, names(tiers)[2], names(tiers)[3])), levels = names(tiers))
  focus <- unique(s$taxon[s$pct_species >= 50])
  ord <- s %>% filter(scenario == "All samples", taxon %in% focus) %>% arrange(desc(pct_species)) %>% pull(taxon)
  labs_x <- sprintf("%s\n(%d especies)", sc, sapply(names(sc), function(k) s$n_species[s$scenario == k][1]))
  s <- s %>% filter(taxon %in% focus) %>% mutate(taxon = factor(taxon, levels = rev(ord)),
         lab = factor(labs_x[match(scenario, names(sc))], levels = labs_x))
  ggplot(s, aes(lab, taxon, fill = tier)) + geom_tile(colour = "white", linewidth = 0.7) +
    geom_text(aes(label = num_es(pct_species, 1)), size = 2.6 * TXT, colour = ifelse(s$tier == "Núcleo universal", "white", "#2B2B2B")) +
    scale_fill_manual(values = tiers, name = NULL, drop = FALSE) + scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, caption = "Valores = % de especies hospederas con el género presente") +
    theme_es() + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text.y = element_text(face = "italic"))
}

fig_phylosymbiosis_es <- function(d) {
  mt <- read_csv_out("mantel_host_genus.csv"); mt <- mt[mt$set == "min_n2" & mt$test == "phylogeny | geography", ]
  meta <- d$meta; g <- intersect(host_genera_min_n(meta), d$tree$tip.label)
  prof <- genus_profiles(d$abund, meta, g)[g, ]
  pairs <- tibble(phylo = as.vector(as.dist(nodal_distance(keep.tip(d$tree, g))[g, g])), tax = as.vector(vegdist(prof, "bray", binary = TRUE)))
  ggplot(pairs, aes(phylo, tax)) + geom_point(colour = col_tax, alpha = 0.55, size = 1.9) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "#2B2B2B", fill = "#D0D0D0", linewidth = 0.6) +
    scale_y_continuous(labels = function(v) num_es(v, 1)) +
    labs(x = "Distancia nodal (topológica) entre géneros hospederos", y = "Disimilitud de Sørensen\n(perfiles medios por género hospedero)",
         caption = sprintf("Mantel parcial (filogenia | geografía, %d géneros hospederos): r = %s; %s", mt$n_host_genera, num_es(mt$r), p_es(mt$P))) +
    theme_es()
}
