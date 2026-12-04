# Figure and table functions. Statistics are read from the CSVs of steps 4-6 (one source for every number);
# each figure also writes a CSV with what it draws.
source("7_figures/figure_style.R")

save_fig <- function(p, name, w_mm = 180, h_mm = 100) {
  ggsave(fig_path(paste0(name, ".png")), p, width = w_mm, height = h_mm, units = "mm", dpi = 600, bg = "white")
  message("  figure: ", name, ".png")
}
fig_csv <- function(x, name) write.csv(x, fig_path(paste0(name, ".csv")), row.names = FALSE)
taxon_label <- function(x) gsub("_", " ", sub("_sp\\(gbxid[0-9]+\\)$", " sp.", x))
thousands <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
read_csv_out <- function(f) read.csv(out_path(f), stringsAsFactors = FALSE, check.names = FALSE)

load_figure_data <- function() {
  meta <- read_out("dataset_meta.rds")
  list(meta = meta, abund = read_out("dataset_relabund.rds")[meta$sample_id, ], tree = read_out("host_tree_grafen.rds"),
       bray = read_out("dist_bray.rds"), tax_dist = read_out("dist_sorensen.rds"), func_dist = read_out("dist_function.rds"))
}
host_order <- function(d) {
  g <- d$tree$tip.label[d$tree$tip.label %in% d$meta$Host_genus]
  c(g, setdiff(sort(unique(d$meta$Host_genus)), g))
}

# --- Fig. 1: composition (mean relative abundance of the top taxa)
fig_composition <- function(d, n_show = 11) {
  m <- d$meta
  ab <- t(rowsum(t(d$abund), group = taxon_label(colnames(d$abund))))
  means <- sort(colMeans(ab), decreasing = TRUE); top <- names(means)[seq_len(n_show)]
  ab <- cbind(ab[, top, drop = FALSE], Other = rowSums(ab[, setdiff(colnames(ab), top), drop = FALSE]))
  by_group <- function(g) { s <- rowsum(ab, group = g, reorder = FALSE); s / as.vector(table(factor(g, levels = rownames(s)))) }
  hg <- host_order(d); n_hg <- table(m$Host_genus)[hg]; n_ct <- sort(table(m$continent), decreasing = TRUE)
  long <- function(M, panel, n) as_tibble(100 * M, rownames = "group") %>%
    pivot_longer(-group, names_to = "taxon", values_to = "mean_pct") %>% mutate(panel = panel, n = as.integer(n[group]))
  da <- long(by_group(m$Host_genus)[hg, , drop = FALSE], "A", n_hg)
  db <- long(by_group(m$continent)[names(n_ct), , drop = FALSE], "B", n_ct)
  fig_csv(bind_rows(da, db), "Fig1_composition")
  lev <- c("Other", rev(top)); pal <- taxon_colours(lev)
  panel <- function(df, labels, italic) {
    df$taxon <- factor(df$taxon, levels = lev)
    ggplot(df, aes(factor(group, levels = unique(group)), mean_pct, fill = taxon)) +
      geom_col(width = 0.82, colour = "white", linewidth = 0.15) +
      scale_fill_manual(values = pal, name = "Taxon", drop = FALSE, guide = guide_legend(reverse = TRUE, ncol = 1)) +
      scale_x_discrete(labels = labels) + scale_y_continuous(limits = c(0, 100.01), expand = c(0, 0)) +
      labs(x = NULL, y = "Mean relative abundance (%)") + theme_paper() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, face = if (italic) "italic" else "plain", size = rel(0.85)),
            legend.text = element_text(face = "italic", size = rel(0.85)), panel.grid.major.x = element_blank())
  }
  pA <- panel(da, setNames(sprintf("%s (%d)", hg, as.integer(n_hg)), hg), TRUE)
  pB <- panel(db, setNames(sprintf("%s (%d)", names(n_ct), as.integer(n_ct)), names(n_ct)), FALSE) + theme(axis.title.y = element_blank())
  (pA + pB) + plot_layout(widths = c(3.4, 1.35), guides = "collect") + plot_annotation(tag_levels = "A")
}

# --- Fig. 2 (PCoA) and Fig. S (NMDS): same Bray-Curtis matrix as the PERMANOVA
ordination_plot <- function(d, pts, xlab, ylab, extra = "", n_min_colour = 15) {
  perm <- read_csv_out("permanova_bray.csv")
  cap <- function(v) sprintf("PERMANOVA: R² = %.3f, %s%s", perm$R2[perm$factor == v], fmt_p(perm$P[perm$factor == v]), extra)
  pts <- left_join(pts, d$meta[, c("sample_id", "Host_genus", "continent")], by = "sample_id")
  cnt <- count(d$meta, Host_genus, sort = TRUE); col_g <- head(cnt$Host_genus[cnt$n >= n_min_colour], length(pal_groups))
  pts$group <- factor(ifelse(pts$Host_genus %in% col_g, pts$Host_genus, "Other genera"), levels = c(col_g, "Other genera"))
  pal_g <- c(setNames(pal_groups[seq_along(col_g)], col_g), "Other genera" = "#C9C9C9")
  pA <- ggplot(pts, aes(X, Y)) +
    geom_point(data = filter(pts, group == "Other genera"), colour = "#C9C9C9", size = 1.1, alpha = 0.7) +
    geom_point(data = filter(pts, group != "Other genera"), aes(colour = group), size = 1.3, alpha = 0.8) +
    stat_ellipse(data = filter(pts, group != "Other genera"), aes(colour = group), level = 0.68, linewidth = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = pal_g, name = "Host genus") + labs(x = xlab, y = ylab, caption = cap("Host_genus")) +
    coord_equal() + theme_paper() + theme(legend.text = element_text(face = "italic"))
  lev <- count(d$meta, continent, sort = TRUE)$continent; pts$continent <- factor(pts$continent, levels = lev)
  pB <- ggplot(pts, aes(X, Y, colour = continent)) + geom_point(size = 1.3, alpha = 0.75) +
    stat_ellipse(level = 0.68, linewidth = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = setNames(pal_continent[seq_along(lev)], lev), name = "Continent") +
    labs(x = xlab, y = ylab, caption = cap("continent")) + coord_equal() + theme_paper()
  (pA + pB) + plot_annotation(tag_levels = "A")
}
fig_pcoa <- function(d) {
  sc <- read_csv_out("pcoa_scores.csv"); ax <- read_csv_out("pcoa_axes.csv")
  ordination_plot(d, data.frame(sample_id = sc$sample_id, X = sc$PCo1, Y = sc$PCo2),
                  sprintf("PCo1 (%.1f%%)", ax$pct[1]), sprintf("PCo2 (%.1f%%)", ax$pct[2]))
}
fig_nmds <- function(d) {
  nm <- read_out("nmds_k2.rds")
  ordination_plot(d, data.frame(sample_id = rownames(nm$points), X = nm$points[, 1], Y = nm$points[, 2]),
                  "NMDS1", "NMDS2", sprintf(" | Stress = %.3f", nm$stress))
}

# --- Fig. 3: core heatmap (prevalence within host genus)
fig_core_heatmap <- function(d, prev_min = 25) {
  co <- read_out("core_by_species.rds")
  prev <- sort(100 * co$consistency, decreasing = TRUE); taxa <- names(prev)[prev >= prev_min]
  tier <- ifelse(prev[taxa] >= 75, "Universal", ifelse(prev[taxa] >= 50, "Extended", "Accessory"))
  tier_lab <- c(Universal = "Universal\ncore\n(≥75%)", Extended = "Extended\ncore\n(≥50%)", Accessory = "Accessory\ngenera\n(≥25%)")
  gen <- host_order(d); gen <- gen[gen %in% host_genera_min_n(d$meta)]; G <- length(gen)
  # cell = mean over the host genus' species of the share of samples with the taxon (> 0.1 %)
  pres <- (d$abund[, taxa, drop = FALSE] > ABUNDANCE_DETECTION) * 1
  cells <- as_tibble(pres, rownames = "sample_id") %>% left_join(d$meta[, c("sample_id", "Host_genus", "species")], by = "sample_id") %>%
    pivot_longer(all_of(taxa), names_to = "taxon", values_to = "p") %>% group_by(taxon, Host_genus, species) %>%
    summarise(p = mean(p), .groups = "drop_last") %>% summarise(pct = 100 * mean(p), .groups = "drop") %>% filter(Host_genus %in% gen)
  fig_csv(cells, "Fig3_core_heatmap_cells")
  rows <- tibble(taxon = taxa, tier = factor(tier, levels = names(tier_lab))) %>%
    mutate(i = row_number(), y = -(i + (as.integer(tier) - 1) * 0.5))
  cells <- cells %>% left_join(rows, by = "taxon") %>%
    mutate(x = match(Host_genus, gen), lab = ifelse(pct <= 0, "", ifelse(pct < 1, "<1", sprintf("%.0f", pct))))
  blocks <- rows %>% group_by(tier) %>% summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop") %>%
    mutate(ymid = (ymin + ymax) / 2, lab = tier_lab[as.character(tier)], col = pal_tier_block[as.character(tier)])
  x0 <- -8; x1 <- G + 0.6
  n_gen <- count(d$meta, Host_genus) %>% filter(Host_genus %in% gen) %>% mutate(x = match(Host_genus, gen))
  main <- ggplot() +
    geom_rect(data = blocks, aes(xmin = x0, xmax = x0 + 2.4, ymin = ymin, ymax = ymax), fill = blocks$col) +
    geom_rect(data = blocks, aes(xmin = x0 + 2.5, xmax = 0.45, ymin = ymin, ymax = ymax), fill = "#EDEDED") +
    geom_text(data = blocks, aes(x = x0 + 1.2, y = ymid, label = lab), colour = "white", fontface = "bold", size = 2.1, lineheight = 0.9) +
    geom_tile(data = cells, aes(x, y, fill = pct), width = 0.94, height = 0.94, colour = "white") +
    geom_text(data = cells, aes(x, y, label = lab), colour = ifelse(cells$pct >= 40, "white", "#1A1A1A"), size = 2) +
    geom_text(data = rows, aes(x = 0.35, y = y, label = taxon_label(taxon)), hjust = 1, fontface = "italic", size = 2.6) +
    scale_fill_gradientn(colours = pal_sequential, limits = c(0, 100), labels = function(x) paste0(x, "%"),
                         name = "Prevalence\n(within host\ngenus)", guide = guide_colourbar(barheight = unit(25, "mm"), barwidth = unit(3, "mm"))) +
    scale_x_continuous(breaks = seq_len(G), labels = gen, limits = c(x0, x1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(min(rows$y) - 0.6, max(rows$y) + 0.6), expand = c(0, 0)) + labs(x = NULL, y = NULL) +
    theme_paper() + theme(panel.grid = element_blank(), axis.text.y = element_blank(),
                          axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = rel(0.85)))
  top <- ggplot(n_gen, aes(x, n)) + geom_col(width = 0.7, fill = "#9A9A9A", colour = "#4A4A4A", linewidth = 0.25) +
    geom_text(aes(label = n), vjust = -0.4, size = 2.2, fontface = "bold") +
    annotate("text", x = x0 + 3.6, y = max(n_gen$n) * 0.6, label = "Number of\nsamples (n)", size = 2.7, fontface = "bold", lineheight = 0.9) +
    scale_x_continuous(limits = c(x0, x1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, max(n_gen$n) * 1.2), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_paper() + theme(panel.grid = element_blank(), axis.text = element_blank())
  top / main + plot_layout(heights = c(1, 5))
}

# --- Fig. 4: MPR reconstruction (presence from 5_evolution/02; node pies = MPR states, ties split)
fig_gains_losses <- function(d, name = "Fig4_gains_losses_parsimony", w_mm = 180, h_mm = 235) {
  pres <- read_csv_out("presence_by_host_genus.csv"); rownames(pres) <- pres$host_genus
  gl <- read_csv_out("gains_losses.csv"); gl <- gl[gl$set == "min_n2", ]
  tree <- keep.tip(d$tree, rownames(pres))
  draw <- function() {
    par(mfrow = c(4, 2), mar = c(1, 1, 3, 1), family = if (FONT == "sans") "" else FONT)
    for (b in GAINS_LOSSES_GENERA) {
      trait <- setNames(pres[[b]], rownames(pres)); r <- mpr_gains_losses(trait, tree); tr <- r$tree
      col <- if (!is.na(PAL_BY_GENUS[b])) PAL_BY_GENUS[[b]] else "#0B6E58"
      plot(tr, cex = 0.75, font = 3, label.offset = 0.02, no.margin = FALSE)
      tiplabels(pie = cbind(1 - trait[tr$tip.label], trait[tr$tip.label]), piecol = c("white", col), cex = 0.35)
      ns <- as.numeric(r$states[length(tr$tip.label) + seq_len(tr$Nnode)])
      nodelabels(pie = cbind(1 - ns, ns), piecol = c("white", col), cex = 0.5)
      x <- gl[gl$genus == b, ]
      title(main = bquote(italic(.(b)) * ":" ~ .(sprintf("%d gains, %d losses", x$gains, x$losses))), cex.main = 1)
    }
  }
  png(fig_path(paste0(name, ".png")), width = w_mm, height = h_mm, units = "mm", res = 600, bg = "white"); draw(); invisible(dev.off())
  pdf(fig_path(paste0(name, ".pdf")), width = w_mm / 25.4, height = h_mm / 25.4); draw(); invisible(dev.off())
  message("  figure: ", name, ".png")
}

# --- Fig. 5: biogeographic barriers (all sample pairs with a realm; statistics from 6_function/05)
fig_barriers <- function(d) {
  ids <- labels(d$func_dist)
  realm <- setNames(d$meta[ids, REALM_COLUMN], ids)
  Dt <- as.matrix(align_dist(d$tax_dist, ids)); Df <- as.matrix(d$func_dist)[ids, ids]; ut <- upper.tri(Dt)
  diff_realm <- outer(realm, realm, "!=")[ut]
  df <- tibble(domain = factor(rep(c("taxonomic", "functional"), each = sum(ut)), levels = c("taxonomic", "functional")),
               group = factor(ifelse(rep(diff_realm, 2), "diff", "same"), levels = c("same", "diff")), value = c(Dt[ut], Df[ut]))
  summ <- df %>% group_by(domain, group) %>% summarise(n_pairs = n(), median = median(value), .groups = "drop")
  fig_csv(summ, "Fig5_barriers_pairs")
  man <- read_csv_out("barrier_mantel.csv")
  f3 <- function(x) formatC(x, format = "f", digits = 3)
  ann <- man %>% group_by(domain) %>% summarise(txt = sprintf("Partial Mantel (n = %d)\nBarrier | distance: r = %s, %s\nDistance | barrier: r = %s, %s",
    n_samples[1], f3(r[test == "barrier | distance"]), fmt_p(P[test == "barrier | distance"]),
    f3(r[test == "distance | barrier"]), fmt_p(P[test == "distance | barrier"])), .groups = "drop") %>%
    mutate(domain = factor(domain, levels = c("taxonomic", "functional")))
  n_same <- summ$n_pairs[summ$domain == "taxonomic" & summ$group == "same"]; n_diff <- summ$n_pairs[summ$domain == "taxonomic" & summ$group == "diff"]
  ggplot(df, aes(group, value, fill = domain)) +
    geom_violin(colour = "#2B2B2B", linewidth = 0.25, scale = "width", alpha = 0.9) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", colour = "#2B2B2B", linewidth = 0.3) +
    geom_text(data = ann, aes(x = 0.5, y = Inf, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1.15, size = 2.3, lineheight = 1.05) +
    facet_wrap(~domain, scales = "free_y", labeller = as_labeller(c(taxonomic = "(a) Taxonomic (Sørensen)", functional = "(b) Functional (Bray–Curtis)"))) +
    scale_fill_manual(values = c(taxonomic = col_tax, functional = col_func), guide = "none") +
    scale_x_discrete(labels = c(same = sprintf("Same realm\n(%s pairs)", thousands(n_same)), diff = sprintf("Different realm\n(%s pairs)", thousands(n_diff)))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.32))) + labs(x = NULL, y = "Pairwise dissimilarity") +
    theme_paper() + theme(strip.text = element_text(hjust = 0), panel.grid.major.x = element_blank())
}

# --- Fig. 6: taxonomic-functional decoupling
fig_decoupling <- function(d, n_bins = 20) {
  ids <- labels(d$func_dist)
  x <- as.vector(align_dist(d$tax_dist, ids)); y <- as.vector(d$func_dist)
  sp <- read_csv_out("decoupling_spearman.csv")
  med <- tibble(x, y) %>% mutate(bin = cut(x, seq(min(x), max(x) + 1e-9, length.out = n_bins + 1), include.lowest = TRUE)) %>%
    group_by(bin) %>% summarise(xm = median(x), ym = median(y), n = n(), .groups = "drop") %>% filter(n >= 30)
  fig_csv(med, "Fig6_decoupling_medians")
  ggplot(data.frame(x, y), aes(x, y)) + geom_hex(bins = 60) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#6B6B6B", linewidth = 0.45) +
    geom_line(data = med, aes(xm, ym), inherit.aes = FALSE, colour = "#2B2B2B", linewidth = 0.7) +
    geom_point(data = med, aes(xm, ym), inherit.aes = FALSE, colour = "#2B2B2B", size = 1.1) +
    annotate("text", x = 0.02, y = 0.99, hjust = 0, vjust = 1, size = 2.5, lineheight = 1.1,
             label = sprintf("Spearman ρ = %.3f, %s\n%s sample pairs (n = %d samples)\nDashed: 1:1 line; solid: median",
                             sp$rho, fmt_p(sp$P), thousands(sp$n_pairs), sp$n_samples)) +
    scale_fill_gradientn(colours = pal_sequential[-1], trans = "log10", name = "Sample\npairs") +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(x = "Taxonomic dissimilarity (Sørensen)", y = "Functional dissimilarity (Bray–Curtis)") + theme_paper()
}

# --- Supplementary
fig_core_robustness <- function(d) {
  s <- read_csv_out("core_sensitivity.csv")
  s <- s[s$scenario %in% c("All samples", "Without Melipona", "Without Trigona", "Without Melipona and Trigona"), ]
  s$tier <- factor(ifelse(s$pct_species >= 75, "Universal core", ifelse(s$pct_species >= 50, "Extended core", "Below threshold")), levels = names(pal_tier))
  focus <- unique(s$taxon[s$pct_species >= 50])
  ord <- s %>% filter(scenario == "All samples", taxon %in% focus) %>% arrange(desc(pct_species)) %>% pull(taxon)
  s <- s %>% filter(taxon %in% focus) %>% mutate(taxon = factor(taxon, levels = rev(ord)),
         lab = factor(sprintf("%s\n(%d species)", scenario, n_species), levels = unique(sprintf("%s\n(%d species)", scenario, n_species))))
  fig_csv(s, "FigS_core_robustness")
  ggplot(s, aes(lab, taxon, fill = tier)) + geom_tile(colour = "white", linewidth = 0.7) +
    geom_text(aes(label = sprintf("%.1f", pct_species)), size = 2.6, colour = ifelse(s$tier == "Universal core", "white", "#2B2B2B")) +
    scale_fill_manual(values = pal_tier, name = NULL, drop = FALSE) + scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, caption = "Cell values = % of host species with the genus present") +
    theme_paper() + theme(panel.grid = element_blank(), axis.text.y = element_text(face = "italic"))
}

fig_phylosymbiosis <- function(d) {
  mt <- read_csv_out("mantel_host_genus.csv"); mt <- mt[mt$set == "min_n2" & mt$test == "phylogeny | geography", ]
  meta <- d$meta; g <- intersect(host_genera_min_n(meta), d$tree$tip.label)
  prof <- genus_profiles(d$abund, meta, g)[g, ]
  pairs <- tibble(phylo = as.vector(as.dist(nodal_distance(keep.tip(d$tree, g))[g, g])), tax = as.vector(vegdist(prof, "bray", binary = TRUE)))
  fig_csv(pairs, "FigS_phylosymbiosis_pairs")
  ggplot(pairs, aes(phylo, tax)) + geom_point(colour = col_tax, alpha = 0.55, size = 1.6) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "#2B2B2B", fill = "#D0D0D0", linewidth = 0.5) +
    labs(x = "Host nodal (topological) distance", y = "Sørensen dissimilarity\n(host-genus mean profiles)",
         caption = sprintf("Partial Mantel (phylogeny | geography, %d host genera): r = %.3f, %s", mt$n_host_genera, mt$r, fmt_p(mt$P))) +
    theme_paper()
}

fig_bootstrap <- function(d) {
  b <- read_csv_out("bootstrap_iterations.csv"); s <- read_csv_out("bootstrap_summary.csv")
  s$lab <- sprintf("P < 0.05 in %.1f%%", s$pct_P_below_0.05)
  ggplot(b, aes(r, fill = domain)) + geom_histogram(bins = 40, colour = "white", linewidth = 0.2, alpha = 0.9) +
    geom_vline(xintercept = 0, colour = "#6B6B6B", linewidth = 0.4) +
    geom_text(data = s, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = 1.05, vjust = 1.5, size = 2.6) +
    facet_grid(domain ~ test) + scale_fill_manual(values = c(taxonomic = col_tax, functional = col_func), guide = "none") +
    labs(x = sprintf("Partial Mantel r (%d subsamples, <= %d samples per host genus)", max(b$iteration), BOOT_MAX_PER_GENUS), y = "Iterations") +
    theme_paper()
}

# --- Tables 1-2 (CSV, plus .docx when flextable and officer are installed)
f3 <- function(x) ifelse(is.na(x), "", sprintf("%.3f", x)); fp3 <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
table_signal <- function() {
  x <- read_csv_out("phylogenetic_signal.csv"); x <- x[x$set == "min_n2", ]
  list(title = "Table 1. Phylogenetic signal (Blomberg's K and Pagel's λ) of the core bacterial genera across the host phylogeny.",
       data = data.frame("Trait" = x$trait, "Host genera (n)" = x$n_host_genera, "Blomberg's K" = f3(x$K), "P (K)" = fp3(x$P_K),
                         "Pagel's λ" = f3(x$lambda), "P (λ)" = fp3(x$P_lambda), check.names = FALSE),
       note = sprintf("Trait: mean relative abundance (×100) per host genus; host tree with Grafen branch lengths (%d host genera; Oxytrigona excluded). K: P from %d randomizations; λ: likelihood-ratio test against λ = 0.",
                      max(x$n_host_genera), N_SIM), italic = x$trait != "Shannon evenness")
}
table_r2 <- function() {
  x <- read_csv_out("r2_function_vs_taxonomy.csv")
  w <- x %>% select(factor, domain, R2) %>% pivot_wider(names_from = domain, values_from = R2) %>%
    left_join(distinct(x, factor, reduction_vs_sorensen_pct, reduction_vs_bray_pct), by = "factor")
  list(title = "Table 2. Variance in taxonomic and functional composition explained by continent, host genus and biogeographic realm (PERMANOVA R²).",
       data = data.frame(Factor = c(continent = "Continent", Host_genus = "Host genus", biogeographic_realm = "Biogeographic realm")[w$factor],
                         "Taxonomic R² (Sørensen)" = f3(w$`Taxonomic (Sorensen)`), "Taxonomic R² (Bray–Curtis)" = f3(w$`Taxonomic (Bray-Curtis)`),
                         "Functional R² (Bray–Curtis)" = f3(w$`Functional (Bray-Curtis)`), "Reduction vs Sørensen (%)" = sprintf("%.1f", w$reduction_vs_sorensen_pct),
                         "Reduction vs Bray–Curtis (%)" = sprintf("%.1f", w$reduction_vs_bray_pct), check.names = FALSE),
       note = sprintf("PERMANOVA with %d permutations; n = %d samples. Functional: Bray–Curtis on %d KEGG pathways (Tax4Fun2). Reduction = (taxonomic R² − functional R²) / taxonomic R².",
                      N_PERM, attr(read_out("dist_function.rds"), "Size"), ncol(read_out("pathway_matrix.rds"))), italic = rep(FALSE, nrow(w)))
}
save_tables <- function(tabs) {
  for (i in seq_along(tabs)) write.csv(tabs[[i]]$data, fig_path(sprintf("Table%d.csv", i)), row.names = FALSE, fileEncoding = "UTF-8")
  if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
    doc <- officer::read_docx()
    for (t in tabs) {
      ft <- flextable::autofit(flextable::fontsize(flextable::theme_booktabs(flextable::flextable(t$data)), size = 9, part = "all"))
      if (any(t$italic)) ft <- flextable::italic(ft, i = which(t$italic), j = 1, part = "body")
      doc <- officer::body_add_par(doc, t$title); doc <- flextable::body_add_flextable(doc, ft)
      doc <- officer::body_add_par(doc, t$note); doc <- officer::body_add_par(doc, "")
    }
    print(doc, target = fig_path("Tables.docx")); message("  tables: Tables.docx")
  }
}
