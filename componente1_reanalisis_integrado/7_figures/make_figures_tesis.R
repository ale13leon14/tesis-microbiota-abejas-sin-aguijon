# Component 1 figures for the thesis (Spanish), at page width with readable text -> OUT_DIR/figures/*_tesis.png.
# Run from componente1_reanalisis_integrado: source("7_figures/make_figures_tesis.R")
# showtext is turned off here because it measured and drew text at different sizes (text came out
# too small or clipped); the system sans font is used instead. All figures are 155 mm wide:
# insert them in Word at 15.5 cm without scaling.

source("config/config.R"); source("R/helpers.R"); source("7_figures/figure_functions_es.R")
step_title("7  Figuras para la tesis")

if (requireNamespace("showtext", quietly = TRUE)) showtext::showtext_auto(FALSE)
FONT <- "sans"

ANCHO <- 155      # thesis text width (mm)
BASE  <- 10       # base font size (pt)
TXT   <- 1.2      # multiplier for text drawn inside plots
theme_es <- function() {
  theme_paper(base_size = BASE) +
    theme(axis.text = element_text(size = rel(0.9)), legend.text = element_text(size = rel(0.9)),
          legend.title = element_text(size = rel(0.95)), plot.caption = element_text(size = rel(0.85)),
          plot.tag = element_text(face = "bold", size = BASE + 3),
          plot.margin = margin(6, 8, 6, 6))
}
theme_set(theme_es())
save_tesis <- function(p, name, h_mm) save_fig(p, paste0(name, "_tesis"), ANCHO, h_mm)

d <- load_figure_data()
failed <- character(0)
try_fig <- function(name, expr) tryCatch(expr, error = function(e) { message("  [FALLÓ] ", name, ": ", conditionMessage(e)); failed <<- c(failed, name) })

# Figure 1: composition. Smaller text (BASE = 9) for the 20 host genera; panels A and B in one row
# with the legend below, so the bars use the full page width.
try_fig("Figura 1", {
  BASE <- 9
  comp <- fig_composition_es(d)
  pA <- comp[[1]] + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = rel(0.95)))
  pB <- comp[[2]] + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = rel(0.95)),
                          plot.margin = margin(6, 6, 6, 26))
  fig1 <- (pA | pB) +
    plot_layout(widths = c(4, 1.2), guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom") &
    guides(fill = guide_legend(reverse = TRUE, nrow = 3, byrow = TRUE, title.position = "left"))
  save_tesis(fig1, "Figura1_composicion", 125)
  BASE <- 10
})

# Figure 2: core prevalence by host genus (heatmap), colour scale below
try_fig("Figura 2", {
  TXT <- 1.05
  heat <- fig_core_heatmap_es(d) & theme(legend.position = "bottom") &
    guides(fill = guide_colourbar(title = "Prevalencia dentro del género hospedero", title.position = "top",
                                  barwidth = unit(55, "mm"), barheight = unit(3, "mm")))
  heat[[1]] <- heat[[1]] + scale_y_continuous(expand = expansion(mult = c(0, 0.35)))   # keep the highest n from being clipped
  TXT <- 1.2
  save_tesis(heat, "Figura2_nucleo", 150)
})

# Figure 3: PCoA
try_fig("Figura 3", save_tesis(fig_pcoa_es(d), "Figura3_pcoa", 130))

# Figure 4: gains and losses (base R). Same as fig_gains_losses_es(), with smaller host genus
# labels (cex_tip) so they do not overlap at 15.5 cm.
fig_gains_losses_tesis <- function(d, name, w_mm, h_mm, cex_tip = 0.72, cex_title = 1.05) {
  pres <- read_csv_out("presence_by_host_genus.csv"); rownames(pres) <- pres$host_genus
  gl <- read_csv_out("gains_losses.csv"); gl <- gl[gl$set == "min_n2", ]
  tree <- keep.tip(d$tree, rownames(pres))
  plural <- function(n, s, p) if (n == 1) s else p
  draw <- function() {
    par(mfrow = c(4, 2), mar = c(0.5, 0.5, 2.4, 0.5), family = "")
    for (b in GAINS_LOSSES_GENERA) {
      trait <- setNames(pres[[b]], rownames(pres)); r <- mpr_gains_losses(trait, tree); tr <- r$tree
      col <- if (!is.na(PAL_BY_GENUS[b])) PAL_BY_GENUS[[b]] else "#0B6E58"
      plot(tr, cex = cex_tip, font = 3, label.offset = 0.03, no.margin = FALSE)
      tiplabels(pie = cbind(1 - trait[tr$tip.label], trait[tr$tip.label]), piecol = c("white", col), cex = 0.32)
      ns <- as.numeric(r$states[length(tr$tip.label) + seq_len(tr$Nnode)])
      nodelabels(pie = cbind(1 - ns, ns), piecol = c("white", col), cex = 0.45)
      x <- gl[gl$genus == b, ]
      txt <- sprintf("%d %s, %d %s", x$gains, plural(x$gains, "ganancia", "ganancias"), x$losses, plural(x$losses, "pérdida", "pérdidas"))
      title(main = bquote(italic(.(b)) * ":" ~ .(txt)), cex.main = cex_title)
    }
  }
  png(fig_path(paste0(name, ".png")), width = w_mm, height = h_mm, units = "mm", res = 600, bg = "white"); draw(); invisible(dev.off())
  pdf(fig_path(paste0(name, ".pdf")), width = w_mm / 25.4, height = h_mm / 25.4); draw(); invisible(dev.off())
  message("  figure: ", name, ".png")
}
try_fig("Figura 4", fig_gains_losses_tesis(d, name = "Figura4_ganancias_perdidas_tesis", w_mm = ANCHO, h_mm = 235))

# Figure 5: taxonomic-functional decoupling
try_fig("Figura 5", save_tesis(fig_decoupling_es(d), "Figura5_desacople", 125))

# Figure 6: biogeographic barriers (A taxonomic, B functional)
try_fig("Figura 6", {
  p6 <- fig_barriers_es(d)
  # wrap the partial Mantel label so it is not clipped
  i_txt <- which(vapply(p6$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))
  p6$layers[[i_txt]]$data$txt <- gsub(": r = ", ":\n   r = ", p6$layers[[i_txt]]$data$txt)
  p6 <- p6 +
    facet_wrap(~domain, scales = "free_y",
               labeller = as_labeller(c(taxonomic = "A   Taxonómica (Sørensen)", functional = "B   Funcional (Bray–Curtis)"))) +
    scale_y_continuous(labels = function(v) num_es(v, 2), expand = expansion(mult = c(0.02, 0.75))) +
    theme(strip.text = element_text(hjust = 0, face = "bold", size = BASE + 1))
  save_tesis(p6, "Figura6_barreras", 115)
})

# Supplementary figures
try_fig("Figura S1", save_tesis(fig_core_robustness_es(d), "FiguraS1_estabilidad_nucleo", 90))
try_fig("Figura S2", save_tesis(fig_nmds3_es(d),           "FiguraS2_nmds",               130))
try_fig("Figura S3", save_tesis(fig_phylosymbiosis_es(d),  "FiguraS3_filosimbiosis",      105))

if (length(failed)) stop("Figuras que fallaron: ", paste(failed, collapse = ", "))
message("Listo: figuras *_tesis.png en ", fig_path(""))
