# Figure 3: ancestral state reconstruction of core and accessory genera.
# Tied nodes are drawn as split circles; titles give the range of gains and losses
# (ties counted as absent or present), as in Supplementary Table 8. 155 mm wide.
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/08_figura3_reconstruccion.R")

source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(ape); library(phangorn) })
pres <- read.csv(out_path("presence_by_host_genus.csv"), check.names = FALSE); rownames(pres) <- pres$host_genus
tree <- read_out("host_tree_grafen.rds")

mpr <- function(trait, tree) {
  tr <- keep.tip(tree, names(trait))
  dat <- phyDat(matrix(as.character(trait[tr$tip.label]), ncol = 1, dimnames = list(tr$tip.label, NULL)), type = "USER", levels = c("0", "1"))
  anc <- ancestral.pars(tr, dat, type = "MPR")
  n <- length(tr$tip.label) + tr$Nnode
  p <- t(sapply(seq_len(n), function(j) anc[[j]][1, ])); p <- p / rowSums(p)
  cuenta <- function(empate) {
    st <- ifelse(p[, 2] > p[, 1], 1, ifelse(p[, 1] > p[, 2], 0, empate))
    pe <- st[tr$edge[, 1]]; ch <- st[tr$edge[, 2]]
    c(g = sum(pe == 0 & ch == 1), l = sum(pe == 1 & ch == 0))
  }
  list(tree = tr, p = p, a = cuenta(0), b = cuenta(1))
}
rango <- function(x, y, s, pl) {
  lo <- min(x, y); hi <- max(x, y)
  if (lo == hi) paste(lo, if (lo == 1) s else pl) else paste0(lo, "-", hi, " ", pl)
}

dibujar <- function(cex_tip = 0.72, cex_title = 1.0) {
  par(mfrow = c(4, 2), mar = c(0.5, 0.5, 2.4, 0.5), family = "")
  for (b in GAINS_LOSSES_GENERA) {
    x <- setNames(pres[[b]], rownames(pres)); r <- mpr(x, tree); tr <- r$tree
    col <- if (!is.na(PAL_BY_GENUS[b])) PAL_BY_GENUS[[b]] else "#0B6E58"
    plot(tr, cex = cex_tip, font = 3, label.offset = 0.03, no.margin = FALSE)
    tiplabels(pie = cbind(1 - x[tr$tip.label], x[tr$tip.label]), piecol = c("white", col), cex = 0.32)
    nodos <- r$p[length(tr$tip.label) + seq_len(tr$Nnode), , drop = FALSE]
    nodelabels(pie = nodos, piecol = c("white", col), cex = 0.45)
    txt <- paste0(rango(r$a["g"], r$b["g"], "ganancia", "ganancias"), ", ", rango(r$a["l"], r$b["l"], "pérdida", "pérdidas"))
    title(main = bquote(italic(.(b)) * ":" ~ .(txt)), cex.main = cex_title)
  }
}
nombre <- "Figura3_reconstruccion_tesis"
png(fig_path(paste0(nombre, ".png")), width = 155, height = 235, units = "mm", res = 600, bg = "white"); dibujar(); invisible(dev.off())
pdf(fig_path(paste0(nombre, ".pdf")), width = 155 / 25.4, height = 235 / 25.4); dibujar(); invisible(dev.off())
message("Figura guardada: ", fig_path(paste0(nombre, ".png")))
