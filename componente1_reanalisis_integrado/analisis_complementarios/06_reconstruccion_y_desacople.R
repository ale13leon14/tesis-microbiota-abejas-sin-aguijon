# 1. Parsimony gains and losses with tied nodes counted as absent and as present (a range is reported if they differ).
# 2. Root state by maximum likelihood (equal-rates Mk, ape::ace) to compare with parsimony.
# 3. Mantel test (permutes samples, not pairs) between taxonomic and functional dissimilarity.
# Run from componente1_reanalisis_integrado: source("analisis_complementarios/06_reconstruccion_y_desacople.R")

source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages({ library(vegan); library(ape); library(dplyr) })
step_title("Revisión: reconstrucción ancestral y desacople")
dir.create(out_path("revision_jurado"), showWarnings = FALSE)
pres <- read.csv(out_path("presence_by_host_genus.csv"), check.names = FALSE); rownames(pres) <- pres$host_genus
tree <- read_out("host_tree_grafen.rds")

# --- 1. Ties as absent or present
mpr_con_empates <- function(trait, tree, empate) {
  tr <- keep.tip(tree, names(trait))
  dat <- phangorn::phyDat(matrix(as.character(trait[tr$tip.label]), ncol = 1, dimnames = list(tr$tip.label, NULL)),
                          type = "USER", levels = c("0", "1"))
  anc <- phangorn::ancestral.pars(tr, dat, type = "MPR")
  n <- length(tr$tip.label) + tr$Nnode
  p <- t(sapply(seq_len(n), function(j) anc[[j]][1, ]))
  st <- ifelse(p[, 2] > p[, 1], "1", ifelse(p[, 1] > p[, 2], "0", empate))
  pe <- st[tr$edge[, 1]]; ch <- st[tr$edge[, 2]]
  rp <- p[length(tr$tip.label) + 1, ]
  c(raiz = if (rp[2] > rp[1]) "presente" else if (rp[1] > rp[2]) "ausente" else "empate",
    ganancias = sum(pe == "0" & ch == "1"), perdidas = sum(pe == "1" & ch == "0"), nodos_empatados = sum(p[, 1] == p[, 2]))
}
t1 <- bind_rows(lapply(GAINS_LOSSES_GENERA, function(b) {
  x <- setNames(pres[[b]], rownames(pres))
  a <- mpr_con_empates(x, tree, "0"); pz <- mpr_con_empates(x, tree, "1")
  data.frame(genero = b, presente_en = sum(x), raiz = a[["raiz"]], nodos_empatados = as.integer(a[["nodos_empatados"]]),
             ganancias_empate_ausente = as.integer(a[["ganancias"]]), perdidas_empate_ausente = as.integer(a[["perdidas"]]),
             ganancias_empate_presente = as.integer(pz[["ganancias"]]), perdidas_empate_presente = as.integer(pz[["perdidas"]]))
}))
cat("\n1. Ganancias y pérdidas (parsimonia MPR, 19 géneros hospederos) según cómo se cuentan los nodos empatados\n")
print(t1, row.names = FALSE); write_out(t1, "revision_jurado/ganancias_perdidas_empates.csv")

# --- 2. Maximum likelihood at the root
t2 <- bind_rows(lapply(GAINS_LOSSES_GENERA, function(b) {
  x <- setNames(pres[[b]], rownames(pres)); tr <- keep.tip(tree, names(x))
  if (length(unique(x)) == 1) return(data.frame(genero = b, prob_presente_raiz = as.numeric(x[1]), tasa = NA))
  f <- ace(factor(x[tr$tip.label], levels = c(0, 1)), tr, type = "discrete", model = "ER")
  data.frame(genero = b, prob_presente_raiz = round(f$lik.anc[1, "1"], 3), tasa = signif(f$rates, 3))
}))
t2$parsimonia_raiz <- t1$raiz[match(t2$genero, t1$genero)]
cat("\n2. Probabilidad de presencia en la raíz de los Meliponini (máxima verosimilitud, Mk de tasas iguales)\n")
print(t2, row.names = FALSE); write_out(t2, "revision_jurado/raiz_maxima_verosimilitud.csv")

# --- 3. Mantel: taxonomic vs functional dissimilarity
dt <- read_out("dist_sorensen.rds"); df <- read_out("dist_function.rds")
ids <- intersect(labels(dt), labels(df)); dt <- align_dist(dt, ids); df <- align_dist(df, ids)
set.seed(SEED); m <- mantel(dt, df, method = "spearman", permutations = N_PERM)
t3 <- data.frame(muestras = length(ids), pares = length(dt), rho = round(m$statistic, 3), P_mantel = m$signif, permutaciones = N_PERM)
cat("\n3. Desacople taxonomía-función: Mantel de Spearman (Sørensen taxonómico frente a Bray-Curtis funcional)\n")
print(t3, row.names = FALSE); write_out(t3, "revision_jurado/desacople_mantel.csv")
