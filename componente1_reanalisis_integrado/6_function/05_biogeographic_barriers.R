# D4: do biogeographic barriers (samples in different realms) explain taxonomic and functional
# dissimilarity beyond geographic distance? Partial Mantel on matrices aligned by sample name.
source("config/config.R"); source("R/helpers.R")
suppressPackageStartupMessages(library(dplyr))
step_title("6.5  Biogeographic barriers")
meta <- read_out("dataset_meta.rds")
fun <- read_out("dist_function.rds")
ids <- labels(fun)[meta[labels(fun), "use_in_geography"]]
m <- meta[ids, ]
if (anyNA(m[[REALM_COLUMN]])) stop("Samples without ", REALM_COLUMN)
print(table(realm = m[[REALM_COLUMN]]))
realm <- setNames(m[[REALM_COLUMN]], ids)
barrier <- as.dist(1 * outer(realm, realm, "!="))
geo <- haversine_km(m)
resp <- list(taxonomic = align_dist(read_out("dist_sorensen.rds"), ids), functional = align_dist(fun, ids))
stopifnot(identical(labels(geo), ids), identical(labels(resp$taxonomic), ids))

res <- bind_rows(lapply(names(resp), function(d) {
  set.seed(SEED); a <- mantel.partial(barrier, resp[[d]], geo, permutations = N_PERM)
  set.seed(SEED); b <- mantel.partial(geo, resp[[d]], barrier, permutations = N_PERM)
  data.frame(domain = d, test = c("barrier | distance", "distance | barrier"), r = c(a$statistic, b$statistic),
             P = c(a$signif, b$signif), n_samples = length(ids), realms = paste(sort(unique(realm)), collapse = ", "))
}))
print(res, digits = 3, row.names = FALSE); write_out(res, "barrier_mantel.csv")
k <- function(d, t) res$r[res$domain == d & res$test == t]
record_number("Barriers", "taxonomic: barrier | distance r", k("taxonomic", "barrier | distance"), "6_function/05", ms("barrier_tax"))
record_number("Barriers", "taxonomic: distance | barrier r", k("taxonomic", "distance | barrier"), "6_function/05", ms("distance_tax"))
record_number("Barriers", "functional: barrier | distance r", k("functional", "barrier | distance"), "6_function/05", ms("barrier_func"))
record_number("Barriers", "functional: distance | barrier r", k("functional", "distance | barrier"), "6_function/05", ms("distance_func"))
record_number("Barriers", "samples in barrier test", length(ids), "6_function/05")
