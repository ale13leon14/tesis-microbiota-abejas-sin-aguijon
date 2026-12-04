# Gains and losses of bacterial genera on the host phylogeny (maximum parsimony, MPR).
# A genus is present in a host genus if >= 50 % of its samples have relative abundance > 0.1 %.
# MPR ties count as absent.
source("config/config.R"); source("R/helpers.R")
step_title("5.2  Gains and losses (parsimony)")
dat <- load_dataset(); meta <- dat$meta; rel <- dat$rel
tree <- read_out("host_tree_grafen.rds")
sets <- list(all = sort(unique(meta$Host_genus)), min_n2 = host_genera_min_n(meta))

presence <- function(genera) {
  m <- sapply(GAINS_LOSSES_GENERA, function(b) sapply(genera, function(g) {
    if (!b %in% colnames(rel)) return(0L)
    as.integer(mean(rel[meta$Host_genus == g, b] > ABUNDANCE_DETECTION) >= 0.5 - 1e-12)
  }))
  rownames(m) <- genera; m
}
pres <- lapply(sets, presence)
write_out(data.frame(host_genus = rownames(pres$min_n2), pres$min_n2, check.names = FALSE), "presence_by_host_genus.csv")

gl <- do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(GAINS_LOSSES_GENERA, function(b) {
  r <- mpr_gains_losses(pres[[s]][, b], tree)
  data.frame(set = s, genus = b, n_host_genera = nrow(pres[[s]]), n_present = sum(pres[[s]][, b]),
             root = r$root, gains = r$gains, losses = r$losses, tied_nodes = r$ties)
}))))
print(gl, row.names = FALSE); write_out(gl, "gains_losses.csv")
for (b in GAINS_LOSSES_GENERA) {
  x <- gl[gl$set == "min_n2" & gl$genus == b, ]
  record_number("Gains and losses", paste0(b, " gains"), x$gains, "5_evolution/02")
  record_number("Gains and losses", paste0(b, " losses"), x$losses, "5_evolution/02")
}
d <- merge(gl[gl$set == "all", ], gl[gl$set == "min_n2", ], by = "genus")
changed <- d$genus[d$gains.x != d$gains.y | d$losses.x != d$losses.y | d$root.x != d$root.y]
cat(if (length(changed)) paste("Excluding Oxytrigona changes:", paste(changed, collapse = ", ")) else "Excluding Oxytrigona changes nothing.", "\n")
