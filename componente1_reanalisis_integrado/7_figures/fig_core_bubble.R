# Core microbiome bubble plot: one bubble per bacterial genus with cross-species consistency >= 25 %.
#   x      = consistency: % of host species (>= 2 samples) where the genus is present in >= 50 % of samples
#   size   = mean relative abundance across all samples (%)
#   colour = core tier (Universal >= 75 %, Extended >= 50 %, Accessory >= 25 %)
# Reads core_by_species.rds (4_community). Run from the repo folder:  source("7_figures/fig_core_bubble.R")
# POSTER = TRUE: large text for an A0 poster (250 x 300 mm, one poster column); FALSE: paper size (160 mm wide).
if (!exists("POSTER")) POSTER <- TRUE
source("config/config.R"); source("R/helpers.R"); source("7_figures/figure_style.R")

co  <- read_out("core_by_species.rds")
rel <- read_out("dataset_relabund.rds")
tier_levels <- c("Accessory (≥25%)", "Extended core (≥50%)", "Universal core (≥75%)")

d <- tibble(taxon = names(co$consistency), consistency = 100 * co$consistency,
            abundance = 100 * colMeans(rel)[names(co$consistency)]) %>%
  filter(consistency >= 100 * CORE_TIERS["Accessory"]) %>%
  mutate(tier = factor(ifelse(consistency >= 75, tier_levels[3], ifelse(consistency >= 50, tier_levels[2], tier_levels[1])),
                       levels = tier_levels),
         label = gsub("_", " ", sub("_sp\\(gbxid[0-9]+\\)$", " sp.", taxon)),
         label = ifelse(duplicated(label) | duplicated(label, fromLast = TRUE), gsub("_", " ", taxon), label)) %>%
  arrange(desc(consistency)) %>% mutate(label = factor(label, levels = unique(label)))
# Text, bubble and line sizes for each output
S <- if (POSTER) {
  list(base = 20, note = 5, max_bubble = 14, key = 9, line = 0.7, w = 250, h = 250, dpi = 300, name = "Fig_core_bubble_poster")
} else {
  list(base = 10, note = 2, max_bubble = 9, key = 5, line = 0.4, w = 160, h = 40 + 6 * nrow(d), dpi = 600, name = "Fig_core_bubble")
}
write.csv(d, fig_path(paste0(S$name, ".csv")), row.names = FALSE)

p <- ggplot(d, aes(consistency, label)) +
  geom_vline(xintercept = c(50, 75), linetype = "dashed", linewidth = S$line, colour = "#7F7F7F") +
  { if (POSTER)   # vertical labels along the dashed lines (fit at poster text size)
      annotate("text", x = c(48.5, 73.5), y = Inf, angle = 90, hjust = 1.05, vjust = 0, size = S$note, fontface = "italic",
               colour = "#7F7F7F", label = c("Extended core (50%)", "Universal core (75%)"))
    else
      annotate("text", x = c(50.8, 75.8), y = Inf, hjust = 0, vjust = 1.2, size = S$note, fontface = "italic",
               colour = "#7F7F7F", lineheight = 0.95, label = c("Extended core\nthreshold (50%)", "Universal core\nthreshold (75%)")) } +
  geom_point(aes(size = abundance, colour = tier), alpha = 0.85) +
  scale_colour_manual(values = setNames(unname(pal_tier_block[c("Accessory", "Extended", "Universal")]), tier_levels),
                      name = "Core tier", drop = FALSE) +
  scale_size_area(max_size = S$max_bubble, breaks = c(2, 5, 10, 15), name = "Mean relative\nabundance (%)") +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), expand = expansion(add = c(1, 8))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.4))) +
  labs(x = "Cross-species consistency (%)", y = NULL) +
  guides(size = guide_legend(order = 1, override.aes = list(colour = "#1A1A1A")),
         colour = guide_legend(order = 2, override.aes = list(size = S$key * 0.6))) +
  theme_classic(base_size = S$base, base_family = FONT) +
  theme(axis.text.y = element_text(face = "italic", colour = "#1A1A1A"),
        axis.text.x = element_text(colour = "#1A1A1A"),
        legend.title = element_text(size = rel(0.85)), legend.text = element_text(size = rel(0.75)), legend.key.height = unit(S$key, "mm"), legend.box.just = "left", axis.line = element_line(linewidth = S$line),
        axis.ticks = element_line(linewidth = S$line))

ggsave(fig_path(paste0(S$name, ".png")), p, width = S$w, height = S$h, units = "mm", dpi = S$dpi, bg = "white")
message("  figure: ", S$name, ".png")
# The RStudio Plots pane does not show the real size (text looks huge and gets cut); open the saved PNG instead.
if (interactive()) browseURL(fig_path(paste0(S$name, ".png")))
