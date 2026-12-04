# PERMANOVA R² bars: how much of the taxonomic vs functional variation is explained by each factor.
# Reads r2_function_vs_taxonomy.csv (6_function/04). Run from the repo folder:  source("7_figures/fig_r2_bars.R")
#   DARK = TRUE  -> white text on a transparent background (for the dark poster)
#   DARK = FALSE -> black text on white
source("config/config.R"); source("R/helpers.R"); source("7_figures/figure_style.R")
if (!exists("DARK")) DARK <- TRUE

# --- Sizes and colours (change here)
W <- 175; H <- 108                 # mm (the box in the poster mock-up)
BASE <- 15                         # text size (raise W and H if you raise this)
COLS <- c("Taxonomic (Sørensen)" = "#E58FB0", "Functional (Bray–Curtis)" = "#9AA7B8")
FACTORS <- c(Host_genus = "Host genus", continent = "Continent")   # add biogeographic_realm = "Biogeographic realm" if wanted

x <- read.csv(out_path("r2_function_vs_taxonomy.csv"), stringsAsFactors = FALSE, check.names = FALSE)
d <- x %>% filter(factor %in% names(FACTORS), domain %in% c("Taxonomic (Sorensen)", "Functional (Bray-Curtis)")) %>%
  mutate(factor = factor(FACTORS[factor], levels = FACTORS),
         domain = factor(ifelse(domain == "Taxonomic (Sorensen)", names(COLS)[1], names(COLS)[2]), levels = names(COLS)),
         label = sprintf("%.2f", R2))
print(d[, c("factor", "domain", "R2", "P")], row.names = FALSE)
write.csv(d, fig_path("Fig_r2_bars.csv"), row.names = FALSE)

ink <- if (DARK) "#F2F2F2" else "#1A1A1A"
p <- ggplot(d, aes(factor, R2, fill = domain)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = label), position = position_dodge(width = 0.75), vjust = -0.4, size = BASE / 3.2, colour = ink) +
  scale_fill_manual(values = COLS, name = NULL) +
  scale_y_continuous(limits = c(0, max(d$R2) * 1.18), expand = c(0, 0)) +
  labs(x = NULL, y = "Variance explained (R²)") +
  theme_classic(base_size = BASE, base_family = FONT) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink), axis.line = element_line(colour = ink),
        axis.ticks = element_line(colour = ink), legend.position = "top", legend.justification = "left",
        plot.background = element_rect(fill = if (DARK) "transparent" else "white", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA))

name <- if (DARK) "Fig_r2_bars_poster_dark" else "Fig_r2_bars"
ggsave(fig_path(paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 300, bg = if (DARK) "transparent" else "white")
message("  figure: ", name, ".png")
if (interactive()) browseURL(fig_path(paste0(name, ".png")))
