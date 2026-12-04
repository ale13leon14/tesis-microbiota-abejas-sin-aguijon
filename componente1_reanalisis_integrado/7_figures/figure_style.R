# Shared figure style (same palette as the thesis figures). Uses the Inter font when showtext is
# installed and Google Fonts is reachable; otherwise the default sans font.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(tibble) })

FONT <- tryCatch({
  sysfonts::font_add_google("Inter", "fig_font"); showtext::showtext_auto(); showtext::showtext_opts(dpi = 300); "fig_font"
}, error = function(e) "sans")

col_tax  <- "#0B6E58"
col_func <- "#A65D8F"
pal_sequential <- c("#EAF7F2", "#ADE5D3", "#6FCBAE", "#3FAC8A", "#0B6E58", "#085041")
pal_groups <- c("#0B6E58", "#3FAC8A", "#6B7FA3", "#B08968", "#A65D8F", "#5A91C9",
                "#BCB876", "#CF8D92", "#6FCBAE", "#8878B0", "#D9A66B", "#4F8FA8")
pal_continent <- c("#0B6E58", "#6B7FA3", "#B08968", "#A65D8F", "#5A91C9", "#BCB876", "#CF8D92")
pal_tier <- c("Universal core" = "#085041", "Extended core" = "#1D9E75", "Below threshold" = "#DADADA")
pal_tier_block <- c(Universal = "#085041", Extended = "#1D9E75", Accessory = "#9FE1CB")
pal_bacteria <- c(Lactobacillus = "#085041", Bifidobacterium = "#0B6E58", Bombella = "#1D9E75",
                  Bombilactobacillus = "#3FB58F", Acetilactobacillus = "#6FCBAE", Snodgrassella = "#6B7FA3",
                  Commensalibacter = "#B08968", "Acetobacteraceae sp." = "#8C8C8C", Gilliamella = "#A65D8F",
                  Apibacter = "#C9A66B", "Lactobacillaceae sp." = "#9C9C9C", Neokomagataea = "#D4B483",
                  Fructobacillus = "#CF8D92", Other = "#E0E0E0")

theme_paper <- function(base_size = 9) {
  theme_minimal(base_size = base_size, base_family = FONT) +
    theme(plot.title = element_blank(), plot.subtitle = element_blank(),
          plot.tag = element_text(face = "bold", size = 12),
          plot.caption = element_text(hjust = 0, size = rel(0.8), colour = "#4A4A4A"),
          axis.title = element_text(colour = "#4A4A4A", size = rel(0.9)),
          axis.text = element_text(colour = "#4A4A4A", size = rel(0.8)),
          panel.grid.major = element_line(colour = "#E5E5E5", linewidth = 0.3), panel.grid.minor = element_blank(),
          legend.title = element_text(face = "bold", size = rel(0.85)), legend.text = element_text(size = rel(0.8)),
          legend.key.size = unit(0.4, "cm"), strip.text = element_text(face = "bold", colour = "#1A1A1A"),
          strip.background = element_blank(),
          plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA))
}

taxon_colours <- function(taxa) {
  pal <- pal_bacteria[taxa]; miss <- is.na(pal)
  pal[miss] <- rep_len(c("#5A91C9", "#BCB876", "#8878B0", "#4F8FA8", "#D9A66B", "#A0B4A8", "#C4A3B8"), sum(miss))
  setNames(unname(pal), taxa)
}
