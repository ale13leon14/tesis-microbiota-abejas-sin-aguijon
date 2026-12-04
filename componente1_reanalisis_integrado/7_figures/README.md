# 7 · Figures and tables

`make_figures.R` draws everything from the outputs of steps 4–6 (no statistic is recomputed here).
Output: `results/rerun_2026/figures/` — 600 dpi PNG, 180 mm wide, plus a CSV with what each figure shows.

| File | Content |
|---|---|
| Fig1_composition | Mean relative abundance of the top 11 taxa by host genus and continent |
| Fig2_pcoa | PCoA of Bray–Curtis, coloured by host genus and continent, PERMANOVA R² |
| Fig3_core_heatmap | Prevalence of core and accessory genera within host genera |
| Fig4_gains_losses_parsimony | MPR gains and losses on the host tree (8 genera) |
| Fig5_barriers | Same vs different realm dissimilarity, with partial Mantel results |
| Fig6_decoupling | Taxonomic vs functional dissimilarity for all sample pairs |
| FigS_* | NMDS, core robustness, phylosymbiosis, bootstrap, ancestral states |
| Tables.docx | Table 1 (K and λ), Table 2 (R² taxonomic vs functional) |

`figure_style.R` holds the palette and theme (Inter font when available).

## Spanish thesis figures

`make_figures_es.R` (functions in `figure_functions_es.R`) draws the same figures in Spanish with larger text,
numbered as in the thesis Results, and saves them as `*_es.png` next to the English ones (nothing is overwritten).
Text size: `BASE` (theme) and `TXT` (labels inside the plots) at the top of `figure_functions_es.R`.
Differences from the English versions: decimal comma; Figure 3 without grid lines and with dark text on the
accessory block; Figure 6 uses the 465 samples of the partial Mantel; Figure S2 is the 3-dimension NMDS
(axes 1–2 and 1–3) and prints its stress.
