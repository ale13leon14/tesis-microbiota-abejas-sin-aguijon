# Stingless bee gut microbiome — 16S meta-analysis pipeline

Code for the meta-analysis of 10 public 16S rRNA BioProjects of stingless bees (Meliponini),
11 study labels, 20 host genera. Manuscript in preparation for *Insects* (MDPI).
Authors: Alejandra León-Donato and Roberto Alcántara (Lab. Biomoléculas, UPC).

**To run it, read [RUN_GUIDE.md](RUN_GUIDE.md).**

## Folders

| Folder | What it does | Runs in |
|---|---|---|
| `config/` | `config.sh` (bash settings, primers, truncation per study) and `config.R` (every R decision) | — |
| `R/` | Shared R functions and the SRR → sample ID map | — |
| `1_download_qc/` | SRA download, quality plots, primer removal (Cutadapt), DADA2 | WSL, QIIME 2 |
| `2_taxonomy/` | SILVA 138.1 + BEExact classification, merge, genus tables | WSL, QIIME 2 |
| `3_dataset/` | Sample QC, metadata and coordinates → final dataset | R |
| `4_community/` | PERMANOVA, ordination, alpha diversity, core microbiome | R |
| `5_evolution/` | Phylosymbiosis (genus level), phylogenetic signal, gains/losses | R |
| `6_function/` | Tax4Fun2 (WSL) and function-vs-taxonomy analyses, bootstrap, barriers | WSL + R |
| `7_figures/` | Figures 1–6, supplementary figures, Tables 1–2 | R |
| `docs/` | Methods parameters | — |

`run_all.R` runs every R step in order. All R outputs go to `results/rerun_2026/`;
`final_numbers.tsv` there lists every number for the manuscript with the script that produced it
and the value in the current draft.

## Decisions (D1–D12)

| # | Decision | Setting |
|---|---|---|
| D1 | Sample QC | ≥ 1000 reads assigned to a bacterial genus; S7_81 removed (100% *Brucella*). **n = 509** |
| D2 | Samples in functional analyses | QC samples with predicted pathways. In the 2026 run all have them (S10_KWONG_WK_1 was empty in the original run). **n = 509** |
| D3 | Coordinates | SRA or paper coordinates only. S4 kept (only African study; icipe meliponary). S5 (prefecture centre) and Australia (no coordinates) left out of geographic analyses only. **n = 465** |
| D4 | Biogeographic barriers | Partial Mantel, matrices aligned by sample name, realms by country, 9999 permutations |
| D5 | Ordination | PCoA (Bray–Curtis) in Fig. 2; NMDS in the supplement |
| D6 | Tax4Fun2 input | Bacterial ASVs of the QC samples only |
| D7 | Pathways | KEGG pathways minus 23 eukaryote/human level-2 categories (204 in the original run) |
| D8 | Species count | Report all host species and those with ≥ 2 samples (the core set); both are in `final_numbers.tsv` |
| D9 | Bootstrap | 999 subsamples, ≤ 15 samples per host genus, 99 permutations each; taxonomy and function on the same subsamples |
| D10 | Primer removal | Cutadapt in 8 of 11 studies; S7, S8 and S10_KWONG_WK deposited reads were already primer-free |
| D11 | Code | One master script and one configuration |
| D12 | Randomness | `set.seed(123)` before every random test; 9999 permutations; NMDS `trymax = 100` |

## Key parameters

| Step | Parameter |
|---|---|
| Denoising | DADA2 (QIIME 2 2025.10), truncation lengths per study in `config/config.sh` |
| Taxonomy | SILVA 138.1 full-length Naive Bayes + BEExact; BEExact used when confidence ≥ 0.80 |
| Presence | relative abundance > 0.1 % |
| Core | genus present in a host species if in ≥ 50 % of its samples; Universal ≥ 75 %, Extended ≥ 50 %, Accessory ≥ 25 % of host species |
| Genus-level analyses | host genera with ≥ 2 samples (Oxytrigona, n = 1, left out; results with all 20 genera are also saved) |
| Distances | Bray–Curtis (relative abundance), Sørensen (presence > 0.1 %), Haversine km; host tree with Grafen branch lengths |
| Function | Tax4Fun2 1.1.5, Ref99NR, identity ≥ 0.97, copy-number and pathway normalization |

Everything set in R lives in `config/config.R`; change it there, not in the scripts.
