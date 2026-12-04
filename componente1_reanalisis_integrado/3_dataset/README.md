# 3 · Dataset

| Script | Does | Main outputs |
|---|---|---|
| `01_build_coordinates.R` | Reads `coordinates/S*_Metadata.xlsx` (lat_lon typed from each paper) → `coordinates/coords_manual_overrides.csv`. Only when an Excel changes | coordinates CSV |
| `02_build_dataset.R` | Joins genus tables + metadata, applies QC (D1) and the coordinate rule (D3) | `dataset_*.rds`, `coordinates_used.csv`, `qc_*.csv` |

QC (D1): ≥ 1000 reads assigned to a bacterial genus, S7_81 removed (*Brucella*). 524 → 509 samples.
Host genus, species, continent and realm come from the curated table `meta_df_511_with_realm_FINAL.rds`.

Coordinates (D3), one point per study except S11:

| Study | Point | Source | Geographic analyses |
|---|---|---|---|
| SRA studies | sample `lat_lon` | SRA | yes |
| S4 Kenya | icipe meliponary, Nairobi | paper (only African study) | yes |
| S9 Brazil | Rio Claro, 22°23′49″S 47°32′37″W | paper | yes |
| S11 Thailand | Wat Umong (ST01–03) and Chiang Mai University (ST04–06), 2.2 km apart | paper Table S1 (`coordinates/S11_paper_TableS1_*.pdf`); ST*n* = TP*n* assumed | yes |
| S5 China | centre of the Xishuangbanna range (~167 × 198 km) | paper | **no** |
| Australia (11, S10_KWONG_A) | none | — | **no** |
