# 6 · Function

| Script | Runs in | Does |
|---|---|---|
| `01_export_tax4fun2_inputs.sh` | WSL | Bacterial ASVs of the QC samples, per study (D6) |
| `02_run_tax4fun2.R` | WSL | Tax4Fun2 1.1.5: Ref99NR, identity ≥ 0.97, copy-number and pathway normalization |
| `03_pathway_matrix.R` | R | Joins studies, removes 23 KEGG level-2 categories (D7), keeps samples with pathways (D2) |
| `04_function_vs_taxonomy.R` | R | PERMANOVA R² taxonomic vs functional, Spearman decoupling, sample-level Mantel, bootstrap (D9) |
| `05_biogeographic_barriers.R` | R | Partial Mantel: realm barrier vs geographic distance, taxonomic and functional (D4) |

Sample-level host distance = cophenetic distance on the Grafen tree; geographic distance = Haversine (km).
The barrier and Mantel tests use samples with function and usable coordinates; the Australian realm has no
coordinates, so it is not in the distance-controlled barrier test.
