# 2 · Taxonomy and genus tables (WSL, QIIME 2)

Already run. Output: `results/<study>_genus_table_merged.tsv`, the input of step 3.

| Script | Does |
|---|---|
| `00_build_silva138_classifier.sh` | SILVA 138.1 full-length classifier (rebuilt from provenance; not needed again) |
| `05_taxonomy.sh` | SILVA classification |
| `05b_taxonomy_beexact.sh` | BEExact classification (bee-gut database) |
| `05d_merge_taxonomy.sh` | BEExact if confidence ≥ 0.80, otherwise SILVA |
| `05e_regenerate_genus_tables.sh` | Keeps Bacteria (no mitochondria, chloroplast, unassigned) and collapses to genus |
