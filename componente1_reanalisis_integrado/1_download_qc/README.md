# 1 · Download and denoising (WSL, QIIME 2 2025.10)

Already run; the outputs (`qiime2/<study>/table.qza`, `rep_seqs.qza`) are used as they are.

| Script | Does |
|---|---|
| `00_prepare_accessions.sh`, `00_fetch_accessions_entrez.sh` | Run accession lists per study |
| `01_setup_and_download.sh` | Downloads the reads with q2-fondue |
| `02_quality_check.sh` | Quality plots; truncation lengths are chosen from them |
| `03_cutadapt.sh` | Removes primers (skipped for S7, S8, S10_KWONG_WK: deposited reads were primer-free, D10) |
| `04_dada2.sh` | DADA2 denoising with the per-study settings in `config/config.sh` |

`denoising_stats_all_studies.tsv`: DADA2 read counts per sample. `metadata_examples/`: the expected metadata format.
