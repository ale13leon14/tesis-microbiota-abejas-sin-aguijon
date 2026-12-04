#!/bin/bash
# Tax4Fun2 inputs per study (D6): bacterial ASVs only (same filter as the genus tables:
# Bacteria, no mitochondria/chloroplast/unassigned) and only the samples that passed QC.
# Needs qc_kept_samples.tsv from 3_dataset/02_build_dataset.R.
# Output: tax4fun2_bacterial/input/<S>/<S>_OTU.fasta and <S>_OTU_table.csv (tab-separated)
# Run in WSL inside the QIIME 2 environment:  bash 6_function/01_export_tax4fun2_inputs.sh
set -euo pipefail
source "$(dirname "$0")/../config/config.sh"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate "$CONDA_ENV"

KEEP=${RERUN_DIR:-$PROJECT_DIR/results/rerun_2026}/qc_kept_samples.tsv
[ -f "$KEEP" ] || { echo "Missing $KEEP: run 3_dataset/02_build_dataset.R first."; exit 1; }
OUT_ROOT=$PROJECT_DIR/tax4fun2_bacterial/input

for S in "${STUDIES[@]}"; do
  Q=$PROJECT_DIR/qiime2/$S
  TAX=$Q/taxonomy_merged/taxonomy_merged.qza
  for f in "$Q/table.qza" "$Q/rep_seqs.qza" "$TAX"; do [ -f "$f" ] || { echo "x $S: missing $f"; continue 2; }; done
  OUT=$OUT_ROOT/$S; mkdir -p "$OUT"; TMP=$(mktemp -d)

  qiime taxa filter-table --i-table "$Q/table.qza" --i-taxonomy "$TAX" \
    --p-include Bacteria --p-exclude mitochondria,chloroplast,Unassigned --o-filtered-table "$TMP/bact.qza" --quiet
  qiime feature-table filter-samples --i-table "$TMP/bact.qza" --m-metadata-file "$KEEP" \
    --o-filtered-table "$TMP/bact_qc.qza" --quiet
  qiime feature-table filter-features --i-table "$TMP/bact_qc.qza" --p-min-frequency 1 \
    --o-filtered-table "$TMP/table.qza" --quiet
  qiime feature-table filter-seqs --i-data "$Q/rep_seqs.qza" --i-table "$TMP/table.qza" \
    --o-filtered-data "$TMP/seqs.qza" --quiet

  qiime tools export --input-path "$TMP/table.qza" --output-path "$TMP/table"
  qiime tools export --input-path "$TMP/seqs.qza" --output-path "$TMP/seqs"
  biom convert -i "$TMP/table/feature-table.biom" -o "$TMP/table.tsv" --to-tsv
  tail -n +2 "$TMP/table.tsv" | sed '1s/^#OTU ID/OTU.ID/' > "$OUT/${S}_OTU_table.csv"
  cp "$TMP/seqs/dna-sequences.fasta" "$OUT/${S}_OTU.fasta"
  rm -rf "$TMP"

  N_SAMPLES=$(head -1 "$OUT/${S}_OTU_table.csv" | awk -F'\t' '{print NF-1}')
  N_ASV=$(grep -c "^>" "$OUT/${S}_OTU.fasta")
  if diff -q <(grep "^>" "$OUT/${S}_OTU.fasta" | sed 's/^>//' | sort) \
             <(tail -n +2 "$OUT/${S}_OTU_table.csv" | cut -f1 | sort) > /dev/null; then
    echo "ok $S: $N_SAMPLES samples, $N_ASV bacterial ASVs"
  else
    echo "x $S: ASV IDs in FASTA and table do not match"
  fi
done
