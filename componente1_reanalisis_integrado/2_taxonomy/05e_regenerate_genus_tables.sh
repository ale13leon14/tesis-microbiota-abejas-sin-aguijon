#!/bin/bash
# Step 5e: rebuild the genus tables with the merged taxonomy (taxonomy_merged.qza from 05d)
# instead of the SILVA-only taxonomy.qza: remove non-bacterial ASVs again and collapse to genus.
# Usage: nohup bash 2_taxonomy/05e_regenerate_genus_tables.sh &

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV

LOG=$PROJECT_DIR/logs/regenerate_genus_tables.log

regenerate_study() {
    local study=$1
    local outdir=$PROJECT_DIR/qiime2/$study
    local tax_merged=$outdir/taxonomy_merged/taxonomy_merged.qza

    if [ ! -f "$tax_merged" ]; then
        echo "[$(date +%H:%M:%S)] $study — taxonomy_merged.qza not found, skipping." | tee -a $LOG
        return 0
    fi

    # --- Remove non-bacterial ASVs (merged taxonomy)
    if [ ! -f "$outdir/table_bacteria_merged.qza" ]; then
        echo "[$(date +%H:%M:%S)] Filtering non-bacterial ASVs for $study (merged tax)..." | tee -a $LOG
        qiime taxa filter-table \
            --i-table $outdir/table.qza \
            --i-taxonomy $tax_merged \
            --p-include Bacteria \
            --p-exclude mitochondria,chloroplast,Unassigned \
            --o-filtered-table $outdir/table_bacteria_merged.qza \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study filtering done." | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study filtered table (merged) already exists — skipping." | tee -a $LOG
    fi

    # --- Collapse to genus (merged taxonomy)
    if [ ! -f "$outdir/table_genus_merged.qza" ]; then
        echo "[$(date +%H:%M:%S)] Collapsing $study to genus level (merged tax)..." | tee -a $LOG
        qiime taxa collapse \
            --i-table $outdir/table_bacteria_merged.qza \
            --i-taxonomy $tax_merged \
            --p-level 6 \
            --o-collapsed-table $outdir/table_genus_merged.qza \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study genus collapse (merged) done." | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study genus table (merged) already exists — skipping." | tee -a $LOG
    fi

    # --- Export genus table as TSV
    if [ ! -f "$outdir/genus_table_merged.tsv" ]; then
        echo "[$(date +%H:%M:%S)] Exporting $study genus table (merged)..." | tee -a $LOG
        mkdir -p $outdir/genus_exported_merged
        qiime tools export \
            --input-path $outdir/table_genus_merged.qza \
            --output-path $outdir/genus_exported_merged \
            2>&1 | tee -a $LOG

        biom convert \
            -i $outdir/genus_exported_merged/feature-table.biom \
            -o $outdir/genus_table_merged.tsv \
            --to-tsv \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study genus TSV (merged) exported." | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study genus TSV (merged) already exists — skipping." | tee -a $LOG
    fi

    echo "[$(date +%H:%M:%S)] $study — all merged taxonomy steps complete." | tee -a $LOG
}

echo "[$(date +%H:%M:%S)] Starting genus table regeneration with merged taxonomy..." | tee -a $LOG

for study in "${STUDIES[@]}"; do
    regenerate_study $study
done

# --- Copy the merged genus tables to the results folder
echo "[$(date +%H:%M:%S)] Copying merged genus tables to results folder..." | tee -a $LOG
mkdir -p $PROJECT_DIR/results

for study in "${STUDIES[@]}"; do
    if [ -f "$PROJECT_DIR/qiime2/$study/genus_table_merged.tsv" ]; then
        cp $PROJECT_DIR/qiime2/$study/genus_table_merged.tsv \
           $PROJECT_DIR/results/${study}_genus_table_merged.tsv
    fi
done

echo "" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "STEP 5D COMPLETE — $(date)" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "" | tee -a $LOG
echo "Merged genus tables exported to: $PROJECT_DIR/results/*_genus_table_merged.tsv" | tee -a $LOG
echo "" | tee -a $LOG
echo "SANITY CHECK — comparing OLD vs NEW dominant genera per study:" | tee -a $LOG
for study in "${STUDIES[@]}"; do
    echo "  $study:" | tee -a $LOG
    echo "    OLD (SILVA only) top 5:" | tee -a $LOG
    awk 'NR>2 {sum=0; for(i=2;i<=NF;i++) sum+=$i; print sum"\t"$1}' \
        $PROJECT_DIR/qiime2/$study/genus_table.tsv 2>/dev/null | \
        sort -rn | head -5 | awk '{print "      "$2" ("$1" reads)"}' | tee -a $LOG
    echo "    NEW (BEExact+SILVA) top 5:" | tee -a $LOG
    awk 'NR>2 {sum=0; for(i=2;i<=NF;i++) sum+=$i; print sum"\t"$1}' \
        $PROJECT_DIR/qiime2/$study/genus_table_merged.tsv 2>/dev/null | \
        sort -rn | head -5 | awk '{print "      "$2" ("$1" reads)"}' | tee -a $LOG
    echo "" | tee -a $LOG
done
echo "Next step: update script 06 (R) to load *_genus_table_merged.tsv instead" | tee -a $LOG
echo "           of *_genus_table.tsv, then rebuild phyloseq object." | tee -a $LOG
