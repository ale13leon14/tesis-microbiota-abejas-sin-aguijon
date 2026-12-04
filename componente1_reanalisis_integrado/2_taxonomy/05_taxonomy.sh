#!/bin/bash
# Step 5: assign taxonomy with the full-length SILVA 138 classifier, remove non-bacterial ASVs
# and collapse to genus. The same classifier is used for every amplicon region.
# Usage: nohup bash 2_taxonomy/05_taxonomy.sh &

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV

LOG=$PROJECT_DIR/logs/taxonomy_all.log

# --- Check that the classifier exists
if [ ! -f "$CLASSIFIER" ]; then
    echo "ERROR: Classifier not found at $CLASSIFIER"
    echo "Run Step 1 first, or download manually:"
    echo "  wget -O $CLASSIFIER $CLASSIFIER_URL"
    exit 1
fi

classify_study() {
    local study=$1
    local outdir=$PROJECT_DIR/qiime2/$study

    # --- Taxonomy
    if [ ! -f "$outdir/taxonomy.qza" ]; then
        echo "" | tee -a $LOG
        echo "=== $study taxonomy START $(date) ===" | tee -a $LOG
        qiime feature-classifier classify-sklearn \
            --i-classifier $CLASSIFIER \
            --i-reads $outdir/rep_seqs.qza \
            --p-n-jobs 4 \
            --o-classification $outdir/taxonomy.qza \
            --verbose \
            2>&1 | tee -a $LOG
        echo "=== $study taxonomy DONE $(date) ===" | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study taxonomy already exists — skipping." | tee -a $LOG
    fi

    # --- Remove non-bacterial ASVs
    if [ ! -f "$outdir/table_bacteria.qza" ]; then
        echo "[$(date +%H:%M:%S)] Filtering non-bacterial ASVs for $study..." | tee -a $LOG
        qiime taxa filter-table \
            --i-table $outdir/table.qza \
            --i-taxonomy $outdir/taxonomy.qza \
            --p-include Bacteria \
            --p-exclude mitochondria,chloroplast,Unassigned \
            --o-filtered-table $outdir/table_bacteria.qza \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study filtering done." | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study filtered table already exists — skipping." | tee -a $LOG
    fi

    # --- Collapse to genus (level 6 in SILVA)
    if [ ! -f "$outdir/table_genus.qza" ]; then
        echo "[$(date +%H:%M:%S)] Collapsing $study to genus level..." | tee -a $LOG
        qiime taxa collapse \
            --i-table $outdir/table_bacteria.qza \
            --i-taxonomy $outdir/taxonomy.qza \
            --p-level 6 \
            --o-collapsed-table $outdir/table_genus.qza \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study genus collapse done." | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study genus table already exists — skipping." | tee -a $LOG
    fi

    # --- Genus table as TSV
    if [ ! -f "$outdir/genus_table.tsv" ]; then
        echo "[$(date +%H:%M:%S)] Exporting $study genus table..." | tee -a $LOG
        mkdir -p $outdir/genus_exported
        qiime tools export \
            --input-path $outdir/table_genus.qza \
            --output-path $outdir/genus_exported \
            2>&1 | tee -a $LOG

        biom convert \
            -i $outdir/genus_exported/feature-table.biom \
            -o $outdir/genus_table.tsv \
            --to-tsv \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study genus TSV exported." | tee -a $LOG
    else
        echo "[$(date +%H:%M:%S)] $study genus TSV already exists — skipping." | tee -a $LOG
    fi

    # --- Taxonomy as TSV
    if [ ! -d "$outdir/taxonomy_exported" ]; then
        qiime tools export \
            --input-path $outdir/taxonomy.qza \
            --output-path $outdir/taxonomy_exported \
            2>&1 | tee -a $LOG
    fi

    echo "[$(date +%H:%M:%S)] $study — all taxonomy steps complete." | tee -a $LOG
}

echo "[$(date +%H:%M:%S)] Starting taxonomy pipeline for all studies..." | tee -a $LOG

for study in "${STUDIES[@]}"; do
    classify_study $study
done

# --- Copy the genus tables to the results folder
echo "[$(date +%H:%M:%S)] Copying genus tables to results folder..." | tee -a $LOG
mkdir -p $PROJECT_DIR/results

for study in "${STUDIES[@]}"; do
    cp $PROJECT_DIR/qiime2/$study/genus_table.tsv \
       $PROJECT_DIR/results/${study}_genus_table.tsv
    cp $PROJECT_DIR/metadata/metadata_${study}.tsv \
       $PROJECT_DIR/results/metadata_${study}.tsv 2>/dev/null || \
    echo "  Warning: metadata_${study}.tsv not found — create it in metadata/ before R analysis"
done

echo "" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "STEP 5 COMPLETE — $(date)" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "" | tee -a $LOG
echo "Genus tables exported to: $PROJECT_DIR/results/" | tee -a $LOG
echo "" | tee -a $LOG
echo "SANITY CHECK: Inspect dominant genera per study:" | tee -a $LOG
for study in "${STUDIES[@]}"; do
    echo "  $study top genera:" | tee -a $LOG
    # Top 5 genera by read count
    awk 'NR>2 {
        sum=0; for(i=2;i<=NF;i++) sum+=$i;
        print sum"\t"$1
    }' $PROJECT_DIR/qiime2/$study/genus_table.tsv | \
    sort -rn | head -5 | \
    awk '{print "    "$2" ("$1" reads)"}' | tee -a $LOG
    echo "" | tee -a $LOG
done
echo "Next step: Run R analysis — scripts/06_core_microbiome.R" | tee -a $LOG
