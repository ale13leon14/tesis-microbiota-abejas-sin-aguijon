#!/bin/bash
# Step 5b: taxonomy with the BEExact naive Bayes classifier (merged with SILVA in 05d).
# BEExact_classifier_V4.qza and BEExact_classifier_FL.qza were trained from the same reference
# reads and taxonomy with default settings, so neither is trimmed to a region despite the names
# (seen in their provenance). The training script is not in this repository.
# Output: qiime2/<study>/beexact/
# Usage: nohup bash 2_taxonomy/05b_taxonomy_beexact.sh &

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV

LOG=$PROJECT_DIR/logs/taxonomy_beexact.log

# --- BEExact classifiers
BEEXACT_FL=$PROJECT_DIR/classifier/BEExact_classifier_FL.qza
BEEXACT_V4=$PROJECT_DIR/classifier/BEExact_classifier_V4.qza

# --- Classifier for each study
get_classifier() {
    local study=$1
    local region=$(eval echo \$${study}_REGION)

    case $region in
        V4)    echo $BEEXACT_V4 ;;
        *)     echo $BEEXACT_FL ;;  # use FL for V3V4, V4V5, V5V6
    esac
}

classify_study() {
    local study=$1
    local outdir=$PROJECT_DIR/qiime2/$study/beexact
    local classifier=$(get_classifier $study)

    if [ "$classifier" == "UNKNOWN" ]; then
        echo "[$(date +%H:%M:%S)] $study — unknown region, skipping" | tee -a $LOG
        return 0
    fi

    mkdir -p $outdir

    if [ -f "$outdir/taxonomy.qza" ]; then
        echo "[$(date +%H:%M:%S)] $study BEExact taxonomy already exists — skipping" | tee -a $LOG
        return 0
    fi

    echo "" | tee -a $LOG
    echo "=== $study BEExact taxonomy START $(date) ===" | tee -a $LOG
    echo "  classifier: $(basename $classifier)" | tee -a $LOG

    qiime feature-classifier classify-sklearn \
        --i-classifier $classifier \
        --i-reads $PROJECT_DIR/qiime2/$study/rep_seqs.qza \
        --p-n-jobs 4 \
        --o-classification $outdir/taxonomy.qza \
        --verbose \
        2>&1 | tee -a $LOG

    # Taxonomy as TSV
    qiime tools export \
        --input-path $outdir/taxonomy.qza \
        --output-path $outdir/taxonomy_exported \
        2>&1 | tee -a $LOG

    echo "=== $study BEExact taxonomy DONE $(date) ===" | tee -a $LOG
}

echo "[$(date +%H:%M:%S)] Starting BEExact taxonomy for all studies..." | tee -a $LOG

for study in "${STUDIES[@]}"; do
    classify_study $study
done

echo "" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "STEP 5b COMPLETE — $(date)" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "" | tee -a $LOG
echo "BEExact taxonomy saved to: qiime2/STUDY/beexact/" | tee -a $LOG
echo "Next: compare SILVA vs BEExact assignments in R" | tee -a $LOG
