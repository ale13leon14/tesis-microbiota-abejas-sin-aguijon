#!/bin/bash
# Step 4: DADA2 denoising, one study at a time to keep RAM use low.
# Truncation lengths come from config.sh and must be shorter than the shortest trimmed read
# (see the step 2 plots).
# Optional settings per study in config.sh:
#   SX_ALREADY_TRIMMED=true   use the raw reads (the authors already removed the primers)
#   SX_MAX_EE=5               max expected errors (default DADA2_MAX_EE)
#   SX_TRUNC_Q=0              truncation quality (default DADA2_TRUNC_Q)
#   SX_MIN_OVERLAP=8          minimum overlap (default DADA2_MIN_OVERLAP)
# The parameters of the original run are in docs/methods_parameters.md.
# Usage: nohup bash 1_download_qc/04_dada2.sh &   (nohup keeps it running if the terminal closes)

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV

LOG=$PROJECT_DIR/logs/dada2_all.log

denoise_study() {
    local study=$1

    # --- Settings for this study from config.sh
    local trunc_f=$(eval echo \$${study}_TRUNC_F)
    local trunc_r=$(eval echo \$${study}_TRUNC_R)
    local trim_f=$(eval echo \$${study}_TRIM_LEFT_F)
    local trim_r=$(eval echo \$${study}_TRIM_LEFT_R)
    local already_trimmed=$(eval echo \$${study}_ALREADY_TRIMMED)
    local max_ee=$(eval echo \$${study}_MAX_EE)
    local outdir=$PROJECT_DIR/qiime2/$study
    local trunc_q=$(eval echo \$${study}_TRUNC_Q)

    local min_overlap=$(eval echo \$${study}_MIN_OVERLAP)

    trunc_q=${trunc_q:-$DADA2_TRUNC_Q}
    min_overlap=${min_overlap:-$DADA2_MIN_OVERLAP}

    # --- Defaults for the optional settings
    already_trimmed=${already_trimmed:-false}
    max_ee=${max_ee:-2}
 
    # --- Skip studies already done
    if [ -f "$outdir/table.qza" ]; then
        echo "[$(date +%H:%M:%S)] $study ASV table already exists — skipping." | tee -a $LOG
        return 0
    fi
 
    # --- Input: raw reads if ALREADY_TRIMMED=true, otherwise the Cutadapt output (step 3)
    if [ "$already_trimmed" == "true" ]; then
        input=$PROJECT_DIR/raw_data/$study/paired_reads.qza
        echo "[$(date +%H:%M:%S)] $study — using raw reads (already primer-trimmed)" | tee -a $LOG
    else
        input=$outdir/paired_reads_trimmed.qza
        echo "[$(date +%H:%M:%S)] $study — using Cutadapt-trimmed reads" | tee -a $LOG
    fi
 
    echo "" | tee -a $LOG
    echo "=== $study DADA2 START $(date) ===" | tee -a $LOG
    echo "  input:       $input" | tee -a $LOG
    echo "  trunc-F:     $trunc_f  trunc-R: $trunc_r" | tee -a $LOG
    echo "  trim-left-F: $trim_f  trim-left-R: $trim_r" | tee -a $LOG
    echo "  max-ee:      $max_ee" | tee -a $LOG
    echo "  min-overlap: $min_overlap  trunc-q: $trunc_q" | tee -a $LOG
 
    qiime dada2 denoise-paired \
        --i-demultiplexed-seqs $input \
        --p-trim-left-f $trim_f \
        --p-trim-left-r $trim_r \
        --p-trunc-len-f $trunc_f \
        --p-trunc-len-r $trunc_r \
        --p-min-overlap $min_overlap \
        --p-max-ee-f $max_ee \
        --p-max-ee-r $max_ee \
        --p-trunc-q $trunc_q \
        --p-n-threads $DADA2_THREADS \
        --o-table $outdir/table.qza \
        --o-representative-sequences $outdir/rep_seqs.qza \
        --o-denoising-stats $outdir/denoising_stats.qza \
        --o-base-transition-stats $outdir/transition_stats.qza \
        --verbose \
        2>&1 | tee -a $LOG
 
    echo "=== $study DADA2 DONE $(date) ===" | tee -a $LOG
}
 
echo "[$(date +%H:%M:%S)] Starting DADA2 denoising for all studies..." | tee -a $LOG
echo "Studies: ${STUDIES[*]}" | tee -a $LOG
 
for study in "${STUDIES[@]}"; do
    denoise_study $study
done
 
# --- Denoising stats
echo "" | tee -a $LOG
echo "[$(date +%H:%M:%S)] Generating denoising stats visualizations..." | tee -a $LOG
 
for study in "${STUDIES[@]}"; do
    if [ -f "$PROJECT_DIR/qiime2/$study/denoising_stats.qza" ]; then
        qiime metadata tabulate \
            --m-input-file $PROJECT_DIR/qiime2/$study/denoising_stats.qza \
            --o-visualization $PROJECT_DIR/logs/${study}_denoising_stats.qzv \
            2>&1 | tee -a $LOG
        echo "[$(date +%H:%M:%S)] $study stats saved to logs/${study}_denoising_stats.qzv"
    else
        echo "[$(date +%H:%M:%S)] $study — no denoising stats found, skipping visualization" | tee -a $LOG
    fi
done
 
echo "" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "STEP 4 COMPLETE — $(date)" | tee -a $LOG
echo "==============================" | tee -a $LOG
echo "" | tee -a $LOG
echo "CHECK: Open denoising stats .qzv files at view.qiime2.org" | tee -a $LOG
echo "  Look at 'percentage of input merged' — should be >50% per sample" | tee -a $LOG
echo "  If merging rate is very low (<10%), truncation params may need adjustment" | tee -a $LOG
echo "" | tee -a $LOG
echo "Next step: bash scripts/05_taxonomy.sh" | tee -a $LOG
