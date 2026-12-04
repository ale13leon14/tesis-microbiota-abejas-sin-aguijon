#!/bin/bash
# Step 1: create the project folders and download the SRA runs with fondue.
# Studies already downloaded are skipped, so it is safe to run again.
# Usage: bash 1_download_qc/01_setup_and_download.sh

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

# --- Activate conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV
echo "[$(date +%H:%M:%S)] Environment: $CONDA_ENV activated"

# --- Create folder structure
echo "[$(date +%H:%M:%S)] Creating project folders..."
mkdir -p $PROJECT_DIR/{classifier,metadata,logs,accessions}
for study in "${STUDIES[@]}"; do
    mkdir -p $PROJECT_DIR/raw_data/$study
    mkdir -p $PROJECT_DIR/qiime2/$study
done
echo "[$(date +%H:%M:%S)] Folder structure ready at $PROJECT_DIR"

# --- Download SILVA classifier if not present
if [ ! -f "$CLASSIFIER" ]; then
    echo "[$(date +%H:%M:%S)] Downloading SILVA 138 classifier..."
    mkdir -p $PROJECT_DIR/classifier
    wget -O $CLASSIFIER "$CLASSIFIER_URL" \
        2>&1 | tee $PROJECT_DIR/logs/classifier_download.log
    echo "[$(date +%H:%M:%S)] Classifier downloaded."
else
    echo "[$(date +%H:%M:%S)] Classifier already exists — skipping download."
fi

# --- Download SRAs via fondue
download_study() {
    local study=$1
    local -n accs="${study}_ACCESSIONS"
    local outdir=$PROJECT_DIR/raw_data/$study
    local accdir=$PROJECT_DIR/accessions
    local logfile=$PROJECT_DIR/logs/download_${study}.log

    # Skip if already downloaded
    if [ -f "$outdir/paired_reads.qza" ]; then
        echo "[$(date +%H:%M:%S)] $study already downloaded — skipping."
        return 0
    fi

    echo "[$(date +%H:%M:%S)] Starting download for $study (${#accs[@]} accessions)..."

    # Accessions file for fondue
    echo "id" > $accdir/${study}_accessions.tsv
    for acc in "${accs[@]}"; do
        echo "$acc" >> $accdir/${study}_accessions.tsv
    done

    # Import it as a QIIME 2 artifact
    qiime tools import \
        --type NCBIAccessionIDs \
        --input-path $accdir/${study}_accessions.tsv \
        --output-path $accdir/${study}_accessions.qza \
        2>&1 | tee -a $logfile

    # Download with fondue
    qiime fondue get-sequences \
        --i-accession-ids $accdir/${study}_accessions.qza \
        --p-email $EMAIL \
        --p-threads 4 \
        --o-single-reads $outdir/single_reads.qza \
        --o-paired-reads $outdir/paired_reads.qza \
        --o-failed-runs $outdir/failed_runs.qza \
        --verbose \
        2>&1 | tee -a $logfile

    echo "[$(date +%H:%M:%S)] $study download complete."

    # List the runs that failed
    echo "[$(date +%H:%M:%S)] Checking failed runs for $study..."
    qiime tools peek $outdir/failed_runs.qza | tee -a $logfile
}

# --- Download every study
for study in "${STUDIES[@]}"; do
    download_study $study
done

echo ""
echo "=============================="
echo "STEP 1 COMPLETE — $(date)"
echo "=============================="
echo "Downloaded studies: ${STUDIES[*]}"
echo "Next step: bash scripts/02_quality_check.sh"
