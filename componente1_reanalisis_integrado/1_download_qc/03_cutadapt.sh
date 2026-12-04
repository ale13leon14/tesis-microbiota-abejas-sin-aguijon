#!/bin/bash
# Step 3: remove primers with Cutadapt (primer sequences for each study are in config.sh).
# The trimmed reads go to DADA2.
# Usage: bash 1_download_qc/03_cutadapt.sh

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV

trim_study() {
    local study=$1
    local -n primer_f="${study}_PRIMER_F"
    local -n primer_r="${study}_PRIMER_R"
    local outfile=$PROJECT_DIR/qiime2/$study/paired_reads_trimmed.qza
    local logfile=$PROJECT_DIR/logs/cutadapt_${study}.log

    if [ -f "$outfile" ]; then
        echo "[$(date +%H:%M:%S)] $study trimmed reads already exist — skipping."
        return 0
    fi

    local adapter_f_var="${study}_ADAPTER_F"
    local adapter_r_var="${study}_ADAPTER_R"
    local adapter_f="${!adapter_f_var:-}"
    local adapter_r="${!adapter_r_var:-}"

    echo "[$(date +%H:%M:%S)] Trimming primers for $study..."
    echo "  Forward primer: $primer_f"
    echo "  Reverse primer: $primer_r"

    qiime cutadapt trim-paired \
        --i-demultiplexed-sequences $PROJECT_DIR/raw_data/$study/paired_reads.qza \
        --p-front-f "$primer_f" \
        --p-front-r "$primer_r" \
        --p-discard-untrimmed \
        --p-cores 4 \
        --o-trimmed-sequences $outfile \
        --verbose \
        2>&1 | tee $logfile

    echo "[$(date +%H:%M:%S)] $study trimming complete."

 }

echo "[$(date +%H:%M:%S)] Starting primer trimming for all studies..."

for study in "${STUDIES[@]}"; do
    trim_study $study
done

echo ""
echo "=============================="
echo "STEP 3 COMPLETE — $(date)"
echo "=============================="
echo ""
echo "OPTIONAL: Run demux summarize on trimmed reads to verify primer removal:"
echo "  qiime demux summarize --i-data PROJECT/qiime2/STUDY/paired_reads_trimmed.qza"
echo "  Check that reads no longer start with primer sequence"
echo ""
echo "Next step: bash scripts/04_dada2.sh"
