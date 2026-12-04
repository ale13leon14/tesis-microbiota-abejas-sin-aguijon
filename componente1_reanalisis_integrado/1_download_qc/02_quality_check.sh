#!/bin/bash
# Step 2: read-quality plots (demux summarize) for every study.
# Open the .qzv files at view.qiime2.org to choose the DADA2 truncation lengths.
# Usage: bash 1_download_qc/02_quality_check.sh

set -euo pipefail
source "$(dirname "$0")/../config/config.sh"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV

echo "[$(date +%H:%M:%S)] Generating quality summaries for all studies..."

for study in "${STUDIES[@]}"; do

# --- Paired-end or single-end input
    paired=$PROJECT_DIR/raw_data/$study/paired_reads.qza
    single=$PROJECT_DIR/raw_data/$study/single_reads.qza

    if [ -f "$paired" ] && [ $(stat -c%s "$paired") -gt 1000000 ]; then
        # paired_reads.qza exists and is over 1 MB: use it
        input=$paired
        layout="paired"
    elif [ -f "$single" ] && [ $(stat -c%s "$single") -gt 1000000 ]; then
        # otherwise use single_reads.qza
        input=$single
        layout="single"
    else
        echo "[$study] WARNING: no valid reads file found — skipping"
        continue
    fi

    outfile=$PROJECT_DIR/logs/${study}_demux_summary.qzv

    if [ -f "$outfile" ]; then
        echo "[$study] Summary already exists — skipping"
        continue
    fi

    echo "[$study] Running demux summarize ($layout)..."
    qiime demux summarize \
        --i-data $input \
        --o-visualization $outfile \
        --verbose \
        2>&1 | tee $PROJECT_DIR/logs/demux_${study}.log

    echo "[$study] Done — saved to logs/${study}_demux_summary.qzv"
done

echo ""
echo "=============================="
echo "STEP 2 COMPLETE — $(date)"
echo "=============================="
echo ""
echo "Open each .qzv file at view.qiime2.org and note:"
echo "  - Minimum sequence length (bottom of page)"
echo "  - Position where forward reads drop below Q28"
echo "  - Position where reverse reads drop below Q28 (paired only)"
echo ""
echo "Update TRUNC_F and TRUNC_R in config/config.sh before running Step 3"
echo "Next step: bash scripts/03_cutadapt.sh"
