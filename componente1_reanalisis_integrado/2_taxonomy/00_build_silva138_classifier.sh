#!/bin/bash
# Rebuilds the full-length SILVA 138.1 classifier used by 05_taxonomy.sh (no extract-reads).
# The original script was lost; the steps and parameters come from the QIIME 2 provenance
# of classifier_silva138_fulllength.qza:
#   get_silva_data               138.1, SSURef_NR99, no species labels, rank propagation
#   cull_seqs                    num_degenerates 5, homopolymer_length 8
#   filter_seqs_length_by_taxon  Archaea / Bacteria / Eukaryota, min length 900 / 1200 / 1400
#   dereplicate                  mode uniq
#   fit_classifier_naive_bayes   defaults
# Not needed to re-run the pipeline (the .qza already exists). Takes hours and >= 32 GB RAM.
# Usage: bash 2_taxonomy/00_build_silva138_classifier.sh
set -euo pipefail
source "$(dirname "$0")/../config/config.sh"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate $CONDA_ENV                       # qiime2-amplicon-2025.10 (includes RESCRIPt)

RAW=$PROJECT_DIR/classifier/silva138_raw
OUT=$PROJECT_DIR/classifier/classifier_silva138_fulllength.qza
mkdir -p "$RAW"

if [ -f "$OUT" ]; then echo "$OUT already exists — nothing to do."; exit 0; fi

echo "[1/6] Download SILVA 138.1 SSURef_NR99"
qiime rescript get-silva-data \
    --p-version '138.1' \
    --p-target 'SSURef_NR99' \
    --o-silva-sequences "$RAW/silva-138.1-ssu-nr99-rna-seqs.qza" \
    --o-silva-taxonomy  "$RAW/silva-138.1-ssu-nr99-tax.qza"

echo "[2/6] RNA -> DNA"
qiime rescript reverse-transcribe \
    --i-rna-sequences "$RAW/silva-138.1-ssu-nr99-rna-seqs.qza" \
    --o-dna-sequences "$RAW/silva-138.1-ssu-nr99-seqs.qza"

echo "[3/6] Remove sequences with >5 degenerate bases or homopolymers >8"
qiime rescript cull-seqs \
    --i-sequences "$RAW/silva-138.1-ssu-nr99-seqs.qza" \
    --p-num-degenerates 5 \
    --p-homopolymer-length 8 \
    --o-clean-sequences "$RAW/silva-138.1-ssu-nr99-seqs-cleaned.qza"

echo "[4/6] Filter by length per domain"
qiime rescript filter-seqs-length-by-taxon \
    --i-sequences "$RAW/silva-138.1-ssu-nr99-seqs-cleaned.qza" \
    --i-taxonomy  "$RAW/silva-138.1-ssu-nr99-tax.qza" \
    --p-labels Archaea Bacteria Eukaryota \
    --p-min-lens 900 1200 1400 \
    --o-filtered-seqs  "$RAW/silva-138.1-ssu-nr99-seqs-filt.qza" \
    --o-discarded-seqs "$RAW/silva-138.1-ssu-nr99-seqs-discard.qza"

echo "[5/6] Dereplicate (unique sequences)"
qiime rescript dereplicate \
    --i-sequences "$RAW/silva-138.1-ssu-nr99-seqs-filt.qza" \
    --i-taxa      "$RAW/silva-138.1-ssu-nr99-tax.qza" \
    --p-mode 'uniq' \
    --o-dereplicated-sequences "$RAW/silva-138.1-ssu-nr99-seqs-derep-uniq.qza" \
    --o-dereplicated-taxa      "$RAW/silva-138.1-ssu-nr99-tax-derep-uniq.qza"

echo "[6/6] Train the Naive Bayes classifier (full length)"
qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads    "$RAW/silva-138.1-ssu-nr99-seqs-derep-uniq.qza" \
    --i-reference-taxonomy "$RAW/silva-138.1-ssu-nr99-tax-derep-uniq.qza" \
    --o-classifier "$OUT"

echo "Done: $OUT"
