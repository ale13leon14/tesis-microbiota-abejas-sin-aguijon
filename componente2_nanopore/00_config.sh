#!/bin/bash
# Settings for 99_run_all.sh (component 2: Nanopore 16S and ITS, classified with EMU).
# Change thresholds, primers and databases here only.

# Paths. The project folder can be changed without editing: TESIS_PROJ=/path bash 99_run_all.sh
PROJ="${TESIS_PROJ:-$HOME/tesis_microbioma_asa}"
AQUI_CONFIG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS="$AQUI_CONFIG/scripts"
RAW="$PROJ/01_raw_data"            # 01_raw_data/<marker>/<sample>.fastq
FILT="$PROJ/02_qc/filtered"
TRIM="$PROJ/02_qc/trimmed"
LOGS="$PROJ/02_qc/logs"
REPORTS="$PROJ/02_qc/reports"
EMU_OUT="$PROJ/03_emu_abundance"
DB="$PROJ/04_taxonomy/databases"

MARCADORES="${MARCADORES:-16S ITS}"

# Conda environments (set SIN_CONDA=1 to use whatever is on the PATH)
CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"
ENV_CHOPPER="base"
ENV_CUTADAPT="qiime2-amplicon-2025.10"
ENV_EMU="emu_env"
ENV_PYTHON="qiime2-amplicon-2025.10"   # needs pandas

THREADS=8

# Chopper: minimum mean quality and read length range
QC_QMIN=10
declare -A MIN_LEN=([16S]=1200 [ITS]=400)
declare -A MAX_LEN=([16S]=1800 [ITS]=1200)

# Primers: FWD as written, REV as the reverse complement of the reverse primer.
# 16S: 27F / 1492R; ITS: ITS1F / ITS4
declare -A FWD=([16S]="AGAGTTTGATCCTGGCTCAG" [ITS]="CTTGGTCATTTAGAGGAAGTAA")
declare -A REV=([16S]="AAGTCGTAACAAGGTAACCG" [ITS]="GCATATCAATAAGCGGAGGA")
# Minimum length after primer removal. Lower for ITS because many yeast ITS regions
# (e.g. Metschnikowia) are 300-399 bp once the primers are removed.
declare -A TRIM_MIN=([16S]=1200 [ITS]=300)

# EMU database per marker; DB_NOMBRE names the output folder (03_emu_abundance/<marker>_<name>).
# EMU default database (rrnDB v5.6 + NCBI 16S RefSeq): osf -p 56uf7 fetch osfstorage/emu-prebuilt/emu.tar
declare -A EMU_DB=(
    [16S]="$DB/EMU_16S/emu_default"
    [ITS]="$DB/EMU_ITS/unite-fungi"
)
declare -A DB_NOMBRE=([16S]="emu-default" [ITS]="unite-fungi")
# Extra 16S databases for the "comparacion" step. BEExact is built with comprobaciones/02_emu_beexact.sh.
declare -A EMU_DB_16S_EXTRA=([silva]="$DB/EMU_16S/silva")

# FORZAR=1 reruns steps even if their output exists
FORZAR="${FORZAR:-0}"
