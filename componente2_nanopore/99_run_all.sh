#!/bin/bash
# Component 2 processing: raw reads -> Chopper -> Cutadapt -> EMU -> combined tables -> read counts.
#
# Usage:
#   bash 99_run_all.sh                     # all steps
#   bash 99_run_all.sh trim                # one step: qc | trim | emu | comparacion | tablas | conteo
#   MARCADORES="ITS" bash 99_run_all.sh     # one marker
#   FORZAR=1 bash 99_run_all.sh trim       # redo even if the output exists
#
# Samples that already have output are skipped. The script stops if a sample ends up with 0 reads.
# Logs go to 02_qc/logs/.

set -o pipefail
shopt -s nullglob   # empty globs expand to nothing

AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$AQUI/00_config.sh"

PASO="${1:-todo}"
FECHA="$(date +%Y%m%d_%H%M)"
mkdir -p "$LOGS" "$REPORTS"

info()  { echo -e "\033[1;34m[maestro]\033[0m $*"; }
ok()    { echo -e "\033[1;32m   ✓\033[0m $*"; }
alerta(){ echo -e "\033[1;33m   !\033[0m $*"; }
error() { echo -e "\033[1;31m[ERROR]\033[0m $*" >&2; exit 1; }

# Run a command inside a conda environment (in a subshell)
if [ "${SIN_CONDA:-0}" != "1" ]; then
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || error "No encuentro conda en $CONDA_BASE (revisa CONDA_BASE en 00_config.sh)"
    source "$CONDA_BASE/etc/profile.d/conda.sh"
fi
en_env() {
    local env="$1"; shift
    if [ "${SIN_CONDA:-0}" = "1" ]; then "$@"; return; fi
    ( conda activate "$env" && "$@" )
}

# Reads in a FASTQ = lines / 4 (counting lines that start with @ overcounts,
# because @ is also a quality character)
contar() { [ -s "$1" ] && awk 'END{print int(NR/4)}' "$1" || echo 0; }

# Does this output need to be (re)made?
toca() { [ "$FORZAR" = "1" ] || [ ! -s "$1" ]; }

# --- 0. Checks
revisar() {
    info "Revisión previa"
    [ -d "$PROJ" ] || error "No existe la carpeta del proyecto: $PROJ"
    en_env "$ENV_CHOPPER"  command -v chopper  >/dev/null || error "chopper no está en el entorno '$ENV_CHOPPER'"
    en_env "$ENV_CUTADAPT" command -v cutadapt >/dev/null || error "cutadapt no está en el entorno '$ENV_CUTADAPT'"
    en_env "$ENV_EMU"      command -v emu      >/dev/null || error "emu no está en el entorno '$ENV_EMU'"
    ok "chopper ($ENV_CHOPPER), cutadapt ($ENV_CUTADAPT) y emu ($ENV_EMU) encontrados"
    for M in $MARCADORES; do
        local crudos=("$RAW/$M"/*.fastq)
        [ ${#crudos[@]} -gt 0 ] || error "No hay archivos .fastq en $RAW/$M"
        [ -s "${EMU_DB[$M]}/species_taxid.fasta" ] && [ -s "${EMU_DB[$M]}/taxonomy.tsv" ] \
            || error "La base de EMU para $M no está completa en ${EMU_DB[$M]}"
        ok "$M: ${#crudos[@]} muestras crudas · base EMU ${DB_NOMBRE[$M]}"
    done
}

# --- 1. Quality and length filter (Chopper)
paso_qc() {
    for M in $MARCADORES; do
        info "QC $M (Q≥$QC_QMIN, ${MIN_LEN[$M]}–${MAX_LEN[$M]} pb)"
        mkdir -p "$FILT/$M"
        local log="$LOGS/qc_${M}_${FECHA}.log"
        for IN in "$RAW/$M"/*.fastq; do
            local N; N="$(basename "$IN" .fastq)"
            local OUT="$FILT/$M/${N}_filtered.fastq"
            if toca "$OUT"; then
                en_env "$ENV_CHOPPER" chopper --quality "$QC_QMIN" \
                    --minlength "${MIN_LEN[$M]}" --maxlength "${MAX_LEN[$M]}" \
                    < "$IN" > "$OUT" 2>> "$log" || error "chopper falló en $N (mira $log)"
            fi
            local a b; a=$(contar "$IN"); b=$(contar "$OUT")
            [ "$b" -gt 0 ] || error "$N quedó con 0 lecturas tras el QC (crudas: $a). Mira $log"
            ok "$N: $a crudas → $b filtradas ($(( 100 * b / a ))%)"
        done
    done
}

# --- 2. Primer removal (Cutadapt)
paso_trim() {
    for M in $MARCADORES; do
        info "Primers $M (con --revcomp y --times 2, mínimo ${TRIM_MIN[$M]} pb)"
        mkdir -p "$TRIM/$M"
        local log="$LOGS/cutadapt_${M}_${FECHA}.log"
        local entradas=("$FILT/$M"/*_filtered.fastq)
        [ ${#entradas[@]} -gt 0 ] || error "No hay lecturas filtradas de $M. Corre primero el paso qc."
        for IN in "${entradas[@]}"; do
            local N; N="$(basename "$IN" _filtered.fastq)"
            local OUT="$TRIM/$M/${N}_trimmed.fastq"
            if toca "$OUT"; then
                echo "### $N" >> "$log"
                en_env "$ENV_CUTADAPT" cutadapt \
                    -g "${FWD[$M]}" -a "${REV[$M]}" \
                    --revcomp --times 2 --discard-untrimmed \
                    --minimum-length "${TRIM_MIN[$M]}" \
                    -o "$OUT" "$IN" >> "$log" 2>&1 || error "cutadapt falló en $N (mira $log)"
            fi
            local a b; a=$(contar "$IN"); b=$(contar "$OUT")
            [ "$b" -gt 0 ] || error "$N quedó con 0 lecturas tras cutadapt (filtradas: $a). Mira $log"
            ok "$N: $a filtradas → $b con primers ($(( 100 * b / a ))%)"
        done
    done
}

# --- 3. EMU with the main database
paso_emu() {
    for M in $MARCADORES; do
        local OUTDIR="$EMU_OUT/${M}_${DB_NOMBRE[$M]}"
        info "EMU $M → $OUTDIR"
        mkdir -p "$OUTDIR"
        local log="$LOGS/emu_${M}_${FECHA}.log"
        local entradas=("$TRIM/$M"/*_trimmed.fastq)
        [ ${#entradas[@]} -gt 0 ] || error "No hay lecturas recortadas de $M. Corre primero el paso trim."
        for IN in "${entradas[@]}"; do
            local N; N="$(basename "$IN" _trimmed.fastq)"
            local OUT="$OUTDIR/${N}_rel-abundance.tsv"
            if toca "$OUT"; then
                echo "### $N" >> "$log"
                en_env "$ENV_EMU" emu abundance "$IN" \
                    --db "${EMU_DB[$M]}" --threads "$THREADS" \
                    --output-dir "$OUTDIR" --output-basename "$N" \
                    --keep-counts >> "$log" 2>&1 || error "EMU falló en $N (mira $log)"
            fi
            [ -s "$OUT" ] || error "EMU no generó $OUT"
            ok "$N clasificada"
        done
    done
}

# --- 3b. EMU with the extra 16S databases
paso_comparacion() {
    local entradas=("$TRIM/16S"/*_trimmed.fastq)
    [ ${#entradas[@]} -gt 0 ] || error "No hay lecturas recortadas de 16S. Corre primero el paso trim."
    for NOMBRE in "${!EMU_DB_16S_EXTRA[@]}"; do
        local BASE="${EMU_DB_16S_EXTRA[$NOMBRE]}" OUTDIR="$EMU_OUT/16S_${NOMBRE}"
        [ -s "$BASE/species_taxid.fasta" ] || { alerta "No encuentro la base $NOMBRE en $BASE; se salta"; continue; }
        info "EMU 16S con $NOMBRE -> $OUTDIR"; mkdir -p "$OUTDIR"
        local log="$LOGS/emu_16S_${NOMBRE}_${FECHA}.log"
        for IN in "${entradas[@]}"; do
            local N; N="$(basename "$IN" _trimmed.fastq)"
            local OUT="$OUTDIR/${N}_rel-abundance.tsv"
            if toca "$OUT"; then
                en_env "$ENV_EMU" emu abundance "$IN" --db "$BASE" --threads "$THREADS" \
                    --output-dir "$OUTDIR" --output-basename "$N" --keep-counts >> "$log" 2>&1 || error "EMU falló en $N (mira $log)"
            fi
            ok "$N clasificada con $NOMBRE"
        done
    done
}

# --- 4. Combined tables and classification summary
# A Python script is used instead of 'emu combine-outputs', which fails silently with SILVA
# (taxonomy in a single 'lineage' column).
paso_tablas() {
    for M in $MARCADORES; do
        local OUTDIR="$EMU_OUT/${M}_${DB_NOMBRE[$M]}"
        info "Tablas combinadas $M"
        en_env "$ENV_PYTHON" python3 "$SCRIPTS/build_combined_table_from_lineage.py" "$OUTDIR" \
            || error "No se pudo construir la tabla combinada de $M"
        en_env "$ENV_PYTHON" python3 "$SCRIPTS/classification_summary.py" "$OUTDIR" > /dev/null \
            || error "No se pudo calcular el resumen de clasificación de $M"
        [ -s "$OUTDIR/emu-combined-species.tsv" ]        || error "Falta $OUTDIR/emu-combined-species.tsv"
        [ -s "$OUTDIR/emu-combined-species-counts.tsv" ] || error "Falta $OUTDIR/emu-combined-species-counts.tsv"
        ok "emu-combined-species.tsv · emu-combined-species-counts.tsv · classification_summary.tsv"
    done
}

# --- 5. Reads left after each step
paso_conteo() {
    local TABLA="$REPORTS/conteo_lecturas_${FECHA}.tsv"
    echo -e "marcador\tmuestra\tcrudas\tfiltradas\tcon_primers\tpct_retenido\tpct_clasificado_especie" > "$TABLA"
    for M in $MARCADORES; do
        local RES="$EMU_OUT/${M}_${DB_NOMBRE[$M]}/classification_summary.tsv"
        for IN in "$RAW/$M"/*.fastq; do
            local N; N="$(basename "$IN" .fastq)"
            local a b c pct clas
            a=$(contar "$IN"); b=$(contar "$FILT/$M/${N}_filtered.fastq"); c=$(contar "$TRIM/$M/${N}_trimmed.fastq")
            pct=$(awk -v a="$a" -v c="$c" 'BEGIN{ if (a>0) printf "%.1f", 100*c/a; else print "NA" }')
            clas=$( [ -s "$RES" ] && awk -F'\t' -v n="$N" '$1==n {print $6}' "$RES" )
            echo -e "$M\t$N\t$a\t$b\t$c\t$pct\t${clas:-NA}" >> "$TABLA"
        done
    done
    info "Conteo de lecturas por paso → $TABLA"
    if command -v column >/dev/null; then column -t -s $'\t' "$TABLA"; else cat "$TABLA"; fi
}

case "$PASO" in
    qc)     revisar; paso_qc ;;
    trim)   revisar; paso_trim ;;
    emu)    revisar; paso_emu ;;
    comparacion) revisar; paso_comparacion ;;
    tablas) paso_tablas ;;
    conteo) paso_conteo ;;
    todo)   revisar; paso_qc; paso_trim; paso_emu; paso_comparacion; paso_tablas; paso_conteo ;;
    *)      error "Paso no reconocido: '$PASO'. Usa: todo | qc | trim | emu | comparacion | tablas | conteo" ;;
esac

info "Listo ($PASO). Siguiente: en R, corre analisis_componente2.R"
