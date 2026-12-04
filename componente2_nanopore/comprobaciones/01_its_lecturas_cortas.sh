#!/bin/bash
# Are the short ITS reads real fungal ITS? In some samples most reads were 300-399 bp after primer
# removal and were discarded by a 400 bp minimum. This script:
#   1. shows read lengths before trimming (100 bp bins),
#   2. trims primers keeping only reads < 400 bp,
#   3. classifies those short reads with EMU and UNITE.
# Output goes to 02_qc/prueba_cortas_ITS; nothing else is changed.
# Usage (in the environment with cutadapt and emu): bash comprobaciones/01_its_lecturas_cortas.sh

set -euo pipefail
PROJ="${TESIS_PROJ:-$HOME/tesis_microbioma_asa}"
DB_UNITE=""          # as EMU_DB[ITS] in 00_config.sh; left empty, the script looks for it
MUESTRAS="ZME2 J3ME2 Q1ME3 ATA"     # ATA lost almost no reads (control)
THREADS=8

cd "$PROJ"
if [ -z "$DB_UNITE" ]; then
  DB_UNITE=$(find "$PROJ/04_taxonomy/databases" -maxdepth 4 -name species_taxid.fasta 2>/dev/null | grep -i -E "unite|ITS" | head -1 | xargs -r dirname || true)
  [ -z "$DB_UNITE" ] && { echo "No encontré la base de UNITE; copia la ruta en DB_UNITE"; exit 1; }
  echo "Base de UNITE: $DB_UNITE"
fi
OUT="02_qc/prueba_cortas_ITS"; mkdir -p "$OUT"

longitudes () {   # read length histogram (sequence = line 2 of each 4-line record)
  awk 'NR % 4 == 2 { t = int(length($0) / 100) * 100; c[t]++; n++ }
       END { for (k in c) printf "   %4d-%4d pb: %6d (%4.1f %%)\n", k, k + 99, c[k], 100 * c[k] / n }' "$1" | sort -n
}

for N in $MUESTRAS; do
  echo; echo "================ $N ================"
  echo "Longitudes ANTES del recorte:"; longitudes "02_qc/filtered/ITS/${N}_filtered.fastq"
  # same trimming as the pipeline, but keep only reads < 400 bp
  cutadapt -g CTTGGTCATTTAGAGGAAGTAA -a GCATATCAATAAGCGGAGGA --revcomp --times 2 --discard-untrimmed \
    --maximum-length 399 --cores "$THREADS" -o "$OUT/${N}_cortas.fastq" "02_qc/filtered/ITS/${N}_filtered.fastq" > "$OUT/${N}_cutadapt.log" 2>&1
  echo "Lecturas cortas (< 400 pb) tras quitar los cebadores: $(( $(wc -l < "$OUT/${N}_cortas.fastq") / 4 ))"
  echo "Sus longitudes:"; longitudes "$OUT/${N}_cortas.fastq"
  if [ -s "$OUT/${N}_cortas.fastq" ]; then
    emu abundance "$OUT/${N}_cortas.fastq" --db "$DB_UNITE" --type map-ont --keep-counts \
      --output-dir "$OUT" --output-basename "${N}_cortas" --threads "$THREADS" > /dev/null 2>&1
    echo "EMU sobre las lecturas cortas (las 12 especies con más lecturas):"
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "species") s = i; if ($i == "genus") g = i; if ($i ~ /estimated counts/) c = i }; next }
                { tot += $c; if ($1 == "unassigned" || $1 == "unmapped" || $1 == "mapped_unclassified") na += $c; printf "%s\t%s\t%s\n", $c, ($g == "" ? $1 : $g), $s }
                END { printf "%.0f\tTOTAL\t(%.1f %% sin clasificar)\n", tot, 100 * na / tot }' "$OUT/${N}_cortas_rel-abundance.tsv" \
      | sort -t$'\t' -k1,1 -g -r | head -13 | awk -F'\t' '{ printf "   %8.0f  %-20s %s\n", $1, $2, $3 }'
  fi
done
