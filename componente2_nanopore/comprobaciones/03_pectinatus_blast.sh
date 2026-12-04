#!/bin/bash
# Are the reads EMU assigned to Pectinatus really Pectinatus?
#   1. Find samples with Pectinatus (EMU default database, >= 10 estimated reads).
#   2. Rerun EMU on those samples with --keep-read-assignments to see which read went where.
#   3. Write the reads assigned to Pectinatus (probability > 0.5) to a fasta.
#   4. BLAST up to 3 random reads per sample against NCBI nt (blastn -remote). If that fails,
#      upload pectinatus_para_blast.fasta to the BLAST website.
# Writes to 05_comprobaciones/pectinatus.
# Usage (in the environment with emu): bash comprobaciones/03_pectinatus_blast.sh

set -euo pipefail
PROJ="${TESIS_PROJ:-$HOME/tesis_microbioma_asa}"
DB="$PROJ/04_taxonomy/databases/EMU_16S/emu_default"
EMU_PREV="$PROJ/03_emu_abundance/16S_emu-default"
TRIM="$PROJ/02_qc/trimmed/16S"
OUT="$PROJ/05_comprobaciones/pectinatus"
THREADS=8
mkdir -p "$OUT/emu"
cd "$OUT"

# --- 1. Samples with Pectinatus
python3 - "$EMU_PREV" > muestras.txt <<'EOF'
import sys, glob, os, csv
for f in sorted(glob.glob(sys.argv[1] + "/*_rel-abundance.tsv")):
    m = os.path.basename(f).replace("_rel-abundance.tsv", "")
    if m in ("J3ME1", "ZME1"): continue
    filas = list(csv.DictReader(open(f), delimiter="\t"))
    col = [c for c in filas[0] if "estimated counts" in c][0]
    n = sum(float(r[col] or 0) for r in filas if r.get("genus") == "Pectinatus")
    if n >= 10: print(m, int(round(n)))
EOF
echo ">>> Muestras con Pectinatus (lecturas estimadas):"; cat muestras.txt

# --- 2. EMU keeping per-read assignments
while read -r M N; do
  [ -f "emu/${M}_read-assignment-distributions.tsv" ] && continue
  emu abundance "$TRIM/${M}_trimmed.fastq" --db "$DB" --type map-ont --keep-counts --keep-read-assignments \
    --output-dir emu --output-basename "$M" --threads "$THREADS" > /dev/null 2>&1
  echo "   $M listo"
done < muestras.txt

# --- 3-4. Extract Pectinatus reads and pick some for BLAST
python3 - "$DB/taxonomy.tsv" "$TRIM" <<'EOF'
import sys, csv, random
tax, trim = sys.argv[1:]
pect = {r["tax_id"] for r in csv.DictReader(open(tax), delimiter="\t") if r.get("genus") == "Pectinatus"}
random.seed(2026)
todas = open("pectinatus_lecturas.fasta", "w"); elegidas = open("pectinatus_para_blast.fasta", "w")
for linea in open("muestras.txt"):
    m = linea.split()[0]
    ids = set()
    with open(f"emu/{m}_read-assignment-distributions.tsv") as f:
        cab = f.readline().rstrip("\n").split("\t")
        for l in f:
            v = l.rstrip("\n").split("\t"); probs = [float(x or 0) for x in v[1:]]
            k = max(range(len(probs)), key=probs.__getitem__)
            if cab[k + 1] in pect and probs[k] > 0.5: ids.add(v[0].split()[0])
    seqs = {}
    with open(f"{trim}/{m}_trimmed.fastq") as fq:
        while True:
            h = fq.readline()
            if not h: break
            s = fq.readline().strip(); fq.readline(); fq.readline()
            rid = h[1:].split()[0]
            if rid in ids: seqs[rid] = s
    for rid, s in seqs.items(): todas.write(f">{m}|{rid}\n{s}\n")
    for rid in random.sample(sorted(seqs), min(3, len(seqs))): elegidas.write(f">{m}|{rid}\n{seqs[rid]}\n")
    print(f"   {m}: {len(seqs)} lecturas asignadas a Pectinatus")
EOF
echo ">>> Lecturas para BLAST: $(grep -c '>' pectinatus_para_blast.fasta) (en $OUT/pectinatus_para_blast.fasta)"

# --- Remote BLAST against nt
BLASTN=$(command -v blastn || echo blastn)
echo ">>> BLAST remoto contra nt (puede tardar de 10 a 30 minutos)..."
if timeout 3600 "$BLASTN" -query pectinatus_para_blast.fasta -db nt -remote -max_target_seqs 5 -evalue 1e-50 \
     -outfmt "6 qseqid pident length qlen evalue stitle" > blast_nt.tsv 2> blast.log; then
  echo ">>> Mejor coincidencia de cada lectura (identidad %, largo alineado / largo de la lectura, descripción):"
  awk -F'\t' '!vistos[$1]++ { printf "%-28s %5.1f %%  %5d / %-5d  %s\n", $1, $2, $3, $4, substr($6, 1, 90) }' blast_nt.tsv
  echo ">>> Géneros entre los 5 mejores resultados de todas las lecturas:"
  cut -f6 blast_nt.tsv | awk '{ print $1 }' | sort | uniq -c | sort -rn | head -10
else
  echo "El BLAST remoto no funcionó (ver blast.log). Sube pectinatus_para_blast.fasta a https://blast.ncbi.nlm.nih.gov (Nucleotide BLAST, base nt)."
fi
