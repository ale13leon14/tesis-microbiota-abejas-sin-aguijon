#!/bin/bash
# 16S with a third database, BEExact v2023.01.30 (bee-associated bacteria): does it separate
# Acetilactobacillus from Lactobacillus like the EMU default, or merge them like SILVA?
#   1. Convert BEExact to the files EMU needs for a custom database (fasta, seq2taxid map, taxonomy with one column per rank).
#   2. Build it with emu build-database.
#   3. Run EMU on the trimmed 16S reads (02_qc/trimmed/16S).
#   4. Print a genus summary.
# Writes to 04_taxonomy/databases/EMU_16S/beexact and 03_emu_abundance/16S_beexact; resumes if interrupted.
# Usage (in the environment with emu): bash comprobaciones/02_emu_beexact.sh

set -euo pipefail
PROJ="${TESIS_PROJ:-$HOME/tesis_microbioma_asa}"
BEEX="${BEEXACT_DIR:-$HOME/BEExact/full_database}"   # full_database folder of github.com/bdaisley/BEExact
FASTA_IN="$BEEX/BEEx_v2023.01.30___FL-refs_sequences.fasta"
TAX_IN="$BEEX/BEEx_v2023.01.30___FL-refs_taxonomy.txt"
DBDIR="$PROJ/04_taxonomy/databases/EMU_16S"
SRC="$DBDIR/beexact_fuente"          # prepared input files
DB="$DBDIR/beexact"                  # finished EMU database
OUT="$PROJ/03_emu_abundance/16S_beexact"
THREADS=8
mkdir -p "$SRC" "$OUT"

# --- 1. Prepare the files
if [ ! -f "$DB/species_taxid.fasta" ]; then
  echo ">>> Preparando BEExact para EMU"
  python3 - "$FASTA_IN" "$TAX_IN" "$SRC" <<'EOF'
import sys
fasta_in, tax_in, src = sys.argv[1:]
rangos = ["d", "p", "c", "o", "f", "g", "s"]
lin, ids = {}, {}
seq2tax = []
for linea in open(tax_in, encoding="utf-8"):
    if not linea.strip(): continue
    acc, tax = linea.rstrip("\n").split("\t")[:2]
    niv = {r: "" for r in rangos}
    for parte in tax.strip().strip(";").split(";"):
        if "__" in parte:
            r, nombre = parte.split("__", 1)
            if r in niv: niv[r] = nombre.replace("_", " ").strip()
    clave = tuple(niv[r] for r in rangos)
    if clave not in ids: ids[clave] = len(ids) + 1          # one id per species (full lineage)
    lin[acc] = ids[clave]
# fasta with short names (BX codes) to match seq2taxid.map
n = 0
with open(f"{src}/secuencias.fasta", "w") as fo:
    escribir = False
    for linea in open(fasta_in, encoding="utf-8"):
        if linea.startswith(">"):
            acc = linea[1:].split()[0]
            escribir = acc in lin
            if escribir: fo.write(f">{acc}\n"); seq2tax.append((acc, lin[acc])); n += 1
        elif escribir:
            fo.write(linea)
with open(f"{src}/seq2taxid.map", "w") as f:
    for acc, t in seq2tax: f.write(f"{acc}\t{t}\n")
with open(f"{src}/taxonomy.tsv", "w") as f:
    f.write("tax_id\tspecies\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\n")
    for (d, p, c, o, fa, g, s), t in sorted(ids.items(), key=lambda x: x[1]):
        f.write(f"{t}\t{s}\t{g}\t{fa}\t{o}\t{c}\t{p}\t{d}\n")
acet = [k for k in ids if k[5] == "Acetilactobacillus"]
print(f"   {n} secuencias, {len(ids)} taxones; Acetilactobacillus: {acet}")
EOF
  echo ">>> Construyendo la base de EMU"
  cd "$DBDIR"
  emu build-database beexact --sequences "$SRC/secuencias.fasta" --seq2tax "$SRC/seq2taxid.map" --taxonomy-list "$SRC/taxonomy.tsv"
  ls -lh "$DB"
fi

# --- 2. EMU with BEExact
cd "$PROJ"
echo ">>> EMU 16S con BEExact -> $OUT"
for F in 02_qc/trimmed/16S/*_trimmed.fastq; do
  N=$(basename "$F" _trimmed.fastq)
  [ -f "$OUT/${N}_rel-abundance.tsv" ] && continue
  emu abundance "$F" --db "$DB" --type map-ont --keep-counts \
    --output-dir "$OUT" --output-basename "$N" --threads "$THREADS" > /dev/null 2>&1
  echo "   $N listo"
done

# --- 3. Genus summary (the 20 analysed samples)
python3 - "$OUT" <<'EOF'
import sys, glob, os, csv
from collections import defaultdict
out = sys.argv[1]; excluir = {"J3ME1", "ZME1"}
interes = ["Lactobacillus", "Acetilactobacillus", "Bombilactobacillus", "Apilactobacillus", "Bombella", "Snodgrassella",
           "Gilliamella", "Floricoccus", "Lactococcus", "Pectinatus", "Enterobacter", "Pantoea"]
prop = []; sin = []
for f in sorted(glob.glob(f"{out}/*_rel-abundance.tsv")):
    m = os.path.basename(f).replace("_rel-abundance.tsv", "")
    if m in excluir: continue
    filas = list(csv.DictReader(open(f), delimiter="\t"))
    col = [c for c in filas[0] if "estimated counts" in c][0]
    g = defaultdict(float); tot = 0; na = 0
    for r in filas:
        c = float(r[col] or 0); tot += c
        if r["tax_id"] in ("unassigned", "unmapped", "mapped_unclassified", "mapped_filtered"): na += c; continue
        g[r.get("genus") or "Sin asignar"] += c
    s = sum(g.values()); prop.append({k: v / s for k, v in g.items()}); sin.append(100 * na / tot if tot else 0)
n = len(prop)
media = lambda k: 100 * sum(p.get(k, 0) for p in prop) / n
muestras = lambda k: sum(p.get(k, 0) > 0 for p in prop)
print(f"\nBEExact: {n} muestras; lecturas sin clasificar: mediana {sorted(sin)[n // 2]:.1f} %")
print("Géneros de interés (media % y número de muestras):")
for k in interes: print(f"   {k:20s} {media(k):6.2f} %  {muestras(k):2d}")
todos = sorted({k for p in prop for k in p}, key=media, reverse=True)[:12]
print("Los 12 géneros más abundantes:")
for k in todos: print(f"   {k:20s} {media(k):6.2f} %  {muestras(k):2d}")
EOF
