#!/usr/bin/env python3
# Check the Pinos et al. download (PRJNA1294982): missing files, metadata columns (is the bee
# group given per sample?), number of samples, read length and whether V4 primers are still present.
# Reads the .qza files directly (they are zip files), so only pandas is needed.
# Run in WSL: python3 analisis_complementarios/03_revisar_pinos.py

import os, re, gzip, zipfile, statistics
import pandas as pd

D = os.path.expanduser("~/stingless_bee_core_microbiome/raw_data/S12_PINOS/fondue")
OUT = os.path.expanduser("~/stingless_bee_core_microbiome/raw_data/S12_PINOS")
pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 60)

# 1. Downloaded files
print("1. Archivos en", D)
for f in sorted(os.listdir(D)):
    print(f"   {f:30s} {os.path.getsize(os.path.join(D, f)) / 1e6:10.1f} MB")


def tabla_de_qza(nombre):
    z = zipfile.ZipFile(os.path.join(D, nombre))
    tsv = [n for n in z.namelist() if "/data/" in n and n.endswith(".tsv")]
    if not tsv:
        return None
    df = pd.read_csv(z.open(tsv[0]), sep="\t", dtype=str, comment=None)
    return df[~df.iloc[:, 0].astype(str).str.startswith("#")]


if os.path.exists(os.path.join(D, "failed_runs.qza")):
    fr = tabla_de_qza("failed_runs.qza")
    print(f"   Corridas que fallaron: {0 if fr is None else len(fr)}")
    if fr is not None and len(fr):
        print(fr.head(10).to_string(index=False))

# 2. Metadata
meta = tabla_de_qza("metadata.qza")
meta.to_csv(f"{OUT}/pinos_metadata_completa.tsv", sep="\t", index=False)
print(f"\n2. Metadata: {len(meta)} filas y {meta.shape[1]} columnas (guardada en pinos_metadata_completa.tsv)")
print("   Columnas:", ", ".join(meta.columns))
pistas = re.compile(r"host|organism|isolate|scientific|taxon|genus|species|tribe|title|library name|sample name|lat|lon|elev|alt|geo", re.I)
for c in [c for c in meta.columns if pistas.search(c)]:
    vc = meta[c].value_counts(dropna=False)
    print(f"\n   [{c}]  {len(vc)} valores distintos")
    print("   " + vc.head(25).to_string().replace("\n", "\n   "))

# 3-4. Reads and primers
z = zipfile.ZipFile(os.path.join(D, "paired_reads.qza"))
fq = sorted(n for n in z.namelist() if n.endswith(".fastq.gz"))
r1 = [n for n in fq if "_R1_" in n or n.endswith("_1.fastq.gz")]
r2 = [n for n in fq if "_R2_" in n or n.endswith("_2.fastq.gz")]
print(f"\n3. Lecturas pareadas: {len(fq)} archivos FASTQ ({len(r1)} R1 y {len(r2)} R2)")

F515 = re.compile(r"GTG[CT]CAGC[AC]GCCGCGGTAA")
R806 = re.compile(r"GGACTAC[ACT][ACG]GGGT[AT]TCTAAT")


def revisar(nombre, patron, n=2000):
    largos, con = [], 0
    with gzip.open(z.open(nombre), "rt") as h:
        for i, linea in enumerate(h):
            if i // 4 >= n:
                break
            if i % 4 == 1:
                s = linea.strip(); largos.append(len(s))
                if patron.search(s[:35]):
                    con += 1
    return statistics.median(largos), 100 * con / max(len(largos), 1)


print("\n4. Primeras 2000 lecturas de 5 muestras: largo mediano y % con el cebador al inicio")
for a, b in list(zip(r1, r2))[:5]:
    l1, p1 = revisar(a, F515); l2, p2 = revisar(b, R806)
    print(f"   {os.path.basename(a)[:28]:28s} R1: {l1:.0f} pb, 515F {p1:5.1f} %   R2: {l2:.0f} pb, 806R {p2:5.1f} %")
