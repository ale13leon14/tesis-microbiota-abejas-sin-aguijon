#!/usr/bin/env python3
"""
Per-sample classification summary from EMU *_rel-abundance.tsv files: unmapped,
mapped_filtered, mapped_unclassified and classified to species.
Uses 'estimated counts' (the 'abundance' of those special rows is always 0).

Usage: python3 classification_summary.py <EMU output folder>
"""
import sys
import glob
import os
import pandas as pd

FILAS_ESPECIALES = ["unmapped", "mapped_filtered", "mapped_unclassified"]
COUNT_COL_CANDIDATOS = ["estimated counts", "estimated_counts"]


def main():
    if len(sys.argv) != 2:
        print("Uso: python3 classification_summary.py /ruta/a/carpeta_emu")
        sys.exit(1)

    folder = sys.argv[1]
    files = sorted(glob.glob(os.path.join(folder, "*_rel-abundance.tsv")))
    if not files:
        print(f"No se encontraron archivos *_rel-abundance.tsv en {folder}")
        sys.exit(1)

    rows = []
    for f in files:
        sample = os.path.basename(f).replace("_rel-abundance.tsv", "")
        df = pd.read_csv(f, sep="\t")
        count_col = next((c for c in COUNT_COL_CANDIDATOS if c in df.columns), None)
        if count_col is None:
            print(f"  [!] {sample}: no encontré columna de conteos, se omite")
            continue

        total = df[count_col].sum()
        especiales = df[df["tax_id"].astype(str).isin(FILAS_ESPECIALES)]
        especie = df[~df["tax_id"].astype(str).isin(FILAS_ESPECIALES)]

        unmapped = especiales.loc[especiales["tax_id"] == "unmapped", count_col].sum()
        filtered = especiales.loc[especiales["tax_id"] == "mapped_filtered", count_col].sum()
        unclass = especiales.loc[especiales["tax_id"] == "mapped_unclassified", count_col].sum()
        classified = especie[count_col].sum()

        rows.append({
            "sample": sample,
            "total_reads": round(total, 1),
            "pct_unmapped": round(100 * unmapped / total, 1) if total else 0,
            "pct_filtered": round(100 * filtered / total, 1) if total else 0,
            "pct_mapped_unclassified": round(100 * unclass / total, 1) if total else 0,
            "pct_classified_species": round(100 * classified / total, 1) if total else 0,
        })

    summary = pd.DataFrame(rows).sort_values("sample")
    out = os.path.join(folder, "classification_summary.tsv")
    summary.to_csv(out, sep="\t", index=False)

    print(summary.to_string(index=False))
    print(f"\nGuardado en: {out}")
    print(f"\nPromedio clasificado a especie: {summary['pct_classified_species'].mean():.1f}%")
    print(f"Promedio mapeado pero sin clasificar: {summary['pct_mapped_unclassified'].mean():.1f}%")
    print(f"Promedio sin mapear (unmapped): {summary['pct_unmapped'].mean():.1f}%")


if __name__ == "__main__":
    main()
