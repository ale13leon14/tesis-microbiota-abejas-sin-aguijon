#!/usr/bin/env python3
"""
Combine EMU *_rel-abundance.tsv files into species-level tables (relative abundance and counts).
Needed for databases like SILVA that give taxonomy as one 'lineage' column,
where 'emu combine-outputs ... species' fails silently.

Usage: python3 build_combined_table_from_lineage.py <EMU output folder>
"""
import sys
import glob
import os
import pandas as pd

RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
FILAS_ESPECIALES = {"unmapped", "mapped_filtered", "mapped_unclassified"}


def parse_lineage(lineage):
    if pd.isna(lineage) or str(lineage).strip() == "":
        return {r: "" for r in RANKS}
    parts = [p.strip() for p in str(lineage).split(";") if p.strip() != ""]
    parsed = {r: (parts[i] if i < len(parts) else "") for i, r in enumerate(RANKS)}
    if parsed["genus"] and parsed["species"] and not parsed["species"].startswith(parsed["genus"]):
        parsed["species_full"] = f'{parsed["genus"]} {parsed["species"]}'
    else:
        parsed["species_full"] = parsed["species"] or parsed["genus"] or parsed["family"]
    return parsed


def main():
    if len(sys.argv) != 2:
        print("Uso: python3 build_combined_table_from_lineage.py /ruta/a/carpeta_emu")
        sys.exit(1)

    folder = sys.argv[1]
    files = sorted(glob.glob(os.path.join(folder, "*_rel-abundance.tsv")))
    if not files:
        print(f"No se encontraron archivos *_rel-abundance.tsv en {folder}")
        sys.exit(1)

    print(f"Encontrados {len(files)} archivos de muestra.")

    abund_rows, counts_rows = [], []

    for f in files:
        sample = os.path.basename(f).replace("_rel-abundance.tsv", "")
        df = pd.read_csv(f, sep="\t")
        df = df[~df["tax_id"].astype(str).isin(FILAS_ESPECIALES)].copy()

        if "lineage" in df.columns:
            parsed = df["lineage"].apply(parse_lineage).apply(pd.Series)
            df = pd.concat([df.reset_index(drop=True), parsed.reset_index(drop=True)], axis=1)

        key_col = "species_full" if "species_full" in df.columns else "species"

        for _, row in df.iterrows():
            key = row.get(key_col) or row.get("species") or row.get("genus")
            if not key:
                continue
            base = {
                "species": key, "genus": row.get("genus", ""), "family": row.get("family", ""),
                "order": row.get("order", ""), "class": row.get("class", ""),
                "phylum": row.get("phylum", ""), "superkingdom": row.get("superkingdom", ""),
            }
            abund_rows.append({**base, "sample": sample, "abundance": row["abundance"]})
            count_col = "estimated counts" if "estimated counts" in df.columns else None
            if count_col:
                counts_rows.append({**base, "sample": sample, "counts": row[count_col]})

    idx_cols = ["species", "genus", "family", "order", "class", "phylum", "superkingdom"]

    abund_wide = pd.DataFrame(abund_rows).pivot_table(
        index=idx_cols, columns="sample", values="abundance", aggfunc="sum", fill_value=0
    ).reset_index()
    out_abund = os.path.join(folder, "emu-combined-species.tsv")
    abund_wide.to_csv(out_abund, sep="\t", index=False)
    print(f"  {out_abund}  ({len(abund_wide)} especies x {len(files)} muestras)")

    if counts_rows:
        counts_wide = pd.DataFrame(counts_rows).pivot_table(
            index=idx_cols, columns="sample", values="counts", aggfunc="sum", fill_value=0
        ).reset_index()
        out_counts = os.path.join(folder, "emu-combined-species-counts.tsv")
        counts_wide.to_csv(out_counts, sep="\t", index=False)
        print(f"  {out_counts}")

    print("Listo.")


if __name__ == "__main__":
    main()
