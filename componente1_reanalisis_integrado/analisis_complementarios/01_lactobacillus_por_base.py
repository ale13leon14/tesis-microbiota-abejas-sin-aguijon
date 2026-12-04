#!/usr/bin/env python3
# How much of Lactobacillus comes from BEExact and how much from SILVA 138.1?
# SILVA 138.1 still lumps several current genera into Lactobacillus (Bombilactobacillus,
# Apilactobacillus, Acetilactobacillus...). If most Lactobacillus comes from BEExact, the core is not affected.
# Uses existing files only (pandas, no QIIME 2):
#   tax4fun2_bacterial/input/<study>/<study>_OTU_table.csv              bacterial ASVs of the 509 samples
#   qiime2/<study>/taxonomy_merged/taxonomy_merged_annotated.tsv       taxonomy of each ASV and its source
# Run in WSL: python3 analisis_complementarios/01_lactobacillus_por_base.py

import os, re
import pandas as pd

PROJECT = os.environ.get("BEE_PROJECT", os.path.expanduser("~/stingless_bee_core_microbiome"))
STUDIES = ["S1", "S2", "S4", "S5", "S6", "S7", "S8", "S9", "S10_KWONG_A", "S10_KWONG_WK", "S11"]
OUT = os.path.join(PROJECT, "results", "rerun_2026", "revision_jurado")
os.makedirs(OUT, exist_ok=True)
LAB = ["Lactobacillus", "Bombilactobacillus", "Apilactobacillus", "Acetilactobacillus", "Fructobacillus",
       "Lactiplantibacillus", "Lacticaseibacillus", "Limosilactobacillus", "Ligilactobacillus",
       "Latilactobacillus", "Leuconostoc", "Weissella"]
CORE = ["Lactobacillus", "Bifidobacterium", "Bombella", "Acetilactobacillus", "Bombilactobacillus"]


def genero(t):
    """Saca el nombre del género (g__) de una cadena taxonómica."""
    if not isinstance(t, str):
        return "Sin asignar"
    m = re.search(r"g__([^;]*)", t)
    g = m.group(1).strip() if m else ""
    return g if g and g != "__" else "Sin género"


asv, por_muestra = [], []
for s in STUDIES:
    tab = pd.read_csv(f"{PROJECT}/tax4fun2_bacterial/input/{s}/{s}_OTU_table.csv", sep="\t", index_col=0)
    tm = f"{PROJECT}/qiime2/{s}/taxonomy_merged"
    tax = pd.read_csv(f"{tm}/taxonomy_merged_annotated.tsv", sep="\t", index_col=0)[["Taxon", "Source"]]
    bx = pd.read_csv(f"{tm}/beexact_exported/taxonomy.tsv", sep="\t", index_col=0).iloc[:, :2]
    bx.columns = ["Taxon_BEExact", "Confidence_BEExact"]
    sl = pd.read_csv(f"{tm}/silva_exported/taxonomy.tsv", sep="\t", index_col=0).iloc[:, :1]
    sl.columns = ["Taxon_SILVA"]
    tax = tax.join(bx).join(sl).reindex(tab.index)
    if tax["Source"].isna().any():
        print(f"  ojo {s}: {tax['Source'].isna().sum()} ASV sin taxonomía")
    d = pd.DataFrame({"estudio": s, "lecturas": tab.sum(axis=1),
                      "genero_final": tax["Taxon"].map(genero), "base": tax["Source"],
                      "genero_beexact": tax["Taxon_BEExact"].map(genero),
                      "confianza_beexact": pd.to_numeric(tax["Confidence_BEExact"], errors="coerce"),
                      "genero_silva": tax["Taxon_SILVA"].map(genero)})
    asv.append(d)
    es_lacto = d["genero_final"] == "Lactobacillus"
    por_muestra.append(pd.DataFrame({
        "sample": tab.columns, "estudio": s,
        "lacto_beexact": tab[es_lacto & (d["base"] == "BEExact")].sum().values,
        "lacto_silva": tab[es_lacto & (d["base"] == "SILVA")].sum().values}))
    print(f"ok {s}: {tab.shape[1]} muestras, {tab.shape[0]} ASV")

asv = pd.concat(asv)
pd.concat(por_muestra).to_csv(f"{OUT}/lacto_por_muestra.csv", index=False)

# 1. Core genera: ASVs and reads from each database
res = (asv[asv["genero_final"].isin(CORE)]
       .groupby(["genero_final", "base"]).agg(ASV=("lecturas", "size"), lecturas=("lecturas", "sum"))
       .reset_index())
res["pct_lecturas"] = (100 * res["lecturas"] / res.groupby("genero_final")["lecturas"].transform("sum")).round(1)
res.to_csv(f"{OUT}/nucleo_por_base.csv", index=False)

# 2. Lactobacillus by study
lac = asv[asv["genero_final"] == "Lactobacillus"]
por_est = lac.pivot_table(index="estudio", columns="base", values="lecturas", aggfunc="sum", fill_value=0)
por_est["pct_SILVA"] = (100 * por_est.get("SILVA", 0) / por_est.sum(axis=1)).round(1)
por_est.to_csv(f"{OUT}/lactobacillus_por_estudio.csv")

# 3. ASVs that SILVA called Lactobacillus: what BEExact said (confidence < 0.80)
sil = lac[lac["base"] == "SILVA"]
alt = (sil.groupby("genero_beexact").agg(ASV=("lecturas", "size"), lecturas=("lecturas", "sum"),
                                        confianza_media=("confianza_beexact", "mean"))
       .sort_values("lecturas", ascending=False).round(3))
alt.to_csv(f"{OUT}/lacto_silva_segun_beexact.csv")

# 4. ASVs that BEExact put in another lactic acid genus: what SILVA said
bx_lab = asv[(asv["base"] == "BEExact") & asv["genero_final"].isin(LAB)]
cruz = (bx_lab.groupby(["genero_final", "genero_silva"])["lecturas"].sum()
        .reset_index().sort_values(["genero_final", "lecturas"], ascending=[True, False]))
cruz.to_csv(f"{OUT}/beexact_vs_silva_bacterias_lacticas.csv", index=False)

pd.set_option("display.width", 200)
print("\n1. Núcleo: lecturas según la base que asignó el género")
print(res.to_string(index=False))
print("\n2. Lactobacillus por estudio (lecturas)")
print(por_est.to_string())
print("\n3. ASV que SILVA llamó Lactobacillus, según BEExact (confianza < 0,80)")
print(alt.head(10).to_string())
print("\n4. Bacterias lácticas asignadas por BEExact y cómo las llamaba SILVA")
print(cruz.to_string(index=False))
print(f"\nGuardado en {OUT}")
