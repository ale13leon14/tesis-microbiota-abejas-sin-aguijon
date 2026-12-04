#!/usr/bin/env python3
# Fraction of ASVs and reads without a reference in Tax4Fun2. Tax4Fun2 BLASTs each ASV against Ref99NR
# (ref_blast.txt) and only uses hits with >= 97 % identity. Also prints useful lines from its log, if any.
# Run in WSL: python3 analisis_complementarios/09_tax4fun2_sin_referencia.py

import os, glob
import pandas as pd

PROJECT = os.environ.get("BEE_PROJECT", os.path.expanduser("~/stingless_bee_core_microbiome"))
T4F = os.path.join(PROJECT, "tax4fun2_bacterial")
STUDIES = ["S1", "S2", "S4", "S5", "S6", "S7", "S8", "S9", "S10_KWONG_A", "S10_KWONG_WK", "S11"]
IDENT = 97.0

filas = []
for s in STUDIES:
    tab = pd.read_csv(f"{T4F}/input/{s}/{s}_OTU_table.csv", sep="\t", index_col=0)
    lect = tab.sum(axis=1)
    blast = glob.glob(f"{T4F}/output/{s}/**/ref_blast.txt", recursive=True)
    if not blast:
        print(f"x {s}: no encontré ref_blast.txt en {T4F}/output/{s}"); continue
    b = pd.read_csv(blast[0], sep="\t", header=None, usecols=[0, 2], names=["asv", "identidad"])
    con_ref = set(b.loc[b["identidad"] >= IDENT, "asv"].astype(str))
    tiene = lect.index.astype(str).isin(con_ref)
    filas.append(dict(estudio=s, ASV=len(lect), ASV_sin_referencia_pct=round(100 * (~tiene).mean(), 1),
                      lecturas_sin_referencia_pct=round(100 * lect[~tiene].sum() / lect.sum(), 1)))
    for log in glob.glob(f"{T4F}/output/{s}/**/logfile*.txt", recursive=True):
        utiles = [l.strip() for l in open(log, encoding="utf-8", errors="ignore") if "%" in l or "unknown" in l.lower()]
        if utiles:
            print(f"   {s} ({os.path.basename(log)}): " + " | ".join(utiles[:4]))

r = pd.DataFrame(filas)
print("\nSecuencias sin referencia en Ref99NR con identidad >= 97 % (no aportan a la predicción funcional)")
print(r.to_string(index=False))
tot = r.copy()
print(f"\nMediana entre estudios: {r['ASV_sin_referencia_pct'].median():.1f} % de los ASV y "
      f"{r['lecturas_sin_referencia_pct'].median():.1f} % de las lecturas")
r.to_csv(f"{PROJECT}/results/rerun_2026/revision_jurado/tax4fun2_sin_referencia.csv", index=False)
