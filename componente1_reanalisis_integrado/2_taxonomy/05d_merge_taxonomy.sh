#!/bin/bash
# Step 5d: merge BEExact and SILVA. BEExact is used when its confidence is >= 0.80, otherwise SILVA.
# BEExact placeholder IDs (gbxid/sbxid) become readable names with their family.

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate qiime2-amplicon-2025.10

BASE="$HOME/stingless_bee_core_microbiome"
LOG="$BASE/logs/merge_taxonomy.log"
CONFIDENCE=0.80

echo "=== MERGE TAXONOMY BEExact + SILVA ===" | tee "$LOG"
echo "Cutoff confidence: $CONFIDENCE" | tee -a "$LOG"
echo "$(date)" | tee -a "$LOG"

for STUDY in S1 S2 S4 S5 S6 S7 S8 S9 S10_KWONG_A S10_KWONG_WK S11; do

  echo "" | tee -a "$LOG"
  echo "=== $STUDY ===" | tee -a "$LOG"

  BEEXACT_QZA="$BASE/qiime2/${STUDY}/beexact/taxonomy.qza"
  SILVA_QZA="$BASE/qiime2/${STUDY}/taxonomy.qza"
  OUT_DIR="$BASE/qiime2/${STUDY}/taxonomy_merged"
  mkdir -p "$OUT_DIR"

  # Export both taxonomies as TSV
  qiime tools export \
    --input-path "$BEEXACT_QZA" \
    --output-path "$OUT_DIR/beexact_exported/" \
    2>>"$LOG"

  qiime tools export \
    --input-path "$SILVA_QZA" \
    --output-path "$OUT_DIR/silva_exported/" \
    2>>"$LOG"

  # Merge in Python
  python3 << PYEOF
import pandas as pd
import os
import re

study     = "$STUDY"
out_dir   = "$OUT_DIR"
cutoff    = float("$CONFIDENCE")

bx  = pd.read_csv(f"{out_dir}/beexact_exported/taxonomy.tsv",
                   sep="\t", index_col=0)
sl  = pd.read_csv(f"{out_dir}/silva_exported/taxonomy.tsv",
                   sep="\t", index_col=0)

# Rename columns
bx.columns  = ["Taxon_BEExact",  "Confidence_BEExact"]
sl.columns  = ["Taxon_SILVA",    "Confidence_SILVA"]

# Join by ASV ID
merged = bx.join(sl, how="outer")

# Merge rule
def pick_taxonomy(row):
    bx_conf = float(row["Confidence_BEExact"]) \
              if pd.notna(row["Confidence_BEExact"]) else 0.0
    if bx_conf >= cutoff:
        return pd.Series({
            "Taxon":      row["Taxon_BEExact"],
            "Confidence": bx_conf,
            "Source":     "BEExact"
        })
    else:
        return pd.Series({
            "Taxon":      row["Taxon_SILVA"],
            "Confidence": float(row["Confidence_SILVA"])
                          if pd.notna(row["Confidence_SILVA"]) else 0.0,
            "Source":     "SILVA"
        })

result = merged.apply(pick_taxonomy, axis=1)

# --- BEExact placeholder IDs (gbxid/sbxid/fbxid/obxid)
# Unnamed lineages become "<known family>_sp(<id>)".
def clean_gbxid_names(taxon_string):
    if not isinstance(taxon_string, str):
        return taxon_string

    parts = taxon_string.split(";")

    # Closest family that is not itself a placeholder
    family = ""
    for p in parts:
        p_clean = p.strip()
        if p_clean.startswith("f__") and not re.search(r"fbxid", p_clean):
            fam_name = p_clean.replace("f__", "").strip()
            if fam_name and fam_name != "__":
                family = fam_name

    new_parts = []
    for p in parts:
        p_clean = p.strip()

        # gbxid genus
        gbxid_match = re.search(r"g__(gbxid\d+)", p_clean)
        if gbxid_match:
            gbxid = gbxid_match.group(1)
            if family:
                new_parts.append(f"g__{family}_sp({gbxid})")
            else:
                new_parts.append(f"g__Unresolved_sp({gbxid})")
            continue

        # sbxid species (can come as "gbxidXXXX_sbxidYYYY")
        sbxid_match = re.search(r"s__\w*sbxid\d+", p_clean)
        if sbxid_match:
            sbxid_clean = re.sub(r"gbxid\d+_", "", sbxid_match.group(0))
            sbxid_clean = sbxid_clean.replace("s__", "")
            if family:
                new_parts.append(f"s__{family}_sp({sbxid_clean})")
            else:
                new_parts.append(f"s__Unresolved_sp({sbxid_clean})")
            continue

        # obxid order or fbxid family
        obxid_match = re.search(r"o__(obxid\d+)", p_clean)
        if obxid_match:
            new_parts.append(f"o__Unresolved_order({obxid_match.group(1)})")
            continue

        fbxid_match = re.search(r"f__(fbxid\d+)", p_clean)
        if fbxid_match:
            new_parts.append(f"f__Unresolved_family({fbxid_match.group(1)})")
            continue

        new_parts.append(p_clean)

    return ";".join(new_parts)

# Only rows taken from BEExact
mask_beexact = result["Source"] == "BEExact"
result.loc[mask_beexact, "Taxon"] = result.loc[mask_beexact, "Taxon"].apply(clean_gbxid_names)

# Summary
n_total   = len(result)
n_beexact = (result["Source"] == "BEExact").sum()
n_silva   = (result["Source"] == "SILVA").sum()
n_gbxid   = result["Taxon"].astype(str).str.contains(r"\(gbxid|\(sbxid|\(obxid|\(fbxid", regex=True).sum()

print(f"  {study}: {n_total} ASVs total")
print(f"    BEExact (>={cutoff}): {n_beexact} ({n_beexact/n_total*100:.1f}%)")
print(f"    SILVA   (<{cutoff}):  {n_silva}   ({n_silva/n_total*100:.1f}%)")
print(f"    Unresolved lineages (gbxid/sbxid/etc): {n_gbxid}")

# Save the merged taxonomy in QIIME 2 format
taxonomy_out = result[["Taxon", "Confidence"]].copy()
taxonomy_out.index.name = "Feature ID"
taxonomy_out.to_csv(f"{out_dir}/taxonomy_merged.tsv", sep="\t")

# Also save the Source column
result.index.name = "Feature ID"
result.to_csv(f"{out_dir}/taxonomy_merged_annotated.tsv", sep="\t")

print(f"  ✓ Guardado en {out_dir}/taxonomy_merged.tsv")
PYEOF

  # Import the merged taxonomy into QIIME 2
  rm -f "$OUT_DIR/taxonomy_merged.qza"
  
  qiime tools import \
    --type "FeatureData[Taxonomy]" \
    --input-format TSVTaxonomyFormat \
    --input-path "$OUT_DIR/taxonomy_merged.tsv" \
    --output-path "$OUT_DIR/taxonomy_merged.qza" \
    2>>"$LOG"

  echo "  ✓ $STUDY merged taxonomy imported into QIIME 2" | tee -a "$LOG"

done

echo "" | tee -a "$LOG"
echo "=== FINAL CHECK ===" | tee -a "$LOG"
for STUDY in S1 S2 S4 S5 S6 S7 S8 S9 S10_KWONG_A S10_KWONG_WK S11; do
  QZA="$BASE/qiime2/${STUDY}/taxonomy_merged/taxonomy_merged.qza"
  TSV="$BASE/qiime2/${STUDY}/taxonomy_merged/taxonomy_merged_annotated.tsv"
  OK=$([ -f "$QZA" ] && echo "✓" || echo "✗")
  echo "  $OK $STUDY" | tee -a "$LOG"
done

echo "" | tee -a "$LOG"
echo "=== DONE $(date) ===" | tee -a "$LOG"
echo "Next: 05e_regenerate_genus_tables.sh" | tee -a "$LOG"
