#!/bin/bash

# Step 0: build the accession lists from the metadata TSVs in metadata/study_metadata/.

# Writes, for each study, an SRR list for fondue and an accessions TSV with host info,
# plus config_blocks.sh with the blocks for config.sh.
# Expected columns (extra NCBI columns are ignored):
#   Run, Sample Name, Study_id, BioProject, Host_species, Host_genus,
#   geo_loc_name_country, geo_loc_name_country_continent, Amplicon_region
# Usage: bash 1_download_qc/00_prepare_accessions.sh

set -euo pipefail

METADATA_DIR=~/stingless_bee_core_microbiome/metadata/study_metadata
ACCESSIONS_DIR=~/stingless_bee_core_microbiome/accessions
mkdir -p $ACCESSIONS_DIR

echo "STEP 0 — Preparing accessions"
echo ""

# Stop if there are no TSV files
if [ -z "$(ls $METADATA_DIR/*.tsv 2>/dev/null)" ]; then
    echo "ERROR: No TSV files found in $METADATA_DIR"
    echo "Copy your metadata files first:"
    echo "  cp /mnt/c/Users/<usuario>/.../Metadata/*.tsv $METADATA_DIR/"
    exit 1
fi

echo "Reading TSVs from: $METADATA_DIR"
echo ""

python3 << 'PYEOF'
import os, csv
from collections import Counter

METADATA_DIR   = os.path.expanduser(
    "~/stingless_bee_core_microbiome/metadata/study_metadata")
ACCESSIONS_DIR = os.path.expanduser(
    "~/stingless_bee_core_microbiome/accessions")

# --- Columns expected in the TSVs (a missing one gives a warning, not an error)
REQUIRED_COLS = [
    "Run",                           # SRR accession number
    "Study_id",                      # your study label (S1, S4, S10_KWONG_A...)
    "BioProject",                    # NCBI BioProject ID
    "Host_species",                  # full species name
    "Host_genus",                    # genus only
    "geo_loc_name_country",          # country
    "geo_loc_name_country_continent",# continent/region
    "Amplicon_region",               # V4, V3V4, V1V3, etc.
]

# --- Find all TSV files
tsv_files = sorted([
    f for f in os.listdir(METADATA_DIR)
    if f.endswith('.tsv')
])

print(f"Found {len(tsv_files)} TSV files:")
for f in tsv_files:
    print(f"  {f}")
print()

all_studies = {}  # study_id -> list of row dicts

# --- Read each TSV
for filename in tsv_files:
    filepath = os.path.join(METADATA_DIR, filename)

    with open(filepath, 'r', encoding='utf-8-sig') as f:
        reader  = csv.DictReader(f, delimiter='\t')
        headers = reader.fieldnames or []

        # Warn about missing columns
        missing = [c for c in REQUIRED_COLS if c not in headers]
        if missing:
            print(f"  WARNING in {filename}: missing columns {missing}")
            print(f"  Available columns: {headers[:10]}...")

        rows = []
        for row in reader:
            srr = str(row.get("Run", "")).strip()

            # Skip rows that are not SRA run accessions
            if not srr.startswith(("SRR", "ERR", "DRR")):
                continue

            rows.append({
                "run":        srr,
                "study_id":   str(row.get("Study_id",    "")).strip(),
                "bioproject": str(row.get("BioProject",   "")).strip(),
                "host_sp":    str(row.get("Host_species", "")).strip(),
                "host_gen":   str(row.get("Host_genus",   "")).strip(),
                "country":    str(row.get("geo_loc_name_country",          "")).strip(),
                "continent":  str(row.get("geo_loc_name_country_continent","")).strip(),
                "amplicon":   str(row.get("Amplicon_region", "")).strip(),
            })

        if not rows:
            print(f"  WARNING: {filename} has no valid SRR rows — skipping")
            continue

        # Study_id from the table, or the file name if it is empty
        study_id = rows[0]["study_id"] or filename.replace(".tsv", "")

        # Merge files that share a study_id
        if study_id in all_studies:
            all_studies[study_id].extend(rows)
            print(f"  [{study_id}] merged {len(rows)} more rows from {filename}")
        else:
            all_studies[study_id] = rows
            print(f"  [{study_id}] {len(rows)} accessions | "
                  f"{rows[0]['bioproject']} | {rows[0]['amplicon']}")

print()
print("=" * 65)
print("PROCESSING STUDIES")
print("=" * 65)

# --- Build the config.sh block file
config_lines = [
    "# " + "=" * 63,
    "# AUTO-GENERATED — paste into config/config.sh",
    "# Fill in PRIMER_F and PRIMER_R for each study (check the paper)",
    "# Update TRUNC_F and TRUNC_R after Step 2 quality check",
    "# " + "=" * 63,
    "",
    f"STUDIES=({' '.join(sorted(all_studies.keys()))})",
    "",
]

for study_id in sorted(all_studies.keys()):
    rows       = all_studies[study_id]
    bioproject = rows[0]["bioproject"]
    amplicon   = rows[0]["amplicon"]

    # 1. SRR list for fondue (used by step 1)
    srr_file = os.path.join(ACCESSIONS_DIR, f"{study_id}_SRR_list.tsv")
    with open(srr_file, 'w') as f:
        f.write("id\n")
        for r in rows:
            f.write(f"{r['run']}\n")

    # 2. Accessions with host info (for checking)
    acc_file = os.path.join(ACCESSIONS_DIR, f"{study_id}_accessions.tsv")
    with open(acc_file, 'w') as f:
        f.write("run_accession\tstudy_id\tbioproject\t"
                "host_species\thost_genus\tcountry\tcontinent\tamplicon_region\n")
        for r in rows:
            f.write(
                f"{r['run']}\t{r['study_id']}\t{r['bioproject']}\t"
                f"{r['host_sp']}\t{r['host_gen']}\t{r['country']}\t"
                f"{r['continent']}\t{r['amplicon']}\n"
            )

    # 3. Summary
    host_counts    = Counter(r['host_sp']  for r in rows if r['host_sp'])
    country_counts = Counter(r['country']  for r in rows if r['country'])

    print(f"\n[{study_id}] {bioproject} | {amplicon} | {len(rows)} samples")
    print(f"  Species:")
    for sp, n in sorted(host_counts.items()):
        print(f"    {sp}: {n}")
    print(f"  Countries: {dict(sorted(country_counts.items()))}")
    print(f"  Saved: {srr_file}")

    # 4. config.sh block for this study
    config_lines += [
        f"# ── {study_id} | {bioproject} | {amplicon} " + "─" * 15,
        f"{study_id}_ACCESSIONS=(",
    ]
    for r in rows:
        config_lines.append(
            f"    {r['run']}  # {r['host_sp']} ({r['country']})"
        )
    config_lines += [
        ")",
        f'{study_id}_PRIMER_F="FILL_IN"        # check the paper',
        f'{study_id}_PRIMER_R="FILL_IN"        # check the paper',
        f'{study_id}_TRUNC_F=230               # update after Step 2',
        f'{study_id}_TRUNC_R=200               # update after Step 2',
        f'{study_id}_TRIM_LEFT_F=0',
        f'{study_id}_TRIM_LEFT_R=0',
        f'{study_id}_REGION="{amplicon}"',
        "",
    ]

# --- Save config_blocks.sh
config_out = os.path.join(ACCESSIONS_DIR, "config_blocks.sh")
with open(config_out, 'w') as f:
    f.write('\n'.join(config_lines))

# --- Final summary
total_acc = sum(len(r) for r in all_studies.values())
print()
print("=" * 65)
print(f"Studies processed : {len(all_studies)}")
print(f"Total accessions  : {total_acc}")
print()
print("Files generated:")
print("  accessions/*_SRR_list.tsv    → input for fondue (Step 1)")
print("  accessions/*_accessions.tsv  → reference with host info")
print("  accessions/config_blocks.sh  → paste into config/config.sh")
print()
print("NEXT STEPS:")
print("  1. Open accessions/config_blocks.sh")
print("  2. Fill in every FILL_IN with the correct primer sequences")
print("  3. Paste the content into config/config.sh")
print("  4. Run: bash scripts/01_setup_and_download.sh")
print("=" * 65)
PYEOF

echo ""
echo "STEP 0 COMPLETE — $(date)"
echo "Next: bash scripts/01_setup_and_download.sh"
