#!/bin/bash
# Step 0 (optional): get SRR accessions and host names from NCBI for each BioProject.
# Writes an accessions TSV per study and a block to paste into config/config.sh.
# Needs entrez-direct (conda install -c bioconda entrez-direct).
# Usage: bash 1_download_qc/00_fetch_accessions_entrez.sh

set -euo pipefail

# --- BioProject IDs and study labels (edit)
declare -A BIOPROJECTS
BIOPROJECTS=(
    [S1]="PRJNA896876"
    [S4]="PRJNA755739"
    # Add more as [S5]="PRJNA..."
)

# --- Settings
EMAIL="your@email.com"   # required by NCBI
OUTDIR=~/stingless_bee_core_microbiome/accessions
mkdir -p $OUTDIR

# --- Check that entrez-direct is installed
if ! command -v esearch &> /dev/null; then
    echo "ERROR: entrez-direct not found."
    echo "Install with: conda install -c bioconda entrez-direct -y"
    exit 1
fi

export NCBI_API_KEY=""   # optional NCBI API key, for faster queries
                          # Free key: https://www.ncbi.nlm.nih.gov/account/

echo "=============================="
echo "Fetching accessions from NCBI"
echo "=============================="
echo ""

for study in "${!BIOPROJECTS[@]}"; do
    bioproject=${BIOPROJECTS[$study]}
    outfile=$OUTDIR/${study}_accessions.tsv
    logfile=$OUTDIR/${study}_fetch.log

    echo "[$study] Fetching $bioproject..."

    # Download the run table from NCBI SRA
    esearch -db sra -query "${bioproject}[BioProject]" \
        | efetch -format runinfo \
        > $OUTDIR/${study}_runinfo_raw.csv \
        2> $logfile

    # Stop if nothing came back
    n_raw=$(wc -l < $OUTDIR/${study}_runinfo_raw.csv)
    if [ "$n_raw" -lt 2 ]; then
        echo "  WARNING: No results found for $bioproject"
        echo "  Check the BioProject ID and try again"
        continue
    fi

    echo "  Raw runinfo: $n_raw lines"

    # Keep the useful columns of the run table

    python3 << PYEOF
import csv
import sys

infile  = "$OUTDIR/${study}_runinfo_raw.csv"
outfile = "$outfile"

rows = []
with open(infile, 'r') as f:
    reader = csv.DictReader(f)
    for row in reader:
        acc = row.get('Run', '').strip()
        if not acc.startswith(('SRR', 'ERR', 'DRR')):
            continue

        host = (
            row.get('host', '') or
            row.get('Host', '') or
            row.get('ScientificName', '') or
            row.get('SampleName', '') or
            'Unknown'
        ).strip()

        layout   = row.get('LibraryLayout', 'UNKNOWN').strip()
        platform = row.get('Platform', 'UNKNOWN').strip()
        spots    = row.get('spots', '0').strip()
        biosample = row.get('BioSample', '').strip()
        strategy = row.get('LibraryStrategy', '').strip()
        study_acc = row.get('SRAStudy', '').strip()

        rows.append({
            'run_accession': acc,
            'biosample':     biosample,
            'host':          host,
            'library_layout': layout,
            'platform':      platform,
            'spots':         spots,
            'library_strategy': strategy,
            'sra_study':     study_acc,
        })

if not rows:
    print(f"  WARNING: No SRR accessions parsed from runinfo")
    sys.exit(0)

# Write TSV
with open(outfile, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter='\t')
    writer.writeheader()
    writer.writerows(rows)

print(f"  Parsed {len(rows)} accessions")

# Print summary of hosts found
hosts = {}
for r in rows:
    h = r['host']
    hosts[h] = hosts.get(h, 0) + 1
print("  Hosts detected:")
for h, count in sorted(hosts.items()):
    print(f"    {h}: {count} samples")

# Print layouts
layouts = set(r['library_layout'] for r in rows)
print(f"  Library layouts: {', '.join(layouts)}")
PYEOF

    # Check that the file was written
    if [ ! -f "$outfile" ]; then
        echo "  ERROR: Failed to create $outfile"
        continue
    fi

    n=$(( $(wc -l < $outfile) - 1 ))
    echo "  Saved $n accessions to $outfile"

    # --- Block to paste into config.sh
    echo ""
    echo "  ── Paste into config/config.sh ──────────────────────────"
    echo "  ${study}_ACCESSIONS=("
    tail -n +2 $outfile | cut -f1 | while read acc; do
        echo "      $acc"
    done
    echo "  )"
    echo "  ${study}_PRIMER_F=\"FILL_IN\"       # Check the paper"
    echo "  ${study}_PRIMER_R=\"FILL_IN\"       # Check the paper"
    echo "  ${study}_TRUNC_F=230               # Set after Step 2 quality check"
    echo "  ${study}_TRUNC_R=200               # Set after Step 2 quality check"
    echo "  ${study}_TRIM_LEFT_F=0"
    echo "  ${study}_TRIM_LEFT_R=0"
    echo "  ${study}_REGION=\"V3V4\"            # Update as needed"
    echo "  ─────────────────────────────────────────────────────────"
    echo ""

done

# --- Combined summary
echo "=============================="
echo "Generating combined summary..."
echo "=============================="

SUMMARY=$OUTDIR/all_studies_summary.tsv
echo -e "study\tbioproject\trun_accession\tbiosample\thost\tlibrary_layout\tplatform\tspots" > $SUMMARY

for study in "${!BIOPROJECTS[@]}"; do
    bioproject=${BIOPROJECTS[$study]}
    infile=$OUTDIR/${study}_accessions.tsv
    if [ -f "$infile" ]; then
        tail -n +2 $infile | while IFS=$'\t' read -r acc biosample host layout platform spots strategy sra; do
            echo -e "${study}\t${bioproject}\t${acc}\t${biosample}\t${host}\t${layout}\t${platform}\t${spots}"
        done >> $SUMMARY
    fi
done

echo "Combined summary saved to: $SUMMARY"
echo ""

# --- Full table
echo "Full accession summary:"
echo "─────────────────────────────────────────────────────────────────"
printf "%-8s %-14s %-30s %-12s\n" "Study" "Accession" "Host" "Layout"
echo "─────────────────────────────────────────────────────────────────"
tail -n +2 $SUMMARY | while IFS=$'\t' read -r study bioproject acc biosample host layout platform spots; do
    printf "%-8s %-14s %-30s %-12s\n" "$study" "$acc" "${host:0:30}" "$layout"
done
echo "─────────────────────────────────────────────────────────────────"
echo ""
echo "=============================="
echo "DONE — $(date)"
echo "=============================="
echo ""
echo "Next steps:"
echo "  1. Review $SUMMARY"
echo "  2. Paste accession blocks into config/config.sh"
echo "  3. Fill in primer sequences (check each paper)"
echo "  4. Create metadata TSVs using host info from $SUMMARY"
echo "  5. Run: bash scripts/01_setup_and_download.sh"
