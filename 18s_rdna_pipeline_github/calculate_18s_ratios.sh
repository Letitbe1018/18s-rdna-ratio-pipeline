#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Script Name : calculate_18s_ratios.sh
# Description : Batch-process CRAM files in a given directory to count reads
#               overlapping target regions (e.g., 18S rDNA analogues from BED)
#               and normalize them against total autosome-mapped reads (chr1-22).
#               Compatible with 1000G, HGDP, SGDP, KPGP, or any CRAM cohort.
# Requirements: bash, samtools, awk, find, sort
# ==============================================================================

# --- Default Parameters ---
BASE_DIR=""
BED_FILE=""
OUT_FILE="18S_Ratios.tsv"
REF_FASTA=""
THREADS=8
MAX_DEPTH=4

# --- Usage ---
usage() {
    cat <<EOF
Usage: $(basename "$0") -i <cram_dir> -b <target.bed> [options]

Required arguments:
  -i, --input     Base directory containing CRAM files (supports subdirectories)
  -b, --bed       Path to target regions BED file (e.g., 18s_analogues.bed)

Optional arguments:
  -o, --output    Output TSV file path (default: ${OUT_FILE})
  -r, --ref       Path to reference FASTA (if samtools cannot auto-resolve CRAM)
  -t, --threads   Number of CPU threads for samtools (default: ${THREADS})
  -d, --depth     Max subdirectory depth to search for .cram files (default: ${MAX_DEPTH})
  -h, --help      Show this help message and exit
EOF
    exit 1
}

# --- Parse Arguments ---
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)   BASE_DIR="$2"; shift 2 ;;
        -b|--bed)     BED_FILE="$2"; shift 2 ;;
        -o|--output)  OUT_FILE="$2"; shift 2 ;;
        -r|--ref)     REF_FASTA="$2"; shift 2 ;;
        -t|--threads) THREADS="$2"; shift 2 ;;
        -d|--depth)   MAX_DEPTH="$2"; shift 2 ;;
        -h|--help)    usage ;;
        *)            echo "Error: Unknown option '$1'" >&2; usage ;;
    esac
done

# --- Validate Inputs ---
if [[ -z "$BASE_DIR" || -z "$BED_FILE" ]]; then
    echo "Error: Both -i (input directory) and -b (BED file) are required." >&2
    usage
fi

for cmd in samtools awk find sort; do
    if ! command -v "$cmd" &>/dev/null; then
        echo "Error: Required command '$cmd' is not installed or not in PATH." >&2
        exit 1
    fi
done

if [[ ! -d "$BASE_DIR" ]]; then
    echo "Error: Base directory '$BASE_DIR' not found." >&2
    exit 1
fi

if [[ ! -f "$BED_FILE" ]]; then
    echo "Error: BED file '$BED_FILE' not found." >&2
    exit 1
fi

if [[ -n "$REF_FASTA" && ! -f "$REF_FASTA" ]]; then
    echo "Error: Reference FASTA '$REF_FASTA' not found." >&2
    exit 1
fi

# Create parent directory for output file if needed
mkdir -p "$(dirname "$OUT_FILE")"

# --- Initialize Output ---
echo -e "SampleID\tTotal_18S_Reads\tAutosome_Base_Reads\t18S_Ratio" > "$OUT_FILE"
echo "============================================================"
echo "Input directory : $BASE_DIR"
echo "Target BED      : $BED_FILE"
echo "Output TSV      : $OUT_FILE"
echo "Threads         : $THREADS"
[[ -n "$REF_FASTA" ]] && echo "Reference FASTA : $REF_FASTA"
echo "============================================================"

# --- Batch Processing ---
while IFS= read -r CRAM_PATH; do
    [[ -z "$CRAM_PATH" ]] && continue

    # Extract SampleID from filename (e.g., HG00096.final.cram -> HG00096)
    FILENAME=$(basename "$CRAM_PATH")
    SAMPLE="${FILENAME%%.*}"

    echo "Processing ${SAMPLE} (${CRAM_PATH})..."

    # 1. Count reads overlapping target BED regions
    if [[ -n "$REF_FASTA" ]]; then
        COUNT_18S=$(samtools view -@ "$THREADS" -T "$REF_FASTA" -c -M -L "$BED_FILE" "$CRAM_PATH")
    else
        COUNT_18S=$(samtools view -@ "$THREADS" -c -M -L "$BED_FILE" "$CRAM_PATH")
    fi

    # 2. Count baseline reads mapped to autosomes (chr1 to chr22)
    COUNT_BASE=$(samtools idxstats "$CRAM_PATH" | awk '$1 ~ /^(chr)?([1-9]|1[0-9]|2[0-2])$/ {sum += $3} END {print sum+0}')

    # 3. Calculate Ratio
    if [[ "$COUNT_BASE" -eq 0 ]]; then
        RATIO="NA"
        echo "  Warning: No autosome reads found for ${SAMPLE}." >&2
    else
        RATIO=$(awk -v c="$COUNT_18S" -v b="$COUNT_BASE" 'BEGIN {printf "%.10f", c / b}')
    fi

    # 4. Append results
    echo -e "${SAMPLE}\t${COUNT_18S}\t${COUNT_BASE}\t${RATIO}" >> "$OUT_FILE"

done < <(find -L "$BASE_DIR" -maxdepth "$MAX_DEPTH" -type f -name "*.cram" | sort)

echo "============================================================"
echo "Batch processing complete! All results saved to: $OUT_FILE"
