#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Script Name : extract_18s_analogues.sh
# Description : Build a local BLAST database from a reference genome (e.g.,
#               T2T-CHM13), extract a target region (default: 18S rDNA,
#               positions 3658-5526 of KY962518.1), align via blastn, and
#               export hit coordinates as a 0-based sorted BED file.
# Requirements: bash, python3, awk, sort, blast+ (makeblastdb, blastn), gzip
# ==============================================================================

# --- Default Parameters ---
REF_FASTA=""
QUERY_RAW_FASTA=""
OUT_DIR="./results_18s_blast"
DB_PREFIX="ref_blastdb"
START_POS=3658      # 1-based inclusive
END_POS=5526        # 1-based inclusive
QUERY_NAME="18S_KY962518.1"
THREADS=8

# --- Usage ---
usage() {
    cat <<EOF
Usage: $(basename "$0") -r <ref.fa[.gz]> -q <query_raw.fa> [options]

Required arguments:
  -r, --ref       Path to reference genome FASTA file (.fa, .fasta, .fa.gz, or .fasta.gz)
  -q, --query     Path to unmodified reference sequence FASTA (e.g., KY962518.1.fasta)

Optional arguments:
  -o, --outdir    Output directory (default: ${OUT_DIR})
  -s, --start     1-based start position to extract from query (default: ${START_POS})
  -e, --end       1-based end position to extract from query (default: ${END_POS})
  -n, --name      Header name for extracted query sequence (default: ${QUERY_NAME})
  -t, --threads   Number of CPU threads for blastn (default: ${THREADS})
  -h, --help      Show this help message and exit
EOF
    exit 1
}

# --- Parse Arguments ---
while [[ $# -gt 0 ]]; do
    case "$1" in
        -r|--ref)     REF_FASTA="$2"; shift 2 ;;
        -q|--query)   QUERY_RAW_FASTA="$2"; shift 2 ;;
        -o|--outdir)  OUT_DIR="$2"; shift 2 ;;
        -s|--start)   START_POS="$2"; shift 2 ;;
        -e|--end)     END_POS="$2"; shift 2 ;;
        -n|--name)    QUERY_NAME="$2"; shift 2 ;;
        -t|--threads) THREADS="$2"; shift 2 ;;
        -h|--help)    usage ;;
        *)            echo "Error: Unknown option '$1'" >&2; usage ;;
    esac
done

# --- Validate Inputs ---
if [[ -z "$REF_FASTA" || -z "$QUERY_RAW_FASTA" ]]; then
    echo "Error: Both -r (reference) and -q (query) are required." >&2
    usage
fi

if [[ ! -f "$REF_FASTA" ]]; then
    echo "Error: Reference FASTA not found: $REF_FASTA" >&2
    exit 1
fi

if [[ ! -f "$QUERY_RAW_FASTA" ]]; then
    echo "Error: Query FASTA not found: $QUERY_RAW_FASTA" >&2
    exit 1
fi

for cmd in python3 makeblastdb blastn awk sort; do
    if ! command -v "$cmd" &>/dev/null; then
        echo "Error: Required command '$cmd' is not installed or not in PATH." >&2
        exit 1
    fi
done

# --- Setup Output Directory ---
mkdir -p "$OUT_DIR"
DB_PATH="${OUT_DIR}/${DB_PREFIX}"
QUERY_SUB="${OUT_DIR}/${QUERY_NAME}_query.fa"
BLAST_OUT="${OUT_DIR}/blast_results.txt"
BED_OUT="${OUT_DIR}/18s_analogues.bed"

# --- Step 1: Build local BLAST database ---
if [[ ! -f "${DB_PATH}.nin" && ! -f "${DB_PATH}.nal" ]]; then
    echo "[1/4] Building local BLAST database from: $REF_FASTA"
    if [[ "$REF_FASTA" == *.gz ]]; then
        gzip -dc "$REF_FASTA" | makeblastdb -in - -dbtype nucl -title "$DB_PREFIX" -out "$DB_PATH"
    else
        makeblastdb -in "$REF_FASTA" -dbtype nucl -out "$DB_PATH"
    fi
else
    echo "[1/4] Existing BLAST database found at ${DB_PATH}. Skipping build."
fi

# --- Step 2: Extract target region ---
echo "[2/4] Extracting positions ${START_POS}-${END_POS} (1-based) from $QUERY_RAW_FASTA..."
python3 - "$QUERY_RAW_FASTA" "$START_POS" "$END_POS" "$QUERY_NAME" > "$QUERY_SUB" <<'PYEOF'
import sys

fasta_path = sys.argv[1]
start_1based = int(sys.argv[2])
end_1based = int(sys.argv[3])
query_name = sys.argv[4]

with open(fasta_path, "r") as f:
    seq = "".join(line.strip() for line in f if not line.startswith(">"))

if start_1based < 1 or end_1based > len(seq) or start_1based > end_1based:
    sys.stderr.write(
        f"Error: Invalid extraction range ({start_1based}-{end_1based}) "
        f"for sequence of length {len(seq)}.\n"
    )
    sys.exit(1)

print(f">{query_name}\n{seq[start_1based - 1:end_1based]}")
PYEOF

# --- Step 3: Run BLASTn ---
echo "[3/4] Running blastn with ${THREADS} threads..."
blastn \
    -query "$QUERY_SUB" \
    -db "$DB_PATH" \
    -num_threads "$THREADS" \
    -outfmt "6 sseqid sstart send" \
    -out "$BLAST_OUT"

# --- Step 4: Format output to 0-based sorted BED ---
echo "[4/4] Formatting output to 0-based sorted BED..."
awk 'BEGIN{OFS="\t"} {
    if ($2 < $3) print $1, $2 - 1, $3;
    else print $1, $3 - 1, $2;
}' "$BLAST_OUT" | sort -k1,1 -k2,2n > "$BED_OUT"

echo "Done! Target regions saved to: ${BED_OUT}"
