#!/usr/bin/env bash
#
# Download a host reference genome from NCBI (assembly accession)
# WITHOUT building Bowtie2 index.
#
# Author: Runze Yang
#
# Example:
#   bash download_ncbi_assembly_fasta.sh \
#     -a GCF_009362435.1 \
#     -o /path/to/output_dir
#

set -euo pipefail

ASSEMBLY=""
OUTDIR=""

usage() {
  echo "Usage: $0 -a ASSEMBLY -o OUTDIR"
  echo
  echo "  -a  NCBI assembly accession (e.g. GCF_009362435.1)"
  echo "  -o  Output directory (FASTA will be saved here)"
  exit 1
}

while getopts ":a:o:h" opt; do
  case "$opt" in
    a) ASSEMBLY="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    h|*) usage ;;
  esac
done

if [[ -z "$ASSEMBLY" || -z "$OUTDIR" ]]; then
  usage
fi

for cmd in curl unzip ; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "ERROR: Required command not found: $cmd" >&2
    exit 1
  fi
done

mkdir -p "$OUTDIR"
TMPDIR="${OUTDIR}/_ncbi_tmp_${ASSEMBLY}"
rm -rf "$TMPDIR"
mkdir -p "$TMPDIR"

ZIPFILE="${TMPDIR}/${ASSEMBLY}_genome.zip"

echo "[INFO] Downloading genome for ${ASSEMBLY} ..."
NCBI_URL="https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/${ASSEMBLY}/download?include_annotation_type=GENOME_FASTA"

curl -L "$NCBI_URL" -o "$ZIPFILE"

echo "[INFO] Unzipping..."
unzip -q "$ZIPFILE" -d "$TMPDIR"

echo "[INFO] Locating genomic FASTA..."
FASTA_FILE=""
while IFS= read -r f; do
  FASTA_FILE="$f"
  break
done < <(find "$TMPDIR" -type f \( -name "*genomic.fna" -o -name "*genomic.fna.gz" -o -name "*.fna" \) | sort)

if [[ -z "$FASTA_FILE" ]]; then
  echo "ERROR: genomic FASTA NOT found in NCBI archive." >&2
  exit 1
fi

OUT_FASTA="${OUTDIR}/${ASSEMBLY}.fna"

if [[ "$FASTA_FILE" == *.gz ]]; then
  echo "[INFO] Decompressing -> ${OUT_FASTA}"
  gunzip -c "$FASTA_FILE" > "$OUT_FASTA"
else
  echo "[INFO] Copying -> ${OUT_FASTA}"
  cp "$FASTA_FILE" "$OUT_FASTA"
fi

echo "[INFO] Cleaning temp files..."
rm -rf "$TMPDIR"

echo "[DONE] Genome downloaded."
echo "[INFO] FASTA saved at: ${OUT_FASTA}"
