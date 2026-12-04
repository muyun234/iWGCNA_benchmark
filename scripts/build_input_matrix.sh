#!/bin/bash
# Rebuild data/WGCNA_TPM_gene_by_sample.tsv from the 100 ENCODE RNA-seq
# gene-quantification files listed in data/sample_manifest.tsv.
#
# Steps
#   1. Download each file (ENCODE "@@download" URL) into data/encode_raw/.
#      Files already present are reused.
#   2. Check that every file has the expected columns (gene_id in column 1,
#      TPM in column 6) and the same gene_id list in the same order.
#   3. Write a gene x sample matrix: first column gene_id, then the TPM column
#      of each file, in manifest order, headed by its ENCODE file accession.
#      Values are copied as text exactly as ENCODE reports them (2 decimals);
#      no filtering, normalisation, transformation or imputation is applied.
#   4. Verify the result against data/SHA256SUMS.
#
# Usage: bash scripts/build_input_matrix.sh [output_file]
# Requires: bash, curl, awk, shasum (or sha256sum).

set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
cd "$repo_dir"

manifest="data/sample_manifest.tsv"
raw_dir="data/encode_raw"
output_file="${1:-data/WGCNA_TPM_gene_by_sample.tsv}"
expected_samples=100

if command -v shasum >/dev/null 2>&1; then
  sha256() { shasum -a 256 "$@"; }
elif command -v sha256sum >/dev/null 2>&1; then
  sha256() { sha256sum "$@"; }
else
  echo "ERROR: shasum or sha256sum is required." >&2
  exit 1
fi

mkdir -p "$raw_dir"

# ---- 1. Download --------------------------------------------------------------
accessions=()
while IFS=$'\t' read -r no accession file_name url; do
  [ "$no" = "no" ] && continue            # header
  accessions+=("$accession")
  target="$raw_dir/$file_name"
  if [ -s "$target" ]; then
    echo "[$no] exists: $target"
    continue
  fi
  echo "[$no] downloading $accession"
  curl --fail --silent --show-error --location \
       --retry 5 --retry-delay 10 \
       --output "$target.part" "$url"
  mv "$target.part" "$target"
done < "$manifest"

if [ "${#accessions[@]}" -ne "$expected_samples" ]; then
  echo "ERROR: manifest lists ${#accessions[@]} samples, expected $expected_samples." >&2
  exit 1
fi

# ---- 2. Check format and gene order -------------------------------------------
tmp_dir="$(mktemp -d)"
trap 'rm -rf "$tmp_dir"' EXIT

first="$raw_dir/${accessions[0]}.tsv"
awk -F'\t' 'NR > 1 { print $1 }' "$first" > "$tmp_dir/gene_ids"

for accession in "${accessions[@]}"; do
  f="$raw_dir/$accession.tsv"
  header="$(head -n 1 "$f")"
  col1="$(printf '%s\n' "$header" | cut -f1)"
  col6="$(printf '%s\n' "$header" | cut -f6)"
  if [ "$col1" != "gene_id" ] || [ "$col6" != "TPM" ]; then
    echo "ERROR: $f: expected gene_id in column 1 and TPM in column 6." >&2
    exit 1
  fi
  if ! awk -F'\t' 'NR > 1 { print $1 }' "$f" | cmp -s - "$tmp_dir/gene_ids"; then
    echo "ERROR: $f: gene_id list or order differs from ${accessions[0]}." >&2
    exit 1
  fi
  awk -F'\t' -v acc="$accession" 'NR == 1 { print acc; next } { print $6 }' "$f" \
    > "$tmp_dir/$accession.col"
done

echo "Genes per file: $(wc -l < "$tmp_dir/gene_ids" | tr -d ' ')"

# ---- 3. Merge -----------------------------------------------------------------
{ echo "gene_id"; cat "$tmp_dir/gene_ids"; } > "$tmp_dir/00_gene_id.col"
columns=("$tmp_dir/00_gene_id.col")
for accession in "${accessions[@]}"; do
  columns+=("$tmp_dir/$accession.col")
done
paste "${columns[@]}" > "$output_file"

echo "Wrote $output_file"
echo "Rows (incl. header): $(wc -l < "$output_file" | tr -d ' ')"

# ---- 4. Verify ----------------------------------------------------------------
expected_hash="$(awk '$2 == "data/WGCNA_TPM_gene_by_sample.tsv" { print $1 }' data/SHA256SUMS)"
actual_hash="$(sha256 "$output_file" | awk '{ print $1 }')"
echo "SHA-256: $actual_hash"
if [ "$actual_hash" = "$expected_hash" ]; then
  echo "OK: matches data/SHA256SUMS"
else
  echo "MISMATCH: expected $expected_hash" >&2
  exit 1
fi
