#!/usr/bin/env bash
# Add reference-allele columns to a GWAS-SSF file.
#
#   Usage: align_ssf_ref.sh <input.ssf[.gz]> <reference.fa> <output.ssf[.gz]>
#
# Appends two columns (original columns and row order are kept):
#   ref_allele  REF allele after plink2 --ref-from-fa (unchanged other_allele if
#               REF could not be determined)
#   swapped     FALSE = other_allele is REF, TRUE = effect_allele is REF,
#               NA    = REF could not be determined (provisional: no allele matches,
#                       contig not in FASTA, or indel)
#
# Needs plink2 on PATH. FASTA must be on the same build as the SSF.

set -euo pipefail

## Step 1: Check input parameters
[ "$#" -eq 3 ] || { echo "Usage: $(basename "$0") <input.ssf[.gz]> <reference.fa> <output.ssf[.gz]>" >&2; exit 1; }
input_ssf=$1; 
fasta=$2; 
output_ssf=$3

## Step 2: Temporary folder for intermediate files (removed on exit)
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT

## Function to return column index (1 based), empty if not found
## Usage: column_index <file> <column>
column_index() {
    local header
    read -r header < <(gzip -dcf "$1")
    tr '\t' '\n' <<< "$header" | grep -nx "$2" | cut -d: -f1
}

## Step 3: Check that the required columns exist
for column in chromosome base_pair_location effect_allele other_allele; do
    [ -n "$(column_index "$input_ssf" "$column")" ] || { echo "Missing column in SSF: $column" >&2; exit 1; }
done
[ -z "$(column_index "$input_ssf" ref_allele)" ] || { echo "SSF already has a ref_allele column" >&2; exit 1; }

## Step 4: Check that the SSF is sorted by chromosome and position
chr_col=$(column_index "$input_ssf" chromosome)
pos_col=$(column_index "$input_ssf" base_pair_location)
gzip -dcf "$input_ssf" | tail -n +2 | sort -c -s -t$'\t' -k${chr_col},${chr_col}V -k${pos_col},${pos_col}n || { echo "SSF is not sorted by chromosome and position" >&2; exit 1; }

## Step 5: Convert SSF to PVAR (ID = SSF row number, REF = other_allele, ALT = effect_allele, all provisional)
gzip -dcf "$input_ssf" | awk -F'\t' -v OFS='\t' '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i
              print "##INFO=<ID=PR,Number=0,Type=Flag,Description=\"Provisional reference allele\">"
              print "#CHROM", "POS", "ID", "REF", "ALT", "INFO"; next }
    { print $col["chromosome"], $col["base_pair_location"], NR - 1, $col["other_allele"], $col["effect_allele"], "PR" }
' > "$workdir/input.pvar"

## Step 6: Set REF from the FASTA with plink2 (variants it can resolve lose the PR flag)
plink2 --pvar "$workdir/input.pvar" \
    --fa "$fasta" --ref-from-fa force \
    --allow-extra-chr \
    --output-chr chrMT \
    --make-just-pvar cols=+info \
    --out "$workdir/aligned"

## Step 7: Add ref_allele and swapped columns to the original SSF
# plink2 keeps the row order, so input.pvar and aligned.pvar line up row by row
diff -q <(grep -v '^#' "$workdir/input.pvar" | cut -f3) <(grep -v '^#' "$workdir/aligned.pvar" | cut -f3) > /dev/null \
    || { echo "plink2 output rows do not match the input rows" >&2; exit 1; }

# ref_allele: REF from plink2
# swapped:    NA if REF is still provisional (PR), FALSE if REF is unchanged, TRUE if plink2 swapped it
paste <(gzip -dcf "$input_ssf") \
      <(echo ref_allele; grep -v '^#' "$workdir/aligned.pvar" | cut -f4) \
      <(echo swapped; paste <(grep -v '^#' "$workdir/input.pvar" | cut -f4) <(grep -v '^#' "$workdir/aligned.pvar" | cut -f4,6) |
                      awk '{ if ($3 ~ /PR/) print "NA"; else if ($1 == $2) print "FALSE"; else print "TRUE" }') \
      > "$workdir/out.ssf"

## Step 8: Write the output, gzipped if the name ends in .gz
if [[ "$output_ssf" == *.gz ]]; then
    gzip -c "$workdir/out.ssf" > "$output_ssf"
else
    mv "$workdir/out.ssf" "$output_ssf"
fi
echo "Wrote $output_ssf" >&2
