#!/usr/bin/env Rscript
# Flip GWAS-SSF rows so that effect_allele is the ALT (non-reference) allele.
#
#   Usage: Rscript flip_ssf_effect.R <input.ssf[.gz]> <output.ssf.gz>
#
# Input must have ref_allele and swapped columns (from align_ssf_ref.sh).
# Rows with swapped == TRUE (effect_allele is the REF allele) are flipped:
#   effect_allele <-> other_allele
#   beta                     -> -beta
#   odds_ratio, hazard_ratio -> 1 / value
#   effect_allele_frequency  -> 1 - value
#   ci_lower, ci_upper       -> swapped and negated (beta) or inverted (odds/hazard ratio)
#   swapped                  -> FALSE
# Rows with swapped FALSE or NA are left unchanged. Other columns are not touched.
# Output is bgzip-compressed with a tabix index (.tbi), so it can be read by region.

suppressPackageStartupMessages(library(data.table))

## Step 1: Check input parameters
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript flip_ssf_effect.R <input.ssf[.gz]> <output.ssf.gz>")
input_ssf <- args[1]
output_ssf <- args[2]

## Step 2: Read the SSF, all columns as text so values are written back unchanged
ssf <- fread(cmd = paste("gzip -dcf", shQuote(input_ssf)), sep = "\t", colClasses = "character", na.strings = "NA")

for (column in c("effect_allele", "other_allele", "ref_allele", "swapped")) {
    if (!column %in% names(ssf)) stop("Missing column in SSF: ", column)
}

## Step 3: Rows to flip
flip <- which(ssf$swapped == "TRUE")
message("Flipping ", length(flip), " of ", nrow(ssf), " rows")

## Step 4: Swap the alleles
effect <- ssf$effect_allele[flip]
ssf[flip, effect_allele := other_allele]
ssf[flip, other_allele := effect]

## Step 5: Flip the effect sizes and frequency (only columns that exist)
flip_value <- function(column, f) {
    if (column %in% names(ssf)) ssf[flip, (column) := as.character(f(as.numeric(get(column))))]
}
flip_value("beta", function(x) -x)
flip_value("odds_ratio", function(x) 1 / x)
flip_value("hazard_ratio", function(x) 1 / x)
flip_value("effect_allele_frequency", function(x) 1 - x)

## Step 6: Flip the confidence interval (lower and upper swap places)
if (all(c("ci_lower", "ci_upper") %in% names(ssf))) {
    lower <- as.numeric(ssf$ci_lower[flip])
    upper <- as.numeric(ssf$ci_upper[flip])
    ratio_scale <- any(c("odds_ratio", "hazard_ratio") %in% names(ssf))
    if (ratio_scale) {
        ssf[flip, ci_lower := as.character(1 / upper)]
        ssf[flip, ci_upper := as.character(1 / lower)]
    } else {
        ssf[flip, ci_lower := as.character(-upper)]
        ssf[flip, ci_upper := as.character(-lower)]
    }
}

## Step 7: Flipped rows now have other_allele as REF
ssf[flip, swapped := "FALSE"]

## Step 8: Write the output as bgzip + tabix index, so it can be read by region
if (!grepl("\\.gz$", output_ssf)) stop("Output name must end in .gz (bgzip + tabix)")
plain <- sub("\\.gz$", "", output_ssf)
fwrite(ssf, plain, sep = "\t", na = "NA", quote = FALSE)
Rsamtools::bgzip(plain, output_ssf, overwrite = TRUE)
unlink(plain)
Rsamtools::indexTabix(output_ssf, seq = match("chromosome", names(ssf)),
                      start = match("base_pair_location", names(ssf)),
                      end = match("base_pair_location", names(ssf)), skip = 1L)
message("Wrote ", output_ssf, " and ", output_ssf, ".tbi")
