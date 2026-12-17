# Recode GWAS-SSF to the same encoding as LDZip

## Overview

The GWAS-SSF file often comes from a different source than the LDZip matrix, which makes it hard to match variants between the two correctly. The SSF file and the LDZip matrix must use the same allele encoding (i.e. the `1` allele/`ALT` allele in LDZip must match the `effect_allele` from the SSF file). This matters for two reasons:

- **Sign:** signed LD (`r`) and z-scores both depend on which allele is counted. If the SSF `effect_allele` is `REF` while the LD matrix counts `ALT`, that variant's `z` has the wrong sign relative to `R`. Fine-mapping methods such as SuSiE assume `z` and `R` are consistent, and mismatched signs can give spurious signals or wrong credible sets.

- **Matching:** variants are looked up by CPRA, so `22:16050115:G:GA` and `22:16050115:GA:G` are different variants. If the SSF codes a variant the other way round, it is not found in the LD matrix.

Recoding the SSF so that `effect_allele` is the `ALT` allele (from the reference FASTA) puts both on the same encoding.

### Why a reference genome is needed

Matching alleles to the LD matrix alone is not enough, because for some indels both alleles match the reference genome. For example, an external variant at `chr1:100` with alleles `A` and `AC` (and no stated `REF`/`ALT`) could be a deletion (`AC` → `A`) or a insertion (`A` → `AC`); even if our dataset only has the deletion, there is no way to tell which one the external variant is. Checking against the reference genome resolves `REF` where it can, and these ambiguous variants are marked `swapped = NA` and dropped.

This tutorial shows how to prepare a [GWAS-SSF](https://github.com/EBISPOT/gwas-summary-statistics-standard) summary statistics file so that it can be matched to an LDZip matrix by CPRA (`chr:pos:ref:alt`), and then how to build the z-scores and LD matrix for a region, ready for fine-mapping with [SuSiE](https://github.com/stephenslab/susieR) (see the [UKBB SuSiE analysis tutorial](ukbb-susie-analysis.md) for a full fine-mapping example).


The workflow has two parts:

1. Create a re-coded GWAS-SSF file, where `effect_allele` is the `ALT` allele
2. Use the re-coded file to read a region and fetch its LD

## Prerequisites

- [`plink2`](https://www.cog-genomics.org/plink/2.0/) on `PATH`
- R packages: `LDZipMatrix`, `data.table`, `Rsamtools`
- A reference FASTA on the same genome build as the SSF and the LD matrix
- The SSF must be tab-separated and sorted by chromosome and position

---

## Part 1: Create a re-coded GWAS-SSF file

If the SSF already has a `ref_allele` column, skip to Step 2.

### Step 1: Add the reference allele

[`scripts/align_ssf_ref.sh`](../../scripts/align_ssf_ref.sh) adds two columns:

- `ref_allele`: the `REF` allele from the FASTA
- `swapped`: `TRUE` if `effect_allele` is `REF`, `FALSE` if `other_allele` is `REF`, `NA` if ambiguous

```bash
scripts/align_ssf_ref.sh COPD.tsv.gz hg38.fa COPD.ref.tsv.gz
```

### Step 2: Flip variants where `swapped = TRUE`

[`scripts/flip_ssf_effect.R`](../../scripts/flip_ssf_effect.R):

- swaps the alleles, and flips `beta` / `odds_ratio` / `effect_allele_frequency` / `ci_lower`, `ci_upper` to match
- sets `swapped` to `FALSE` on those rows
- writes bgzip with a tabix index

```bash
Rscript scripts/flip_ssf_effect.R COPD.ref.tsv.gz COPD.recoded.tsv.gz
```

---

## Part 2: Use the re-coded GWAS-SSF file

I will update the main susie tutorial so it can direclty use Rsamtools isntead of using it in the command line. For now, I am just filling this in based on the artifact we discussed at work

```r
library(LDZipMatrix); library(Rsamtools); library(data.table); library(susieR)
ld  <- LDZipMatrix("european_maf_1en4_std")
ssf_file <- "COPD.recoded.tsv.gz"; region <- "10:8000000-9000000"

# read the region directly (tabix), drop ambiguous variants, name by CPRA
ssf <- fread(text = c(readLines(ssf_file, n = 1), scanTabix(ssf_file, param = GRanges(region))[[1]]))
ssf <- ssf[!is.na(swapped)]
ssf[, cpra := paste(chromosome, base_pair_location, other_allele, effect_allele, sep = ":")]

# fetch LD for the region, then match SSF variants to the LD variants by CPRA
R       <- fetchLD(ld, region, region, types = "UNPHASED_R")
ld_vars <- fetchVariants(ld, region)
ld_cpra <- paste(sub("^chr", "", ld_vars$CHROM), ld_vars$POS, ld_vars$REF, ld_vars$ALT, sep = ":")
keep    <- ld_cpra %in% ssf$cpra
R       <- R[keep, keep]
ssf     <- ssf[match(ld_cpra[keep], cpra)]
z       <- ssf$beta / ssf$standard_error
n       <- median(ssf$n)   # no n column: use the study's total N
```
