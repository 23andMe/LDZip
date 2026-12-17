# LDZip Documentation

This directory contains tutorials and examples for working with LDZip-compressed LD matrices.

## Tutorials

- **[g1k-tutorial.md](tutorials/g1k-tutorial.md)** - Generate whole-genome LDZip matrices from 1000 Genomes VCF files. Demonstrates creation of LDZip matrices from raw genotype data.

- **[ukbb-tutorial.md](tutorials/ukbb-tutorial.md)** - Generate whole-genome LDZip matrices from UK Biobank pre-computed LD matrices. Demonstrates creation of LDZip matrices from pre-computed LD matrices stored as NPZ files.

- **[ukbb-susie-analysis.md](tutorials/ukbb-susie-analysis.md)** - Perform SuSiE fine-mapping using LDZip-compressed LD matrices.

- **[gwas-ssf-tutorial.md](tutorials/gwas-ssf-tutorial.md)** - Recode GWAS-SSF summary statistics to the reference allele and fetch LD for a region by CPRA.

## Tests

The [tests/](tests/) directory contains executable test scripts for each tutorial that validate the quick-run workflows.
