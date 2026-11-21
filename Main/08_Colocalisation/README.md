# 08_Colocalisation

This folder contains scripts for performing colocalisation analysis between caQTL and GWAS/eQTL signals in the TenK10K phase 1 multiome dataset.

## Overview

Two main analyses are provided:

1. **caQTL to GWAS colocalisation** (`caQTL2GWAS/`)
   - Tests for shared causal variants between caQTL peaks and GWAS signals.
   - Organised by trait category: BloodTraits, DiseaseTraits and NewDiseases.
   - Workflow: Prepare caQTL statistics → Process GWAS statistics → Run colocalisation.

2. **caQTL to eQTL colocalisation** (`caQTL2eQTL/`)
   - Tests for shared causal variants between caQTL peaks and eQTL signals.
   - Preprocesses caQTL and eQTL data, then runs colocalisation.

## Files and Structure

### caQTL2GWAS/

- `process_caQTL.R`  
  Prepares caQTL summary statistics for colocalisation. Run this before the trait-specific colocalisation scripts.

- `snp_id_map.fst`  
  Lookup table containing both allele orders for each variant. GWAS preprocessing uses it to align variant IDs with the caQTL data and reverse beta values when the alleles are swapped.

- `celltype_donors.csv`  
  Number of donors analysed for each cell type. Used to supply the caQTL sample size to `coloc.abf()`.

#### BloodTraits/, DiseaseTraits/, NewDiseases/

Each trait category contains the following scripts:

- `1_process_GWAS.R` / `1_process_GWAS.sh`  
  Processes GWAS summary statistics, including column selection, filtering and variant-ID formatting.

- `2_coloc.R` / `2_coloc.sh`  
  Runs colocalisation between prepared caQTL statistics and processed GWAS data using the `coloc` R package.

#### Reproducible Example

See [RA colocalisation in Tregs](caQTL2GWAS/DiseaseTraits/Example/) for a step-by-step example using `GCST90132223_parsed.tsv`. It includes input preparation, colocalisation and comparison of the number of variants tested per peak against the released results.

Required inputs, download instructions and instructions for running the example are provided in the example README.

### caQTL2eQTL/

- `1_coloc.R` / `1_coloc.sh`  
  Preprocesses caQTL peaks and eQTL signals, then runs colocalisation between them.

## Output

The outputs include the number of variants tested and posterior probabilities for the coloc hypotheses, including support for a shared causal variant between caQTL and GWAS/eQTL signals.