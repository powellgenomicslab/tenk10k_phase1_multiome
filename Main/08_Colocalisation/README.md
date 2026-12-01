# 08_Colocalisation

This folder contains scripts for performing colocalisation analysis between caQTL and GWAS/eQTL signals in the TenK10K phase 1 multiome dataset.

## Overview

Two main analyses are provided:

1. **caQTL to GWAS colocalisation** (`caQTL2GWAS/`)
   - Tests for shared causal variants between caQTL peaks and GWAS signals.
   - Organised by trait category: BloodTraits, DiseaseTraits and NewDiseases.
   - Workflow: Create SNP-ID map → Prepare caQTL statistics → Process GWAS statistics → Run colocalisation.

2. **caQTL to eQTL colocalisation** (`caQTL2eQTL/`)
   - Tests for shared causal variants between caQTL peaks and eQTL signals.
   - Preprocesses caQTL and eQTL data, then runs colocalisation.

## Files and Structure

### caQTL2GWAS/

The scripts run in this order:

| Step | Script                                         | Input                                           | Output                             |
| :--: | ---------------------------------------------- | ----------------------------------------------- | ---------------------------------- |
|  1   | `create_snp_id_map.R`                          | Genotype `.bim` files (chr1–22)                 | `snp_id_map.fst`                   |
|  2   | `process_caQTL.R`                              | TensorQTL caQTL results                         | caQTL `chr<N>.fst`, caPeak summary |
|  3*  | `DiseaseTraits/Example/GWAS_catalog_sum_qc.py` | GWAS Catalog `*.h.tsv.gz`                       | `*_parsed.tsv`                     |
|  4   | `<Trait>/1_process_GWAS.R`                     | GWAS statistics, `snp_id_map.fst`               | GWAS `chr<N>.fst`                  |
|  5   | `<Trait>/2_coloc.R`                            | Outputs of steps 2 and 4, `celltype_donors.csv` | Colocalisation results             |

\* Only for DiseaseTraits studies downloaded from the GWAS Catalog.  
`<Trait>` is `BloodTraits`, `DiseaseTraits` or `NewDiseases`.

- `create_snp_id_map.R`  
  Builds `snp_id_map.fst` from the PLINK `.bim` files used for TensorQTL caQTL mapping (`07_caQTL_mapping/TensorQTL/3_tensorQTL.py`). Run this before `1_process_GWAS.R`.

- `snp_id_map.fst` (not included in this repository because of its size)  
  Lookup table containing both allele orders for each variant (`id`, `bim_style`, `swapped_style`). `1_process_GWAS.R` uses it to align GWAS variant IDs with the caQTL data and to reverse beta values when the alleles are swapped.

- `process_caQTL.R`  
  Prepares caQTL summary statistics for colocalisation. Run this before the trait-specific colocalisation scripts.

- `celltype_donors.csv`  
  Number of donors analysed for each cell type. Used to supply the caQTL sample size to `coloc.abf()`.

#### BloodTraits/, DiseaseTraits/, NewDiseases/

Each trait category contains the following scripts:

- `1_process_GWAS.R` / `1_process_GWAS.sh`  
  Processes GWAS summary statistics, including column selection, filtering and variant-ID formatting. Variant IDs are aligned to the caQTL data with `snp_id_map.fst`. For DiseaseTraits, `GWAS_catalog_sum_qc.py` shows how GWAS Catalog summary statistics are parsed into the `*_parsed.tsv` files read by this script.

- `2_coloc.R` / `2_coloc.sh`  
  Runs colocalisation between prepared caQTL statistics and processed GWAS data using the `coloc` R package.

#### Reproducible Example

See [RA colocalisation in Tregs](caQTL2GWAS/DiseaseTraits/Example/) for a step-by-step example using `GCST90132223_parsed.tsv`. It covers parsing the GWAS Catalog file, input preparation, colocalisation and comparison of the number of variants tested per peak against the released results.

Required inputs, download instructions and instructions for running the example are provided in the example README.

### caQTL2eQTL/

- `1_coloc.R` / `1_coloc.sh`  
  Preprocesses caQTL peaks and eQTL signals, then runs colocalisation between them.

## Output

The outputs include the number of variants tested and posterior probabilities for the coloc hypotheses, including support for a shared causal variant between caQTL and GWAS/eQTL signals.