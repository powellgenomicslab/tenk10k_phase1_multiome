# Reproducing RA colocalisation in Tregs

This example runs colocalisation between Treg caQTLs and rheumatoid arthritis GWAS summary statistics (`GCST90132223`) and compares the number of variants tested per peak against the released results.

## Directory structure

```text
Example/
├── README.md
├── GWAS_catalog_sum_qc.py
├── prepare_inputs.R
├── coloc.Rmd
├── Inputs/
│   ├── Raw/
│   │   ├── GCST90132223_parsed.tsv
│   │   ├── snp_id_map.fst
│   │   ├── celltype_donors.csv
│   │   └── caQTL/
│   │       └── Treg/
│   │           ├── TenK10K.sig_cis_qtl_pairs.chr<N>.csv
│   │           └── TenK10K.cis_qtl_pairs.chr<N>.parquet
│   ├── Processed/
│   │   ├── GWAS/
│   │   │   └── chr<N>.fst
│   │   └── caQTL/
│   │       ├── Treg/
│   │       │   └── chr<N>.fst
│   │       └── ResultSummaries/
│   │           └── Treg.csv
│   └── Reference/
│       └── Treg/
│           └── chr<N>.csv
└── Outputs/
    └── Treg/
        └── chr<N>.csv
```

`<N>` represents chromosomes 1–22. `Inputs/Processed/` and `Outputs/` are generated when the example runs.

## Workflow

```text
GWAS Catalog GCST90132223 ──► GWAS_catalog_sum_qc.py ──► GCST90132223_parsed.tsv ───┐
TenK10K genotype .bim files ──► ../../create_snp_id_map.R ──► snp_id_map.fst ───────┼──► prepare_inputs.R ──► coloc.Rmd ──► Outputs/
TenK10K caQTL results (Hugging Face) ───────────────────────────────────────────────┘
```

## Required inputs

Place the following files in `Inputs/Raw/`, as shown above:

- **`GCST90132223_parsed.tsv`:** RA GWAS summary statistics (Ishigaki et al., 2022) from the [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90132223), parsed by `GWAS_catalog_sum_qc.py`. The script is written for `GCST004748`, so set `file_path` and the output path for `GCST90132223` before running it. The parsed file contains `chromosome`, `position`, `snp`, `beta`, `varbeta` and `p_value`.
- **`snp_id_map.fst`:** created by [`create_snp_id_map.R`](../../create_snp_id_map.R) from the TenK10K genotype PLINK `.bim` files.
- **`celltype_donors.csv`:** copy [`celltype_donors.csv`](../../celltype_donors.csv).

Additional inputs are available from the [TenK10K multiome dataset](https://huggingface.co/datasets/anglixue/TenK10K_multiome):

- **caQTL statistics:** download the nominal association Parquet files and permutation result CSV files from `caQTL_common_TensorQTL/Treg/` into `Inputs/Raw/caQTL/Treg/`.
- **Reference results:** extract the RA (`ra_GCST90132223`) Treg results from `colocalization/coloc_results_caQTL2GWAS.zip` into `Inputs/Reference/Treg/`.

## Requirements

```r
install.packages(c(
    "data.table", "glue", "fst", "arrow",
    "coloc", "dplyr", "rmarkdown", "knitr"
))
```

## Run the example

Use this example folder as the working directory. Open `coloc.Rmd` and run its chunks in order, or render the complete report:

```bash
Rscript -e 'rmarkdown::render("coloc.Rmd")'
```

The document sources `prepare_inputs.R`, runs colocalisation and compares the results with the reference files.

## Processing and analysis

The example uses a condensed version of the original scripts (`../../process_caQTL.R`, `../1_process_GWAS.R` and `../2_coloc.R`) for readability, while preserving the processing steps, filtering criteria and analysis settings:

- Select caQTL peaks with `qval < 0.05`.
- Retain single-base variants and prepare effect sizes, effect-size variances and minor allele frequencies.
- Format GWAS variant IDs, reverse beta values for swapped alleles, remove incomplete rows and retain the first occurrence of each SNP ID.
- Select GWAS variants from `peak_mid - 1,000,000` to `peak_mid + 1,000,001`, inclusive.
- Run `coloc.abf()` using quantitative caQTL data and case-control GWAS data.

## Comparison with released results

The final chunk compares `nsnps_coloc_tested` by peak, reports the number of exact matches and lists mismatches. Peaks present in only one set count as mismatches.