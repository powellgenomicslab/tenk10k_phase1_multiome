library(data.table)
library(glue)
library(fst)
library(arrow)

celltype <- "Treg"
caqtl_output <- glue("Inputs/Processed/caQTL/{celltype}")
summary_dir <- "Inputs/Processed/caQTL/ResultSummaries"
gwas_output <- "Inputs/Processed/GWAS"

for (path in c(caqtl_output, summary_dir, gwas_output)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

## Prepare GWAS ------------------------------------------------------------

snp_map <- read_fst("Inputs/Raw/snp_id_map.fst", as.data.table = TRUE)
setkey(snp_map, swapped_style)

gwas_df <- fread("Inputs/Raw/GCST90132223_parsed.tsv")[
    grepl("_[ACGT]_[ACGT]$", snp) & varbeta != 0
]

# Match SNP IDs to PLINK and reverse beta for swapped alleles
setnames(gwas_df, "snp", "old_snp")
gwas_df[, snp := gsub("_", ":", sub("^chr", "", old_snp))]
gwas_df[snp_map, bim_style := i.bim_style, on = .(snp = swapped_style)]
gwas_df[!is.na(bim_style), `:=`(beta = -beta, snp = bim_style)]
gwas_df <- na.omit(
    gwas_df[, .(chromosome, beta, varbeta, position, snp, p_value)]
)[!duplicated(snp)]

for (chr_num in 1:22) {
    write_fst(
        gwas_df[chromosome == paste0("chr", chr_num), .(beta, varbeta, position, snp)],
        glue("{gwas_output}/chr{chr_num}.fst")
    )
}

## Prepare caQTL -----------------------------------------------------------

sig_data_list <- list()
for (chr_num in 1:22) {
    print(glue("Processing caQTL chromosome {chr_num}"))
    sig_file <- glue("Inputs/Raw/caQTL/{celltype}/TenK10K.sig_cis_qtl_pairs.chr{chr_num}.csv")
    if (!file.exists(sig_file)) next

    sig_data <- fread(sig_file)[qval < 0.05]
    sig_data_list[[chr_num]] <- sig_data
    if (!nrow(sig_data)) next

    raw_data <- as.data.table(read_parquet(
        glue("Inputs/Raw/caQTL/{celltype}/TenK10K.cis_qtl_pairs.chr{chr_num}.parquet"),
        col_select = c(
            "phenotype_id", "variant_id", "af",
            "slope", "slope_se", "pval_nominal"
        )
    ))[phenotype_id %in% sig_data$phenotype_id]

    # Remove INDELs
    raw_data[, c("chrom", "position", "ref", "effect") :=
                 tstrsplit(variant_id, ":", fixed = TRUE)]
    raw_data <- raw_data[nchar(ref) == 1 & nchar(effect) == 1]
    if (!nrow(raw_data)) next

    processed_data <- na.omit(raw_data[, .(
        phenotype_id,
        beta = slope,
        varbeta = slope_se^2,
        position,
        snp = variant_id,
        MAF = pmin(af, 1 - af),
        pval_nominal
    )])
    write_fst(processed_data, glue("{caqtl_output}/chr{chr_num}.fst"))
}

fwrite(
    rbindlist(sig_data_list, use.names = TRUE, fill = TRUE),
    glue("{summary_dir}/{celltype}.csv")
)