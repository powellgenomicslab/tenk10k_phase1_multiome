# Load libraries
library(data.table)
library(glue)
library(fst)
library(arrow)

# Capture command line arguments
args <- commandArgs(trailingOnly = TRUE)
celltype <- args[1]
print(glue("Processing celltype: {celltype}"))

# Create output directory if it does not exist
dir.create(glue("ProcessedResults/{celltype}"), showWarnings = FALSE, recursive = TRUE)

sig_data_list <- list()
for (chr_num in 1:22) {
    print(glue("Processing chromosome: {chr_num}"))

    # Load significant caQTLs
    file_path <- glue(
        "{celltype}/TenK10K.sig_cis_qtl_pairs.chr{chr_num}.csv"
    )
    if (!file.exists(file_path)) {
        next
    }

    sig_data <- fread(file_path)[qval < 0.05]
    sig_data_list[[chr_num]] <- sig_data

    if (length(sig_data$phenotype_id) == 0) {
        print(glue("No significant caQTLs found for celltype {celltype} on chromosome {chr_num}."))
        next 
    }
    
    # Load raw caQTL data
    raw_data <- as.data.table(read_parquet(
        glue("{celltype}/TenK10K.cis_qtl_pairs.chr{chr_num}.parquet"),
        col_select = c(
            "phenotype_id", "variant_id", "af",
            "slope", "slope_se", "pval_nominal"
        )
    ))[phenotype_id %in% sig_data$phenotype_id]

    # Remove INDELs
    print("Removing INDELs ...")
    raw_data[, c("chr_num", "position", "ref", "effect") := tstrsplit(variant_id, ":", fixed = TRUE)]
    raw_data <- raw_data[nchar(ref) == 1 & nchar(effect) == 1]

    if (nrow(raw_data) == 0) {
        print(glue("No valid caQTLs found for celltype {celltype} on chromosome {chr_num}."))
        next
    }

    # Update columns for final output
    raw_data[, `:=`(
        snp = variant_id,
        beta = slope,
        varbeta = slope_se^2,
        MAF = pmin(af, 1 - af)
    )]    

    # Remove rows with NA values and select relevant columns
    raw_data <- na.omit(raw_data[, .(phenotype_id, beta, varbeta, position, snp, MAF, pval_nominal)])

    if (nrow(raw_data) == 0) {
        print(glue("No valid caQTLs after processing for celltype {celltype} on chromosome {chr_num}."))
        next 
    }

    # Save the processed data
    write_fst(raw_data, glue(
        "ProcessedResults/{celltype}/chr{chr_num}.fst"
    ))
}

# Combine all significant data across chromosomes and save
combined_sig_data <- rbindlist(sig_data_list, use.names = TRUE, fill = TRUE)
fwrite(
    combined_sig_data, 
    glue("ResultSummaries/{celltype}.csv"),
    row.names = FALSE
)

print("Finished!")
