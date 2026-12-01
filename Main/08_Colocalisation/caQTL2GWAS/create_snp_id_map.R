# Create the SNP-ID mapping table used to align GWAS variants with caQTL variants
#
# Input:  TenK10K PLINK .bim files (chr1-22). These are the same common-variant
#         genotypes used for caQTL mapping in 07_caQTL_mapping/TensorQTL/3_tensorQTL.py.
# Output: snp_id_map.fst, with one row per variant:
#           id            - variant ID from the .bim file
#           bim_style     - chr:pos:A2:A1, the allele order used in the caQTL variant IDs
#           swapped_style - chr:pos:A1:A2, the same variant with the alleles swapped
# Next:   1_process_GWAS.R in BloodTraits/, DiseaseTraits/ and NewDiseases/, and
#         DiseaseTraits/Example/prepare_inputs.R, read this table. GWAS variants
#         matching swapped_style are renamed to bim_style and their beta is reversed.

# Load libraries
library(data.table)
library(glue)
library(fst)

# Create SNP ID mapping using PLINK .bim file
df_list <- list()
for (chr_num in 1:22) {
    print(glue("Processing chromosome {chr_num}..."))
    bim <- fread(
        glue("/g/data/ei56/ax3061/proj/tenk10k/caQTL/data/genotype/TenK10K_TOB_ATAC_renamed_chr{chr_num}_common_variants_qced.bim"),
        select = c(1, 2, 4, 5, 6),
        col.names = c("chr", "id", "pos", "a1", "a2")
    )
    bim[, bim_style := paste(chr, pos, a2, a1, sep = ":")]
    bim[, swapped_style := paste(chr, pos, a1, a2, sep = ":")]
    df_list[[chr_num]] <- bim[, .(id, bim_style, swapped_style)]
}
df <- rbindlist(df_list)

# Save mapping to file
write_fst(df, "/g/data/fy54/od8037/TenK10K/ColocNew/snp_id_map.fst")
