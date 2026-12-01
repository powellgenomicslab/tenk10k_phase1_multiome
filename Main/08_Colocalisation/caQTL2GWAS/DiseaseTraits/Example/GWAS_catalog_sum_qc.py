# GWAS summary data format QC
# This script generates parsed GWAS summary from the original file downloaded from GWAS catalog
# The parsed file will be further converted to .fst format for coloc analysis
# by DiseaseTraits/1_process_GWAS.R (or prepare_inputs.R in this example)

import pandas as pd

file_path = './gwas_catalog/gcst/28604730-GCST004748-EFO_0001071.h.tsv.gz'

df = pd.read_csv(file_path, sep='\t', compression='gzip',usecols =['hm_chrom','hm_pos','hm_beta','standard_error','hm_other_allele','hm_effect_allele', 'p_value'])
df = df[~df['hm_chrom'].isna()]
df['chromosome'] = 'chr'+df['hm_chrom'].astype(str)
df['position'] = df['hm_pos'].astype(int)
df['beta'] = df['hm_beta']
df = df[~df['beta'].isna()]

df['varbeta'] = df['standard_error']**2
df['snp'] = df['chromosome'].astype(str) + '_' + df['position'].astype(str) + '_' + df['hm_other_allele'].astype(str) + '_' + df['hm_effect_allele'].astype(str)
df[['chromosome', 'position', 'snp', 'beta', 'varbeta','p_value']].to_csv('./gwas_catalog/gcst/gcst-gwas-catalogs/GCST004748.h_parsed.tsv', sep = '\t')
