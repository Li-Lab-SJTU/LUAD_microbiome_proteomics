# calculate the taxon abundance and normalize the taxon abundance matrix
rm(list=ls())
# Load libraries
library(openxlsx)
library(stringr)
library(getopt)
library(dplyr)
library(reshape2)
library(ggplot2)
library(scales)

# The text file that stores the information on the intensities of peptides
pep_intensity_path = './peptide_intensity_data/CNHPP_peptide_intensity.tsv'
# The the unipept output file that stores the taxon information of peptides
unipept_out_path = './unipept_output_data/CNHPP_unipept_annotation.xlsx'

pep_intensity_df = read.csv(pep_intensity_path, sep = '\t')
unipept_out_df = read.xlsx(unipept_out_path)

pep_intensity_df = pep_intensity_df %>% filter(peptide %in% unipept_out_df$peptide)

# Calculate the abundances of taxa at different levels
intensity_add = function(peptide_taxonomy_intensity_df,
                         taxa_name) {
  x = aggregate(
    peptide_taxonomy_intensity_df$intensity,
    by = list(
      peptide_taxonomy_intensity_df$sample,
      peptide_taxonomy_intensity_df[, taxa_name]
    ),
    sum
  )
  return(x)
}

get_taxon_intensity = function(pep_intensity_df,unipept_out_df) {
  peptide_taxonomy_intensity_df = merge(pep_intensity_df,
                                        unipept_out_df,
                                        by.x = 'peptide',
                                        by.y = 'peptide',
  )
  
  
  sample_taxonomy_intensity_df = rbind(
    intensity_add(peptide_taxonomy_intensity_df, 'domain_realm'),
    intensity_add(peptide_taxonomy_intensity_df, 'phylum'),
    intensity_add(peptide_taxonomy_intensity_df, 'class'),
    intensity_add(peptide_taxonomy_intensity_df, 'order'),
    intensity_add(peptide_taxonomy_intensity_df, 'family'),
    intensity_add(peptide_taxonomy_intensity_df, 'genus'),
    intensity_add(peptide_taxonomy_intensity_df, 'species')
  )
  colnames(sample_taxonomy_intensity_df) = c('sample', 'taxonomy', 'intensity')
  
  out_df = acast(sample_taxonomy_intensity_df, taxonomy ~ sample, value.var = 'intensity', drop = F, fun.aggregate = sum)
  
  out_df = out_df[!rownames(out_df) %in% c('_dr',
                                           '_p',
                                           '_c',
                                           '_f',
                                           '_o',
                                           '_g',
                                           '_s'), ]
  out_df[out_df==0] = NA
  return(out_df)
}

out_df = get_taxon_intensity(pep_intensity_df,unipept_out_df)
out_df = out_df[-1,]

# Sample types: NAT or Tumor
sample_type = sapply(
  str_split(colnames(out_df), '_'),
  FUN = function(x)
    x[[3]]
)
sample_id = colnames(out_df)
out_df_header = rbind(sample_type, sample_id)

# sample loading normalization
# sl : sample loading
raw_frame = out_df
col_sums = colSums(raw_frame,na.rm = T)
target = mean(col_sums)
norm_facts = target / col_sums
sl_frame = sweep(raw_frame, 2, norm_facts, FUN='*')

# Remove the high missing ratio (> 0.9) taxon in both tumor and NAT samples
data_matrix_frame = sl_frame
sample_type = out_df_header['sample_type',]

is_na_NAT_data_matrix_frame = is.na(data_matrix_frame[, sample_type == "NF"])
is_na_Tumor_data_matrix_frame = is.na(data_matrix_frame[, sample_type ==
                                                          "TF"])

row_NAT_na_count_data_matrix_frame = apply(is_na_NAT_data_matrix_frame, 1, sum)
row_Tumor_na_count_data_matrix_frame = apply(is_na_Tumor_data_matrix_frame, 1, sum)

is_NAT_na_ratio_smallerthreshold_matrix_frame = row_NAT_na_count_data_matrix_frame /
  ncol(is_na_NAT_data_matrix_frame) < 0.9
is_Tumor_na_ratio_smallerthreshold_matrix_frame = row_Tumor_na_count_data_matrix_frame / 
  ncol(is_na_Tumor_data_matrix_frame) < 0.9
is_all_na_ratio_smallerthreshold_matrix_frame = is_NAT_na_ratio_smallerthreshold_matrix_frame |
  is_Tumor_na_ratio_smallerthreshold_matrix_frame

data_matrix_NAsmallerthreshold_frame = data_matrix_frame[is_all_na_ratio_smallerthreshold_matrix_frame,]

##write the data after sample loading normalization
write_frame = data_matrix_NAsmallerthreshold_frame

sample_type = sapply(
  str_split(colnames(write_frame), '_'),
  FUN = function(x)
    x[[3]]
)
sample_id = colnames(write_frame)
out_df_header = rbind(sample_type, sample_id)

write.table(
  write_frame,
  './output_taxon_abundance_data/CNHPP.taxon_abundance.sl.NAfiltered.tsv',
  col.names = F,
  sep = '\t',
  quote = F
)

write.table(
  out_df_header,
  './output_taxon_abundance_data/CNHPP.taxon_abundance.sl.NAfiltered.header',
  col.names = F,
  sep = '\t',
  quote = F
)
