# Calculate the GO abundance and normalize the GO abundance matrix
rm(list=ls())
library(openxlsx)
library(stringr)
library(getopt)
library(dplyr)
library(reshape2)
library(ggplot2)
library(tidyverse)


# The text file that stores the information on the intensities of peptides
pep_intensity_path = './peptide_intensity_data/CNHPP_peptide_intensity.tsv'
# The the unipept output file that stores the GO information of peptides
unipept_out_path = './unipept_output_data/CNHPP_unipept_annotation.xlsx'

pep_intensity_df = read.csv(pep_intensity_path, sep = '\t')
unipept_out_df = read.xlsx(unipept_out_path)

cc_df = unipept_out_df[,c('peptide','GO..cellular.component.')]
mf_df = unipept_out_df[,c('peptide','GO..molecular.function.')]
bp_df = unipept_out_df[,c('peptide','GO..biological.process.')]

cc_df = cc_df %>% as_tibble() %>% separate_rows(GO..cellular.component., sep = "\t")
mf_df = mf_df %>% as_tibble() %>% separate_rows(GO..molecular.function., sep = "\t")
bp_df = bp_df %>% as_tibble() %>% separate_rows(GO..biological.process., sep = "\t")

changeColNames = function(df) {
  colnames(df)[2] = 'Go.Terms'
  return(df)
}

get_ratio = function(all_df){
  all_df$ratio = sapply(strsplit(all_df$Go.Terms, ' '),function(x) x[2])
  all_df$ratio = as.numeric(substr(all_df$ratio, 2, nchar(all_df$ratio)-2)) / 100
  all_df$Go.Terms = sapply(strsplit(all_df$Go.Terms, ' '),function(x) x[1])
  return(all_df)
}

cc_df = changeColNames(cc_df)
mf_df = changeColNames(mf_df)
bp_df = changeColNames(bp_df)

cc_df = get_ratio(cc_df)
mf_df = get_ratio(mf_df)
bp_df = get_ratio(bp_df)

## get the protein ratio and filter the peptides with protein ratio > 5% (refer to metaquantome https://doi.org/10.1074/mcp.RA118.001240)  
all_df = rbind(cc_df,mf_df,bp_df)
all_df = all_df %>% filter(ratio > 0.05 & !is.na(ratio))

pep_intensity_df = pep_intensity_df %>% filter(peptide %in% all_df$peptide)

peptide_go_intensity_df = merge(pep_intensity_df,
                                all_df,
                                by.x = 'peptide',
                                by.y = 'peptide')

# Calculate the abundances of GOs
intensity_sum = function(peptide_go_intensity_df) {
  x = aggregate(
    peptide_go_intensity_df$intensity,
    by = list(
      peptide_go_intensity_df$sample,
      peptide_go_intensity_df$Go.Terms
    ),
    sum
  )
  return(x)
}

sample_go_intensity_df = intensity_sum(peptide_go_intensity_df)
colnames(sample_go_intensity_df) = c('sample', 'go', 'intensity')

# Reshape the data to a go_sample_abundance matrix
out_df = acast(
  sample_go_intensity_df,
  go ~ sample,
  value.var = 'intensity',
  drop = F,
  fun.aggregate = mean
)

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
col_sums = colSums(raw_frame, na.rm = T)
target = mean(col_sums)
norm_facts = target / col_sums
sl_frame = sweep(raw_frame, 2, norm_facts, FUN = '*')

# Remove the high missing ratio (> 0.9) go in both tumor and NAT samples
data_matrix_frame = sl_frame
sample_type = out_df_header['sample_type', ]

is_na_NAT_data_matrix_frame = is.na(data_matrix_frame[, sample_type == "NF"])
is_na_Tumor_data_matrix_frame = is.na(data_matrix_frame[, sample_type ==
                                                          "TF"])

row_NAT_na_count_data_matrix_frame = apply(is_na_NAT_data_matrix_frame, 1, sum)
row_Tumor_na_count_data_matrix_frame = apply(is_na_Tumor_data_matrix_frame, 1, sum)

is_NAT_na_ratio_smallerthreshold_matrix_frame = row_NAT_na_count_data_matrix_frame / ncol(is_na_NAT_data_matrix_frame) < 0.9
is_Tumor_na_ratio_smallerthreshold_matrix_frame = row_Tumor_na_count_data_matrix_frame / ncol(is_na_Tumor_data_matrix_frame) < 0.9
is_all_na_ratio_smallerthreshold_matrix_frame = is_NAT_na_ratio_smallerthreshold_matrix_frame |
  is_Tumor_na_ratio_smallerthreshold_matrix_frame

data_matrix_NAsmallerthreshold_frame = data_matrix_frame[is_all_na_ratio_smallerthreshold_matrix_frame, ]


# write the data after sample loading normalization
write_frame = data_matrix_NAsmallerthreshold_frame
sample_type = sapply(
  str_split(colnames(write_frame), '_'),
  FUN = function(x)
    x[[3]]
)
sample_type[sample_type == 'NF'] = 'NAT'
sample_type[sample_type == 'TF'] = 'Tumor'
sample_id = colnames(write_frame)
out_df_header = rbind(sample_type, sample_id)

write.table(
  write_frame,
  './output_go_abundance_data/CNHPP_go_abundance_SLS_NAfiltered.tsv',
  col.names = F,
  sep = '\t',
  quote = F
)

write.table(
  out_df_header,
  './output_go_abundance_data/CNHPP_go_abundance_SLS_NAfiltered.header',
  col.names = F,
  sep = '\t',
  quote = F
)
