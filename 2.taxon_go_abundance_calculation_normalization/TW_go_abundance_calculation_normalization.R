# Calculate the GO abundance and normalize the GO abundance matrix
rm(list=ls())
# Load libraries
library(openxlsx)
library(stringr)
library(getopt)
library(dplyr)
library(tidyverse)
library(reshape2)
library(scales)


# 10 plex TMT labels
ion_names = c(
  'Ion_126.128',
  'Ion_127.125',
  'Ion_127.131',
  'Ion_128.128',
  'Ion_128.134',
  'Ion_129.131',
  'Ion_129.138',
  'Ion_130.135',
  'Ion_130.141',
  'Ion_131.138'
)

# The text file that stores the information on the intensities of peptides
pep_intensity_path = './peptide_intensity_data/TW_peptide_intensity.tsv'
# The the unipept output file that stores the go information of peptides
unipept_out_path = './unipept_output_data/TW_unipept_annotation.xlsx'
# The meta file that stores the sample name of each plex in TMT experiments
sample_info_path = './MS_experiment_sample_info/TW_MS_experiment_sample_info.xlsx'

pep_intensity_df = read.csv(pep_intensity_path, sep = '\t')
sample_info_df = read.xlsx(sample_info_path)
batch_name = sapply(strsplit(sample_info_df$experiment,'-'),function(x) x[1])

# Add experiment name postfixes to the taxon name
for (i in 4:13) {
  sample_info_df[, i] = paste(sample_info_df[, i], batch_name, sep =
                                '_')
}

unipept_out_df = read.xlsx(unipept_out_path)


# get GO annotation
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

all_df = rbind(cc_df,mf_df,bp_df)

all_df = all_df %>% filter(ratio > 0.05 & !is.na(ratio))

peptide_go_intensity_df = merge(pep_intensity_df,
                                all_df,
                                by.x = 'peptide',
                                by.y = 'peptide')

intensity_sum = function(peptide_go_intensity_df,
                         ion_names) {
  x = aggregate(
    peptide_go_intensity_df[, ion_names],
    by = list(
      peptide_go_intensity_df$experiment,
      peptide_go_intensity_df$Go.Terms
    ),
    sum
  )
  return(x)
}

experiment_go_intensity_df = intensity_sum(peptide_go_intensity_df, ion_names)
colnames(experiment_go_intensity_df)[1:2] = c('experiment', 'Go.Terms')

# Get the sample name according to the TMT channel in each MS experiments
x = melt(
  experiment_go_intensity_df,
  id.vars = c('experiment', 'Go.Terms'),
  measure.vars = ion_names,
  variable.name = 'channel',
  value.name = 'intensity'
)

y = melt(
  sample_info_df,
  id.vars = c('experiment'),
  measure.vars = ion_names,
  variable.name = 'channel',
  value.name = 'sample'
)

z = merge(x, y, by = c('experiment', 'channel'))

# Removal of samples that are not suitable for further analysis
z$sample = gsub('\n', '_', z$sample)
# Disqualified samples in the experiment
z = z %>% filter(!str_detect(sample, 'Disqualified'))
# QC2: pool of Late Stage Tumor
z = z %>% filter(!str_detect(sample, 'LateStageTumor'))

# Reshape the data to a go_sample_abundance matrix
out_df = acast(
  z,
  Go.Terms ~ sample,
  value.var = 'intensity',
  drop = F,
  fun.aggregate = sum
)
out_df[out_df == 0] = NA

# Sample types: NAT or Tumor
sample_type = sapply(
  str_split(colnames(out_df), '_'),
  FUN = function(x)
    x[[2]]
)
sample_id = colnames(out_df)

out_df_header = rbind(sample_type, sample_id)
out_df_header[out_df_header == 'Normal Adjacent Tissue'] = 'NAT'


# internal reference scaling normalization (IRS)
raw_frame = out_df
ir_sample = data.frame(raw_frame[,str_detect(colnames(raw_frame),'QC')])
ir_sample_names = colnames(ir_sample)
sum(ir_sample==0,na.rm=T) ## there are some ref-channels that were 0
ir_sample[ir_sample==0] = NA
sum(ir_sample==0,na.rm=T)
ir_sample$average = apply(ir_sample, 1, function(x) exp(mean(log(x), na.rm=T)))
ir_fracs = ir_sample$average / ir_sample[,1:27]

data_exp = raw_frame[,str_detect(colnames(raw_frame), '_Proteome_Batch001$')]
ir_frac_exp = ir_fracs[, str_detect(colnames(ir_fracs), '_Proteome_Batch001$')]
irs_frame = data_exp * ir_frac_exp

ir_sample_postfix = sapply(str_split(ir_sample_names,'.Reported_'),function(x) x[2])[2:27]

for (exp_name in ir_sample_postfix) {
  data_exp = raw_frame[,str_detect(colnames(raw_frame), exp_name)]
  ir_frac_exp = ir_fracs[, str_detect(colnames(ir_fracs), exp_name)]
  irs_frame = cbind(irs_frame, data_exp * ir_frac_exp)
}

# sample loading normalization (SL)
raw_frame = irs_frame
col_sums = colSums(raw_frame,na.rm = T)
target = mean(col_sums)
norm_facts = target / col_sums
irs_sl_frame = sweep(raw_frame, 2, norm_facts, FUN='*')

# Write the data after IRS + SL normalization
write_frame = irs_sl_frame
write_frame = write_frame[,!str_detect(colnames(write_frame), 'QC')]

sample_type = sapply(
  str_split(colnames(write_frame), '_'),
  FUN = function(x)
    x[[2]]
)
sample_id = colnames(write_frame)

out_df_header = rbind(sample_type, sample_id)
out_df_header[out_df_header == 'Normal Adjacent Tissue'] = 'NAT'

# Remove the high missing ratio (> 0.9) taxon in both tumor and NAT samples
data_matrix_frame = write_frame
sample_type = out_df_header['sample_type', ]

is_na_NAT_data_matrix_frame = is.na(data_matrix_frame[, sample_type == "NAT"])
is_na_Tumor_data_matrix_frame = is.na(data_matrix_frame[, sample_type ==
                                                          "Tumor"])

row_NAT_na_count_data_matrix_frame = apply(is_na_NAT_data_matrix_frame, 1, sum)
row_Tumor_na_count_data_matrix_frame = apply(is_na_Tumor_data_matrix_frame, 1, sum)

is_NAT_na_ratio_smallerthreshold_matrix_frame = row_NAT_na_count_data_matrix_frame / 
  ncol(is_na_NAT_data_matrix_frame) < 0.9
is_Tumor_na_ratio_smallerthreshold_matrix_frame = row_Tumor_na_count_data_matrix_frame / 
  ncol(is_na_Tumor_data_matrix_frame) < 0.9
is_all_na_ratio_smallerthreshold_matrix_frame = is_NAT_na_ratio_smallerthreshold_matrix_frame |
  is_Tumor_na_ratio_smallerthreshold_matrix_frame

data_matrix_NAsmallerthreshold_frame = data_matrix_frame[is_all_na_ratio_smallerthreshold_matrix_frame, ]

write.table(
  data_matrix_NAsmallerthreshold_frame,
  './output_go_abundance_data/TW_go_abundance_IRS_SLS_NAfiltered.tsv',
  col.names = F,
  sep = '\t',
  quote = F
)

write.table(
  out_df_header,
  './output_go_abundance_data/TW_go_abundance_IRS_SLS_NAfiltered.header',
  col.names = F,
  sep = '\t',
  quote = F
)
