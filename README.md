# Proteomic Lung Adenocarcinoma Microbiome Analysis
The codes of statistical analysis and visualization of "Proteomic Characterization Reveals Microbiome Diversity in Lung Adenocarcinoma Cohorts"

# Directory contents
## 1.separate_fdr_calculation
__add_FDR_in_msgf_tsvfile_separateFDR_revise.R :__ Calculate the separate fdr of microbial PSMs in the MF-GF+ output files.

__20170207_LC_TMTB1_prot_F15_01.mzML.s3.smalldb.tsv :__ An example file for the separate fdr calculation. MS-GF+ Output file of one fraction of MS experiments in the TW cohort. 

## 2.taxon_go_abundance_calculation_normalization
__MS_experiment_sample_info :__ The sample information of each plex in the TMT-10 plex analysis cohorts TW.

__normalization_plots :__ The taxon/go abundance distribution before and after normalization.

__output_go/taxon_abundance_data :__ The abundances of microbial taxa or GO terms in samples of each cohort.

-  `*.noheader` : The abundances data.       
-  `*.header` : The header file, contains the sample names and sample types (tumor or NAT) of each cohort.

__peptide_intensity_data :__ The intensity values of identified microbial peptides in each sample in the three cohorts.

__unipept_output_data :__ The taxonomic annotations and GO (Gene Ontology) annotations of the identified microbial peptides in Unipept metaproteomics annotation. 

***_go/abundance_calculation_normalization.R :** The script to calculate and normalize the go terms/taxon abundances in each sample of the two cohorts, combining the peptide_intensity_data and unipept_output_data.

## 3.two_part_wilcoxon_test
__test_result :__ The results of statistical tests of the taxon/go term abundances between the tumor and NAT samples in each cohort.

__statistical_test.R :__ The script of statistical test. 

__two_part_test.R :__ The function of two-part wilcoxon test.

