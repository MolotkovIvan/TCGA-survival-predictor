BiocManager::install("TCGAbiolinks")
BiocManager::install("SummarizedExperiment")


library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)

#setwd('~/Desktop/Projects/OSU/BMI 7235 Machine Learning/Final_Project/')


# 1) Query RNA-seq counts
query_exp <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# 2) Download
GDCdownload(query_exp)

# 3) Prepare into a SummarizedExperiment
se <- GDCprepare(query_exp)

# Expression matrix: genes x samples
expr <- assay(se)

# Sample-level metadata containing clinical information
sample_meta <- as.data.frame(colData(se))

# Gene annotations
gene_annot <- as.data.frame(rowData(se))

# 4) Clinical data at patient level
clin <- GDCquery_clinic(project = "TCGA-BRCA", type = "clinical")

head(clin)
mean(clin$days_to_last_follow_up > 365, na.rm=TRUE)
mean(clin$days_to_death < 365, na.rm=TRUE)
sample_meta$tissue_or_organ_of_origin %>% table()
