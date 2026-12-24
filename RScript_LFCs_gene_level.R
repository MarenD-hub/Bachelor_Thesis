###### convert corrected and uncorrected LFCs from sgRNA level to gene level and save as .csv files 

# load CRISPRcleanR library
library(CRISPRcleanR)

# read in corrected and uncorrected LFCs from CRISPRcleanR loop
all_LFCs_uncor <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/norm_counts_LFC_uncor/all_uncorrected_LFCs.csv", header = TRUE)
all_LFCs_cor <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/cor_counts_LFCs/all_corrected_LFCs.csv", header = TRUE)

# read in Jacquere annotation file
Jac_anno <- read.csv(file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/input/Jacquere_anno.csv", header = TRUE)
# name first column from X to sgRNA
names(Jac_anno)[names(Jac_anno) == "X"] <- "sgRNA"
#Jac_anno needs rownames
rownames(Jac_anno) = Jac_anno$sgRNA


### convert all uncorrected LFCs to gene level

# 1. prepare LFC data
lfc_data <- all_LFCs_uncor[, !(colnames(all_LFCs_uncor) %in% c("sgRNA", "gene")), drop = FALSE]

# set sgRNAs as rownames
rownames(lfc_data) <- all_LFCs_uncor$sgRNA

# 2. find out whether all sgRNAs are annotated
stopifnot(all(rownames(lfc_data) %in% rownames(Jac_anno)))

# 3. aggregate each sample
gene_LFC_list <- lapply(colnames(lfc_data), function(sample_name) {
  
  # IMPORTANT: sgRNA-IDs as names for vector
  sample_vector <- setNames(lfc_data[[sample_name]], rownames(lfc_data))
  
  ccr.geneMeanFCs(
    sgRNA_FCprofile = sample_vector,
    libraryAnnotation = Jac_anno)
  })

names(gene_LFC_list) <- colnames(lfc_data)

# 4. collect all gene names
all_genes <- sort(unique(unlist(lapply(gene_LFC_list, names))))

# 5. make Gene-Level-Dataframe
gene_LFCs <- data.frame(gene = all_genes)

for (sample_name in names(gene_LFC_list)) {
  gene_LFCs[[sample_name]] <- gene_LFC_list[[sample_name]][
    match(all_genes, names(gene_LFC_list[[sample_name]]))]
}

# 6. save CSV file
write.csv(gene_LFCs,
          file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/LFCs_gene_level/gene_level_LFCs_uncorrected.csv",
          row.names = FALSE,
          na = "")

# 7. check results
dim(gene_LFCs)
head(gene_LFCs)


#---------------------------------------------------------------------

### convert all corrected LFCs to gene level

# 1. prepare LFC data
lfc_data <- all_LFCs_cor[, !(colnames(all_LFCs_cor) %in% c("sgRNA", "gene")), drop = FALSE]

# set sgRNAs as rownames
rownames(lfc_data) <- all_LFCs_cor$sgRNA

# 2. find out whether all sgRNAs are annotated
stopifnot(all(rownames(lfc_data) %in% rownames(Jac_anno)))

# 3. aggregate each sample
gene_LFC_list <- lapply(colnames(lfc_data), function(sample_name) {
  
  # IMPORTANT: sgRNA-IDs as names for vector
  sample_vector <- setNames(lfc_data[[sample_name]], rownames(lfc_data))
  
  ccr.geneMeanFCs(
    sgRNA_FCprofile = sample_vector,
    libraryAnnotation = Jac_anno)
})

names(gene_LFC_list) <- colnames(lfc_data)

# 4. collect all gene names
all_genes <- sort(unique(unlist(lapply(gene_LFC_list, names))))

# 5. make Gene-Level-Dataframe
gene_LFCs <- data.frame(gene = all_genes)

for (sample_name in names(gene_LFC_list)) {
  gene_LFCs[[sample_name]] <- gene_LFC_list[[sample_name]][
    match(all_genes, names(gene_LFC_list[[sample_name]]))]
}

# 6. save CSV file
write.csv(gene_LFCs,
          file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/LFCs_gene_level/gene_level_LFCs_corrected.csv",
          row.names = FALSE,
          na = "")

# 7. check results
dim(gene_LFCs)
head(gene_LFCs)
