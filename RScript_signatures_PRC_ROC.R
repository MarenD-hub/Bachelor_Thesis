############### Depletion profile and gene signatures #################

# load libraries
library(CRISPRcleanR)

# read in file with corrected FCs gene level average
cor_FCs_gene_avg <- read.csv(file.path("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/gene_level_LFCs_cor_avg.csv"), header = TRUE)

# read in Jac_anno file
Jac_anno <- read.csv(file = "Jacquere_anno.csv", header = TRUE)
# name first column from X to sgRNA
names(Jac_anno)[names(Jac_anno) == "X"] = "sgRNA"
# Jac_anno needs row names, use sequences of sgRNAs
rownames(Jac_anno) <- Jac_anno$sgRNA

# Define ouput directory
output_dir <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/signatures_PRC_ROC/"


#essential and non-essential genes
essential_genes = read.delim(file = "CEGv2.txt", header = TRUE)
essential_genes = as.vector(essential_genes[,1])
essential_genes <- essential_genes[essential_genes %in% Jac_anno$GENES]

non_essential_genes = read.delim(file = "NEGv1.txt", header = TRUE)
non_essential_genes = as.vector(non_essential_genes[,1])
non_essential_genes <- non_essential_genes[non_essential_genes %in% Jac_anno$GENES]


##### Visualize pan-essential signatures in all 16 samples

# 1. Load gene signatures
data(package = "CRISPRcleanR")
data("EssGenes.ribosomalProteins")
data("EssGenes.KEGG_rna_polymerase")
data("EssGenes.DNA_REPLICATION_cons")
data("EssGenes.SPLICEOSOME_cons")

# 2. Define all gene signatures
SIGNATURES <- list(Ribosomal = EssGenes.ribosomalProteins,
                   RNA_Polymerase = EssGenes.KEGG_rna_polymerase,
                   DNA_Replication = EssGenes.DNA_REPLICATION_cons,
                   Spliceosome = EssGenes.SPLICEOSOME_cons,
                   Essentials = essential_genes,
                   Nonessentials = non_essential_genes)

# 3. Define positive and negative reference signatures
pIs <- match("Essentials", names(SIGNATURES))
nIs <- match("Nonessentials", names(SIGNATURES))

# 4. Define all 16 samples
sample_names <- setdiff(colnames(cor_FCs_gene_avg), "gene")

# Initialize lists for results
Recall_scores_all <- list()
Errors_all <- list()

# 5. Run analysis for all samples
for (sample in sample_names) {
  
  message("Processing: ", sample)
  
  # Extract fold changes and assign gene names
  FCs_gene <- cor_FCs_gene_avg[[sample]]
  names(FCs_gene) <- cor_FCs_gene_avg$gene
  
  # Define PDF filename
  pdf_file <- file.path(output_dir, "depletion_pdfs/", paste0("Depletion_signatures_", sample, ".pdf"))
  
  # Run visualization and capture errors
  Recall_scores <- tryCatch({
    
    pdf(pdf_file, width = 10, height = 7)
    
    ccr.VisDepAndSig(FCsprofile = FCs_gene,
                     SIGNATURES = SIGNATURES,
                     TITLE = paste0("Signatures_", sample),
                     pIs = pIs,
                     nIs = nIs)
    }, 
  error = function(e) {
    Errors_all[[sample]] <<- conditionMessage(e)
    message("ERROR in ", sample, ": ", conditionMessage(e))
    NULL
  }, 
  finally = {
    if (grDevices::dev.cur() != 1) {
      grDevices::dev.off()}
  })
  
  # Store recall scores
  Recall_scores_all[[sample]] <- Recall_scores
  
  message("Finished: ", sample)
}

# 6. Save recall scores as RData and RDS
save(Recall_scores_all, Errors_all, file = file.path(output_dir, "Recall_scores_all_samples.RData"))
saveRDS(Recall_scores_all, file = file.path(output_dir, "Recall_scores_all_samples.rds"))

# 7. Check whether all samples were processed successfully
failed_samples <- names(Recall_scores_all)[vapply(Recall_scores_all, is.null, logical(1))]

cat("Number of samples processed:", length(sample_names), "\n")
cat("Number of successful samples:", sum(!vapply(Recall_scores_all, is.null, logical(1))), "\n")
cat("Number of failed samples:", length(failed_samples), "\n")

if (length(failed_samples) > 0) {
  print(failed_samples)}


# 8. Combine recall scores into one table
if (length(failed_samples) == 0) {
  
  recall_matrix <- do.call(rbind, Recall_scores_all)
  recall_table <- as.data.frame(recall_matrix)
  recall_table$Sample <- rownames(recall_table)
  
  recall_table <- recall_table[, c("Sample", setdiff(names(recall_table), "Sample"))]
  
  # Export as CSV
  write.csv(recall_table, file = file.path(output_dir, "Recall_scores_all_samples.csv"), row.names = FALSE)
  print(recall_table)
}

message("Depletion and signature analysis finished!")



######################### Precision Recall Curve ########################

pr_dir <- file.path(output_dir, "pr_curves")

##### Precision-Recall curves for all 16 samples

# 1. Define samples
sample_names <- setdiff(colnames(cor_FCs_gene_avg), "gene")

# 2. Initialize result lists
PR_results_all <- list()
PR_errors_all <- list()

# 3. Calculate and save PR curves
for (sample in sample_names) {
  
  message("Processing: ", sample)
  
  # Extract fold changes for current sample
  FCs_gene <- cor_FCs_gene_avg[[sample]]
  names(FCs_gene) <- cor_FCs_gene_avg$gene
  
  # Define PDF filename
  pdf_file <- file.path(pr_dir, paste0("PR_curve_", sample, ".pdf"))
  
  # Open PDF device
  pdf(pdf_file, width = 8, height = 7)
  
  # Calculate PR curve and save plot in PDF
  PR_result <- tryCatch({
    
    ccr.PrRc_Curve(FCsprofile = FCs_gene,
                   positives = essential_genes,
                   negatives = non_essential_genes,
                   display = TRUE)}, 
  error = function(e) {
    PR_errors_all[[sample]] <<- conditionMessage(e)
    message("ERROR in ", sample, ": ", conditionMessage(e))
    NULL
    }, 
  finally = {
    dev.off()
  })
  
  # Store results
  PR_results_all[[sample]] <- PR_result
  
  message("Finished: ", sample)
}

# 4. Save all PR results as RDS
saveRDS(PR_results_all, file = file.path(output_dir, "PR_results_all_samples.rds"))

# Save as RData
save(PR_results_all, PR_errors_all, file = file.path(output_dir, "PR_results_all_samples.RData"))

# 5. Export PR curve coordinates as TXT files
# Identify successful samples
successful_samples <- names(PR_results_all)[!vapply(PR_results_all, is.null, logical(1))]

# Initialize list for individual data frames
PR_curve_data <- list()

# Extract curve coordinates for each sample
for (sample in successful_samples) {
  
  # Extract curve matrix and convert to data frame
  PR_curve_data[[sample]] <- as.data.frame(PR_results_all[[sample]]$curve)
  
  # Define individual TXT filename
  txt_file <- file.path(pr_dir, paste0("PR_curve_data_", sample, ".txt"))
  
  # Save individual sample data frame as TXT
  write.table(PR_curve_data[[sample]], file = txt_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
}

# Combine all individual data frames
PR_curve_data_all <- do.call(rbind, lapply(names(PR_curve_data), function(sample) {
  data.frame(Sample = sample, PR_curve_data[[sample]])}))

# Save combined TXT file
write.table(PR_curve_data_all, file = file.path(output_dir, "PR_curve_data_all_samples.txt"), 
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# 6. Combine PR statistics into one table
successful_samples <- names(PR_results_all)[!vapply(PR_results_all, is.null, logical(1))]

PR_statistics <- do.call(rbind, lapply(successful_samples, function(sample) {
    
    result <- PR_results_all[[sample]]
    
    data.frame(Sample = sample,
               AUC = result$AUC,
               Recall = if (is.null(result$Recall)) NA_real_
               else result$Recall,
               sigthreshold = if (is.null(result$sigthreshold)) NA_real_
               else result$sigthreshold)}))

# 7. Export combined statistics as CSV
write.csv(PR_statistics, file = file.path(output_dir, "PR_statistics_all_samples.csv"), row.names = FALSE)

# 8. Check results
cat("Successful PR curves:", length(successful_samples), "\n")
cat("Failed PR curves:", length(PR_errors_all), "\n")

print(PR_statistics)

message("PR curve analysis finished!")


######################### ROC Curve #########################
# can also be created with ggplot2 or Jupyter Notebooks

# 1. Create output folder
roc_dir <- file.path(output_dir, "roc_curves")
dir.create(roc_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Get the 16 sample names
sample_names <- setdiff(colnames(cor_FCs_gene_avg), "gene")

# 3. Store results and errors and create PDFs
ROC_results_all <- list()
ROC_errors_all <- list()

for (sample in sample_names) {
  
  message("Processing: ", sample)
  
  # Extract fold changes for the current sample
  FCs_gene <- cor_FCs_gene_avg[[sample]]
  names(FCs_gene) <- cor_FCs_gene_avg$gene
  
  # Create PDF filename
  pdf_file <- file.path(roc_dir, paste0("ROC_curve_", sample, ".pdf"))
  pdf(pdf_file, width = 8, height = 7)
  
  ROC_result <- tryCatch({
    
    ccr.ROC_Curve(FCsprofile = FCs_gene,
                  positives = essential_genes,
                  negatives = non_essential_genes,
                  display = TRUE,
                  expName = sample)
  }, 
  error = function(e) {
    ROC_errors_all[[sample]] <<- conditionMessage(e)
    message("ERROR in ", sample, ": ", conditionMessage(e))
    NULL
  }, 
  finally = {
    dev.off()
  })
  
  ROC_results_all[[sample]] <- ROC_result
  
  message("Finished: ", sample)
}

# 4. Save ROC results as RDS and RData
saveRDS(ROC_results_all, file = file.path(output_dir, "ROC_results_all_samples.rds"))
save(ROC_results_all, ROC_errors_all, file = file.path(output_dir, "ROC_results_all_samples.RData"))

# 5. Identify successful samples
successful_samples <- names(ROC_results_all)[!vapply(ROC_results_all, is.null, logical(1))]

# 6. Export PR curve coordinates as TXT files
# Initialize list for individual data frames
ROC_curve_data <- list()

# Extract curve coordinates for each sample
for (sample in successful_samples) {
  
  # Extract curve matrix and convert to data frame
  ROC_curve_data[[sample]] <- as.data.frame(ROC_results_all[[sample]]$curve)
  
  # Define individual TXT filename
  txt_file <- file.path(roc_dir, paste0("ROC_curve_data_", sample, ".txt"))
  
  # Save individual sample data frame as TXT
  write.table(ROC_curve_data[[sample]], file = txt_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)}

# Combine all individual data frames
ROC_curve_data_all <- do.call(rbind, lapply(names(ROC_curve_data), function(sample) {
    data.frame(Sample = sample, ROC_curve_data[[sample]])}))

# Save combined TXT file
write.table(ROC_curve_data_all, file = file.path(output_dir, "ROC_curve_data_all_samples.txt"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# 7. Extract AUC values
ROC_statistics <- do.call(rbind, lapply(successful_samples, function(sample) {
    result <- ROC_results_all[[sample]]
    data.frame(Sample = sample, AUC = as.numeric(result$AUC))}))

# 8. Save ROC statistics
write.csv(ROC_statistics, file = file.path(output_dir, "ROC_statistics_all_samples.csv"), row.names = FALSE)

message("ROC curve analysis finished!")
