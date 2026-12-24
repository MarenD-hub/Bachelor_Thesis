######### CRISPRcleanR
# remove gene-independent effects

# load library
library(CRISPRcleanR)

# read in read counts sgRNAs
raw_counts <- read.csv(file = "raw_counts_Jac.csv", header = TRUE)
raw_counts <- raw_counts[,-13] # remove one duplicate in column 13

# read in Jac_anno file
Jac_anno <- read.csv(file = "Jacquere_anno.csv", header = TRUE)
# name first column from X to sgRNA
names(Jac_anno)[names(Jac_anno) == "X"] = "sgRNA"
# Jac_anno needs row names, use sequences of sgRNAs
rownames(Jac_anno) <- Jac_anno$sgRNA

# sanity check
# do both annotation and raw counts feature the same sgRNAs?
all(raw_counts$Construct.Barcode %in% Jac_anno$sgRNA)  
# are they also in the same order?
all(raw_counts$Construct.Barcode == Jac_anno$sgRNA) 

# reorder sgNRAs
Jac_anno <- Jac_anno[match(raw_counts$Construct.Barcode, Jac_anno$sgRNA),]

# combine raw counts and sgRNAs into all_data variable
all_data <- cbind(Jac_anno[,1:2], raw_counts[,3:35])


################################################################################
# Define cell lines, conditions and replicates
cell_lines <- c("T98G", "LN18", "LN229", "LNZ308")
conditions <- c("Ctrl", "TMZ", "RT", "Combi")
replicates <- c("A", "B")


# --------------------------------------------------
# Save the output and define data structure
# --------------------------------------------------

#list for storing all raw counts 
all_raw_counts <- list()

# list for storing corrected counts for mageck 
all_corrected_counts_for_mageck <- list()

# list for all normalized counts
all_normalized_counts <- list()

# list for all corrected LFCs
all_corrected_LFCs <- list()

# list for all uncorrected LFCs
all_LFCs_uncorrected <- list()


# ============================================================
# FUNCTION 1: Combine count tables
# ============================================================

combine_count_tables <- function(count_list) {
  
  sample_names <- names(count_list)
  
  # Use the first sample to initialize the identifier columns
  first_table <- as.data.frame(count_list[[1]])
  
  required_cols <- c("sgRNA", "gene", "plasmid")
  
  if (!all(required_cols %in% colnames(first_table))) {
    stop("Count table must contain columns: sgRNA, gene, plasmid. ",
         "Check the structure of count_list[[1]].")
  }
  
  combined <- first_table[, required_cols, drop = FALSE]
  
  # Add one sample-specific count column at a time
  for (sample in sample_names) {
    
    current <- as.data.frame(count_list[[sample]])
    
    count_col <- setdiff(colnames(current), required_cols)
    
    if (length(count_col) != 1) {
      stop(
        paste("Expected exactly one sample-specific count column in:", sample))
    }
    
    # Match guides to ensure the counts are assigned correctly
    idx <- match(combined$sgRNA, current$sgRNA)
    
    if (anyNA(idx)) {
      stop(
        paste("Missing sgRNAs in sample:", sample))
    }
    
    # Check that gene annotations agree
    if (!identical(as.character(combined$gene), as.character(current$gene[idx]))) {
      stop(
        paste("Gene annotations do not match in sample:", sample))
    }
    
    # Retain the plasmid column from the first sample
    combined[[sample]] <- current[[count_col]][idx]
  }
  
  return(combined)
}


# ============================================================
# FUNCTION 2: Combine LFC tables
# ============================================================

combine_lfc_tables <- function(lfc_list, annotation = NULL) {
  
  if (length(lfc_list) == 0 || is.null(names(lfc_list))) {
    stop("The LFC list is empty or has no sample names.")
  }
  
  sample_names <- names(lfc_list)
  
  # Define the master sgRNA and gene table
  if (is.null(annotation)) {
    
    first_table <- as.data.frame(lfc_list[[1]])
    combined <- first_table[, c("sgRNA", "gene"), drop = FALSE]
    } 
  
  else {
    
    combined <- data.frame(
      sgRNA = annotation$sgRNA, 
      gene = annotation$GENES,
      stringsAsFactors = FALSE)
  }
  
  if (anyDuplicated(combined$sgRNA)) {
    stop("Duplicate sgRNA sequences in the master table.")
  }
  
  # Add one LFC column per sample
  for (sample in sample_names) {
    
    current <- as.data.frame(lfc_list[[sample]])
    value_col <- setdiff(colnames(current), c("sgRNA", "gene"))
    
    if (length(value_col) != 1) {
      stop(paste(
        "Expected exactly one LFC column in sample:", sample))
    }
    
    if (anyDuplicated(current$sgRNA)) {
      stop(paste("Duplicate sgRNAs in sample:", sample))
    }
    
    idx <- match(combined$sgRNA, current$sgRNA)
    
    # Missing corrected guides receive NA
    combined[[sample]] <- current[[value_col]][idx]
  }
  
  return(combined)
}



# ============================================================
# Loop over all 32 samples
# ============================================================
for (cell in cell_lines) {
  for (condition in conditions) {
    for (rep in replicates) {
      
      # Sample name in alldata
      sample_name <- paste0(cell, "_", condition, "_", "REP", "_", rep)
      
      # Sample name for output files
      output_name <- paste0(cell, "_", condition, "_", rep)
      
      message("Processing sample: ", sample_name)
      
      
      # --------------------------------------------------
      # 1. Create dataframe and save raw counts
      # --------------------------------------------------
      
      # count table has 60,550 sgRNAs
      
      counts_df <- cbind.data.frame(
        all_data[, "sgRNA"],
        all_data[, "GENES"],
        all_data[, "pDNA"],
        all_data[, sample_name])
      
      colnames(counts_df) <- c("sgRNA", "gene", "plasmid", output_name)
      
      write.csv(counts_df, 
                file = paste0("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/raw_counts_replicates/", output_name, ".csv"), 
                row.names = FALSE)
      
      # Store raw counts for later combination
      all_raw_counts[[output_name]] <- counts_df
      
      # --------------------------------------------------
      # 2. Normalization and fold changes
      # --------------------------------------------------
      
      # during normalization, 16 sgRNAs are excluded due to < 30 reads in the plasmid (n=60,534 sgRNAs)
      
      normANDfcs <- ccr.NormfoldChanges(
        Dframe = counts_df,
        saveToFig = TRUE,
        libraryAnnotation = Jac_anno,
        EXPname = output_name,
        outdir = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/norm_counts_LFC_uncor/")
      
      # Store normalized counts
      all_normalized_counts[[output_name]] <- normANDfcs$norm_counts
      
      # Store uncorrected LFCs
      all_LFCs_uncorrected[[output_name]] <- normANDfcs$logFCs
      
      
      # --------------------------------------------------
      # 3. LFC correction
      # --------------------------------------------------
      
      # all guides are retained during positioning
      
      gwSortedFCs <- ccr.logFCs2chromPos(
        normANDfcs$logFCs, 
        Jac_anno)
      
      # 153 sgRNAs are not corrected (CHRM=NA) and 16 sgRNAs are missing due to normalization (under 30 reads),
      # so total number is n=60,381 sgRNAs in corrected LFCs (and 169 NAs)
      
      correctedFCs <- ccr.GWclean(
        gwSortedFCs,
        display = TRUE,
        label = output_name,
        min.ngenes = 5,
        saveTO = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/cor_counts_LFCs/")
      
      corrected_logFCs <- correctedFCs$corrected_logFCs
      
      save(corrected_logFCs, 
           file = paste0("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/cor_counts_LFCs/", output_name, "_corrected_LFCs.RData"))
      
      
      # Store corrected LFCs with sgRNA and gene identifiers
      
      corrected_lfc_df <- data.frame(
        sgRNA = rownames(corrected_logFCs),
        gene = normANDfcs$logFCs$gene[match(rownames(corrected_logFCs), normANDfcs$logFCs$sgRNA)],
        correctedFC = corrected_logFCs$correctedFC,
        row.names = NULL,
        stringsAsFactors = FALSE)
      
      all_corrected_LFCs[[output_name]] <- corrected_lfc_df
      
      
      # --------------------------------------------------
      # 4. Prepare corrected counts for MAGeCK
      # --------------------------------------------------
      
      # contains 60534 sgRNAs from normalized counts
      
      correctedCounts <- ccr.correctCounts(
        output_name,
        normANDfcs$norm_counts,
        correctedFCs,
        Jac_anno, 
        OutDir = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/cor_counts_for_mageck/")
      
      # Store corrected counts for MAGeCK
      all_corrected_counts_for_mageck[[output_name]] <- correctedCounts
      
      message("Finished sample: ", sample_name)
    }
  }
}

message("All 32 samples have been processed!")




# ============================================================
# COMBINE ALL RESULTS INTO WIDE TABLES
# ============================================================

# 1. Raw counts
combined_raw_counts <- combine_count_tables(all_raw_counts)

# 2. Normalized counts
combined_normalized_counts <- combine_count_tables(all_normalized_counts)

# 3. Uncorrected LFCs
combined_uncorrected_LFCs <- combine_lfc_tables(all_LFCs_uncorrected)

# 4. Corrected LFCs, retaining all annotated sgRNAs
combined_corrected_LFCs <- combine_lfc_tables(all_corrected_LFCs, annotation = Jac_anno)

# 5. Corrected counts for MAGeCK
combined_corrected_counts <- combine_count_tables(all_corrected_counts_for_mageck)


# ============================================================
# verify the table dimensions
# ============================================================

stopifnot(
  ncol(combined_raw_counts) == 35, 
  ncol(combined_normalized_counts) == 35,
  ncol(combined_uncorrected_LFCs) == 34,
  ncol(combined_corrected_LFCs) == 34,
  ncol(combined_corrected_counts) == 35)


# ============================================================
# SAVE ALL FOUR TABLES
# ============================================================

# raw counts
write.csv(combined_raw_counts,
  file = paste0(
    "C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
    "Maren eigene Analyse/01 CRISPRcleanR/results/",
    "raw_counts_replicates/all_raw_counts.csv"),
  row.names = FALSE)

# Normalized counts
write.csv(combined_normalized_counts,
  file = paste0(
    "C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
    "Maren eigene Analyse/01 CRISPRcleanR/results/",
    "norm_counts_LFC_uncor/all_normalized_counts.csv"),
  row.names = FALSE)

# Uncorrected LFCs
write.csv(combined_uncorrected_LFCs,
  file = paste0(
    "C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
    "Maren eigene Analyse/01 CRISPRcleanR/results/",
    "norm_counts_LFC_uncor/all_uncorrected_LFCs.csv"),
  row.names = FALSE)

# Corrected LFCs
# Caution: 169 sgRNAs contain "NA" instead of a corrected LFC (before 60550 rows)
# remove the NAs (then 60381 rows)
combined_corrected_LFCs <- na.omit(combined_corrected_LFCs)

write.csv(combined_corrected_LFCs,
  file = paste0(
    "C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
    "Maren eigene Analyse/01 CRISPRcleanR/results/",
    "cor_counts_LFCs/all_corrected_LFCs.csv"),
  row.names = FALSE)

# Normalized corrected counts
write.csv(combined_corrected_counts,
  file = paste0(
    "C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
    "Maren eigene Analyse/01 CRISPRcleanR/results/",
    "cor_counts_for_mageck/all_samples_for_mageck.csv"),
  row.names = FALSE)

# Also save the MAGeCK input as a tab-separated file
write.table(combined_corrected_counts,
  file = paste0(
    "C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
    "Maren eigene Analyse/01 CRISPRcleanR/results/",
    "cor_counts_for_mageck/all_samples_for_mageck.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE)

message("All combined tables have been saved.")


