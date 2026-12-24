######### Density plots of uncorrected and corrected LFCs 

# read in files on gene level
sgRNA_level_LFCs_cor <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/cor_counts_LFCs/all_corrected_LFCs.csv", header = TRUE)
sgRNA_level_LFCs_uncor <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/norm_counts_LFC_uncor/all_uncorrected_LFCs.csv", header = TRUE)
gene_level_LFCs_cor <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/LFCs_gene_level/gene_level_LFCs_corrected.csv", header = TRUE)
gene_level_LFCs_uncor <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/LFCs_gene_level/gene_level_LFCs_uncorrected.csv", header = TRUE)

# load libraries
library(ggplot2)
library(CRISPRcleanR)
library(dplyr)
library(tidyr)

# read in Jac_anno file
Jac_anno <- read.csv(file = "Jacquere_anno.csv", header = TRUE)
# name first column from X to sgRNA
names(Jac_anno)[names(Jac_anno) == "X"] = "sgRNA"
# Jac_anno needs row names, use sequences of sgRNAs
rownames(Jac_anno) <- Jac_anno$sgRNA

#essential and non-essential genes
essential_genes = read.delim(file = "CEGv2.txt", header = TRUE)
essential_genes = as.vector(essential_genes[,1])
essential_genes <- essential_genes[essential_genes %in% Jac_anno$GENES]

non_essential_genes = read.delim(file = "NEGv1.txt", header = TRUE)
non_essential_genes = as.vector(non_essential_genes[,1])
non_essential_genes <- non_essential_genes[non_essential_genes %in% Jac_anno$GENES]


# ------------------- sgRNA LEVEL ----------------------

# sanity check: 
# do both dataframes (corrected and uncorrected LFCs) contain the same sgRNAs?
all(sgRNA_level_LFCs_cor$sgRNA %in% sgRNA_level_LFCs_uncor$sgRNA)
# returns TRUE
all(gene_level_LFCs_cor$gene %in% gene_level_LFCs_uncor$gene)
# returns TRUE

# for sgRNA extractions, use uncorrected LFC dataframe, 
# since this one was used to create all other dataframes

# extract all sgRNAs for essential genes as vector
essential_sgRNAs <- sgRNA_level_LFCs_uncor$sgRNA[sgRNA_level_LFCs_uncor$gene %in% essential_genes]

# extract all sgRNAs for non-essential genes as vector
non_essential_sgRNAs <- sgRNA_level_LFCs_uncor$sgRNA[sgRNA_level_LFCs_uncor$gene %in% non_essential_genes]

# extract all sgRNAs with NO_SITE as vector
NO_SITE_sgRNAs <- sgRNA_level_LFCs_uncor$sgRNA[sgRNA_level_LFCs_uncor$gene == "NO_SITE"]

# extract all sgRNAs with ONE_SITE_INTERGENIC as vector
ONE_SITE_INTERGENIC_sgRNAs <- sgRNA_level_LFCs_uncor$sgRNA[sgRNA_level_LFCs_uncor$gene == "ONE_SITE_INTERGENIC"]


### make sgRNA level files into averages of the replicates A and B 

# define function
average_sgRNA_level <- function(df, output_file) {
  
  averaged_df <- df |> 
    pivot_longer(cols = -c(gene, sgRNA),
                 names_to = c("cell_line", "condition", "replicate"),
                 names_pattern = "(.+)_(Ctrl|TMZ|RT|Combi)_([AB])$",
                 values_to = "LFC") |>
    group_by(gene, sgRNA, cell_line, condition) |>
    summarise(avg = mean(LFC, na.rm = TRUE),
              .groups = "drop") |>
    unite("sample", cell_line, condition, sep = "_") |>
    mutate(sample = paste0(sample, "_avg")) |>
    pivot_wider(names_from = sample,
                values_from = avg) |>
    select(sgRNA, 
           gene,
           matches("^T98G_"),
           matches("^LN18_"),
           matches("^LN229_"),
           matches("^LNZ308_"))
  
  # Save the averaged data frame as a CSV file
  write.csv(averaged_df, file = output_file, row.names = FALSE)
  
  # Return the averaged data frame
  return(averaged_df)
}


# call the function for the sgRNA level dataframes
sgRNA_level_LFCs_uncor_avg <- average_sgRNA_level(sgRNA_level_LFCs_uncor, "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/sgRNA_level_LFCs_uncor_avg.csv")

sgRNA_level_LFCs_cor_avg <- average_sgRNA_level(sgRNA_level_LFCs_cor, "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/sgRNA_level_LFCs_cor_avg.csv")


# Output folder definition
out_dir_uncor_sgRNA <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/density_plots_sgRNAs_uncorrected_LFCs"
out_dir_cor_sgRNA <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/density_plots_sgRNAs_corrected_LFCs"



### Function to calculate shared axis limits
get_axis_limits_sgRNA <- function(df_uncor, df_cor, sample_name) {
  
  # Define the four sgRNA subsets
  subsets <- list(essential_sgRNAs = essential_sgRNAs,
                  non_essential_sgRNAs = non_essential_sgRNAs,
                  NO_SITE_sgRNAs = NO_SITE_sgRNAs,
                  ONE_SITE_INTERGENIC_sgRNAs = ONE_SITE_INTERGENIC_sgRNAs)
  
  # Calculate densities for both datasets
  densities <- list()
  
  # Loop through both dataframes
  for (i in seq_along(list(df_uncor, df_cor))) {
    
    df <- list(df_uncor, df_cor)[[i]]
    
    # Extract sample values
    df_sample <- data.frame(sgRNA = df$sgRNA, 
                            LFC = as.numeric(df[[sample_name]]))
    
    # Remove missing and non-finite values
    df_sample <- df_sample[is.finite(df_sample$LFC), ]
    
    # Calculate density for each subset
    for (subset_name in names(subsets)) {
      
      # Skip NO_SITE_sgRNAs in corrected dataframe
      if (i == 2 && subset_name == "NO_SITE_sgRNAs") {
        next
      }
      
      subset_data <- subset(df_sample, sgRNA %in% subsets[[subset_name]])
      
      # Calculate density if at least 2 observations exist
      if (nrow(subset_data) >= 2) {
        densities[[length(densities) + 1]] <- density(subset_data$LFC)
      }
    }
  }
  
  # Check that density estimates exist
  if (length(densities) == 0) {
    stop("No valid density estimates for sample: ", sample_name)
  }
  
  # Calculate x-axis limits based on all density estimates
  x_limits <- range(unlist(lapply(densities, function(d) d$x)))
  
  # Calculate y-axis limits
  max_density <- max(sapply(densities, function(d) max(d$y)))
  
  y_limits <- c(0, max_density * 1.05)
  
  return(list(x = x_limits,
              y = y_limits))
}


### Function to create density plots with four sgRNA subsets
plot_sgRNA_distributions <- function(df, sample_name, output_folder, axis_limits) {
  
  # Define the four sgRNA subsets
  subsets <- list(essential_sgRNAs = essential_sgRNAs,
                  non_essential_sgRNAs = non_essential_sgRNAs,
                  NO_SITE_sgRNAs = NO_SITE_sgRNAs,
                  ONE_SITE_INTERGENIC_sgRNAs = ONE_SITE_INTERGENIC_sgRNAs)
  
  # Define colours for the filled distributions
  colors <- c(essential_sgRNAs = rgb(0.8, 0, 0, alpha = 0.6),
              non_essential_sgRNAs = rgb(0.2117647, 0.3921569, 0.5450980, alpha = 0.6))
  
  # Extract sgRNA names and LFC values
  df_sample <- data.frame(sgRNA = df$sgRNA, 
                          LFC = as.numeric(df[[sample_name]]))
  
  # Remove missing and non-finite LFC values
  df_sample <- df_sample[is.finite(df_sample$LFC), ]
  
  # Calculate densities for each subset
  densities <- list()
  medians <- list()
  
  for (subset_name in names(subsets)) {
    
    subset_data <- subset(df_sample, sgRNA %in% subsets[[subset_name]])
    
    # Check that at least 2 valid observations exist
    if (nrow(subset_data) >= 2) {
      densities[[subset_name]] <- density(subset_data$LFC)
      medians[[subset_name]] <- median(subset_data$LFC)
    }
  }
  
  # Check that at least one valid density exists
  if (length(densities) == 0) {
    warning("No valid density estimates for sample: ", sample_name)
    return(invisible(NULL))
  }
  
  # Create PDF file
  pdf(file.path(output_folder, paste0(sample_name, "_distributions_sgRNAs.pdf")), width = 6, height = 5)
  
  # Ensure PDF device is closed
  on.exit(dev.off(), add = TRUE)
  
  # Initialize plot
  plot(densities[[1]],
       type = "n",
       xlim = axis_limits$x,
       ylim = axis_limits$y,
       xlab = "logfold change",
       ylab = "Density",
       main = paste("sgRNA Distribution LFCs", sample_name),
       bty = "n")
  
  # Essential sgRNAs: red, filled
  if ("essential_sgRNAs" %in% names(densities)) {
    polygon(densities[["essential_sgRNAs"]], col = colors["essential_sgRNAs"], border = NA)}
  
  # Non-essential sgRNAs: blue, filled
  if ("non_essential_sgRNAs" %in% names(densities)) {
    polygon(densities[["non_essential_sgRNAs"]], col = colors["non_essential_sgRNAs"], border = NA)}
  
  # NO_SITE sgRNAs: black, dotted line, no filling
  if ("NO_SITE_sgRNAs" %in% names(densities)) {
    lines(densities[["NO_SITE_sgRNAs"]], col = "black", lty = 3, lwd = 1.5)}
  
  # ONE_SITE_INTERGENIC sgRNAs: black, dashed line, no filling
  if ("ONE_SITE_INTERGENIC_sgRNAs" %in% names(densities)) {
    lines(densities[["ONE_SITE_INTERGENIC_sgRNAs"]], col = "black", lty = 5, lwd = 1.5)}
  
  # Add legend
  legend("topleft", 
         legend = c("Essential sgRNAs", "Non-essential sgRNAs", "NO_SITE sgRNAs", "ONE_SITE_INTERGENIC sgRNAs"),
         fill = c(colors["essential_sgRNAs"], colors["non_essential_sgRNAs"], NA, NA),
         border = NA,
         lty = c(NA, NA, 3, 5),
         col = c(NA, NA, "black", "black"),
         lwd = 3,
         bty = "n",
         cex = 0.75)
}


# Get all sample column names
samples_uncor <- setdiff(names(sgRNA_level_LFCs_uncor_avg), c("gene", "sgRNA"))

samples_cor <- setdiff(names(sgRNA_level_LFCs_cor_avg), c("gene", "sgRNA"))

# Check that both datasets contain the same samples
stopifnot(setequal(samples_uncor, samples_cor))


### Generate plots with shared axis limits

for (sample in samples_uncor) {

  # Calculate shared axis limits for each sample
  axis_limits <- get_axis_limits_sgRNA(df_uncor = sgRNA_level_LFCs_uncor_avg,
                                       df_cor = sgRNA_level_LFCs_cor_avg,
                                       sample_name = sample)

  # Generate uncorrected plot (4 subsets)
  plot_sgRNA_distributions(df = sgRNA_level_LFCs_uncor_avg,
                           sample_name = sample,
                           output_folder = out_dir_uncor_sgRNA,
                           axis_limits = axis_limits)

  # Generate corrected plot (3 subsets)
  plot_sgRNA_distributions(df = sgRNA_level_LFCs_cor_avg,
                           sample_name = sample,
                           output_folder = out_dir_cor_sgRNA,
                           axis_limits = axis_limits)
}


# ------------------- GENE LEVEL -----------------------

### make gene level LFC files into averages (combine A and B)

# define function
average_gene_level <- function(df, output_file) {
  
  averaged_df <- df |>
    pivot_longer(cols = -gene,
                 names_to = c("cell_line", "condition", "replicate"),
                 names_pattern = "(.+)_(Ctrl|TMZ|RT|Combi)_([AB])$",
                 values_to = "LFC") |>
    group_by(gene, cell_line, condition) |>
    summarise(avg = mean(LFC, na.rm = TRUE),
              .groups = "drop") |>
    unite("sample", cell_line, condition, sep = "_") |>
    mutate(sample = paste0(sample, "_avg")) |>
    pivot_wider(names_from = sample,
                values_from = avg) |>
    select(gene,
           matches("^T98G_"),
           matches("^LN18_"),
           matches("^LN229_"),
           matches("^LNZ308_"))
  
  # Save the averaged data frame as a CSV file
  write.csv(averaged_df,
            file = output_file,
            row.names = FALSE)
  
  # Return the averaged data frame
  return(averaged_df)
}

# call the function for the gene level dataframes
gene_level_LFCs_uncor_avg <- average_gene_level(gene_level_LFCs_uncor, "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/gene_level_LFCs_uncor_avg.csv")
gene_level_LFCs_cor_avg <- average_gene_level(gene_level_LFCs_cor, "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/gene_level_LFCs_cor_avg.csv")

# Output folder definition
out_dir_uncor_gene <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/density_plots_genes_uncorrected_LFCs"
out_dir_cor_gene <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/density_plots_genes_corrected_LFCs"


### Function to calculate shared axis limits
get_axis_limits <- function(df_uncor, df_cor, sample_name) {
  
  # Calculate densities for both datasets
  densities <- list()
  
  for (df in list(df_uncor, df_cor)) {
    
    df_sample <- data.frame(gene = df$gene,
                            LFC = as.numeric(df[[sample_name]]))
    
    df_sample <- df_sample[is.finite(df_sample$LFC), ]
    
    essentials <- subset(df_sample, gene %in% essential_genes)
    nonessentials <- subset(df_sample, gene %in% non_essential_genes)
    
    if (nrow(essentials) >= 2 && nrow(nonessentials) >= 2) {
      densities[[length(densities) + 1]] <- density(essentials$LFC)
      densities[[length(densities) + 1]] <- density(nonessentials$LFC)}
  }
  
  # Check that density estimates exist
  if (length(densities) == 0) {
    stop("No valid density estimates for sample: ", sample_name)
  }
  
  # Calculate x-axis limits based on all density estimates
  x_limits <- range(unlist(lapply(densities, function(d) d$x)))
  
  # Calculate y-axis limits
  max_density <- max(sapply(densities, function(d) max(d$y)))
  y_limits <- c(0, max_density * 1.05)
  
  return(list(x = x_limits,
              y = y_limits))
}



### Function to create a density plot with essential and non-essential genes
plot_gene_distributions <- function(df, sample_name, output_folder, axis_limits) {
  
  # Extract gene names and LFC values for the sample
  df_sample <- data.frame(gene = df$gene, LFC = as.numeric(df[[sample_name]]))
  
  # Remove missing and non-finite LFC values
  df_sample <- df_sample[is.finite(df_sample$LFC), ]
  
  # Separate essential and non-essential genes
  essentials <- subset(df_sample, gene %in% essential_genes)
  nonessentials <- subset(df_sample, gene %in% non_essential_genes)
  
  # Check that both groups contain enough values
  if (sum(is.finite(essentials$LFC)) < 2 ||
      sum(is.finite(nonessentials$LFC)) < 2) {
    warning("Not enough valid values for sample: ", sample_name)
    return(invisible(NULL))
  }
  
  # Calculate densities
  dens_ess <- density(essentials$LFC)
  dens_noness <- density(nonessentials$LFC)
  
  # Create PDF file
  pdf(file.path(output_folder, paste0(sample_name, "_gene_level_ess_noness.pdf")), width = 5, height = 5)
  
  # Ensure PDF device is closed
  on.exit(dev.off(), add = TRUE)
  
  # Initialize plot
  plot(dens_ess,
       xlim = axis_limits$x,
       ylim = axis_limits$y,
       xlab = "logfold change",
       col = "transparent",
       main = paste("Gene Distribution LFCs", sample_name),
       bty = "n")
  
  # Essential genes: red
  polygon(dens_ess,
          col = rgb(0.8, 0, 0, alpha = 0.6),
          border = "transparent")
  
  # Non-essential genes: blue
  polygon(dens_noness,
          col = rgb(0.2117647, 0.3921569, 0.5450980, alpha = 0.6),
          border = "transparent")
  
  # Median lines
  abline(v = median(essentials$LFC),
         col = rgb(0.8, 0, 0),
         lty = 2,
         lwd = 3)
  
  abline(v = median(nonessentials$LFC),
         col = rgb(0.2117647, 0.3921569, 0.5450980),
         lty = 2,
         lwd = 3)
}

# Get all sample column names
samples_uncor <- setdiff(names(gene_level_LFCs_uncor_avg), "gene")

samples_cor <- setdiff(names(gene_level_LFCs_cor_avg), "gene")

# Check that both datasets contain the same samples
stopifnot(setequal(samples_uncor, samples_cor))


### Generate plots with shared axis limits
for (sample in samples_uncor) {
  
  # Calculate shared axis limits for each sample
  axis_limits <- get_axis_limits(df_uncor = gene_level_LFCs_uncor_avg,
                                 df_cor = gene_level_LFCs_cor_avg,
                                 sample_name = sample)
  
  # Generate uncorrected plot
  plot_gene_distributions(df = gene_level_LFCs_uncor_avg,
                          sample_name = sample,
                          output_folder = out_dir_uncor_gene,
                          axis_limits = axis_limits)
  
  # Generate corrected plot
  plot_gene_distributions(df = gene_level_LFCs_cor_avg,
                          sample_name = sample,
                          output_folder = out_dir_cor_gene,
                          axis_limits = axis_limits)
}
