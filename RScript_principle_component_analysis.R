################## Principle Component Analysis ###################

######### PCA for each cell line on replicate level 

# read in files 
cor_FCs_gene <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/LFCs_gene_level/gene_level_LFCs_corrected.csv", header = TRUE)

# load libraries
library(readxl)
library(ggplot2)
library(patchwork)

# Define output directory
output_dir <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/principle_component_analysis/"

# Define cell line colors
my_colors <- c("T98G"   = "#0072B2",
               "LN18"   = "#E6AB02",
               "LN229"  = "#56B4A9",
               "LNZ308" = "#7B61A8")

# Define treatment shapes
my_shapes <- c("Ctrl"  = 19,
               "TMZ"   = 17,
               "RT"    = 15,
               "Combi" = 18)

### Function to run PCA and create all plots for one cell line
run_pca <- function(cor_FCs_gene, cellline) {
  
  treatments <- c("Ctrl", "TMZ", "RT", "Combi")
  
  # Identify the eight sample columns
  sample_cols <- unlist(lapply(treatments, function(trt) {
    
    cols <- grep(paste0("^", cellline, "_", trt, "_"), colnames(cor_FCs_gene), value = TRUE)
    
    if (length(cols) != 2) {
      stop(paste("Expected two replicates for", cellline, trt))}
    cols
  }))
  
  # Extract gene-level LFC values
  mat <- as.matrix(cor_FCs_gene[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  
  rownames(mat) <- make.unique(as.character(cor_FCs_gene$gene))
  
  # Remove genes with missing values
  mat <- mat[complete.cases(mat), , drop = FALSE]
  
  # Transpose: samples in rows, genes in columns
  mat <- t(mat)
  
  # Remove genes with zero variance
  mat <- mat[, apply(mat, 2, var) > 0, drop = FALSE]
  
  # Perform PCA
  pca <- prcomp(mat,
                center = TRUE,
                scale. = FALSE)
  
  # Sample metadata
  metadata <- data.frame(Sample = sample_cols,
                         Cellline = cellline,
                         Treatment = factor(sub(paste0("^", cellline, "_([^_]+)_.*$"), 
                                                "\\1", sample_cols), levels = treatments),
                         Replicate = sub(".*_", "", sample_cols))
  
  # PCA scores
  scores <- as.data.frame(pca$x[, 1:2, drop = FALSE])
  scores$Treatment <- metadata$Treatment
  scores$Replicate <- metadata$Replicate
  scores$Sample <- metadata$Sample
  scores$Cellline <- metadata$Cellline
  
  # Percentage of variance explained
  variance <- pca$sdev^2 / sum(pca$sdev^2)
  
  # Create variance data frame
  pca_variance <- data.frame(PC = seq_along(variance),
                             ExplainedVariance = variance * 100,
                             CumulativeVariance = cumsum(variance) * 100)
  # Scree plot
  scree_plot <- ggplot(
    pca_variance,
    aes(x = PC, y = ExplainedVariance)) +
    geom_point(size = 3) +
    geom_line() +
    scale_x_continuous(breaks = pca_variance$PC) +
    labs(title = paste("Scree plot -", cellline),
         x = "Principal Component",
         y = "Explained variance (%)") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  # Cumulative explained variance plot
  cumulative_plot <- ggplot(
    pca_variance,
    aes(x = PC, y = CumulativeVariance)) +
    geom_point(size = 3) +
    geom_line() +
    geom_hline(yintercept = 80, linetype = "dashed", color = "red") +
    geom_hline(yintercept = 90, linetype = "dashed", color = "blue") +
    scale_x_continuous(breaks = pca_variance$PC) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(title = paste("Cumulative variance -", cellline),
         x = "Principal Component",
         y = "Cumulative variance (%)") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  # PCA scatter plot
  p <- ggplot(
    scores,
    aes(x = PC1, y = PC2, 
        color = Cellline, 
        shape = Treatment)) +
    geom_point(size = 6) +
    scale_color_manual(values = my_colors) +
    scale_shape_manual(values = my_shapes) +
    labs(title = cellline,
         x = paste0("PC1 (", round(variance[1] * 100, 1), "%)"),
         y = paste0("PC2 (", round(variance[2] * 100, 1), "%)"),
         color = "Cell line",
         shape = "Treatment") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom")
  
  # Return all results
  return(list(pca = pca,
              plot = p,
              scree_plot = scree_plot,
              cumulative_plot = cumulative_plot,
              scores = scores,
              variance = variance,
              pca_variance = pca_variance))
}

### call the function for all 4 cell lines
pca_T98G <- run_pca(cor_FCs_gene, "T98G")
pca_LN18 <- run_pca(cor_FCs_gene, "LN18")
pca_LN229 <- run_pca(cor_FCs_gene, "LN229")
pca_LNZ308 <- run_pca(cor_FCs_gene, "LNZ308")

# Collect all PCA results
pca_results <- list(T98G = pca_T98G,
                    LN18 = pca_LN18,
                    LN229 = pca_LN229,
                    LNZ308 = pca_LNZ308)

### Save all plots individually
for (cellline in names(pca_results)) {
  
  # PCA scatter plot
  ggsave(file.path(output_dir, "PCA_celllines", paste0("PCA_", cellline, ".png")), 
         pca_results[[cellline]]$plot, width = 12, height = 9, dpi = 300)
  ggsave(file.path(output_dir, "PCA_celllines", paste0("PCA_", cellline, ".pdf")),
         pca_results[[cellline]]$plot)
  
  # Scree plot
  ggsave(file.path(output_dir, "PCA_celllines", paste0("Scree_Plot_", cellline, ".png")),
         pca_results[[cellline]]$scree_plot, width = 10, height = 7, dpi = 300)
  ggsave(file.path(output_dir, "PCA_celllines", paste0("Scree_Plot_", cellline, ".pdf")),
         pca_results[[cellline]]$scree_plot)
  
  # Cumulative variance plot
  ggsave(file.path(output_dir, "PCA_celllines", paste0("Cumulative_Variance_", cellline, ".png")),
         pca_results[[cellline]]$cumulative_plot, width = 10, height = 7, dpi = 300)
  ggsave(file.path(output_dir, "PCA_celllines", paste0("Cumulative_Variance_", cellline, ".pdf")),
         pca_results[[cellline]]$cumulative_plot)
}

# Combine and save scree plots
combined_scree <- (pca_T98G$scree_plot + pca_LN18$scree_plot) / (pca_LN229$scree_plot + pca_LNZ308$scree_plot)
combined_scree

ggsave(file.path(output_dir, "PCA_celllines", "Scree_Plots_all_celllines.png"),
       combined_scree, width = 12, height = 9, dpi = 300)
ggsave(file.path(output_dir, "PCA_celllines", "Scree_Plots_all_celllines.pdf"), combined_scree)


# Combine cumulative plots
combined_cumulative <- (pca_T98G$cumulative_plot + pca_LN18$cumulative_plot) / (pca_LN229$cumulative_plot + pca_LNZ308$cumulative_plot)
combined_cumulative

ggsave(file.path(output_dir, "PCA_celllines", "Cumulative_Plots_all_celllines.png"),
       combined_cumulative, width = 12, height = 9, dpi = 300)
ggsave(file.path(output_dir, "PCA_celllines", "Cumulative_Plots_all_celllines.pdf"), combined_cumulative)



######### PCA with all cell lines and treatment conditions on averaged gene level

# read in file of gene level corrected LFCs avg
cor_FCs_gene_avg <- read.csv(file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/density_plots_LFCs_cor/gene_level_LFCs_cor_avg.csv", header = TRUE,   row.names = 1)

# load libraries 
library(ggplot2)
library(dplyr)
library(tibble)


# Transpose data
pca_data <- t(cor_FCs_gene_avg)

# Convert to dataframe
pca_data <- as.data.frame(pca_data)

# Perform PCA 
# be careful with the center and scale. settings
pca_result <- prcomp(pca_data, 
                     center = TRUE, 
                     scale. = FALSE)

# Extract PCA coordinates
pca_scores <- as.data.frame(pca_result$x)

# Add sample names
pca_scores$Sample <- rownames(pca_scores)


# Extract cell line and treatment
pca_scores <- pca_scores |>
  mutate(CellLine = sub("_.*", "", Sample),
         Treatment = sub("^[^_]+_(.*?)_avg$", "\\1", Sample))


# Calculate explained variance for all principal components
percentVar <- round(100 * summary(pca_result)$importance[2, 1:ncol(pca_result$x)], 1)

# Display explained variance
percentVar



###### Scree Plot and cumulative variance plot for PCA of all samples and cell lines

### Prepare the PCa variance data
# Extract explained variance for all PCs
explained_variance <- summary(pca_result)$importance[2, ] * 100

# Calculate cumulative explained variance
cumulative_variance <- cumsum(explained_variance)

# Create dataframe
pca_variance <- data.frame(PC = seq_along(explained_variance),
                           ExplainedVariance = explained_variance,
                           CumulativeVariance = cumulative_variance)

# Round values
pca_variance$ExplainedVariance <- round(pca_variance$ExplainedVariance, 2)
pca_variance$CumulativeVariance <- round(pca_variance$CumulativeVariance, 2)

# Display results
print(pca_variance)

# Save PCA variance
write.csv(pca_variance, file = file.path(output_dir, "PCA_all_samples", "PCA_Variance_all_samples.csv"), row.names = FALSE)


### Create the Scree Plot
scree_plot <- ggplot(
  pca_variance,
  aes(x = PC, y = ExplainedVariance)) +
  geom_point(size = 3) +
  geom_line() +
  scale_x_continuous(breaks = pca_variance$PC) +
  labs(title = "Scree plot",
       x = "Principal Component",
       y = "Explained variance (%)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5,face = "bold"))

print(scree_plot)

# Save scree plot
ggsave(filename = file.path(output_dir, "PCA_all_samples", "Scree_Plot_all_samples.png"), 
       plot = scree_plot, width = 12, height = 9, dpi = 300)
ggsave(filename = file.path(output_dir, "PCA_all_samples", "Scree_Plot_all_samples.pdf"), plot = scree_plot)


### create a cumulative variance plot
cumulative_plot <- ggplot(
  pca_variance,
  aes(x = PC, y = CumulativeVariance)) +
  geom_point(size = 3) +
  geom_line() +
  geom_hline(yintercept = 80,
             linetype = "dashed",
             color = "red") +
  geom_hline(yintercept = 90,
             linetype = "dashed",
             color = "blue") +
  scale_x_continuous(breaks = pca_variance$PC) +
  labs(title = "Cumulative explained variance",
       x = "Principal Component",
       y = "Cumulative variance (%)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(cumulative_plot)

# save cumulative plot
ggsave(filename = file.path(output_dir, "PCA_all_samples", "Cumulative_Plot_all_samples.png"), 
       plot = cumulative_plot, width = 12, height = 9, dpi = 300)
ggsave(filename = file.path(output_dir, "PCA_all_samples", "Cumulative_Plot_all_samples.pdf"), plot = cumulative_plot)

### automatically determine how many PCs reach 80% and 90%
# Number of PCs needed to explain 80% of variance
which(cumulative_variance >= 80)[1]

# Number of PCs needed to explain 90% of variance
which(cumulative_variance >= 90)[1]

### use this information to determine how many combinations of PCs to display


###### Function to create PCA plots for any combination of PCs
create_pca_plot <- function(pc_x, pc_y) {
  
  ggplot(
    pca_scores,
    aes(x = .data[[paste0("PC", pc_x)]],
        y = .data[[paste0("PC", pc_y)]],
        color = CellLine,
        shape = Treatment)) +
    geom_point(size = 6) +
    scale_color_manual(values = my_colors) +
    scale_shape_manual(values = my_shapes) +
    labs(title = paste0("PCA of corrected gene-level LFCs: PC", pc_x, " vs. PC", pc_y),
         x = paste0("PC", pc_x, " (", percentVar[pc_x], "%)"),
         y = paste0("PC", pc_y, " (", percentVar[pc_y], "%)"),
         color = "Cell line",
         shape = "Treatment") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right")
}

# Define number of PCs to compare
n_pcs <- 5

# Generate all unique combinations
pc_combinations <- combn(1:n_pcs, 2)

### Create a list of PCA plots
pca_plots <- list()

for (i in 1:ncol(pc_combinations)) {
  
  pc_x <- pc_combinations[1, i]
  pc_y <- pc_combinations[2, i]
  
  plot_name <- paste0("PC", pc_x, "_", pc_y)
  
  ### call the function for all PC combinations 
  pca_plots[[plot_name]] <- create_pca_plot(pc_x, pc_y)
}

# Display all plots
pca_plots

# Save all PCA plots individually
for (plot_name in names(pca_plots)) {
  
  ggsave(filename = file.path(output_dir, "PCA_all_samples", paste0("PCA_", plot_name, ".png")),
         plot = pca_plots[[plot_name]], width = 12, height = 9, units = "in", dpi = 300)
  ggsave(filename = file.path(output_dir, "PCA_all_samples", paste0("PCA_", plot_name, ".pdf")), plot = pca_plots[[plot_name]])
}
