################# Correlation analysis ######################

# read in corrected normalized read count file
cor_counts <- read.csv(file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/cor_counts_for_mageck/all_samples_for_mageck.csv", header = TRUE)

# define output directory 
output_dir <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/correlation_heatmap"

# load libraries 
library("Hmisc")
library(pheatmap)
library(dplyr)
library(stringr)
library(ggplot2)

# calculate variance of each sgRNA 
# Select only numeric columns and leave out plasmid column 
numeric_counts <- cor_counts[, sapply(cor_counts, is.numeric) & names(cor_counts) != "plasmid"]
variance_cor_counts <- cbind(cor_counts[c("sgRNA", "gene")], numeric_counts, variance = apply(numeric_counts, 1, var))

# sort sgRNAs by decreasing variance and take top 3% high variance genes, exclude variance column
sort_variance_cor_counts <- variance_cor_counts[order(variance_cor_counts$variance, decreasing = TRUE),
                                                !names(variance_cor_counts) %in% "variance"]

###### Function for heatmap and boxplots of top_percent variance sgRNAs

run_correlation_analysis <- function(top_percent) {
  
  ### 1. Select top percentage of high-variance sgRNAs
  n <- ceiling(nrow(sort_variance_cor_counts) * top_percent / 100)
  high_variance_cor_counts <- sort_variance_cor_counts[1:n, ]
  
  ### 2. Select numeric experimental columns
  correlation_data <- high_variance_cor_counts[, sapply(high_variance_cor_counts, is.numeric)]
  
  ### 3. Calculate Pearson correlation
  correlation_counts <- rcorr(as.matrix(correlation_data), type = "pearson")
  
  ### 4. Flatten correlation matrix and save correlation table
  flattenCorrMatrix <- function(cormat, pmat) {
    ut <- upper.tri(cormat)
    
    data.frame(first_sample = rownames(cormat)[row(cormat)[ut]],
               second_sample = rownames(cormat)[col(cormat)[ut]],
               cor = cormat[ut],
               p = pmat[ut])
  }
  
  mat_correlation_counts <- flattenCorrMatrix(correlation_counts$r, correlation_counts$P)
  
  
  write.csv(mat_correlation_counts, 
            file = file.path(output_dir, paste0("Correlation_table_top_", top_percent, "percent.csv")), 
            row.names = FALSE)
  
  
  ### 5. Generate heatmap
  pal <- colorRampPalette(c("#D6D6D6", "#27408B"))
  
  pdf(file = file.path(output_dir, paste0("Heatmap_Pearson_correlation_top_", top_percent, "percent.pdf")), 
      height = 10, width = 11)
  
  pheatmap(correlation_counts$r,
           border_color = NA,
           color = pal(1000))
  
  dev.off()
  
  
  ### 6. Prepare correlation data for boxplots
  correlation_boxplot_data <- mat_correlation_counts |>
    mutate(cell_line_1 = str_extract(first_sample, "^[^_]+"),
           cell_line_2 = str_extract(second_sample, "^[^_]+"),
           condition_1 = str_extract(first_sample, "(?<=_)[^_]+(?=_)"),
           condition_2 = str_extract(second_sample, "(?<=_)[^_]+(?=_)"),
           replicate_1 = str_extract(first_sample, "[AB]$"),
           replicate_2 = str_extract(second_sample, "[AB]$"))
  
  
  ### 7. Subset the three correlation categories
  
  # Correlation between replicates
  replicate_correlations <- correlation_boxplot_data |>
    filter(cell_line_1 == cell_line_2,
           condition_1 == condition_2,
           replicate_1 != replicate_2)
  
  # Correlation within cell lines
  cellline_correlations <- correlation_boxplot_data |>
    filter(cell_line_1 == cell_line_2,
           condition_1 != condition_2)
  
  # Correlation between cell lines
  between_correlations <- correlation_boxplot_data |>
    filter(cell_line_1 != cell_line_2)
  
  
  ### 8. Combine all correlation datasets
  boxplot_data_combined <- bind_rows(replicate_correlations |>
                                       mutate(category = "Replicates"), cellline_correlations |>
                                       mutate(category = "Within cell lines"), between_correlations |>
                                       mutate(category = "Between cell lines"))
  
  boxplot_data_combined$category <- factor(boxplot_data_combined$category,
                                           levels = c("Replicates", 
                                                      "Within cell lines",
                                                      "Between cell lines"))
  
  
  ### 9. Generate combined boxplots
  combined_boxplots <- ggplot(boxplot_data_combined,
                              aes(x = category, y = cor, fill = category)) +
    
    geom_boxplot(alpha = 0.8,
                 outlier.size = 0.5) +
    
    scale_fill_manual(values = c("Replicates" = "#27408B",
                                 "Within cell lines" = "#5277B8",
                                 "Between cell lines" = "#A6B9D8")) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_classic() +
    
    labs(title = paste0("Pearson correlation of top ", top_percent, "% high-variance sgRNAs"),
         x = "",
         y = "Pearson correlation") +
    
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11),
          plot.title = element_text(hjust = 0.5))
  

  ### 10. Save combined boxplots
  ggsave(filename = file.path(output_dir, paste0("Boxplots_Pearson_correlation_top_", top_percent, "percent.pdf")),
         combined_boxplots, width = 8, height = 6)

  
  ### 11. Return results
  return(list(selected_sgRNAs = high_variance_cor_counts,
              correlation = correlation_counts,
              correlation_table = mat_correlation_counts,
              replicate_correlations = replicate_correlations,
              cellline_correlations = cellline_correlations,
              between_correlations = between_correlations,
              boxplot_data = boxplot_data_combined,
              boxplots = combined_boxplots))
}

###### Run the function for top , top 5 and top 10% of sgRNAs with highest variability

results_3 <- run_correlation_analysis(3)
results_5 <- run_correlation_analysis(5)
results_10 <- run_correlation_analysis(10)
results_15 <- run_correlation_analysis(15)
results_20 <- run_correlation_analysis(20)
