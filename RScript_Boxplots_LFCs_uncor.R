######### Boxplots with uncorrected LFCs (average of replicates)

# read in file 
all_uncor_LFCs <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/norm_counts_LFC_uncor/all_uncorrected_LFCs.csv", header = TRUE)


# load libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)


### first make average file (of replicates A and B)

# Identify replicate A columns
cols_A <- grep("_A$", names(all_uncor_LFCs), value = TRUE)

# Create the averaged data frame
all_uncor_LFCs_avg <- all_uncor_LFCs |> select(sgRNA, gene) |> bind_cols(sapply(cols_A, function(col) {
      rowMeans(all_uncor_LFCs[, c(col, sub("_A$", "_B", col))], na.rm = TRUE)}) |> 
        as.data.frame() |> setNames(sub("_A$", "_avg", cols_A)))

# store the averaged data frame
write.csv(all_uncor_LFCs_avg, file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/boxplots_LFCs_uncor/LFCs_uncor_avg.csv", row.names = FALSE)

# ----------------------------------------------------------

###### make boxplots to compare cell lines across conditions

# Reshape the dataframe to long format
lfc_long <- all_uncor_LFCs_avg |>
  pivot_longer(cols = ends_with("_avg"),
               names_to = c("cell_line", "condition"),
               names_pattern = "^(.*?)_(Ctrl|TMZ|RT|Combi)_avg$",
               values_to = "LFC") |>
  mutate(cell_line = factor(cell_line, 
                            levels = c("T98G", "LN18", "LN229", "LNZ308")),
         condition = factor(condition,
                            levels = c("Ctrl", "TMZ", "RT", "Combi")))


###### Function for plot creation

my_colors <- c("T98G"   = "#0072B2",
               "LN18"   = "#E6AB02",
               "LN229"  = "#56B4A9",
               "LNZ308" = "#7B61A8")

make_condition_plot <- function(data, condition_name, plot_title) {
  
  # Filter data for the selected condition
  plot_data <- data |> filter(condition == condition_name, !is.na(LFC))
  
  # Calculate mean and standard deviation per cell line
  summary_data <- plot_data |>
    group_by(cell_line) |>
    summarise(mean_LFC = mean(LFC, na.rm = TRUE),
              sd_LFC = sd(LFC, na.rm = TRUE),
              .groups = "drop") |>
    mutate(mean_plus_sd = mean_LFC + sd_LFC,
           mean_minus_sd = mean_LFC - sd_LFC,
           x_pos = as.numeric(cell_line))
  
  # Create plot
  ggplot(plot_data, aes(x = cell_line, y = LFC, fill = cell_line)) +
    
    geom_boxplot(outlier.shape = 1, 
                 outlier.size = 1, 
                 outlier.colour = "black") +
    
    # Red horizontal line: mean
    geom_segment(data = summary_data,
                 aes(x = x_pos - 0.2, xend = x_pos + 0.2,
                     y = mean_LFC, yend = mean_LFC),
                 inherit.aes = FALSE,
                 colour = "#B2182B",
                 linewidth = 1) +
    
    # Blue horizontal line: mean + SD
    geom_segment(data = summary_data,
                 aes(x = x_pos - 0.3, xend = x_pos + 0.3,
                     y = mean_plus_sd, yend = mean_plus_sd),
                 inherit.aes = FALSE,
                 colour = "blue",
                 linewidth = 0.7) +
    
    # Blue horizontal line: mean - SD
    geom_segment(data = summary_data,
                 aes(x = x_pos - 0.3, xend = x_pos + 0.3,
                     y = mean_minus_sd, yend = mean_minus_sd),
                 inherit.aes = FALSE,
                 colour = "blue",
                 linewidth = 0.7) +
    
    scale_fill_manual(values = my_colors) +
    
    labs(title = plot_title,
         x = "Cell line",
         y = "Average LFC") +
    
    theme_bw() +
    
    theme(legend.position = "none")
}


### call the function for each condition 

plot_ctrl <- make_condition_plot(lfc_long, "Ctrl", "Control (Ctrl)")
plot_tmz <- make_condition_plot(lfc_long, "TMZ", "Temozolomide (TMZ)")
plot_rt <- make_condition_plot(lfc_long, "RT", "Radiotherapy (RT)")
plot_combi <- make_condition_plot(lfc_long, "Combi", "Combination (Combi)")

# Display individual plots
plot_ctrl
plot_tmz
plot_rt
plot_combi

# combine the diagrams in 2x2 format using patchwork

combined_diagrams_LFCs_uncor <- (plot_ctrl | plot_tmz) / (plot_rt | plot_combi)
print(combined_diagrams_LFCs_uncor)

# save diagrams

output_dir <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/boxplots_LFCs_uncor"

ggsave(file.path(output_dir, "plot_ctrl.png"), plot = plot_ctrl, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "plot_ctrl.pdf"), plot = plot_ctrl, width = 8, height = 6)

ggsave(file.path(output_dir, "plot_tmz.png"), plot = plot_tmz, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "plot_tmz.pdf"), plot = plot_tmz, width = 8, height = 6)

ggsave(file.path(output_dir, "plot_rt.png"), plot = plot_rt, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "plot_rt.pdf"), plot = plot_rt, width = 8, height = 6)

ggsave(file.path(output_dir, "plot_combi.png"), plot = plot_combi, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "plot_combi.pdf"), plot = plot_combi, width = 8, height = 6)

ggsave(file.path(output_dir, "all_LFC_uncor_plots.png"), plot = combined_diagrams_LFCs_uncor, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "all_LFC_uncor_plots.pdf"), plot = combined_diagrams_LFCs_uncor, width = 8, height = 6)

