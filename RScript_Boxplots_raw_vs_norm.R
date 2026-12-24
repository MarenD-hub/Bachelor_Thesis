######### Boxplots raw counts vs. normalized counts
# Read in files
all_raw_counts <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/raw_counts_replicates/all_raw_counts.csv")

all_norm_counts <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/norm_counts_LFC_uncor/all_normalized_counts.csv")

# Load libraries
library(dplyr)
library(tidyr)
library(ggplot2)

# Define the order of the 16 averaged samples
sample_order <- unlist(lapply(
  c("T98G", "LN18", "LN229", "LNZ308"), 
  function(cell) {
  paste0(cell, "_", c("Ctrl", "TMZ", "RT", "Combi"), "_avg")}))

# Function to average replicates A and B
average_replicates <- function(df) {
  
  df |> pivot_longer(cols = -c(sgRNA, gene, plasmid),
                 names_to = c("cell_line", "condition", "replicate"),
                 names_pattern = "(T98G|LN18|LN229|LNZ308)_(Ctrl|TMZ|RT|Combi)_([AB])",
                 values_to = "value") |>
    group_by(sgRNA, gene, plasmid, cell_line, condition) |>
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") |>
    mutate(sample = paste(cell_line, condition, "avg", sep = "_")) |>
    select(-cell_line, -condition) |>
    pivot_wider(names_from = sample, values_from = value) |>
    select(sgRNA, gene, plasmid, all_of(sample_order))
}


### Call the function for converting the dataframes 

# Average raw counts
raw_counts_avg <- average_replicates(all_raw_counts)

# Average normalized counts
norm_counts_avg <- average_replicates(all_norm_counts)


### save the new dataframes to .csv files 

# Save averaged raw counts
write.csv(raw_counts_avg,
          file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/boxplots_normalization/raw_counts_avg.csv",
          row.names = FALSE)

# Save averaged normalized counts
write.csv(norm_counts_avg,
          file = "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/boxplots_normalization/normalized_counts_avg.csv",
          row.names = FALSE)

# -------------------------------------------------------------------



### define function to make plots for each cell line

make_cell_line_plots <- function(cell_line) {
  
  # Extract the four conditions for the selected cell line
  prepare_data <- function(df) {
    df |> 
      select(sgRNA, plasmid, all_of(paste0(
        cell_line, "_", c("Ctrl", "TMZ", "RT", "Combi"), "_avg"))) |>
      pivot_longer(cols = ends_with("_avg"),
                   names_to = "condition",
                   values_to = "count") |>
      mutate(condition = sub(paste0("^", cell_line, "_(.*)_avg$"), "\\1", condition)) |>
      select(sgRNA, condition, count) |>
      bind_rows(df |>
          transmute(sgRNA,
                    condition = "Plasmid", 
                    count = plasmid)) |>
      mutate(condition = factor(condition, 
                                levels = c("Plasmid", "Ctrl", "TMZ", "RT", "Combi")))
  }
  
  raw_data  <- prepare_data(raw_counts_avg)
  norm_data <- prepare_data(norm_counts_avg)
  
  
  # Calculate y-axis limits separately for raw and normalized data
  get_y_limits <- function(data) {
    
    whiskers <- data |>
      group_by(condition)|>
      summarise(lower = boxplot.stats(count[is.finite(count)])$stats[1],
                upper = boxplot.stats(count[is.finite(count)])$stats[5],
                .groups = "drop")
    
    y_min <- min(whiskers$lower, 0, na.rm = TRUE)
    y_max <- max(whiskers$upper, na.rm = TRUE)
    
    padding <- (y_max - y_min) * 0.05
    
    c(y_min, y_max + padding)
  }
  
  y_limits_raw  <- get_y_limits(raw_data)
  y_limits_norm <- get_y_limits(norm_data)
  
  
  # Shared colors across all plots
  condition_colors <- c(
    "Plasmid" = "grey50",
    "Ctrl"    = "grey60",
    "TMZ"     = "grey60",
    "RT"      = "grey60",
    "Combi"   = "grey60")
  
  make_plot <- function(data, title, y_label, y_limits) {
    ggplot(data, 
           aes(x = condition, y = count, fill = condition)) +
      
      geom_boxplot(outliers = FALSE, 
                   na.rm = TRUE) +
      
      stat_summary(fun = mean, 
                   geom = "crossbar",
                   width = 0.5,
                   fatten = 1,
                   color = "red",
                   linewidth = 0.8,
                   na.rm = TRUE) +
      
      scale_fill_manual(values = condition_colors) +
      
      coord_cartesian(ylim = y_limits) +
      
      labs(title = title,
           x = NULL,
           y = y_label) +
      
      theme_bw() +
      
      theme(legend.position = "none",
            axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
            plot.title = element_text(hjust = 0.5, face = "bold"))
  }
  
  # calling the function make_plot
  p_raw <- make_plot(raw_data,
                     paste(cell_line, "- Raw counts"),
                     "Raw counts",
                     y_limits_raw)
  
  p_norm <- make_plot(norm_data,
                      paste(cell_line, "- Normalized counts"),
                      "Normalized counts",
                      y_limits_norm)
  
  list(raw = p_raw, normalized = p_norm)
}

### generate the plots for each cell line

plots_T98G <- make_cell_line_plots("T98G")
plots_LN18  <- make_cell_line_plots("LN18")
plots_LN229 <- make_cell_line_plots("LN229")
plots_LNZ308 <- make_cell_line_plots("LNZ308")


### print the plots

print(plots_T98G$raw)
print(plots_T98G$normalized)

print(plots_LN18$raw)
print(plots_LN18$normalized)

print(plots_LN229$raw)
print(plots_LN229$normalized)

print(plots_LNZ308$raw)
print(plots_LNZ308$normalized)


### save each plot as .png and .pdf 

# Define output folder
output_dir <- "C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/boxplots_normalization"

# Save all plots
ggsave(file.path(output_dir, "T98G_raw_counts.png"),
       plot = plots_T98G$raw, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "T98G_raw_counts.pdf"),
       plot = plots_T98G$raw, width = 7, height = 5)

ggsave(file.path(output_dir, "T98G_normalized_counts.png"),
       plot = plots_T98G$normalized, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "T98G_normalized_counts.pdf"),
       plot = plots_T98G$normalized, width = 7, height = 5)

ggsave(file.path(output_dir, "LN18_raw_counts.png"),
       plot = plots_LN18$raw, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "LN18_raw_counts.pdf"),
       plot = plots_LN18$raw, width = 7, height = 5)

ggsave(file.path(output_dir, "LN18_normalized_counts.png"),
       plot = plots_LN18$normalized, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "LN18_normalized_counts.pdf"),
       plot = plots_LN18$normalized, width = 7, height = 5)

ggsave(file.path(output_dir, "LN229_raw_counts.png"),
       plot = plots_LN229$raw, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "LN229_raw_counts.pdf"),
       plot = plots_LN229$raw, width = 7, height = 5)

ggsave(file.path(output_dir, "LN229_normalized_counts.png"),
       plot = plots_LN229$normalized, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "LN229_normalized_counts.pdf"),
       plot = plots_LN229$normalized, width = 7, height = 5)

ggsave(file.path(output_dir, "LNZ308_raw_counts.png"),
       plot = plots_LNZ308$raw, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "LNZ308_raw_counts.pdf"),
       plot = plots_LNZ308$raw, width = 7, height = 5)

ggsave(file.path(output_dir, "LNZ308_normalized_counts.png"),
       plot = plots_LNZ308$normalized, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "LNZ308_normalized_counts.pdf"),
       plot = plots_LNZ308$normalized, width = 7, height = 5)

