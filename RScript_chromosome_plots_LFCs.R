######### Chromosome Plots before and after LFC correction in averaged LFCs

# read in files
LFCs_uncor_avg <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/boxplots_LFCs_uncor/LFCs_uncor_avg.csv", header = TRUE)

Jac_anno <- read.csv("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/input/Jacquere_anno.csv", header = TRUE)
# name first column from X to sgRNA
names(Jac_anno)[names(Jac_anno) == "X"] = "sgRNA"
# Jac_anno needs row names, use sequences of sgRNAs
rownames(Jac_anno) <- Jac_anno$sgRNA

# load libraries
library(CRISPRcleanR)
library(dplyr)

### start at the LFC correction step in CRISPRcleanR workflow (RScript_Loop_final)
# loop to create sample data frames, then run ccr.logFCs2chromPos and ccr.GWclean

# Define output directories
base_dir <- file.path("C:/Users/Maren/Desktop/Maren Bachelorarbeit/",
  "Maren eigene Analyse/01 CRISPRcleanR/results/figures/")

# Define output directories
plot_dir <- file.path(base_dir, "chromosome_plots_LFCs_cor")
lfc_dir <- file.path(plot_dir, "avg_uncor_LFCs_per_sample")
gwclean_dir <- paste0(file.path(plot_dir, "GWclean_results"), "/")

# Create directories
dir.create(lfc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(gwclean_dir, recursive = TRUE, showWarnings = FALSE)

# Identify all averaged LFC columns
sample_cols <- grep("_avg$", names(LFCs_uncor_avg), value = TRUE)

# Create lists for storing results
logFCs_all <- list()
gwSortedFCs_all <- list()
GWclean_all <- list()

# Loop through all samples
for (sample_name in sample_cols) {
  
  message("Processing sample: ", sample_name)
  
  # 1. Create LFC data frame
  logFCs <- LFCs_uncor_avg |>
    select(sgRNA, gene, all_of(sample_name))
  
  logFCs_all[[sample_name]] <- logFCs
  
  # 2. Save LFC input as CSV
  write.csv(logFCs,
            file = file.path(lfc_dir, paste0("LFCs_", sample_name, ".csv")),
            row.names = FALSE)
  
  # 3. Convert LFCs to chromosome positions
  gwSortedFCs <- ccr.logFCs2chromPos(
    logFCs,
    Jac_anno)
  
  gwSortedFCs_all[[sample_name]] <- gwSortedFCs
  
  # 4. Run GWclean
  GWclean_all[[sample_name]] <- ccr.GWclean(
    gwSortedFCs,
    label = sample_name,
    display = FALSE,
    saveTO = gwclean_dir)
}