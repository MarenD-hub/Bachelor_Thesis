######### Stacked Barplots for mapped sgRNAs in original data 
# graph with matched and unmatched sgRNAs

library(CRISPRcleanR)
library(ggplot2)
library(reshape)
library(dplyr)

# read in files 
q1 <- read.delim(
  file.path("C:/Users/Maren/Desktop/Maren Bachelorarbeit",
    "Maren eigene Analyse/01 CRISPRcleanR/input/quality.txt"),
  header = TRUE)

# add column with proportions
quality = cbind.data.frame(q1, (as.numeric((q1$Construct_Matched/as.numeric(q1$Sample_Matched)))))
quality = cbind.data.frame(quality, (as.numeric(quality$Sample_Matched)-as.numeric(quality$Construct_Matched)))
colnames(quality) = c("condition", "reads_matched", "total_reads", "fraction_matched", "reads_unmatched")


##### quality control

# make dataframe into long format
quality_long = melt(quality[,c(1,2,5)], id.vars = c("condition"))

# order within cell line condition
quality_long <- quality_long |>
  mutate(cellline = case_when(grepl("^LN18", condition)   ~ "LN18",
                              grepl("^LN229", condition)  ~ "LN229",
                              grepl("^LNZ308", condition) ~ "LNZ308",
                              grepl("^T98G", condition)   ~ "T98G",
                              grepl("^pDNA", condition)   ~ "pDNA"),
    
    treatment = case_when(grepl("_Ctrl_", condition)  ~ "Ctrl",
                          grepl("_TMZ_", condition)   ~ "TMZ",
                          grepl("_RT_", condition)    ~ "RT",
                          grepl("_Combi_", condition) ~ "Combi",
                          grepl("^pDNA", condition)   ~ "pDNA"),
    
    cellline = factor(cellline, levels = c("LN18", "LN229", "LNZ308", "T98G", "pDNA")),
    
    treatment = factor(treatment, levels = c("Ctrl", "TMZ", "RT", "Combi", "pDNA"))) |> 
  arrange(cellline, treatment, condition)


# Set condition factor levels according to this ordering
quality_long$condition <- factor(quality_long$condition, levels = unique(quality_long$condition))

# Remove temporary columns
quality_long <- quality_long |> select(-cellline, -treatment)

# Take sum over conditions
quality_sum <- quality_long |> group_by(condition, variable) |> summarise(value = sum(value, na.rm = TRUE), .groups = "drop")

# Add column for cell line
line <- c(rep("LN18", times = 16),
          rep("LN229", times = 16),
          rep("LNZ308", times = 16),
          rep("T98G", times = 16),
          rep("pDNA", times = 2))

# Integrate line into quality_sum
quality_sum <- cbind(quality_sum, line)

### make width of pDNA bar adjust top the other bars (adjusted graph)
# Prepare quality_sum
quality_sum <- quality_sum |> mutate(condition = as.character(condition), 
                                     line = as.character(line)) |>
  # Remove old spacer categories and NA rows
  filter(!is.na(condition), !grepl("^pDNA_spacer", condition))

# Add invisible spacer categories on both sides of pDNA
quality_sum <- bind_rows(quality_sum, 
                         data.frame(condition = "pDNA_spacer_left",
                                                 variable = "reads_matched",
                                                 value = 0,
                                                 line = "pDNA"), 
                         data.frame(condition = "pDNA_spacer_right",
                                    variable = "reads_matched",
                                    value = 0,
                                    line = "pDNA"))

# Set condition factor levels
existing_conditions <- unique(as.character(quality_long$condition))

quality_sum$condition <- factor(quality_sum$condition,
                                levels = c(setdiff(existing_conditions, "pDNA"),
                                           "pDNA_spacer_left",
                                           "pDNA",
                                           "pDNA_spacer_right"))

# Set line as factor
quality_sum$line <- factor(quality_sum$line, 
                           levels = c("T98G", "LN18", "LN229", "LNZ308", "pDNA"))

### Make graph
ggplot(quality_sum, aes(x = condition, y = value, fill = variable)) +
  geom_bar(stat = "identity",
           width = 0.9,
           position = position_stack(reverse = TRUE)) +
  facet_grid(. ~ line,
             scales = "free_x",
             space = "free_x") +
  scale_fill_manual(values = c('reads_matched' = '#3B638E',
                               'reads_unmatched' = '#B29F65')) +
  scale_x_discrete(breaks = function(x) {
    x[!grepl("spacer", x)]},
    expand = expansion(add = c(1, 1)),
    drop = TRUE) +
  geom_hline(yintercept = 30275000,
             color = "red") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90),
        strip.clip = "off",
        strip.text.x = element_text(size = 10),
        panel.spacing.x = unit(0.5, "cm"))

# Save graph
ggsave(file.path("C:/Users/Maren/Desktop/Maren Bachelorarbeit/Maren eigene Analyse/01 CRISPRcleanR/results/figures/stacked_barplots/barplots_qc.pdf"))
