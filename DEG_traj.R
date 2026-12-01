library(dlypr)
library(tidyverse)
library(ggplot2)

raw_traj <- read_csv("Sequential_DEG_Trajectories_Summary.csv")
raw_meta <- read_csv("metadata_labels.csv")

raw <- na.omit(raw_traj)

raw2 <- raw %>% filter(padj <= 0.05)

raw2$Zyg_vs_Ooc_padj <- NULL
raw2$Two-cell_vs_Zyg_padj <- NULL
raw2$Four-cell_vs_Two-cell_padj <- NULL
raw2$Day-2_vs_Four-cell_padj <- NULL
raw2$Day-3_vs_Day-2_padj <- NULL
raw2$Morula_vs_Day-3_padj <- NULL

raw_slope <- raw2
raw_slope$Oocyte <- NULL
raw_slope$Zygote <- NULL
raw_slope$Two-cell <- NULL
raw_slope$Four-cell <- NULL
raw_slope$Day-2 <- NULL
raw_slope$Day-3 <- NULL
raw_slope$Morula <- NULL

raw_data <- raw2

raw_data$Zyg_vs_Ooc_log2FoldChange <- NULL
raw_data$Two-cell_vs_Zyg_log2FoldChange <- NULL
raw_data$Four-cell_vs_Two-cell_log2FoldChange <- NULL
raw_data$Day-2_vs_Four-cell_log2FoldChange <- NULL
raw_data$Day-3_vs_Day-2_log2FoldChange <- NULL
raw_data$Morula_vs_Day-3_log2FoldChange <- NULL

clean_meta <- raw_meta %>% select(-c("GEO", "Tissue"))

# using this in an unusual way to get what is needed!
raw_elongate <- raw_data %>%
  pivot_longer(cols = -c(gene), names_to = "Tissue", values_to = "expression") 

minimal_df <- left_join(raw_elongate, clean_meta, by = "Label")

# using this in an unusual way to get what is needed!
raw_elongate2 <- raw_slope %>%
  pivot_longer(cols = -c(gene), names_to = "Tissue", values_to = "slope") 

slope_df <- left_join(raw_elongate2, clean_meta, by = "Label")

# combine the slope and the expression data into a single plot for comparison
combined_df <- bind_rows( 
  "experimental" = minimal_df,
  "sloped" = slope_df,
  .id = "shared_pig_data"
)

# 1. Map x, y (trajectory/slope), and colour points by read count - might have to hange 
# is slope value larger than actual for that spot
Traj <- ggplot(combined_df, aes(x = Time, y = expression)) +
  # 2. Handle large datasets: use small, semi-transparent points to prevent overplotting
  geom_point(aes(colour = "aquamarine"), alpha = 0.4, size = 1) +
    
  # 3. Use a high-contrast colour gradient (viridis) to differentiate dense data
  scale_colour_viridis_c(option = "plasma", name = "Tissue") +
    
  # 4. Add a trend curve with a fixed, distinct colour separate from the dot gradient
  geom_smooth(method = "loess", colour = "#000000", fill = "grey70", linewidth = 1.2) +
    
  # Clean theme for dense data
  theme_minimal() +
  labs(
    title = "Trajectory of Gene Expression Across Developmental Stages",
    x = "Hours Post Fertilization (hpf)",
    y = "Relative Gene Expression (log2 Fold Change)",
  )

print(Traj)