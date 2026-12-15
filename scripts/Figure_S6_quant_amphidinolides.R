# Analyses of Amphidinolide-like compound quantification
# by Sandra Montaño Salazar
# Supplementary Figure S6

# 1. Load libraries

library(readxl)
library(ggplot2)
library(tidyr)
library(dplyr)

# 2. Load data

workdir <- '/lisc/home/user/montano/Defensymb/'
setwd(workdir)

# 2.1 Positive mode list

pos<- read_excel("data/GNPS_filter_pos_area_quant.xlsx", sheet = 'filter_sw_amphi_pos')
colnames(pos)[1] <- "feature_id"

# 2.2 Reshape the positive mode table
df_long <- pos %>%
  pivot_longer(
    cols      = -feature_id,
    names_to  = "sample_replicate",
    values_to = "intensity"
  ) %>%
  mutate(
    bio_sample = sub("^\\d+_VG_\\d+_(SYM\\d+)_pos_\\d+\\.mzML$", "\\1", sample_replicate),
    tech_replicate = sub("^.*_pos_(\\d+)\\.mzML$", "\\1", sample_replicate),
    feature_id    = factor(feature_id)
  )

# 2.3 Average technical replicates in the positive mode table
df_avg <- df_long %>%
  group_by(feature_id, bio_sample) %>%
  summarise(
    intensity = mean(intensity, na.rm = TRUE),
    .groups   = "drop"
  )

# 2.4 Exploratory plot: Raw data, all features, one boxplot per feature

n_features <- n_distinct(df_avg$feature_id)
plot_width  <- max(14, n_features * 0.6)

p_raw <- ggplot(df_avg, aes(x = feature_id, y = intensity)) +
  
  geom_boxplot(
    outlier.shape = NA,
    fill  = "grey85",
    color = "grey30",
    alpha = 0.7,
    width = 0.5
  ) +
  
  geom_jitter(
    aes(color = bio_sample),
    size  = 2.5,
    width = 0.15,
    alpha = 0.9
  ) +
  
  labs(
    title = "Raw Peak Intensities — All Features",
    x     = "Feature ID",
    y     = "Peak Intensity",
    color = "Biological\nReplicate"
  ) +
  
  theme_bw(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "right",
    plot.title      = element_text(face = "bold", hjust = 0.5)
  )
p_raw

# 2.5 Filter specific features from positive mode table

selected_features <- c("2120", "1161", "1327","1925", "11600", "10953", "2341", "2996")

p_filtered <- ggplot(
  df_avg %>% filter(feature_id %in% selected_features),
  aes(x = feature_id, y = intensity)) +
  
  geom_boxplot(
    outlier.shape = NA,
    fill  = "#d55e00",
    color = "grey30",
    alpha = 1,
    width = 0.5
  ) +
  
  geom_jitter(
    aes(shape = bio_sample),
    color = "black",
    size  = 2.5,
    width = 0.15,
    alpha = 0.9
  ) +
  
  scale_shape_manual(
    values = c(16, 15, 17, 4)  # dot, square, triangle, x
  ) +
  
  labs(
    title = "Peak Intensities — Selected Features",
    x     = "Feature ID",
    y     = "Peak Intensity",
    shape = "Biological\nReplicate"
  ) +
  
  theme_bw(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "right",
    plot.title      = element_text(face = "bold", hjust = 0.5)
  ) +
  
  scale_x_discrete(limits = selected_features)

print(p_filtered)

# 3. Negative mode table upload

neg<- read_excel("data/GNPS_filter_neg_area_quant.xlsx", sheet = 'filt_neg_amphi')

colnames(neg)[1] <- "feature_id"

# 3.1 Reshape the negative mode table
df_long_neg <- neg %>%
  pivot_longer(
    cols      = -feature_id,
    names_to  = "sample_replicate",
    values_to = "intensity"
  ) %>%
  mutate(
    # Fixed: handles both negative and positive mode tables in filename
    bio_sample = sub("^\\d+_VG_\\d+_(SYM\\d+)_(pos|neg)_\\d+\\.mzML$", "\\1", sample_replicate),
    tech_replicate = sub("^.*_(pos|neg)_(\\d+)\\.mzML$", "\\2", sample_replicate),
    feature_id     = factor(feature_id)
  )

# 3.2 Average technical replciates in negative mode table
df_avg_neg <- df_long_neg %>%
  group_by(feature_id, bio_sample) %>%
  summarise(
    intensity = mean(intensity, na.rm = TRUE),
    .groups   = "drop"
  )

# 3.3 Exploratory plot: raw data negative mode amphidinolides 
n_features_neg <- n_distinct(df_avg_neg$feature_id)
plot_width_neg  <- max(14, n_features_neg * 0.6)

p_raw_neg <- ggplot(df_avg_neg, aes(x = feature_id, y = intensity)) +
  geom_boxplot(
    outlier.shape = NA,
    fill  = "grey85",
    color = "grey30",
    alpha = 0.7,
    width = 0.5
  ) +
  geom_jitter(
    aes(color = bio_sample),
    size  = 2.5,
    width = 0.15,
    alpha = 0.9
  ) +
  labs(
    title = "Raw Peak Intensities — All Features (Negative Mode)",
    x     = "Feature ID",
    y     = "Peak Intensity",
    color = "Biological\nReplicate"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "right",
    plot.title      = element_text(face = "bold", hjust = 0.5)
  )

p_raw_neg

# 4. Selected amphidinolide-like compounds from negative and positive mode
# and compare them in a plot Figure S6

selected_pos <- c("2120", "1161", "1327","11600", "10953", "2341", "2561")
selected_neg <- c("1079", "539",  "640",  NA, NA, "1214", "1422")

# 4.1 Filter and label each mode
df_pos_selected <- df_avg %>%
  filter(feature_id %in% selected_pos) %>%
  mutate(
    mode       = "Positive Mode",
    feature_id = factor(feature_id, levels = selected_pos)  # keep your custom order
  )

df_neg_selected <- df_avg_neg %>%
  filter(feature_id %in% selected_neg) %>%
  mutate(
    mode       = "Negative Mode",
    feature_id = factor(feature_id, levels = selected_neg)  
  )

# 4.2 Combine positive and negative mode amphidinolide-like compounds 
df_pos_neg <- bind_rows(df_pos_selected, df_neg_selected) %>%
  mutate(mode = factor(mode, levels = c("Positive Mode", "Negative Mode")))

# 4.3 Create a table of equivalence of the compounds

compound_map <- tibble::tribble(
  ~compound, ~pos_id, ~neg_id,
  "Compound IX", "1161", "539",
  "Compound X", "1327", "640",
  "Compound XI", "2120", "1079",
  "Compound XII", "2341",  "1214",
  "Compound XIII", "2561",  "1422",
  "Compound XIV", "2996",  "1540",
  "Compound XV", "10953", "",
  "Compound XVI", "11600", ""
)

# 4.4 Clean your mapping table

compound_map <- compound_map %>%
  mutate(
    pos_id = na_if(pos_id, ""),
    neg_id = na_if(neg_id, "")
  )

# 4.5 Join with the datasets

df_pos_selected <- df_avg %>%
  inner_join(compound_map, by = c("feature_id" = "pos_id")) %>%
  mutate(mode = "Positive Mode")

df_neg_selected <- df_avg_neg %>%
  inner_join(compound_map, by = c("feature_id" = "neg_id")) %>%
  mutate(mode = "Negative Mode")

# 4.6 Combine and align compounds 

df_pos_neg <- bind_rows(df_pos_selected, df_neg_selected) %>%
  mutate(
    compound = factor(compound, levels = compound_map$compound),
    mode = factor(mode, levels = c("Positive Mode", "Negative Mode"))
  )

# 4.7 Plot figure S6

shape_values <- c(16, 15, 17, 18)  # circle, square, triangle, diamond

p_pos_vs_neg <- ggplot(df_pos_neg, aes(x = compound, y = intensity)) +
  
  geom_boxplot(
    fill  = "#d55e00",
    color = "black",
    linewidth = 0.3, 
    outlier.shape = NA,
    width = 0.6
  ) +
  
  geom_jitter(
    aes(shape = bio_sample),
    size  = 3,
    width = 0.15,
    color = "black"
  ) +
  
  scale_shape_manual(values = shape_values) +
  
  facet_wrap(
    ~mode,
    scales = "free_y",
    ncol   = 1
  ) +
  
  labs(
    title = "Peak Areas — Positive vs Negative Mode",
    x     = "Compound",
    y     = "Peak Area",
    shape = "Biological Replicate"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.position  = "right",
    plot.title       = element_text(face = "bold", hjust = 0.5),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "lightgray")
  )

print(p_pos_vs_neg)


