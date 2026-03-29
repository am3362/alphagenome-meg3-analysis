library(ggplot2)
library(dplyr)
library(pheatmap)
library(tidyr)

# DOT PLOT + MEAN + SEM (4 graphs, with different tissue)

## Read raw data
data <- read.csv("R studio plotting.csv")

## Remove space in typing
data$Mouse <- trimws(data$Mouse)
data$Exon <- trimws(data$Exon)

## Distinguish CB / BC origin
data <- data %>%
  mutate(
    Origin = case_when(
      grepl("_CB", Mouse) ~ "CB",
      grepl("_BC", Mouse) ~ "BC",
      TRUE ~ NA_character_
    )
  )

## Remove Ex5_small from dot plot
plot_data <- data %>%
  filter(Exon != "Ex5_small")

## Exon order (along the Gtl2 transcript)
plot_data$Exon <- factor(
  plot_data$Exon,
  levels = c(
    "Ex1-2",
    "Alt_ex1",
    "Ex5",
    "Alt_ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  )
)

## Separate data based on tissue
cere <- subset(plot_data, Tissue == "Cerebellum")
cort <- subset(plot_data, Tissue == "Cortex")
hypo <- subset(plot_data, Tissue == "Hypothalamus")
hipp <- subset(plot_data, Tissue == "Hippocampus")

## Define plotting function
plot_function <- function(df, ymax){
  
  ggplot(df, aes(x = Exon, y = Expression, color = Origin)) +
    geom_jitter(width = 0.15, size = 3, alpha = 0.85) +
    stat_summary(
      fun = mean,
      geom = "point",
      size = 4,
      color = "black"
    ) +
    stat_summary(
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.2,
      color = "black",
      linewidth = 0.7
    ) +
    scale_color_manual(values = c(
      "CB" = "#F39C12",
      "BC" = "#4DBBD5"
    )) +
    scale_x_discrete(drop = FALSE) +
    coord_cartesian(ylim = c(0, ymax)) +
    theme_classic() +
    labs(
      title = paste0(unique(df$Tissue)," (CB n=4, BC n=4)"),
      x = "Exon",
      y = "Relative expression (GAPDH)",
      color = "Origin"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 11),
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 10),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
    )
}

## Plotting one-by-one (2 abnormalities are removed from cerebellum/hypothalamus Ex1-2, therefore additional note on n is needed. 1 abnormality is removed from hypothalamus Ex10. And hippocampus has a different scale)
plot_function(cere, 1) +
  annotate("text", x = "Ex1-2", y = 0.95, label = "CB n=3, BC n=4", size = 3)
plot_function(cort, 1)
plot_function(hypo, 1) +
  annotate("text", x = "Ex1-2", y = 0.95, label = "CB n=4, BC n=3", size = 3) +
  annotate("text", x = "Ex10", y = 0.95, label = "CB n=4, BC n=3", size = 3)
plot_function(hipp, 10)

## Saving the plots in png format
ggsave("cerebellum_dotplot.png", plot_function(cere, 1) + annotate("text", x = "Ex1-2", y = 0.95, label = "CB n=3, BC n=4", size = 3), width = 7, height = 5, dpi = 600)
ggsave("cortex_dotplot.png", plot_function(cort, 1), width = 7, height = 5, dpi = 600)
ggsave("hypothalamus_dotplot.png", plot_function(hypo, 1) + annotate("text", x = "Ex1-2", y = 0.95, label = "CB n=4, BC n=3", size = 3) + annotate("text", x = "Ex10", y = 0.95, label = "CB n=4, BC n=3", size = 3), width = 7, height = 5, dpi = 600)
ggsave("hippocampus_dotplot.png", plot_function(hipp, 10), width = 7, height = 5, dpi = 600)


# EXON ARCHITECTURE PLOT (Normalised to GAPDH, Exon 5, exon 1-2, exon 10)

## Normalised to GAPDH (this graph is not included in the final report, but run it before doing the relative exon architectures to write in some variables)

data <- read.csv("R studio plotting.csv",
                 stringsAsFactors = FALSE)

### remove space
data$Exon <- trimws(data$Exon)
data$Tissue <- trimws(data$Tissue)

### remove excess exon
plot_data <- data %>%
  filter(Exon %in% c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  ))

### order of exons
plot_data$Exon <- factor(
  plot_data$Exon,
  levels = c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  )
)

### order of tissue
plot_data$Tissue <- factor(
  plot_data$Tissue,
  levels = c(
    "Cerebellum",
    "Cortex",
    "Hippocampus",
    "Hypothalamus"
  )
)

### mean and SEM
summary_data <- plot_data %>%
  group_by(Tissue, Exon) %>%
  summarise(
    mean = mean(Expression, na.rm = TRUE),
    sem = sd(Expression, na.rm = TRUE) / sqrt(sum(!is.na(Expression))),
    .groups = "drop"
  )

### Plot
line_width <- 0.5

p <- ggplot(summary_data, aes(x = as.numeric(Exon), y = mean, group = Tissue, color = Tissue)) +
  
  # use geom segment to draw dashes between exons
  geom_segment(
    data = summary_data %>% 
      group_by(Tissue) %>% 
      mutate(next_mean = lead(mean),
             next_x = lead(as.numeric(Exon))) %>%
      filter(!is.na(next_mean)), # no line for the last exon
    aes(x = as.numeric(Exon) + line_width/2, 
        xend = next_x - line_width/2, 
        y = mean, 
        yend = next_mean), 
    linetype = "dashed", 
    linewidth = 0.6, 
    alpha = 0.6
  ) +
  
  # draw the line of mean value 
  geom_errorbar(aes(x = as.numeric(Exon), ymin = mean, ymax = mean), 
                width = line_width,       
                linewidth = 1.2) + 
  
  # draw SEM
  geom_errorbar(
    aes(x = as.numeric(Exon), ymin = mean - sem, ymax = mean + sem),
    width = 0.15,
    alpha = 0.5,
    linewidth = 0.6
  ) +
  
  # labels of the x axis
  scale_x_continuous(breaks = 1:length(levels(summary_data$Exon)), 
                     labels = levels(summary_data$Exon)) +
  
  theme_classic() +
  labs(
    title = "Gtl2 exonal architecture (normalised to GAPDH)",
    x = "Exon",
    y = "Relative Expression (GAPDH)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11)
  )

print(p)


## Normalised to Ex5

data <- read.csv("R studio plotting.csv", stringsAsFactors = FALSE)

### remove space
data$Mouse <- trimws(data$Mouse)
data$Tissue <- trimws(data$Tissue)
data$Exon <- trimws(data$Exon)

### Ex5 reference
ref_data <- data %>%
  filter(Exon == "Ex5") %>%
  select(Mouse, Tissue, Ex5_ref = Expression)

### normalization
data_norm <- data %>%
  left_join(ref_data, by = c("Mouse", "Tissue")) %>%
  mutate(relative_expression = Expression / Ex5_ref)

### filter exon
plot_data <- data_norm %>%
  filter(Exon %in% c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  ))

### order
plot_data$Exon <- factor(
  plot_data$Exon,
  levels = c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  )
)

### new mean and SEM
summary_norm <- plot_data %>%
  group_by(Tissue, Exon) %>%
  summarise(
    n_valid = sum(!is.na(relative_expression)),
    mean = mean(relative_expression, na.rm = TRUE),
    sem = sd(relative_expression, na.rm = TRUE) / sqrt(n_valid),
    .groups = "drop"
  )

### plot
line_width <- 0.5

p <- ggplot(summary_norm, aes(x = as.numeric(Exon), y = mean, group = Tissue, color = Tissue)) +
  # dashed lines connecting exons
  geom_segment(
    data = summary_norm %>% 
      group_by(Tissue) %>% 
      mutate(next_mean = lead(mean),
             next_x = lead(as.numeric(Exon))) %>%
      filter(!is.na(next_mean)),
    aes(x = as.numeric(Exon) + line_width/2, 
        xend = next_x - line_width/2, 
        y = mean, 
        yend = next_mean), 
    linetype = "dashed", 
    linewidth = 0.6, 
    alpha = 0.8
  ) +
  
  # lines representing the mean
  geom_errorbar(aes(ymin = mean, ymax = mean), 
                width = line_width,       
                linewidth = 1.2) + 
  
  # error bar for SEM
  geom_errorbar(
    aes(ymin = mean - sem, ymax = mean + sem),
    width = 0.15,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  
  # x axis labels
  scale_x_continuous(breaks = 1:length(levels(summary_norm$Exon)), 
                     labels = levels(summary_norm$Exon)) +
  theme_classic() +
  labs(
    title = "Relative Gtl2 exonal architecture (normalised to Ex5)",
    x = "Exon",
    y = "Relative expression (Ex5)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

print(p)


## Normalised to Ex1-2

data <- read.csv("R studio plotting.csv", stringsAsFactors = FALSE)

### remove space
data$Mouse <- trimws(data$Mouse)
data$Tissue <- trimws(data$Tissue)
data$Exon <- trimws(data$Exon)

### use Ex1-2 as reference
ref_data <- data %>%
  filter(Exon == "Ex1-2") %>%
  select(Mouse, Tissue, Ex1_2_ref = Expression)

### Normalization
data_norm <- data %>%
  left_join(ref_data, by = c("Mouse", "Tissue")) %>%
  mutate(relative_expression = Expression / Ex1_2_ref)

### filter exon
plot_data <- data_norm %>%
  filter(Exon %in% c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  ))

### order
plot_data$Exon <- factor(
  plot_data$Exon,
  levels = c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  )
)

### new mean and SEM
summary_norm <- plot_data %>%
  group_by(Tissue, Exon) %>%
  summarise(
    n_valid = sum(!is.na(relative_expression)),
    mean = mean(relative_expression, na.rm = TRUE),
    sem = sd(relative_expression, na.rm = TRUE) / sqrt(n_valid),
    .groups = "drop"
  )

### plot (same as above)
line_width <- 0.5

p <- ggplot(summary_norm, aes(x = as.numeric(Exon), y = mean, group = Tissue, color = Tissue)) +
  # dashed lines connecting exons
  geom_segment(
    data = summary_norm %>% 
      group_by(Tissue) %>% 
      mutate(next_mean = lead(mean),
             next_x = lead(as.numeric(Exon))) %>%
      filter(!is.na(next_mean)),
    aes(x = as.numeric(Exon) + line_width/2, 
        xend = next_x - line_width/2, 
        y = mean, 
        yend = next_mean), 
    linetype = "dashed", 
    linewidth = 0.6, 
    alpha = 0.8
  ) +
  
  # lines representing the mean
  geom_errorbar(aes(ymin = mean, ymax = mean), 
                width = line_width,       
                linewidth = 1.2) + 
  
  # error bar for SEM
  geom_errorbar(
    aes(ymin = mean - sem, ymax = mean + sem),
    width = 0.15,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  
  # x axis labels
  scale_x_continuous(breaks = 1:length(levels(summary_norm$Exon)), 
                     labels = levels(summary_norm$Exon)) +
  theme_classic() +
  labs(
    title = "Relative Gtl2 exonal architecture (normalised to Ex1-2)",
    x = "Exon",
    y = "Relative expression (Ex1-2)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

print(p)


## Normalised to Ex10

data <- read.csv("R studio plotting.csv", stringsAsFactors = FALSE)

### remove space
data$Mouse <- trimws(data$Mouse)
data$Tissue <- trimws(data$Tissue)
data$Exon <- trimws(data$Exon)

### Using exon 10 as reference
ref_data <- data %>%
  filter(Exon == "Ex10") %>%
  select(Mouse, Tissue, Ex10_ref = Expression)

### Normalization
data_norm <- data %>%
  left_join(ref_data, by = c("Mouse", "Tissue")) %>%
  mutate(relative_expression = Expression / Ex10_ref)
    
### filter exon
plot_data <- data_norm %>%
  filter(Exon %in% c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  ))

### order
plot_data$Exon <- factor(
  plot_data$Exon,
  levels = c(
    "Ex1-2",
    "Ex5",
    "Ex8",
    "Ex10",
    "Ex11"
  )
)

### new mean and SEM
summary_norm <- plot_data %>%
  group_by(Tissue, Exon) %>%
  summarise(
    n_valid = sum(!is.na(relative_expression)),
    mean = mean(relative_expression, na.rm = TRUE),
    sem = sd(relative_expression, na.rm = TRUE) / sqrt(n_valid),
    .groups = "drop"
  )

### plot (same as above)
line_width <- 0.5

p <- ggplot(summary_norm, aes(x = as.numeric(Exon), y = mean, group = Tissue, color = Tissue)) +
  # dashed lines connecting exons
  geom_segment(
    data = summary_norm %>% 
      group_by(Tissue) %>% 
      mutate(next_mean = lead(mean),
             next_x = lead(as.numeric(Exon))) %>%
      filter(!is.na(next_mean)),
    aes(x = as.numeric(Exon) + line_width/2, 
        xend = next_x - line_width/2, 
        y = mean, 
        yend = next_mean), 
    linetype = "dashed", 
    linewidth = 0.6, 
    alpha = 0.8
  ) +
  
  # lines representing the mean
  geom_errorbar(aes(ymin = mean, ymax = mean), 
                width = line_width,       
                linewidth = 1.2) + 
  
  # error bar for SEM
  geom_errorbar(
    aes(ymin = mean - sem, ymax = mean + sem),
    width = 0.15,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  
  # x axis labels
  scale_x_continuous(breaks = 1:length(levels(summary_norm$Exon)), 
                     labels = levels(summary_norm$Exon)) +
  theme_classic() +
  labs(
    title = "Relative Gtl2 exonal architecture (normalised to Ex10)",
    x = "Exon",
    y = "Relative expression (Ex10)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

print(p)


## Relative expression of different TSS (normalised against ex10)

data <- read.csv("R studio plotting.csv", stringsAsFactors = FALSE)

### remove space
data$Mouse <- trimws(data$Mouse)
data$Tissue <- trimws(data$Tissue)
data$Exon <- trimws(data$Exon)

### Using exon 10 as reference
ref_data <- data %>%
  filter(Exon == "Ex10") %>%
  select(Mouse, Tissue, Ex10_ref = Expression)

### Normalisation, filter exons, and rename exons for clarity
plot_data_b <- data %>%
    left_join(ref_data, by = c("Mouse", "Tissue")) %>%
    mutate(relative_expression = Expression / Ex10_ref) %>%
    filter(Exon %in% c("Ex1-2", "Alt_ex1", "Alt_ex5")) %>%
    mutate(Exon_Label = factor(case_when(
      Exon == "Ex1-2" ~ "Exon 1",
      Exon == "Alt_ex1" ~ "Alternative exon 1",
      Exon == "Alt_ex5" ~ "Alternative exon 5"
    ), levels = c("Exon 1", "Alternative exon 1", "Alternative exon 5")))

### calculate mean and SEM
summary_b <- plot_data_b %>%
  group_by(Tissue, Exon_Label) %>%
  summarise(
    mean_val = mean(relative_expression, na.rm = TRUE),
    sem_val = sd(relative_expression, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

### plot bar graph
ggplot(summary_b, aes(x = Tissue, y = mean_val, fill = Exon_Label)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(
    aes(ymin = mean_val - sem_val, ymax = mean_val + sem_val),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  # use log scales due to large variation between expression
  scale_y_log10() + 
  scale_fill_manual(values = c(
    "Exon 1" = "#778899", 
    "Alternative exon 1" = "#8FBC8F", 
    "Alternative exon 5" = "#E9967A"
  )) +
  theme_classic() +
  labs(
    title = "Gtl2 relative TSS choice (normalised to Ex10)",
    x = "Tissue",
    y = "Relative expression (Ex10, log scale)",
    fill = "Exon Type"
  ) +
  theme(
    axis.text.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )


# PCA (tissue, and strain)

## Tissue

### read raw data
data <- read.csv("R studio plotting_pure raw data without ex5.csv", stringsAsFactors = FALSE)
pca_data <- data %>%
  filter(!is.na(Exon), Exon != "", !is.na(Expression)) %>%
  unite(Sample, Mouse, Tissue, remove = FALSE) %>%
  select(Sample, Tissue, Exon, Expression) %>%
  pivot_wider(names_from = Exon, values_from = Expression)

### extract meta-data
meta <- pca_data %>%
  select(Sample, Tissue)

### construct matrix
pca_matrix <- pca_data %>%
  select(-Sample, -Tissue)

### set sample id as row names
pca_matrix <- as.data.frame(pca_matrix)
rownames(pca_matrix) <- pca_data$Sample

### clean missing values
pca_matrix[is.infinite(as.matrix(pca_matrix))] <- NA
pca_matrix_clean <- na.omit(pca_matrix)

meta_clean <- meta[meta$Sample %in% rownames(pca_matrix_clean), ]

### perform PCA
pca_result <- prcomp(pca_matrix_clean, scale. = TRUE)

### merge PCA scores & metadata, which is required for plotting
pca_scores <- as.data.frame(pca_result$x)
pca_scores$Sample <- rownames(pca_scores)
pca_scores <- left_join(pca_scores, meta_clean, by = "Sample")

### percentage variance explained by the unsupervised PCs
var_explained <- (pca_result$sdev^2) / sum(pca_result$sdev^2)
pc1_var <- round(var_explained[1] * 100, 1)
pc2_var <- round(var_explained[2] * 100, 1)

### plot PCA
ggplot(pca_scores,
       aes(x=PC1,
           y=PC2,
           color=Tissue)) +
  geom_point(size=4, alpha=0.9) +
  stat_ellipse(type = "norm", level=0.8) +
  theme_classic() +
  labs(
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)"),
    title="PCA of Gtl2 exonal architecture (Tissue)"
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

### show rotation matrix: exons driving the change, and to calculate (by hand) variance within each PC that is explained by tissue
pca_result$rotation

## Strain

### read raw data
data <- read.csv("R studio plotting_pure raw data without ex5.csv", stringsAsFactors = FALSE)
data$Mouse <- trimws(data$Mouse)
data$Tissue <- trimws(data$Tissue)
data$Exon  <- trimws(data$Exon)

### recognise strain CB and BC from names
data <- data %>%
  mutate(
    Strain = case_when(
      grepl("_CB", Mouse) ~ "CB",
      grepl("_BC", Mouse) ~ "BC",
    )
  )

### transfer sample id into row names
pca_wide <- data %>%
  filter(!is.na(Exon), Exon != "", !is.na(Expression)) %>%
  mutate(Sample = paste(Mouse, Tissue, sep = "_")) %>%
  select(Sample, Mouse, Tissue, Strain, Exon, Expression) %>%
  pivot_wider(
    names_from = Exon,
    values_from = Expression
  )

### metadata
meta <- pca_wide %>%
  select(Sample, Mouse, Tissue, Strain)

### construct PCA matrix
pca_matrix <- pca_wide %>%
  select(-Sample, -Mouse, -Tissue, -Strain)

pca_matrix <- as.data.frame(pca_matrix)
rownames(pca_matrix) <- pca_wide$Sample

### clean NAs in PCA and in metadata
pca_matrix[is.infinite(as.matrix(pca_matrix))] <- NA
pca_matrix_clean <- na.omit(pca_matrix)

meta_clean <- meta %>%
  filter(Sample %in% rownames(pca_matrix_clean))

### run PCA
pca_result <- prcomp(pca_matrix_clean, scale. = TRUE)

### combine PCA data with metadata for plotting
pca_scores <- as.data.frame(pca_result$x)
pca_scores$Sample <- rownames(pca_scores)

pca_scores <- left_join(pca_scores, meta_clean, by = "Sample")

### variance explained by PC1/2
var_explained <- (pca_result$sdev^2) / sum(pca_result$sdev^2)
pc1_var <- round(var_explained[1] * 100, 1)
pc2_var <- round(var_explained[2] * 100, 1)

### plot PCA
p <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = Strain)) +
  geom_point(size = 4, alpha = 0.9) +
  stat_ellipse(aes(group = Strain), type = "norm", level = 0.8, linewidth = 0.8) +
  theme_classic() +
  labs(
    title = "PCA of Gtl2 exonal architecture (Strain)",
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)"),
    color = "Strain",
  ) +
  scale_color_manual(values = c("CB" = "#F39C12", "BC" = "#4DBBD5")) +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

print(p)

### identify contribution of each PC, and calculate (by hand) the variance within each PC explained by strain
print(pca_result$rotation)

### print summary (used for calculation by hand)
pc1_strain <- aov(PC1 ~ Strain, data = pca_scores)
pc2_strain <- aov(PC2 ~ Strain, data = pca_scores)

summary(pc1_strain)
summary(pc2_strain)

pc1_tissue <- aov(PC1 ~ Tissue, data = pca_scores)
pc2_tissue <- aov(PC2 ~ Tissue, data = pca_scores)

summary(pc1_tissue)
summary(pc2_tissue)