# ==============================================================================
# EVALUATION OF METABOLOMICS PREPROCESSING (WITH INTERNAL STANDARDS / SPIKE-INS)
# ==============================================================================
# Description: Evaluates normalization strategies (including IS-PQN), recovery metrics,
#              matrix suppression, transformations, and scaling workflows using
#              internal standards.
# License: MIT
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. SETUP & DEPENDENCIES
# ------------------------------------------------------------------------------
required_packages <- c(
  "mpactr", "tidyverse", "corrplot", "ggtext", "ggplot2", 
  "ggpubr", "vegan", "pairwiseAdonis", "ComplexHeatmap", 
  "circlize", "ragg", "matrixStats", "moments"
)

new_pkgs <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) {
  message("Installing missing packages: ", paste(new_pkgs, collapse = ", "))
  install.packages(new_pkgs, repos = "https://cloud.r-project.org/")
}

invisible(lapply(required_packages, suppressPackageStartupMessages(library), character.only = TRUE))

output_dir <- file.path("results", "with_spikein")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# ------------------------------------------------------------------------------
pareto_scale <- function(x) {
  x_mean <- mean(x, na.rm = TRUE)
  x_sd   <- sd(x, na.rm = TRUE)
  if (is.na(x_sd) || x_sd == 0) return(rep(0, length(x)))
  return((x - x_mean) / sqrt(x_sd))
}

get_sig_pairs <- function(data, x_var, y_var, pairs_list, alpha = 0.05) {
  sig_pairs <- list()
  for (pair in pairs_list) {
    sub_data <- data[data[[x_var]] %in% pair, ]
    if (length(unique(sub_data[[x_var]])) == 2 && sum(!is.na(sub_data[[y_var]])) > 2) {
      p_val <- tryCatch({
        wilcox.test(as.formula(paste(y_var, "~", x_var)), data = sub_data)$p.value
      }, error = function(e) return(NA))
      
      if (!is.na(p_val) && p_val <= alpha) {
        sig_pairs <- append(sig_pairs, list(pair))
      }
    }
  }
  if (length(sig_pairs) == 0) return(NULL)
  return(sig_pairs)
}

bind_matrix_data <- function(mat, method_name) {
  as.data.frame(mat) %>%
    rownames_to_column("compound") %>%
    pivot_longer(-compound, names_to = "Injection", values_to = "Intensity") %>%
    mutate(Method = method_name)
}

# ------------------------------------------------------------------------------
# 3. DATA IMPORT & MPACTR PRE-FILTERING
# ------------------------------------------------------------------------------
# Data needs to be imported into R using mpactR package. 
# More about mpactR package: https://www.mums2.org/mpactr/

metadata_path   <- file.path("data", "metadata_human.csv")
peak_table_path <- file.path("data", "250325_spikedin_human.csv")

if (!file.exists(metadata_path) || !file.exists(peak_table_path)) {
  stop("Input files missing! Place 'metadata_human.csv' and '250325_spikedin_human.csv' in the 'data/' directory.")
}

metadata <- read_csv(metadata_path, show_col_types = FALSE)

data <- import_data(
  peak_table = peak_table_path,
  meta_data   = metadata,
  format     = "None"
)
imported_data <- get_raw_data(data)
str(imported_data[, metadata$Injection])

# filtering with mpactR package. Users can opt to use unfiltered data by setting line 122: mat_raw <- imported_data
data_filtered <- data %>%
  filter_group(group_to_remove = "blank") %>%
  filter_cv(cv_threshold = 0.5, cv_param = "median") %>%
  filter_insource_ions(cluster_threshold = 0.99)

mpactr_data_filtered <- get_peak_table(data_filtered)

qc_summary(data_filtered) %>% write_csv(file.path(output_dir,"mpactr_qc_summary.csv"))
get_peak_table(data_filtered) %>% write_csv(file.path(output_dir,"mpactr_filtered_table.csv"))

# ------------------------------------------------------------------------------
# 3. METADATA REFORMATTING & INTERNAL STANDARD DEFINITION
# ------------------------------------------------------------------------------
metadata <- metadata %>%  
  select("Injection", "Biological_Group") %>% 
  filter(Biological_Group != "blank") %>% 
  mutate(Has_IS = grepl("std2|standard", Biological_Group))

# Set the list of internal standards as appeared in "compound" column
internal_standards_list <- c(
  "Erythromycin 733.45956 Da 189.25 s", "Clarithromycin 747.47526 Da 208.84 s",
  "Azithromycin 748.50697 Da 156.92 s", "Lincomycin 406.21261 Da 129.59 s",
  "Two'-Deoxycytidine 227.08944 Da 45.33 s", "Cytidine 243.08437 Da 43.97 s",
  "Ara-Cytosine 243.08440 Da 65.29 s", "Uridine 244.06834 Da 62.89 s",
  "Ara-Uracil 244.06830 Da 68.25 s", "D-Fructose 180.06234 Da 41.86 s",
  "Pterine 163.04849 Da 65.34 s", "Ursodeoxycholic acid Derivative 356.27022 Da 262.23 s",
  "Cholic acid Derivative 372.26509 Da 257.86 s", "Glycoursodeoxycholic acid 449.31276 Da 230.82 s",
  "Glycochenodeoxycholic acid 449.31281 Da 259.81 s", "Glycocholic acid 465.30687 Da 229.34 s",
  "L-Cystine 240.02264 Da 49.15 s", "L-Alanine 89.04822 Da 40.94 s",
  "L-Proline 115.06324 Da 43.33 s", "L-Tryptophan 204.08888 Da 125.91 s",
  "L-Tyrosine 181.07296 Da 65.16 s"
)

# Extract peak table matrix
mat_raw <- mpactr_data_filtered %>% 
  column_to_rownames("Compound") %>% 
  as.matrix()
mat_raw <- mat_raw[, metadata$Injection] 

# ------------------------------------------------------------------------------
# 4. COMPARING NORMALIZATION STRATEGIES (5 Methods)
# ------------------------------------------------------------------------------
# Method 1: TIC
tic_factors <- colSums(mat_raw, na.rm = TRUE)
mat_tic     <- sweep(mat_raw, 2, tic_factors / mean(tic_factors), "/")

# Method 2: Median
median_factors <- apply(mat_raw, 2, function(column_data) {
  valid_signals <- column_data[column_data > 0 & is.finite(column_data)]
  if (length(valid_signals) == 0) return(1) 
  return(median(valid_signals))
})
mat_median <- sweep(mat_raw, 2, median_factors / mean(median_factors), "/")

# Method 3: IS-PQN
ref_samples <- metadata$Injection[metadata$Biological_Group == "standard mix"]
if (length(ref_samples) == 0) {
  stop("CRITICAL ERROR: No samples matched 'standard mix'.")
}

# see which internal standards are in the samples
valid_standards <- intersect(internal_standards_list, rownames(mat_raw))
missing_stds <- setdiff(internal_standards_list, rownames(mat_raw))
if (length(missing_stds) > 0) {
  warning(paste(
    "The following internal standards were NOT found in your filtered data (skipping them):",
    paste(missing_stds, collapse = ", ")
  ))
}

if (length(valid_standards) == 0) {
  stop("Error: None of your internal standards were found in the filtered peak table! Double-check your spelling or mpactr filter thresholds.")
}

ref_matrix_std <- mat_raw[valid_standards, ref_samples, drop = FALSE]
ref_spectrum_std <- rowMedians(ref_matrix_std, na.rm = TRUE)
names(ref_spectrum_std) <- rownames(ref_matrix_std)
ref_spectrum_std[!is.finite(ref_spectrum_std) | ref_spectrum_std == 0] <- 1

pqn_factors_is <- sapply(1:ncol(mat_raw), function(i) {
  quotients <- mat_raw[valid_standards, i] / ref_spectrum_std
  valid_quotients <- quotients[is.finite(quotients) & quotients > 0]
  
  if (length(valid_quotients) == 0) return(NA)
  return(median(valid_quotients))
})

pqn_factors_is[!is.finite(pqn_factors_is) | pqn_factors_is == 0] <- 1

mean_factor <- mean(pqn_factors_is, na.rm = TRUE)
if (is.na(mean_factor) || mean_factor == 0) mean_factor <- 1
mat_ispqn <- sweep(mat_raw, 2, pqn_factors_is / mean_factor, "/")

# Method 4: Global PQN
ref_spectrum_global <- rowMedians(mat_raw, na.rm = TRUE)
pqn_factors_global <- sapply(1:ncol(mat_raw), function(i) {
  quotients <- mat_raw[, i] / ref_spectrum_global
  median(quotients[is.finite(quotients) & quotients > 0], na.rm = TRUE)
})
mat_pqn <- sweep(mat_raw, 2, pqn_factors_global / mean(pqn_factors_global), "/")

# ------------------------------------------------------------------------------
# 5. TIDYING DATA & COEFFICIENT OF VARIATION (CV%) EVALUATION
# ------------------------------------------------------------------------------
bind_matrix_data <- function(mat, method_name) {
  as.data.frame(mat) %>%
    rownames_to_column("compound") %>%
    pivot_longer(-compound, names_to = "Injection", values_to = "Intensity") %>%
    mutate(Method = method_name)
}

long_data <- bind_rows(
  bind_matrix_data(mat_raw, "Raw (None)"),
  bind_matrix_data(mat_tic, "TIC"),
  bind_matrix_data(mat_median, "Median"),
  bind_matrix_data(mat_ispqn, "IS-PQN"),
  bind_matrix_data(mat_pqn, "PQN")
) %>%
  left_join(metadata, by = "Injection") %>%
  mutate(Log2_Intensity = log2(Intensity + 1))

cv_summary <- long_data %>%
  filter(Has_IS == TRUE) %>%
  group_by(Method, compound) %>%
  summarise(
    Mean = mean(Intensity, na.rm = TRUE),
    SD = sd(Intensity, na.rm = TRUE),
    CV_Percent = (SD / Mean) * 100,
    .groups = 'drop'
  ) %>% 
  mutate(Method = factor(Method, levels = c("Raw (None)", "TIC", "Median", "IS-PQN", "PQN")))

# Base Combinations
method_pairs_all <- combn(levels(cv_summary$Method), 2, simplify = FALSE)

# Filter for Significant Pairs 
sig_method_pairs_1 <- get_sig_pairs(cv_summary, "Method", "CV_Percent", method_pairs_all)

# Plot Boxplots of all features CV%
p_cv_all <- ggplot(cv_summary, aes(x = Method, y = CV_Percent, fill = Method)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, linewidth = 0.1, color = "black") + 
  geom_jitter(width = 0.1, alpha = 0.2, color = "grey20", size = 0.5) + 
  scale_fill_brewer(palette = "Set2") +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.15, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 2, fontface = "bold", color = "black") +
  theme_bw(base_size = 10) + 
  labs(x = "Normalization Method", y = "Coefficient of Variation (CV, %)") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.title = element_text(size = 10, face = "bold"))

if (!is.null(sig_method_pairs_1)) {
  p_cv_all <- p_cv_all + stat_compare_means(comparisons = sig_method_pairs_1, method = "wilcox.test", label = "p.signif")
}

print(p_cv_all)
ggsave(file.path(output_dir, "cv_allfeatures.pdf"), plot = p_cv_all, width = 3, height = 3)


# Internal Standards Cleanup
sample_stats <- long_data %>%
  filter(Has_IS == TRUE) %>%
  filter(compound %in% internal_standards_list) %>%
  group_by(Method, Biological_Group, compound) %>%
  summarise(Mean_Intensity = mean(Intensity, na.rm = TRUE), SD_Intensity = sd(Intensity, na.rm = TRUE),
            CV_Percent = (SD_Intensity / Mean_Intensity) * 100, .groups = 'drop') %>% 
  mutate(Biological_Group = factor(Biological_Group, levels = c("standard mix", "BHI media + std2", "Pseudomicrobiome +std2",
                                                                "H3+std2", "H3_10dil+std2", "H17+std2", "H17_10dil+std2")),
         Method = factor(Method, levels = c("Raw (None)", "TIC", "Median", "IS-PQN", "PQN")))

# Set colors for your samples
matrix_colors <- c("standard mix" = "grey", "BHI media + std2" = "#3C5488FF", "Pseudomicrobiome +std2" = "#7E6148FF",
                       "H3+std2" = "#117A65", "H3_10dil+std2" = "#48C9B0", "H17+std2" = "#A04000", "H17_10dil+std2" = "#EDBB99")

cv_summary_is_only <- cv_summary %>%
  filter(compound %in% internal_standards_list) %>%
  mutate(Method = factor(Method, levels = c("Raw (None)", "TIC", "Median", "IS-PQN", "PQN")))

# Filter for Significant Pairs (Plot 2)
sig_method_pairs_2 <- get_sig_pairs(cv_summary_is_only, "Method", "CV_Percent", method_pairs_all)

p_cv_is <- ggplot(cv_summary_is_only, aes(x = Method, y = CV_Percent, fill = Method)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, linewidth = 0.1, color = "black") + 
  geom_jitter(width = 0.1, alpha = 0.5, color = "grey20", size = 0.5) + 
  scale_fill_brewer(palette = "Set2") +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.15, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 2, fontface = "bold", color = "black") +
  theme_bw(base_size = 10) + 
  labs(x = "Normalization Method", y = "Coefficient of Variation (CV, %)") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.title = element_text(size = 10, face = "bold"))

if (!is.null(sig_method_pairs_2)) {
  p_cv_is <- p_cv_is + stat_compare_means(comparisons = sig_method_pairs_2, method = "wilcox.test", label = "p.signif")
}
print(p_cv_is)
ggsave(file.path(output_dir,"cv_standards.pdf"), plot = p_cv_is, width = 3, height = 3)


# Faceted Sample Stats
bio_pairs_all <- combn(levels(sample_stats$Biological_Group), 2, simplify = FALSE)
sig_bio_pairs_3 <- get_sig_pairs(sample_stats, "Biological_Group", "CV_Percent", bio_pairs_all)

p_cv_bymethod <- ggplot(sample_stats, aes(x = Biological_Group, y = CV_Percent, fill = Biological_Group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, linewidth = 0.2, color = "black") + 
  geom_jitter(width = 0.12, alpha = 0.4, color = "grey20", size = 1.0) + 
  facet_wrap(~Method, scales = "free_y") +
  theme_bw(base_size = 10, base_family = "Helvetica") + 
  scale_fill_manual(values = matrix_colors) +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.15, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 3, fontface = "bold", color = "black") +
  labs(x = "Sample Matrix Type", y = "Coefficient of Variation (CV, %)") +
  theme(legend.position = "none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),       
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.5),
        strip.text = element_text(size = 9, face = "bold", color = "black"), axis.title = element_text(size = 10, face = "bold", color = "black"),
        axis.text = element_text(size = 8, color = "black"), axis.text.x = element_text(angle = 45, hjust = 1), axis.ticks = element_line(color = "black", linewidth = 0.5))

if (!is.null(sig_bio_pairs_3)) {
  p_cv_bymethod <- p_cv_bymethod + stat_compare_means(comparisons = sig_bio_pairs_3, method = "wilcox.test", label = "p.signif", size = 2.5)
}
print(p_cv_bymethod)
ggsave(file.path(output_dir,"cv_standards_bysample.pdf"), plot = p_cv_bymethod, width = 10, height = 8)

# ------------------------------------------------------------------------------
# 6. RECOVERY METRICS & MATRIX SUPPRESSION EVALUATION
# ------------------------------------------------------------------------------
group_stats <- long_data %>%
  filter(Has_IS == TRUE & compound %in% internal_standards_list) %>%
  group_by(Method, Biological_Group, compound) %>%
  summarise(Mean_Intensity = mean(Intensity, na.rm = TRUE), SD_Intensity = sd(Intensity, na.rm = TRUE),
            CV_Percent = (SD_Intensity / Mean_Intensity) * 100, .groups = 'drop') %>%
  mutate(Biological_Group = factor(Biological_Group, levels = c("standard mix", "BHI media + std2", "Pseudomicrobiome +std2",
                                                                "H3+std2", "H3_10dil+std2", "H17+std2", "H17_10dil+std2")),
         Method = factor(Method, levels = c("Raw (None)", "TIC", "Median", "IS-PQN", "PQN")))

baseline_stats <- group_stats %>%
  filter(Biological_Group == "standard mix") %>%
  select(Method, compound, Baseline_Mean = Mean_Intensity, Baseline_CV = CV_Percent)

matrix_evaluation <- group_stats %>%
  filter(Biological_Group != "standard mix") %>% 
  left_join(baseline_stats, by = c("Method", "compound")) %>%
  mutate(Relative_Recovery_Percent = (Mean_Intensity / Baseline_Mean) * 100, CV_Difference = CV_Percent - Baseline_CV)

# Filter for Significant Pairs
sig_method_pairs_4 <- get_sig_pairs(matrix_evaluation, "Method", "Relative_Recovery_Percent", method_pairs_all)

p_recovery <- ggplot(matrix_evaluation, aes(x = Method, y = Relative_Recovery_Percent, fill = Method)) +
  geom_hline(yintercept = 100, color = "grey", linewidth = 0.3) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, linewidth = 0.2, color = "black") + 
  geom_jitter(width = 0.1, alpha = 0.5, color = "grey20", size = 0.5) + 
  scale_fill_brewer(palette = "Set2") +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.15, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 2, fontface = "bold", color = "black") +
  theme_bw(base_size = 10) + 
  labs(x = "Normalization Method", y = "Relative Recovery (%)") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.title = element_text(size = 10, face = "bold"))

if (!is.null(sig_method_pairs_4)) {
  p_recovery <- p_recovery + stat_compare_means(comparisons = sig_method_pairs_4, method = "wilcox.test", label = "p.signif")
}
print(p_recovery)
ggsave(file.path(output_dir,"recovery_plot_normalization.pdf"), plot = p_recovery, width = 3, height = 3)


# Filter for Significant Pairs (Plot 5)
sig_method_pairs_5 <- get_sig_pairs(matrix_evaluation, "Method", "Relative_Recovery_Percent", method_pairs_all)

p_recovery_bysample <- ggplot(matrix_evaluation, aes(x = Method, y = Relative_Recovery_Percent, fill = Method)) +
  geom_hline(yintercept = 100, color = "grey", linewidth = 0.3) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, linewidth = 0.2, color = "black") +
  geom_jitter(width = 0.1, alpha = 0.4, color = "grey20", size = 1.0) +
  facet_wrap(~Biological_Group, ncol = 2) + 
  scale_fill_brewer(palette = "Set2") +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.15, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 3, fontface = "bold", color = "black") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(x = "Normalization Method", y = "Relative Recovery (%)") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))

if (!is.null(sig_method_pairs_5)) {
  p_recovery_bysample <- p_recovery_bysample + stat_compare_means(comparisons = sig_method_pairs_5, method = "wilcox.test", label = "p.signif", size = 2.5)
}
print(p_recovery_bysample)
ggsave(file.path(output_dir,"recovery_plot_bysamples.pdf"), plot = p_recovery_bysample, width = 7, height = 9)


# Filter for Significant Pairs
matrix_bio_pairs <- combn(levels(factor(matrix_evaluation$Biological_Group)), 2, simplify = FALSE)
sig_bio_pairs_6 <- get_sig_pairs(matrix_evaluation, "Biological_Group", "Relative_Recovery_Percent", matrix_bio_pairs)

p_recovery_bymethod <- ggplot(matrix_evaluation, aes(x = Biological_Group, y = Relative_Recovery_Percent, fill = Biological_Group)) +
  geom_hline(yintercept = 100, color = "grey", linewidth = 0.3) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, linewidth = 0.2, color = "black") +
  geom_jitter(width = 0.1, alpha = 0.4, color = "grey20", size = 1.0) +
  facet_wrap(~Method, ncol = 2) + 
  scale_fill_manual(values = matrix_colors) +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.15, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 3, fontface = "bold", color = "black") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(x = "Sample", y = "Relative Recovery (%)") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))

if (!is.null(sig_bio_pairs_6)) {
  p_recovery_bymethod <- p_recovery_bymethod + stat_compare_means(comparisons = sig_bio_pairs_6, method = "wilcox.test", label = "p.signif", size = 2.5)
}
print(p_recovery_bymethod)
ggsave(file.path(output_dir,"recovery_plot_bymethod.pdf"), plot = p_recovery_bymethod, width = 7, height = 9)

# ------------------------------------------------------------------------------
# 7. VISUALIZING METHOD PERFORMANCE WITH COMPLEXHEATMAP (Log2 FC)
# ------------------------------------------------------------------------------
baselines <- long_data %>%
  filter(Biological_Group == "standard mix" & compound %in% internal_standards_list) %>%
  filter(is.finite(Intensity) & Intensity > 0) %>% 
  group_by(Method, compound) %>%
  summarise(Baseline_Mean = mean(Intensity, na.rm = TRUE), .groups = 'drop')

heatmap_data_long <- long_data %>%
  filter(Has_IS == TRUE & compound %in% internal_standards_list) %>% 
  left_join(baselines, by = c("Method", "compound")) %>%
  mutate(Relative_Recovery = if_else(is.finite(Intensity) & is.finite(Baseline_Mean) & Baseline_Mean > 0, 
                                     (Intensity / Baseline_Mean) * 100, as.numeric(NA)),
         Col_ID = paste(Method, Injection, sep = "___"))

heatmap_matrix <- heatmap_data_long %>%
  select(compound, Col_ID, Relative_Recovery) %>%
  pivot_wider(names_from = Col_ID, values_from = Relative_Recovery) %>%
  column_to_rownames("compound") %>%
  as.matrix()

ordered_rows   <- internal_standards_list[internal_standards_list %in% rownames(heatmap_matrix)]
heatmap_matrix <- heatmap_matrix[ordered_rows, ]
heatmap_matrix_log2 <- log2(heatmap_matrix / 100)
heatmap_matrix_log2[is.infinite(heatmap_matrix_log2)] <- NA

col_info <- data.frame(Col_ID = colnames(heatmap_matrix_log2)) %>%
  separate(Col_ID, into = c("Method", "Injection"), sep = "___", remove = FALSE) %>%
  left_join(metadata, by = "Injection") %>%
  mutate(across(c(Biological_Group, Method), ~ str_squish(str_trim(.)))) %>%
  mutate(Method = factor(Method, levels = c("Raw (None)", "TIC", "Median", "IS-PQN", "PQN")),
         Biological_Group = factor(Biological_Group, levels = unique(metadata$Biological_Group))) %>%
  arrange(Method, Biological_Group)

heatmap_matrix_log2 <- heatmap_matrix_log2[, col_info$Col_ID]

log2_color_fun <- colorRamp2(c(-2, 0, 2), c("#313695", "#F7F7F7", "#A50026"))
method_colors  = c("Raw (None)" = "#66C2A5", "TIC" = "#FC8D62", "Median" = "#8DA0CB", "IS-PQN" = "#E78AC3", "PQN" = "#A6D854")

top_annotation <- HeatmapAnnotation(
  Method = col_info$Method,
  `Matrix Type` = col_info$Biological_Group,
  col = list(Method = method_colors, `Matrix Type` = matrix_colors),
  annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
  simple_anno_size = unit(3, "mm")
)

pdf(file.path(output_dir,"heatmap_log2.pdf"), height = 5, width = 10)
Heatmap(
  heatmap_matrix_log2,
  name = "log2 Fold\nChange",       
  col = log2_color_fun,           
  na_col = "grey75", 
  column_split = col_info$Method, 
  cluster_columns = FALSE,          
  show_column_names = FALSE,        
  cluster_rows = FALSE, 
  row_names_gp = gpar(fontsize = 7, fontfamily = "Helvetica"),
  top_annotation = top_annotation,
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 7))
)
dev.off()

# ------------------------------------------------------------------------------
# 8. TESTING 9 TRANSFORMATION AND SCALING WORKFLOWS
# ------------------------------------------------------------------------------
full_raw_matrix <- mat_median

pareto_scale <- function(x) {
  x_mean <- mean(x, na.rm = TRUE)
  x_sd   <- sd(x, na.rm = TRUE)
  if (x_sd == 0) return(rep(0, length(x)))
  (x - x_mean) / sqrt(x_sd)
}

df_wide_raw <- as.data.frame(t(full_raw_matrix)) %>% rownames_to_column("Injection")

df_w1 <- df_wide_raw %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "1. Raw (None)")
df_w2 <- as.data.frame(t(log2(full_raw_matrix + 1))) %>% rownames_to_column("Injection") %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "2. Log2 Only")
df_w3 <- as.data.frame(t(full_raw_matrix^(1/3))) %>% rownames_to_column("Injection") %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "3. Cube Root Only")
df_w4 <- df_wide_raw %>% mutate(across(-Injection, ~ as.numeric(scale(.)))) %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "4. Auto-Scale Only")
df_w5 <- df_wide_raw %>% mutate(across(-Injection, pareto_scale)) %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "5. Pareto Only")
df_w6 <- as.data.frame(t(log2(full_raw_matrix + 1))) %>% rownames_to_column("Injection") %>% mutate(across(-Injection, ~ as.numeric(scale(.)))) %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "6. Log2 + Auto-Scale")
df_w7 <- as.data.frame(t(log2(full_raw_matrix + 1))) %>% rownames_to_column("Injection") %>% mutate(across(-Injection, pareto_scale)) %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "7. Log2 + Pareto")
df_w8 <- as.data.frame(t(full_raw_matrix^(1/3))) %>% rownames_to_column("Injection") %>% mutate(across(-Injection, ~ as.numeric(scale(.)))) %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "8. Cube Root + Auto")
df_w9 <- as.data.frame(t(full_raw_matrix^(1/3))) %>% rownames_to_column("Injection") %>% mutate(across(-Injection, pareto_scale)) %>% pivot_longer(-Injection, names_to = "Compound", values_to = "Value") %>% mutate(Workflow = "9. Cube Root + Pareto")

eval_data_full <- bind_rows(df_w1, df_w2, df_w3, df_w4, df_w5, df_w6, df_w7, df_w8, df_w9) %>%
  left_join(metadata, by = "Injection") %>% 
  mutate(Workflow = factor(Workflow))

# ------------------------------------------------------------------------------
# 9. SKEWNESS & DENSITY DISTRIBUTION ANALYSIS
# ------------------------------------------------------------------------------
skew_summary <- eval_data_full %>%
  group_by(Workflow, Compound) %>%
  summarize(Skewness = moments::skewness(Value, na.rm = TRUE), .groups = "drop")

# Filter for Significant Pairs (Plot 7)
workflow_pairs_all <- combn(levels(skew_summary$Workflow), 2, simplify = FALSE)
sig_workflow_pairs <- get_sig_pairs(skew_summary, "Workflow", "Skewness", workflow_pairs_all)

p_skew <- ggplot(skew_summary, aes(x = Workflow, y = Skewness, fill = Workflow)) +
  geom_hline(yintercept = 0, color = "grey", linewidth = 0.3) +
  geom_boxplot(alpha = 0.7, outlier.shape = 16, outlier.size = 0.8, linewidth = 0.2) +
  scale_fill_brewer(palette = "Set3") +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.25, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 4, fontface = "bold", color = "black") +
  theme_bw(base_size = 10, base_family = "Helvetica", ) +
  labs(x = "Workflow Strategy", y = "Compound Skewness Distribution") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.title = element_text(size = 10, face = "bold"))

if (!is.null(sig_workflow_pairs)) {
  p_skew <- p_skew + stat_compare_means(comparisons = sig_workflow_pairs, method = "wilcox.test", label = "p.signif", size = 3)
}
print(p_skew)
ggsave(file.path(output_dir,"skewness.pdf"), plot = p_skew, width = 8, height = 7)


# 1. Define explicit pairs: Workflow 1 vs each of the rest only
workflow_levels <- levels(skew_summary$Workflow)
wf1_vs_others_pairs <- lapply(workflow_levels[workflow_levels != "1. Raw (None)"], function(wf) {
  c("1. Raw (None)", wf)
})

# 2. Filter using our helper function to keep ONLY significant pairs (p <= 0.05)
sig_workflow_pairs <- get_sig_pairs(skew_summary, "Workflow", "Skewness", wf1_vs_others_pairs)

p_skew2 <- ggplot(skew_summary, aes(x = Workflow, y = Skewness, fill = Workflow)) +
  geom_hline(yintercept = 0, color = "grey", linewidth = 0.3) +
  geom_boxplot(alpha = 0.7, outlier.shape = 16, outlier.size = 0.8, linewidth = 0.2) +
  scale_fill_brewer(palette = "Set3") +
  stat_summary(fun.data = function(y) data.frame(y = max(y, na.rm = TRUE) * 1.25, label = sprintf("%.2f", median(y, na.rm = TRUE))),
               geom = "text", vjust = 0, size = 2, fontface = "bold", color = "black") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(x = "Workflow Strategy", y = "Compound Skewness Distribution") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.title = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))

# 3. Add brackets only if any of the targeted Workflow 1 comparisons are significant
if (!is.null(sig_workflow_pairs)) {
  p_skew2 <- p_skew2 + stat_compare_means(comparisons = sig_workflow_pairs, method = "wilcox.test", label = "p.signif", size = 3)
}
print(p_skew2)
ggsave(file.path(output_dir,"skewness_selected_stats_small.pdf"), plot = p_skew2, width = 6, height = 3)

p_dist <- ggplot(eval_data_full, aes(x = Value, fill = Workflow)) +
  geom_density(alpha = 0.7, color = "black", linewidth = 0.2) +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_brewer(palette = "Set3") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(x = "Transformed Abundance Value", y = "Density") +
  theme(legend.position = "none", panel.grid.major = element_blank(), panel.grid.minor = element_blank())
print(p_dist)
ggsave(file.path(output_dir,"distribution.pdf"), plot = p_dist, width = 6, height = 5)

# ------------------------------------------------------------------------------
# 10. EVALUATION USING PRINCIPAL COMPONENT ANALYSIS (PCA) SCREENING GRID
# ------------------------------------------------------------------------------
workflow_list <- unique(eval_data_full$Workflow)
pca_master_results <- data.frame()

for (wf in workflow_list) {
  wf_data <- eval_data_full %>% filter(Workflow == wf)
  
  wide_mat <- wf_data %>%
    select(Injection, Compound, Value) %>%
    pivot_wider(names_from = Compound, values_from = Value) %>%
    column_to_rownames("Injection")
  
  var_check      <- apply(wide_mat, 2, var, na.rm = TRUE)
  wide_mat_clean <- wide_mat[, !is.na(var_check) & var_check > 0]
  
  pca_calc    <- prcomp(wide_mat_clean, center = TRUE, scale. = FALSE)
  pca_scores  <- as.data.frame(pca_calc$x[, 1:2]) %>% rownames_to_column("Injection")
  
  var_explained <- (pca_calc$sdev^2) / sum(pca_calc$sdev^2) * 100
  meta_subset   <- wf_data %>% select(Injection, Biological_Group) %>% distinct()
  
  wf_pca_combined <- pca_scores %>%
    left_join(meta_subset, by = "Injection") %>%
    mutate(Workflow = wf,
           PC1_Text = paste0("PC1 (", round(var_explained[1], 1), "%)"),
           PC2_Text = paste0("PC2 (", round(var_explained[2], 1), "%)"))
  
  pca_master_results <- bind_rows(pca_master_results, wf_pca_combined)
}

panel_labels <- pca_master_results %>%
  group_by(Workflow) %>%
  summarize(min_x = min(PC1) + (max(PC1) - min(PC1)) * 0.05,
            min_y = min(PC2) + (max(PC2) - min(PC2)) * 0.05,
            PC1_Text = first(PC1_Text), PC2_Text = first(PC2_Text), .groups = "drop") %>%
  mutate(Combined_Label = paste0(PC1_Text, "\n", PC2_Text))

matrix_colors2 <- c("blank" = "lightgrey", "standard mix" = "#2E4053", "BHI media + std2" = "navy", "BHI media" = "#7FB3D5", 
                        "Pseudomicrobiome +std2" = "#884EA0", "Pseudomicrobiome" = "#D7BDE2", "H3+std2" = "#117A65", "H3" = "#A3E4D7", 
                        "H3_10dil+std2" = "#1E8449", "H3_10dil" = "#ABEBC6", "H17+std2" = "#A04000", "H17" = "#F5CBA7", 
                        "H17_10dil+std2" = "#D35400", "H17_10dil" = "#F9E79F")

ggplot(pca_master_results, aes(x = PC1, y = PC2)) +
  geom_point(size = 2.5, alpha = 0.85, stroke = 0.1, aes(fill = Biological_Group), shape = 21, color = "black", 
             position = position_jitter(width = 0.15, height = 0.15, seed = 42)) +
  geom_text(data = panel_labels, aes(x = min_x, y = min_y, label = Combined_Label),
            hjust = 0, vjust = 0, size = 4, fontface = "italic", color = "grey30", lineheight = 0.9) +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_manual(values = matrix_colors2) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(title = "PCA Global Screening Across Data Scaling Strategies", x = "PC 1 Scores", y = "PC 2 Scores") +
  theme(legend.position = "bottom", plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text = element_blank(), axis.ticks = element_blank()) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE))

ggsave(file.path(output_dir,"pca_transformation_scaling.pdf"), width = 6, height = 6)

# ------------------------------------------------------------------------------
# 11. EVALUATION USING NON-METRIC MULTIDIMENSIONAL SCALING (NMDS) GRID
# ------------------------------------------------------------------------------
nmds_master_results <- data.frame()

for (wf in workflow_list) {
  wf_data <- eval_data_full %>% filter(Workflow == wf)
  
  wide_mat <- wf_data %>%
    select(Injection, Compound, Value) %>%
    pivot_wider(names_from = Compound, values_from = Value) %>%
    column_to_rownames("Injection")
  
  var_check      <- apply(wide_mat, 2, var, na.rm = TRUE)
  wide_mat_clean <- wide_mat[, !is.na(var_check) & var_check > 0]
  
  nmds_calc <- tryCatch({
    metaMDS(wide_mat_clean, distance = "euclidean", k = 2, trymax = 50, trace = FALSE)
  }, error = function(e) {
    message(paste0("Warning: NMDS ordination failed for ", wf, ". Skipping panel."))
    return(NULL)
  })
  
  if (!is.null(nmds_calc)) {
    nmds_scores <- as.data.frame(scores(nmds_calc, display = "sites")) %>% rownames_to_column("Injection")
    meta_subset <- wf_data %>% select(Injection, Biological_Group) %>% distinct()
    
    wf_nmds_combined <- nmds_scores %>%
      left_join(meta_subset, by = "Injection") %>%
      mutate(Workflow = wf, Stress_Text = paste0("Stress: ", round(nmds_calc$stress, 4)))
    
    nmds_master_results <- bind_rows(nmds_master_results, wf_nmds_combined)
  }
}

panel_labels_nmds <- nmds_master_results %>%
  group_by(Workflow) %>%
  summarize(min_x = min(NMDS1) + (max(NMDS1) - min(NMDS1)) * 0.05,
            min_y = min(NMDS2) + (max(NMDS2) - min(NMDS2)) * 0.05,
            Stress_Text = first(Stress_Text), .groups = "drop")

ggplot(nmds_master_results, aes(x = NMDS1, y = NMDS2)) +
  geom_point(size = 2.5, alpha = 0.85, stroke = 0.1, aes(fill = Biological_Group), shape = 21, color = "black",
             position = position_jitter(width = 0.15, height = 0.15, seed = 42)) +
  geom_text(data = panel_labels_nmds, aes(x = min_x, y = min_y, label = Stress_Text),
            hjust = 0, vjust = 0, size = 4, fontface = "italic", color = "grey30") +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_manual(values = matrix_colors2) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(title = "NMDS Global Ordination Across Data Scaling Strategies", x = "NMDS Dimension 1", y = "NMDS Dimension 2") +
  theme(legend.position = "bottom", plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text = element_blank(), axis.ticks = element_blank()) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE))

ggsave(file.path(output_dir,"nmds_transformation_scaling.pdf"), width = 6, height = 6)

# ------------------------------------------------------------------------------
# 12. PERMANOVA EVALUATION ACROSS WORKFLOWS
# ------------------------------------------------------------------------------
permanova_summary <- data.frame()

for (wf in workflow_list) {
  wf_data <- eval_data_full %>% filter(Workflow == wf)
  
  wide_mat <- wf_data %>%
    select(Injection, Compound, Value) %>%
    pivot_wider(names_from = Compound, values_from = Value) %>%
    column_to_rownames("Injection")
  
  var_check      <- apply(wide_mat, 2, var, na.rm = TRUE)
  wide_mat_clean <- wide_mat[, !is.na(var_check) & var_check > 0]
  
  meta_subset <- data.frame(Injection = rownames(wide_mat_clean)) %>%
    left_join(metadata, by = "Injection") %>%
    mutate(Matrix_Type = case_when(
      grepl("Pseudomicrobiome", Biological_Group, ignore.case = TRUE) ~ "Pseudomicrobiome",
      grepl("BHI media", Biological_Group, ignore.case = TRUE)        ~ "BHI media",
      grepl("H17", Biological_Group, ignore.case = TRUE)              ~ "H17",
      grepl("H3", Biological_Group, ignore.case = TRUE)               ~ "H3",
      TRUE ~ NA_character_ 
    ))
  
  perm_is <- adonis2(wide_mat_clean ~ Has_IS, data = meta_subset, method = "euclidean", permutations = 999)
  valid_matrix_indices <- !is.na(meta_subset$Matrix_Type)
  
  if (sum(valid_matrix_indices) > 0) {
    wide_mat_sub <- wide_mat_clean[valid_matrix_indices, ]
    meta_sub     <- meta_subset[valid_matrix_indices, ]
    
    perm_matrix <- adonis2(wide_mat_sub ~ Matrix_Type, data = meta_sub, method = "euclidean", permutations = 999)
    r2_matrix  <- perm_matrix$R2[1]
    p_matrix   <- perm_matrix$`Pr(>F)`[1]
  } else {
    r2_matrix  <- NA
    p_matrix   <- NA
  }
  
  wf_results <- data.frame(Workflow            = wf,
                           Test1_Standards_R2      = perm_is$R2[1],
                           Test1_Standards_p_val   = perm_is$`Pr(>F)`[1],
                           Test2_Matrix_R2     = r2_matrix,
                           Test2_Matrix_p_val  = p_matrix)
  
  permanova_summary <- bind_rows(permanova_summary, wf_results)
}

print("PERMANOVA Screening Summary across workflows:")
print(permanova_summary)
write_csv(permanova_summary, file.path(output_dir,"permanova_summary.csv"))

# ------------------------------------------------------------------------------
# 13. PAIRWISE PERMANOVA FOR MATRIX GROUPS
# ------------------------------------------------------------------------------
pairwise_permanova_results <- data.frame()

for (wf in workflow_list) {
  wf_data <- eval_data_full %>% filter(Workflow == wf)
  
  wide_mat <- wf_data %>%
    select(Injection, Compound, Value) %>%
    pivot_wider(names_from = Compound, values_from = Value) %>%
    column_to_rownames("Injection")
  
  var_check      <- apply(wide_mat, 2, var, na.rm = TRUE)
  wide_mat_clean <- wide_mat[, !is.na(var_check) & var_check > 0]
  
  meta_subset <- data.frame(Injection = rownames(wide_mat_clean)) %>%
    left_join(metadata, by = "Injection") %>%
    mutate(Matrix_Type = case_when(
      grepl("Pseudomicrobiome", Biological_Group, ignore.case = TRUE) ~ "Pseudomicrobiome",
      grepl("BHI media", Biological_Group, ignore.case = TRUE)        ~ "BHI media",
      grepl("H17", Biological_Group, ignore.case = TRUE)              ~ "H17",
      grepl("H3", Biological_Group, ignore.case = TRUE)               ~ "H3",
      TRUE ~ NA_character_
    ))
  
  valid_matrix_indices <- !is.na(meta_subset$Matrix_Type)
  
  if (sum(valid_matrix_indices) > 0) {
    wide_mat_sub <- wide_mat_clean[valid_matrix_indices, ]
    meta_sub     <- meta_subset[valid_matrix_indices, ]
    
    wf_pairwise <- tryCatch({
      pairwise.adonis(x = wide_mat_sub, factors = meta_sub$Matrix_Type, sim.method = "euclidean", p.adjust.m = "BH", perm = 999)
    }, error = function(e) return(NULL))
    
    if (!is.null(wf_pairwise)) {
      wf_pairwise_clean <- as.data.frame(wf_pairwise) %>%
        mutate(Workflow = wf) %>%
        select(Workflow, Comparison = pairs, Df, F.Model, R2 = R2, p_value = p.value, p_adjusted_FDR = p.adjusted)
      
      pairwise_permanova_results <- bind_rows(pairwise_permanova_results, wf_pairwise_clean)
    }
  }
}

print(head(pairwise_permanova_results, 10))
write_csv(pairwise_permanova_results, file.path(output_dir,"pairwise_permanova_matrix_groups.csv"))

