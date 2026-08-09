# ==============================================================================
# EVALUATION OF METABOLOMICS PREPROCESSING
# ==============================================================================
# Description: Evaluates normalization strategies (including IS-PQN), recovery metrics,
#              matrix suppression, transformations, and scaling workflows without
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

output_dir <- file.path("results", "no_spikein")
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

metadata_path   <- file.path("data", "metadata_human_nospikedin.csv")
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
# 3. METADATA REFORMATTING & SPIKE-IN REMOVAL FILTER
# ------------------------------------------------------------------------------
metadata <- metadata %>%  
  select("Injection", "Biological_Group") %>% 
  filter(Biological_Group != "blank")

# Extract feature expression matrix synchronized exactly to unspiked samples
mat_raw <- mpactr_data_filtered %>% 
  column_to_rownames("Compound") %>% 
  as.matrix()
mat_raw <- mat_raw[, metadata$Injection] 

# ------------------------------------------------------------------------------
# 4. COMPARING NORMALIZATION STRATEGIES (4 Methods)
# ------------------------------------------------------------------------------

# Method 1: Total Ion Count (TIC) / Sum Normalization
tic_factors <- colSums(mat_raw, na.rm = TRUE)
mat_tic     <- sweep(mat_raw, 2, tic_factors / mean(tic_factors), "/")

# Method 2: Median Normalization 
median_factors <- apply(mat_raw, 2, function(column_data) {
  valid_signals <- column_data[column_data > 0 & is.finite(column_data)]
  if (length(valid_signals) == 0) return(1) 
  return(median(valid_signals))
})
mat_median <- sweep(mat_raw, 2, median_factors / mean(median_factors), "/")

# Method 3: Global Probabilistic Quotient Normalization (PQN)
ref_spectrum_global <- rowMedians(mat_raw, na.rm = TRUE)

pqn_factors_global <- sapply(1:ncol(mat_raw), function(i) {
  quotients <- mat_raw[, i] / ref_spectrum_global
  median(quotients[is.finite(quotients) & quotients > 0], na.rm = TRUE)
})
mat_pqn <- sweep(mat_raw, 2, pqn_factors_global / mean(pqn_factors_global), "/")

# ------------------------------------------------------------------------------
# 5. TIDYING DATA & COEFFICIENT OF VARIATION (CV%) EVALUATION
# ------------------------------------------------------------------------------
long_data <- bind_rows(
  bind_matrix_data(mat_raw, "Raw (None)"),
  bind_matrix_data(mat_tic, "TIC"),
  bind_matrix_data(mat_median, "Median"),
  bind_matrix_data(mat_pqn, "PQN")
) %>%
  left_join(metadata, by = "Injection") %>%
  mutate(Log2_Intensity = log2(Intensity + 1))

# Calculate CV% summary statistics across unspiked biological samples
cv_summary <- long_data %>%
  group_by(Method, compound) %>%
  summarise(
    Mean = mean(Intensity, na.rm = TRUE),
    SD = sd(Intensity, na.rm = TRUE),
    CV_Percent = (SD / Mean) * 100,
    .groups = 'drop'
  ) %>% 
  mutate(Method = factor(Method, levels = c("Raw (None)", "TIC", "Median", "PQN")))

# Pre-calculate and filter significant pairs for normalization methods
method_pairs_all <- combn(levels(cv_summary$Method), 2, simplify = FALSE)
sig_method_pairs <- get_sig_pairs(cv_summary, "Method", "CV_Percent", method_pairs_all)

# Plot Boxplots of feature variations across biological matrices
p_cv_all <- ggplot(cv_summary, aes(x = Method, y = CV_Percent, fill = Method)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, linewidth = 0.2, color = "black") + 
  geom_jitter(width = 0.1, alpha = 0.2, color = "grey20", size = 0.5) + 
  scale_fill_brewer(palette = "Set2") +
  stat_summary(
    fun.data = function(y) {
      return(data.frame(
        y = max(y, na.rm = TRUE) * 1.15,        
        label = sprintf("%.2f", median(y, na.rm = TRUE)) 
      ))
    },
    geom = "text", vjust = 0, size = 2, fontface = "bold", color = "black") +
  theme_bw(base_size = 10) + 
  labs(x = "Normalization Method", y = "Coefficient of Variation (CV, %)") +
  theme(
    legend.position = "none",                 
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),       
    axis.title = element_text(size = 10, face = "bold")
  )

# Add stats brackets only for pre-filtered significant differences
if (!is.null(sig_method_pairs)) {
  p_cv_all <- p_cv_all + stat_compare_means(comparisons = sig_method_pairs, method = "wilcox.test", label = "p.signif")
}
print(p_cv_all)
ggsave(file.path(output_dir, "cv_normalization_small.pdf"), plot = p_cv_all, width = 3, height = 3)

# Color configurations for unspiked baseline matrices
matrix_colors <- c(
  "BHI media"        = "#7FB3D5", 
  "Pseudomicrobiome" = "#D7BDE2", 
  "H3"               = "#006d2c", 
  "H3_10dil"         = "#bae4b3", 
  "H17"              = "#a50f15", 
  "H17_10dil"        = "#fcae91"  
)

# ------------------------------------------------------------------------------
# 8. TESTING 9 TRANSFORMATION AND SCALING WORKFLOWS
# ------------------------------------------------------------------------------
# (optional) Use unnormalized or normalized data by using the matrices created in line 93-110
full_raw_matrix <- mat_tic
active_samples  <- colnames(full_raw_matrix)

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

# Generate explicit workflow pairs comparing Workflow 1 against all others exclusively
workflow_levels <- levels(skew_summary$Workflow)
wf1_vs_others_pairs <- lapply(workflow_levels[workflow_levels != "1. Raw (None)"], function(wf) {
  c("1. Raw (None)", wf)
})
sig_workflow_pairs <- get_sig_pairs(skew_summary, "Workflow", "Skewness", wf1_vs_others_pairs)

p_skew <- ggplot(skew_summary, aes(x = Workflow, y = Skewness, fill = Workflow)) +
  geom_hline(yintercept = 0, color = "grey", linewidth = 0.3) +
  geom_boxplot(alpha = 0.7, outlier.shape = 16, outlier.size = 0.8, linewidth = 0.2) +
  scale_fill_brewer(palette = "Set3") +
  stat_summary(
    fun.data = function(y) {
      return(data.frame(
        y = max(y, na.rm = TRUE) * 1.25,        
        label = sprintf("%.2f", median(y, na.rm = TRUE)) 
      ))
    },
    geom = "text", vjust = 0, size = 4, fontface = "bold", color = "black") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(x = "Workflow Strategy", y = "Compound Skewness Distribution") +
  theme(legend.position = "none", panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), axis.title = element_text(size = 10, face = "bold"))

# Append statistics layer for significant pairings matching Workflow 1 targets
if (!is.null(sig_workflow_pairs)) {
  p_skew <- p_skew + stat_compare_means(comparisons = sig_workflow_pairs, method = "wilcox.test", label = "p.signif", size = 3)
}
print(p_skew)
ggsave(file.path(output_dir, "skewness_selected_stats.pdf"), plot = p_skew, width = 6, height = 3)

p_dist <- ggplot(eval_data_full, aes(x = Value, fill = Workflow)) +
  geom_density(alpha = 0.7, color = "black", linewidth = 0.2) +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_brewer(palette = "Set3") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(x = "Transformed Abundance Value", y = "Density") +
  theme(legend.position = "none", panel.grid.major = element_blank(), panel.grid.minor = element_blank())

print(p_dist)
ggsave(file.path(output_dir, "distribution.pdf"), plot = p_dist, width = 6, height = 5)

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
    mutate(
      Workflow = wf,
      PC1_Text = paste0("PC1 (", round(var_explained[1], 1), "%)"),
      PC2_Text = paste0("PC2 (", round(var_explained[2], 1), "%)")
    )
  
  pca_master_results <- bind_rows(pca_master_results, wf_pca_combined)
}

panel_labels <- pca_master_results %>%
  group_by(Workflow) %>%
  summarize(
    min_x = min(PC1) + (max(PC1) - min(PC1)) * 0.05,
    min_y = min(PC2) + (max(PC2) - min(PC2)) * 0.05,
    PC1_Text = first(PC1_Text),
    PC2_Text = first(PC2_Text),
    .groups = "drop"
  ) %>%
  mutate(Combined_Label = paste0(PC1_Text, "\n", PC2_Text))

ggplot(pca_master_results, aes(x = PC1, y = PC2)) +
  geom_point(size = 2.5, alpha = 0.85, stroke = 0.1, aes(fill = Biological_Group), shape = 21, color = "black") +
  geom_text(data = panel_labels, aes(x = min_x, y = min_y, label = Combined_Label),
            hjust = 0, vjust = 0, size = 4, fontface = "italic", color = "grey30", lineheight = 0.9) +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_manual(values = matrix_colors) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(title = "PCA Global Screening Across Data Scaling Strategies", x = "PC 1 Scores", y = "PC 2 Scores") +
  theme(
    legend.position = "bottom",
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_blank(), 
    axis.ticks = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# Pre-calculate relative jittered coordinates
set.seed(42) # Keeps the jitter pattern perfectly reproducible

pca_plot <- pca_master_results %>%
  group_by(Workflow) %>%
  mutate(
    # Find the data span for this specific facet
    range_x = max(PC1, na.rm = TRUE) - min(PC1, na.rm = TRUE),
    range_y = max(PC2, na.rm = TRUE) - min(PC2, na.rm = TRUE),
    
    # Inject a random shift that is strictly 3% of that workflow's total range
    PC1_jittered = PC1 + runif(n(), -0.03, 0.03) * range_x,
    PC2_jittered = PC2 + runif(n(), -0.03, 0.03) * range_y
  ) %>%
  ungroup()

p_pca <- ggplot(pca_plot, aes(x = PC1_jittered, y = PC2_jittered)) +
  geom_point(size = 2.5, alpha = 0.85, stroke = 0.1, 
             aes(fill = Biological_Group), shape = 21, color = "black") +
  geom_text(data = panel_labels, aes(x = min_x, y = min_y, label = Combined_Label),
            hjust = 0, vjust = 0, size = 4, fontface = "italic", color = "grey30", lineheight = 0.9) +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_manual(values = matrix_colors) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(title = "PCA Global Screening Across Data Scaling Strategies", x = "PC 1 Scores", y = "PC 2 Scores") +
  theme(legend.position = "bottom", plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text = element_blank(), axis.ticks = element_blank()) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

print(p_pca)
ggsave(file.path(output_dir, "pca_transformation_scaling.pdf"), plot = p_pca,width = 6, height = 6)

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
    nmds_scores <- as.data.frame(scores(nmds_calc, display = "sites")) %>% 
      rownames_to_column("Injection")
    
    meta_subset <- wf_data %>% select(Injection, Biological_Group) %>% distinct()
    
    wf_nmds_combined <- nmds_scores %>%
      left_join(meta_subset, by = "Injection") %>%
      mutate(
        Workflow = wf,
        Stress_Text = paste0("Stress: ", round(nmds_calc$stress, 4))
      )
    
    nmds_master_results <- bind_rows(nmds_master_results, wf_nmds_combined)
  }
}

panel_labels_nmds <- nmds_master_results %>%
  group_by(Workflow) %>%
  summarize(
    min_x = min(NMDS1) + (max(NMDS1) - min(NMDS1)) * 0.05,
    min_y = min(NMDS2) + (max(NMDS2) - min(NMDS2)) * 0.05,
    Stress_Text = first(Stress_Text),
    .groups = "drop"
  )

ggplot(nmds_master_results, aes(x = NMDS1, y = NMDS2)) +
  geom_point(size = 2.5, alpha = 0.85, stroke = 0.1, aes(fill = Biological_Group), shape = 21, color = "black") +
  geom_text(data = panel_labels_nmds, aes(x = min_x, y = min_y, label = Stress_Text),
            hjust = 0, vjust = 0, size = 4, fontface = "italic", color = "grey30") +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_manual(values = matrix_colors) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(title = "NMDS Global Ordination Across Data Scaling Strategies", x = "NMDS Dimension 1", y = "NMDS Dimension 2") +
  theme(
    legend.position = "bottom",
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_blank(), 
    axis.ticks = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# 1. Pre-calculate relative jittered NMDS coordinates based on each Workflow's specific data range
set.seed(42) # Keeps the jitter pattern perfectly reproducible across runs

nmds_plot <- nmds_master_results %>%
  group_by(Workflow) %>%
  mutate(
    # Find the precise data span for this specific NMDS facet
    range_x = max(NMDS1, na.rm = TRUE) - min(NMDS1, na.rm = TRUE),
    range_y = max(NMDS2, na.rm = TRUE) - min(NMDS2, na.rm = TRUE),
    
    # Inject a random shift that is strictly 3% of that workflow's total NMDS coordinate space
    NMDS1_jittered = NMDS1 + runif(n(), -0.03, 0.03) * range_x,
    NMDS2_jittered = NMDS2 + runif(n(), -0.03, 0.03) * range_y
  ) %>%
  ungroup()

# 2. Plot using the new dynamically scaled NMDS jitter coordinates
p_nmds <- ggplot(nmds_plot, aes(x = NMDS1_jittered, y = NMDS2_jittered)) +
  geom_point(size = 2.5, alpha = 0.85, stroke = 0.1, 
             aes(fill = Biological_Group), shape = 21, color = "black") +
  geom_text(data = panel_labels_nmds, aes(x = min_x, y = min_y, label = Stress_Text),
            hjust = 0, vjust = 0, size = 4, fontface = "italic", color = "grey30") +
  facet_wrap(~Workflow, scales = "free", ncol = 3) +
  scale_fill_manual(values = matrix_colors) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  labs(title = "NMDS Global Ordination Across Data Scaling Strategies", 
       x = "NMDS Dimension 1", y = "NMDS Dimension 2") +
  theme(
    legend.position = "bottom",
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_blank(), 
    axis.ticks = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

print(p_nmds)
ggsave(file.path(output_dir, "nmds_transformation_scaling.pdf"), plot = p_nmds, width = 6, height = 6)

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
    mutate(
      Matrix_Type = case_when(
        grepl("Pseudomicrobiome", Biological_Group, ignore.case = TRUE) ~ "Pseudomicrobiome",
        grepl("BHI media", Biological_Group, ignore.case = TRUE)        ~ "BHI media",
        grepl("H17", Biological_Group, ignore.case = TRUE)              ~ "H17",
        grepl("H3", Biological_Group, ignore.case = TRUE)               ~ "H3",
        TRUE ~ NA_character_ 
      )
    )
  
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
  
  wf_results <- data.frame(
    Workflow            = wf,
    Matrix_Group_R2     = r2_matrix,
    Matrix_Group_p_val  = p_matrix
  )
  
  permanova_summary <- bind_rows(permanova_summary, wf_results)
}

print("PERMANOVA Screening Summary across workflows:")
print(permanova_summary)
write_csv(permanova_summary, file.path(output_dir, "permanova_summary.csv"))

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
    mutate(
      Matrix_Type = case_when(
        grepl("Pseudomicrobiome", Biological_Group, ignore.case = TRUE) ~ "Pseudomicrobiome",
        grepl("BHI media", Biological_Group, ignore.case = TRUE)        ~ "BHI media",
        grepl("H17", Biological_Group, ignore.case = TRUE)              ~ "H17",
        grepl("H3", Biological_Group, ignore.case = TRUE)               ~ "H3",
        TRUE ~ NA_character_
      )
    )
  
  valid_matrix_indices <- !is.na(meta_subset$Matrix_Type)
  
  if (sum(valid_matrix_indices) > 0) {
    wide_mat_sub <- wide_mat_clean[valid_matrix_indices, ]
    meta_sub     <- meta_subset[valid_matrix_indices, ]
    
    wf_pairwise <- tryCatch({
      pairwise.adonis(
        x             = wide_mat_sub, 
        factors       = meta_sub$Matrix_Type, 
        sim.method    = "euclidean", 
        p.adjust.m    = "BH",        
        perm          = 999
      )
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
write_csv(pairwise_permanova_results, file.path(output_dir, "pairwise_permanova_matrix_groups.csv"))

