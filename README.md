# Data Conditioning Workflows for LC-MS/MS
R based script for data conditioning workflows designed to optimize normalization, transformation, and scaling of LC-MS/MS data from diverse biological samples with complex chemical matrices. This data conditioning script takes LC-MS/MS pre-processed peak table and metadata as input and provides visualizations of many workflow options for data conditioning.

# Overview
This R program utilizes multiple normalization, transformation, and scaling workflows to condition LC-MS/MS data for appropriate skewness, ideal variation between samples, and optimal discriminant analyses of biological groups with appropriate statistical parameters. While analyzing and visualizing raw LC-MS/MS data can be important for global analyses, maintaining biological differences, and interpreting results without modifying data, raw LC-MS/MS is often skewed and filled with zeroes and very large abundance differences between features which may perturb statistical analyses and biological interpretations. Therefore, scientists utilize data conditioning methods to clean up LC-MS/MS data for appropriate downstream analyses.

While there are many options for data conditioning workflows, there are no standard data conditioning methods for untargeted metabolomics studies. The lack of results-based recommendations for how to condition LC-MS/MS data reflects the diverse applications of metabolomics, many instrument types, and lack of comprehensive comparisons of data conditioning workflows. Our program here serves as a platform for scientists to analyze their LC-MS/MS data with many types of data conditioning methods while providing visual and statistical outputs that guide scientists to choose the correct, project-tailored data conditioning for their metabolomics studies.


# Get started
Download full R data conditioning script [here](https://github.com/BalunasLab/mpact/archive/refs/heads/main.zip).
These scripts also make uses of the R package [mpactr](https://github.com/mums2/mpactr/blob/main/README.md) to initially filter metabolomics features prior to data conditioning.

There are two (2) scripts made available:
- data_conditioning_no_spikein.R - can be used to evaluate data conditioning metrics based on all metabolomic features.
- data_conditioning_with_spikein.R - can be used to evaluate data conditioning metrics based on all metabolomic features or just the standards.

As input, the script requires two input files:
- peak table - a csv file containing LC-MS/MS features and abundances across sample injections, formatted for mpactr.
- metadata file - a csv file containing the same sample injections names from the feature table with categories for sample codes and biological groups, formatted for mpactr.

Example data (human-related extracts and squid-related extracts datasets) can be found in ~/data

After filtering features using your chosen parameters with the mpactr package, internal standards names (if using internal standards) are defined in an internal_standards_list.

# Comparing normalization methods
- Method 1: Raw (no normalization) - data is not normalized and is left as completely raw data.
- Method 1: Total Ion Count (TIC) Normalization - data is normalized by dividing the intensity of every feature in a sample by the sum of the total ion count for that sample.
- Method 2: Median Normalization - data is normalized by scaling the values within every sample so that the median intensity of each sample matches the global average median across all of the samples.
- Method 3: Probabilistic Quotient Normalization (PQN) - data is normalized by estimating a sample-specific dilution factor based on the median of quotients from a reference sample, and then each sample is scaled accordingly.
- Method 4: Internal Standard PQN (IS-PQN) - data is normalized by estimating a sample-specific dilution factor based on the median of quotients between a reference sample and a sample of internal standards, and then each sample is scaled accordingly.

# Comparing transformation and scaling workflows
- Workflow 1: Raw (no transformation or scaling) - data is not transformed or scaled and is left as normalized or completely raw data.
- Workflow 2: Log2 Transformation - data is transformed by applying a log2 function to each data point of feature intensity.
- Workflow 3: Cube Root Transformation - data is transformed by applying a cube root function to each data point of feature intensity.
- Workflow 4: Auto-Scaling (Z-score) - data is scaled by shifting the mean to become zero and the standard deviation to become one.
- Workflow 5: Pareto Scaling - data is scaled by mean-centering across all samples of a feature and then dividing by the square root of the standard deviation for each feature.
- Workflow 6: Log2 Transformation + Auto-Scaling
- Workflow 7: Log2 Transformation + Pareto Scaling
- Workflow 8: Cube Root Transformation + Auto-Scaling
- Workflow 9: Cube Root Transformation + Pareto Scaling
  
# Getting help
