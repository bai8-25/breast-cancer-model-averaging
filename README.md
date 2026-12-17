================================================================================
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25330945.svg)](https://doi.org/10.5281/zenodo.25330945)
Project: Model Averaging for Multi-Omics Breast Cancer Subtype Classification
Language: R
================================================================================

1. Overview
This repository contains the complete R source code for the research project
"Model Averaging for Multi-Omics Breast Cancer Subtype Classification".
The pipeline covers data preprocessing, multi-omics feature integration,
SVM-based model averaging strategies, external validation, statistical correlation
analysis (partial and stratified correlations), and downstream biological
interpretation and visualization.

2. Repository Structure & File Descriptions
The scripts are organized by their functional modules:

[Main Modeling & Validation]
- `svm_main_50cv_extValidation_bioanalysis.R`
  The core analysis script. It performs 50 repeated 5-fold cross-validations
  evaluating 7 different strategies (AIC, BIC, CV Model Averaging, Equal Weight,
  SAIC, SBIC, standard SVM) across 8 feature groups. It also includes external
  validation, SHAP (using fastshap/kernelshap), permutation importance, and
  biological pathway analysis.

- `svm_final_model_ext_validation.R`
  A streamlined version focused on training the final full multi-omics model
  using CV Model Averaging on the entire training set and directly validating
  it on the external independent cohort.

- `svm8_models_feature_importance_heatmap.R`
  Focuses on training the 8 specific feature combinations (Clinical, CNA, SNV,
  RNA, etc.) and extracting/visualizing feature importance (weights) for each
  modality across the 8 models using heatmaps.

[External Validation & Statistical Analysis]
- `svm_ext_validation_confusion_matrix.R`
  Runs the final multi-omics CV Model Averaging model on the external dataset
  (e.g., TCGA) and generates the external validation metrics. It specifically
  includes code to plot and save a formatted external validation Confusion
  Matrix (Counts) using ggplot2.

- `partial_correlation.R`
  Calculates the Partial Spearman correlation between specific CNA and RNA
  features, adjusting for clinical covariates (PAM50, age, ER/PR/HER2 status,
  LN, MENOPAUSE). It also runs PAM50-stratified Spearman correlations and
  exports the results into an Excel file (S16, S17, and Table 7).

- `correlation_heatmap.R`
  Calculates and visualizes correlation matrices among selected omics features.
  It provides multiple rendering options using `pheatmap` (with/without text
  numbers, clustering on/off) and `corrplot`.

[Data Visualization]
- `multiomics_feature_distribution.R`
  Generates boxplots comparing the exposure/distribution of CNA, SNV, and RNA
  features between the TCGA and METABRIC datasets.

3. Data Preparation
Due to privacy and size constraints, the raw datasets are NOT included in this
repository. The scripts expect data frames to be pre-loaded in the R environment.
Required datasets typically include:
- Training cohort (e.g., METABRIC dataset)
- External validation cohort (e.g., TCGA dataset)

Expected data structure:
- Column 1: Sample_ID
- Column 2: Label (PAM50 subtype)
- Columns 3 onwards: Features ordered by modality (e.g., CNA 21 cols,
  Clinical 6 cols, RNA 50 cols, SNV 30 cols).

Note: Please refer to the specific "Feature column index" sections in the
scripts if your column order differs. For the partial correlation script,
ensure your Excel files contain the required columns as defined in the script.

4. Dependencies
- R version: 4.0 or higher recommended.
- Required packages:
  install.packages(c(
    "caret", "e1071", "quadprog", "pROC", "PRROC",
    "ggplot2", "reshape2", "dplyr", "tidyr", "readxl", "writexl",
    "pheatmap", "corrplot", "kernlab", "fastshap", "kernelshap",
    "iml", "igraph", "ggraph", "openxlsx"
  ))

5. How to Run
1. Open R or RStudio.
2. Load your training and external validation data:
   data  <- readRDS("path/to/your/training_data.rds")
   data2 <- readRDS("path/to/your/external_data.rds")
3. Source the script you want to run, e.g.:
   source("svm_final_model_ext_validation.R")
   source("svm_ext_validation_confusion_matrix.R")
4. Results (CSV/Excel) and figures (PNG/PDF) will be written to the current
   working directory.

6. Outputs
- Performance summaries: SVM_model_averaging_summary*.csv,
  external_validation_metrics.csv
- Feature importance: shap_top30_features.csv,
  permutation_importance_top30.csv, heatmaps
- Statistical tables: CNA_RNA_Correlation_Results.xlsx
  (partial and PAM50-stratified correlations)
- Visualizations: metric boxplots, correlation heatmaps, and the external
  validation confusion matrix plot

7. Contact
Author: Zhaoyang Kunying
Email: 3120261539@bit.edu.cn
