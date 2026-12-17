install.packages(c("readxl", "dplyr", "writexl"))library(readxl)
library(dplyr)
library(writexl)

# ============================================================
# 1. Read data
# ============================================================

# 修改为你自己的文件路径
metabric_file <- "xiangguanxing2.xlsx"
tcga_file     <- "xiangguanxing3.xlsx"

metabric <- read_excel(metabric_file)
tcga     <- read_excel(tcga_file)

# ============================================================
# 2. Define variables
# ============================================================

# CNA features
cna_features <- c("CN1", "CN17")

# RNA features
rna_features <- c("E2F_TARGETS", "MYC_TARGETS_V1")

# Covariates
covariates <- c(
  "PAM50",
  "age_continuous",
  "ER.Status",
  "PR.status",
  "HER2.status",
  "LN",
  "MENOPAUSE"
)

# Check required columns
required_vars <- c(
  cna_features,
  rna_features,
  covariates
)

check_columns <- function(data, dataset_name) {
  missing_vars <- setdiff(required_vars, names(data))
  
  if (length(missing_vars) > 0) {
    stop(
      paste0(
        dataset_name,
        " is missing columns: ",
        paste(missing_vars, collapse = ", ")
      )
    )
  }
}

check_columns(metabric, "METABRIC")
check_columns(tcga, "TCGA")

# ============================================================
# 3. Partial Spearman correlation function
# ============================================================

partial_spearman <- function(data, x, y) {
  
  vars <- c(x, y, covariates)
  
  # Complete-case analysis
  dat <- data[, vars, drop = FALSE]
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  # Ensure categorical variables are factors
  factor_vars <- c(
    "PAM50",
    "ER.Status",
    "PR.status",
    "HER2.status",
    "LN",
    "MENOPAUSE"
  )
  
  for (v in factor_vars) {
    dat[[v]] <- as.factor(dat[[v]])
  }
  
  # Age should be numeric
  dat$age_continuous <- as.numeric(dat$age_continuous)
  
  # Rank-transform the two variables of interest
  rank_x <- rank(dat[[x]], ties.method = "average")
  rank_y <- rank(dat[[y]], ties.method = "average")
  
  # Construct covariate design matrix
  cov_formula <- ~ PAM50 +
    age_continuous +
    ER.Status +
    PR.status +
    HER2.status +
    LN +
    MENOPAUSE
  
  X <- model.matrix(cov_formula, data = dat)
  
  # Regress rank-transformed variables on covariates
  fit_x <- lm.fit(x = X, y = rank_x)
  fit_y <- lm.fit(x = X, y = rank_y)
  
  residual_x <- fit_x$residuals
  residual_y <- fit_y$residuals
  
  # Partial Spearman correlation
  r_partial <- cor(
    residual_x,
    residual_y,
    method = "pearson"
  )
  
  # Degrees of freedom for partial correlation test
  n <- nrow(dat)
  q <- qr(X)$rank - 1
  df <- n - q - 2
  
  if (df <= 0) {
    stop("Insufficient degrees of freedom.")
  }
  
  # Two-sided t-test
  t_stat <- r_partial * sqrt(
    df / (1 - r_partial^2)
  )
  
  p_value <- 2 * pt(
    -abs(t_stat),
    df = df
  )
  
  data.frame(
    CNA = x,
    RNA = y,
    n = n,
    r_partial = r_partial,
    df = df,
    t = t_stat,
    p = p_value
  )
}
# ============================================================
# 4. Partial Spearman analysis
# ============================================================

run_partial_analysis <- function(data, cohort_name) {
  
  results <- list()
  
  for (x in cna_features) {
    for (y in rna_features) {
      
      results[[paste(x, y, sep = "_")]] <-
        partial_spearman(data, x, y)
    }
  }
  
  result <- bind_rows(results)
  
  result$Cohort <- cohort_name
  
  result <- result %>%
    select(
      Cohort, CNA, RNA, n,
      r_partial, df, t, p
    )
  
  return(result)
}

# METABRIC
partial_metabric <- run_partial_analysis(
  metabric,
  "METABRIC"
)

# TCGA
partial_tcga <- run_partial_analysis(
  tcga,
  "TCGA"
)

# Combine results
partial_results <- bind_rows(
  partial_metabric,
  partial_tcga
)

# Display results
print(partial_results, digits = 6)

# ============================================================
# 5. PAM50-stratified Spearman correlation
# ============================================================

stratified_spearman <- function(data, subtype, x, y) {
  
  # Select one subtype
  dat <- data %>%
    filter(PAM50 == subtype) %>%
    select(all_of(c(x, y))) %>%
    filter(complete.cases(.))
  
  n <- nrow(dat)
  
  if (n < 3) {
    return(data.frame(
      Subtype = subtype,
      CNA = x,
      RNA = y,
      n = n,
      r = NA_real_,
      p = NA_real_
    ))
  }
  
  # Spearman correlation
  test <- cor.test(
    dat[[x]],
    dat[[y]],
    method = "spearman",
    exact = FALSE
  )
  
  data.frame(
    Subtype = subtype,
    CNA = x,
    RNA = y,
    n = n,
    r = unname(test$estimate),
    p = test$p.value
  )
}

# PAM50 subtype order
pam50_levels <- c(
  "Basal-like",
  "HER2-enriched",
  "Luminal A",
  "Luminal B",
  "Normal-like"
)

# ============================================================
# 6. Run all subtype-stratified analyses
# ============================================================

stratified_results <- list()

for (subtype in pam50_levels) {
  
  for (x in cna_features) {
    
    for (y in rna_features) {
      
      key <- paste(
        subtype, x, y,
        sep = "_"
      )
      
      stratified_results[[key]] <-
        stratified_spearman(
          metabric,
          subtype,
          x,
          y
        )
    }
  }
}

stratified_results <- bind_rows(
  stratified_results
)

print(stratified_results, digits = 6)

# ============================================================
# 7. S.16 table
# ============================================================

S16 <- partial_metabric %>%
  select(
    CNA,
    RNA,
    r_partial,
    p
  )

print(S16, digits = 6)

# ============================================================
# 8. S.17 table
# ============================================================

S17 <- partial_tcga %>%
  select(
    CNA,
    RNA,
    r_partial,
    p
  )

print(S17, digits = 6)

# ============================================================
# 9. Table 7
# ============================================================

Table7 <- stratified_results %>%
  mutate(
    Subtype = factor(
      Subtype,
      levels = pam50_levels
    )
  ) %>%
  arrange(Subtype, CNA, RNA) %>%
  select(
    Subtype,
    CNA,
    RNA,
    n,
    r,
    p
  )

print(Table7, digits = 6)

# ============================================================
# 10. Export all results
# ============================================================

write_xlsx(
  list(
    Partial_METABRIC = partial_metabric,
    Partial_TCGA = partial_tcga,
    Table7_PAM50 = Table7,
    All_Partial = partial_results,
    All_Stratified = stratified_results
  ),
  path = "CNA_RNA_Correlation_Results.xlsx"
)

cat(
  "All correlation results have been saved to ",
  "CNA_RNA_Correlation_Results.xlsx\n"
)