# 加载必要包
library(caret)
library(ggplot2)
library(reshape2)
library(pROC)
library(e1071)
library(quadprog)
library(dplyr)
library(tidyr)
library(PRROC)
library(readxl)

# ========================== 1. 数据预处理 ==========================
set.seed(2026)
#data <- read_excel("C:/Users/1120222673/Downloads/metabric_data_filtered_107_unscaled_5.xlsx")# 示例数据（请根据实际数据修改）
data<-metabric_final_data_unscaled_10
# 加载必要包
library(caret)
library(ggplot2)
library(reshape2)
library(pROC)
library(e1071)
library(quadprog)
library(dplyr)
library(tidyr)
library(PRROC)
library(readxl)

# ========================== 1. 数据预处理 ==========================
set.seed(2026)
#data <- metabric_data_filtered_107_unscaled_5  # 请根据实际数据调整
#data <- read_excel("C:/Users/1120222673/Downloads/metabric_data_filtered_107_unscaled_5_xin.xlsx")# 示例数据（请根据实际数据修改）

sample_id <- data$Sample_ID
y <- data$iC10
x <- data[, 3:ncol(data)]

y <- as.factor(y)
class_names <- levels(y)
K <- length(class_names)
y_num <- as.numeric(y) - 1

x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
if (any(is.na(x_numeric))) {
  warning("存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 2. 定义各模态特征列（原始，无筛选） ==========================
all_features <- colnames(data)[3:ncol(data)]

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]
print(snv_cols)
# ========================== 3. 定义特征组（模态组合） ==========================
# 交换 Clinical+CNV 和 Clinical+SNV 的位置：现在 SNV 在前，CNV 在后
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),   # 原为 CNV，现为 SNV
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),   # 原为 SNV，现为 CNV
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

# 生成每个特征组的所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

for (i in seq_along(feature_groups)) {
  feature_groups[[i]]$subsets <- get_all_nonempty_subsets(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- length(feature_groups[[i]]$subsets)
}

# 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# ========================== 4. 辅助函数定义 ==========================
# SVM预测函数（返回预测类别和概率）
svm_pred <- function(traindata, testdata, formula, kernel = "linear", cost = 1) {
  model <- svm(formula, data = traindata, 
               kernel = kernel, cost = cost, 
               probability = TRUE, scale = FALSE)
  pred <- predict(model, testdata)
  probabilities <- attr(predict(model, testdata, probability = TRUE), "probabilities")
  return(list(model = model, pred = pred, probabilities = probabilities))
}

# 加权预测函数
weighted_pred <- function(weights, hatp_ijs, true_labels) {
  n_test <- dim(hatp_ijs)[1]
  J <- dim(hatp_ijs)[2]
  S <- dim(hatp_ijs)[3]
  c <- levels(true_labels)
  weighted_probs_test <- matrix(0, n_test, J)
  for(s in 1:S) {
    weighted_probs_test <- weighted_probs_test + weights[s] * hatp_ijs[, , s]
  }
  colnames(weighted_probs_test) <- c
  row_sums <- rowSums(weighted_probs_test)
  weighted_probs_test <- weighted_probs_test / row_sums
  pred_class <- c[apply(weighted_probs_test, 1, which.max)]
  pred_class <- factor(pred_class, levels = c)
  return(list(predictions = pred_class, probabilities = weighted_probs_test))
}

# 基于交叉验证概率计算AIC/BIC
calc_ABIC_cv <- function(cv_probs, y_train, svm_model) {
  n1 <- length(y_train)
  idx <- cbind(1:n1, as.numeric(y_train))
  logL <- sum(log(cv_probs[idx] + 1e-15))
  k <- ncol(svm_model$SV)   # 特征数
  AIC <- 2 * k - 2 * logL
  BIC <- log(n1) * k - 2 * logL
  return(list(AIC = AIC, BIC = BIC))
}

# 增强版评估函数：计算21个指标
calc_metrics <- function(predictions, probabilities, true_labels) {
  n_test <- length(true_labels)
  K <- ncol(probabilities)
  pred_class <- as.numeric(predictions) - 1
  true_y <- as.numeric(true_labels) - 1
  
  acc <- mean(pred_class == true_y)
  
  cm <- table(predictions, true_labels)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  y_onehot <- model.matrix(~ true_labels - 1)
  colnames(y_onehot) <- NULL
  
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], probabilities[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(probabilities)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  class_weights <- table(true_labels) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(levels(true_labels))])
  
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = probabilities[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(levels(true_labels))])
  
  precision_per_class <- recall_per_class <- specificity_per_class <- f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    precision <- ifelse(tp+fp > 0, tp/(tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp/(tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn/(tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2*precision*recall/(precision+recall), 0)
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  class_weights_vec <- as.vector(class_weights[as.character(levels(true_labels))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator/denominator, 0)
  
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  logloss <- -mean(y_onehot * log(probabilities + 1e-15))
  mse <- mean((y_onehot - probabilities)^2)
  brier_score <- mse
  
  metrics <- c(
    accuracy = acc, kappa = kappa, roc_auc = weighted_roc_auc, pr_auc = weighted_pr_auc,
    logloss = logloss, mse = mse, roc_auc_macro = macro_roc_auc, roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc, pr_auc_micro = micro_pr_auc, macro_precision = macro_precision,
    macro_recall = macro_recall, macro_f1 = macro_f1, macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean, weighted_precision = weighted_precision,
    weighted_recall = weighted_recall, weighted_f1 = weighted_f1, mcc = mcc,
    hamming_loss = hamming_loss, brier_score = brier_score
  )
  return(list(metrics = metrics, cm = cm))
}

# ========================== 5. 外层循环参数 ==========================
R <- 5                    # 重复次数（可改为100）
method_names <- c("AIC选择", "BIC选择", "CV模型平均", "等权重平均", "SAIC", "SBIC", "普通SVM")
n_methods <- length(method_names)

metric_names <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                  "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                  "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                  "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                  "mcc", "hamming_loss", "brier_score")

# 存储结果
results_metrics <- list()
train_metrics <- list()
diff_metrics <- list()
weights_cv <- list()
weights_saic <- list()
weights_sbic <- list()

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  results_metrics[[group_name]] <- list()
  train_metrics[[group_name]] <- list()
  diff_metrics[[group_name]] <- list()
  for (m in method_names) {
    results_metrics[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
    colnames(results_metrics[[group_name]][[m]]) <- metric_names
    train_metrics[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
    colnames(train_metrics[[group_name]][[m]]) <- metric_names
    diff_metrics[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
    colnames(diff_metrics[[group_name]][[m]]) <- metric_names
  }
  weights_cv[[group_name]] <- matrix(0, nrow = R, ncol = n_models)
  weights_saic[[group_name]] <- matrix(0, nrow = R, ncol = n_models)
  weights_sbic[[group_name]] <- matrix(0, nrow = R, ncol = n_models)
}

# 进度条
pb <- txtProgressBar(min = 0, max = R, style = 3)

# ========================== 6. 外层循环 ==========================
for (r in 1:R) {
  set.seed(r * 12345)
  train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
  y_train <- y[train_idx]
  y_test  <- y[-train_idx]
  
  # 标准化：基于当前训练集标准化所有特征
  X_train_raw <- x_numeric[train_idx, , drop = FALSE]
  X_test_raw  <- x_numeric[-train_idx, , drop = FALSE]
  
  train_mean <- apply(X_train_raw, 2, mean, na.rm = TRUE)
  train_sd   <- apply(X_train_raw, 2, sd, na.rm = TRUE)
  train_sd[train_sd == 0] <- 1
  X_train_scaled <- scale(X_train_raw, center = train_mean, scale = train_sd)
  X_test_scaled  <- scale(X_test_raw,  center = train_mean, scale = train_sd)
  
  X_train_scaled <- as.data.frame(X_train_scaled)
  X_test_scaled  <- as.data.frame(X_test_scaled)
  colnames(X_train_scaled) <- colnames(x_numeric)
  colnames(X_test_scaled)  <- colnames(x_numeric)
  
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    subsets <- group$subsets
    n_models <- length(subsets)
    
    test_probs <- vector("list", n_models)
    train_probs <- vector("list", n_models)
    svm_models <- vector("list", n_models)
    cv_probs <- vector("list", n_models)
    
    for (s in 1:n_models) {
      feature_names <- get_features_by_modalities(subsets[[s]])
      if (length(feature_names) == 0) next
      
      X_train <- X_train_scaled[, feature_names, drop = FALSE]
      X_test  <- X_test_scaled[, feature_names, drop = FALSE]
      
      train_df <- data.frame(X_train, label = y_train)
      test_df  <- data.frame(X_test, label = y_test)
      
      svm_fit <- svm_pred(train_df, test_df, label ~ ., kernel = "linear", cost = 1)
      test_probs[[s]] <- svm_fit$probabilities[, levels(y_test), drop = FALSE]
      train_probs[[s]] <- attr(predict(svm_fit$model, train_df, probability = TRUE), "probabilities")
      train_probs[[s]] <- train_probs[[s]][, levels(y_train), drop = FALSE]
      svm_models[[s]] <- svm_fit$model
      
      n_train <- nrow(X_train)
      K_fold <- 5
      folds <- createFolds(y_train, k = K_fold, list = TRUE, returnTrain = FALSE)
      oof_prob <- matrix(0, nrow = n_train, ncol = K)
      for (fold in 1:K_fold) {
        val_idx <- folds[[fold]]
        train_idx_fold <- setdiff(1:n_train, val_idx)
        X_tr <- X_train[train_idx_fold, , drop = FALSE]
        y_tr <- y_train[train_idx_fold]
        X_val <- X_train[val_idx, , drop = FALSE]
        train_df_fold <- data.frame(X_tr, label = y_tr)
        test_df_fold <- data.frame(X_val, label = y_train[val_idx])
        svm_fold <- svm_pred(train_df_fold, test_df_fold, label ~ ., kernel = "linear", cost = 1)
        oof_prob[val_idx, ] <- svm_fold$probabilities[, levels(y_train), drop = FALSE]
      }
      cv_probs[[s]] <- oof_prob
    }
    
    valid_idx <- which(!sapply(test_probs, is.null))
    if (length(valid_idx) == 0) {
      warning(paste("特征组", group_name, "第", r, "次无有效模型"))
      next
    }
    
    test_probs_valid <- test_probs[valid_idx]
    train_probs_valid <- train_probs[valid_idx]
    svm_models_valid <- svm_models[valid_idx]
    cv_probs_valid <- cv_probs[valid_idx]
    n_valid <- length(valid_idx)
    
    n_test <- nrow(test_df)
    hatp_ijs_test <- array(0, dim = c(n_test, K, n_valid))
    for (s in 1:n_valid) hatp_ijs_test[, , s] <- test_probs_valid[[s]]
    
    n_train <- nrow(X_train)
    hatp_ijs_cv <- array(0, dim = c(n_train, K, n_valid))
    for (s in 1:n_valid) hatp_ijs_cv[, , s] <- cv_probs_valid[[s]]
    
    Y_ind <- model.matrix(~ y_train - 1)
    colnames(Y_ind) <- levels(y_train)
    
    aic_vals <- numeric(n_valid)
    bic_vals <- numeric(n_valid)
    for (s in 1:n_valid) {
      abic <- calc_ABIC_cv(cv_probs_valid[[s]], y_train, svm_models_valid[[s]])
      aic_vals[s] <- abic$AIC
      bic_vals[s] <- abic$BIC
    }
    
    get_test_metrics <- function(weights, probs_array, y_true) {
      pred_res <- weighted_pred(weights, probs_array, y_true)
      return(calc_metrics(pred_res$predictions, pred_res$probabilities, y_true))
    }
    
    # AIC选择
    best_aic <- which.min(aic_vals)
    aic_test_class <- factor(levels(y_test)[apply(test_probs_valid[[best_aic]], 1, which.max)], levels = levels(y_test))
    aic_eval_test <- calc_metrics(aic_test_class, test_probs_valid[[best_aic]], y_test)
    aic_train_class <- factor(levels(y_train)[apply(train_probs_valid[[best_aic]], 1, which.max)], levels = levels(y_train))
    aic_eval_train <- calc_metrics(aic_train_class, train_probs_valid[[best_aic]], y_train)
    results_metrics[[group_name]][["AIC选择"]][r, ] <- aic_eval_test$metrics
    train_metrics[[group_name]][["AIC选择"]][r, ] <- aic_eval_train$metrics
    diff_metrics[[group_name]][["AIC选择"]][r, ] <- aic_eval_train$metrics - aic_eval_test$metrics
    
    # BIC选择
    best_bic <- which.min(bic_vals)
    bic_test_class <- factor(levels(y_test)[apply(test_probs_valid[[best_bic]], 1, which.max)], levels = levels(y_test))
    bic_eval_test <- calc_metrics(bic_test_class, test_probs_valid[[best_bic]], y_test)
    bic_train_class <- factor(levels(y_train)[apply(train_probs_valid[[best_bic]], 1, which.max)], levels = levels(y_train))
    bic_eval_train <- calc_metrics(bic_train_class, train_probs_valid[[best_bic]], y_train)
    results_metrics[[group_name]][["BIC选择"]][r, ] <- bic_eval_test$metrics
    train_metrics[[group_name]][["BIC选择"]][r, ] <- bic_eval_train$metrics
    diff_metrics[[group_name]][["BIC选择"]][r, ] <- bic_eval_train$metrics - bic_eval_test$metrics
    
    # CV模型平均
    Q <- matrix(0, n_valid, n_valid)
    b <- numeric(n_valid)
    for (s1 in 1:n_valid) {
      for (s2 in 1:n_valid) Q[s1, s2] <- sum(hatp_ijs_cv[, , s1] * hatp_ijs_cv[, , s2])
      b[s1] <- sum(Y_ind * hatp_ijs_cv[, , s1])
    }
    Q <- Q + diag(1e-8, n_valid)
    Amat <- cbind(rep(1, n_valid), diag(n_valid))
    bvec <- c(1, rep(0, n_valid))
    meq <- 1
    solution <- solve.QP(2 * Q, 2 * b, Amat, bvec, meq)
    cv_weights <- solution$solution
    cv_weights <- pmax(cv_weights, 0)
    cv_weights <- cv_weights / sum(cv_weights)
    
    cv_test_res <- get_test_metrics(cv_weights, hatp_ijs_test, y_test)
    cv_train_res <- get_test_metrics(cv_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["CV模型平均"]][r, ] <- cv_test_res$metrics
    train_metrics[[group_name]][["CV模型平均"]][r, ] <- cv_train_res$metrics
    diff_metrics[[group_name]][["CV模型平均"]][r, ] <- cv_train_res$metrics - cv_test_res$metrics
    
    full_weights_cv <- rep(0, n_models)
    full_weights_cv[valid_idx] <- cv_weights
    weights_cv[[group_name]][r, ] <- full_weights_cv
    
    # 等权重平均
    equal_weights <- rep(1/n_valid, n_valid)
    equal_test_res <- get_test_metrics(equal_weights, hatp_ijs_test, y_test)
    equal_train_res <- get_test_metrics(equal_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["等权重平均"]][r, ] <- equal_test_res$metrics
    train_metrics[[group_name]][["等权重平均"]][r, ] <- equal_train_res$metrics
    diff_metrics[[group_name]][["等权重平均"]][r, ] <- equal_train_res$metrics - equal_test_res$metrics
    
    # SAIC
    aic_min <- min(aic_vals)
    saic_weights <- exp(-0.5 * (aic_vals - aic_min))
    saic_weights <- saic_weights / sum(saic_weights)
    saic_test_res <- get_test_metrics(saic_weights, hatp_ijs_test, y_test)
    saic_train_res <- get_test_metrics(saic_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["SAIC"]][r, ] <- saic_test_res$metrics
    train_metrics[[group_name]][["SAIC"]][r, ] <- saic_train_res$metrics
    diff_metrics[[group_name]][["SAIC"]][r, ] <- saic_train_res$metrics - saic_test_res$metrics
    
    full_weights_saic <- rep(0, n_models)
    full_weights_saic[valid_idx] <- saic_weights
    weights_saic[[group_name]][r, ] <- full_weights_saic
    
    # SBIC
    bic_min <- min(bic_vals)
    sbic_weights <- exp(-0.5 * (bic_vals - bic_min))
    sbic_weights <- sbic_weights / sum(sbic_weights)
    sbic_test_res <- get_test_metrics(sbic_weights, hatp_ijs_test, y_test)
    sbic_train_res <- get_test_metrics(sbic_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["SBIC"]][r, ] <- sbic_test_res$metrics
    train_metrics[[group_name]][["SBIC"]][r, ] <- sbic_train_res$metrics
    diff_metrics[[group_name]][["SBIC"]][r, ] <- sbic_train_res$metrics - sbic_test_res$metrics
    
    full_weights_sbic <- rep(0, n_models)
    full_weights_sbic[valid_idx] <- sbic_weights
    weights_sbic[[group_name]][r, ] <- full_weights_sbic
    
    # 普通SVM：使用当前特征组的全部模态（全集）
    full_feature_names <- get_features_by_modalities(group$modalities)
    if (length(full_feature_names) > 0) {
      X_train_full <- X_train_scaled[, full_feature_names, drop = FALSE]
      X_test_full  <- X_test_scaled[, full_feature_names, drop = FALSE]
      
      train_df_full <- data.frame(X_train_full, label = y_train)
      test_df_full  <- data.frame(X_test_full, label = y_test)
      
      svm_full <- svm_pred(train_df_full, test_df_full, label ~ ., kernel = "linear", cost = 1)
      full_test_probs <- svm_full$probabilities[, levels(y_test), drop = FALSE]
      full_train_probs <- attr(predict(svm_full$model, train_df_full, probability = TRUE), "probabilities")
      full_train_probs <- full_train_probs[, levels(y_train), drop = FALSE]
      
      full_test_class <- factor(levels(y_test)[apply(full_test_probs, 1, which.max)], levels = levels(y_test))
      full_eval_test <- calc_metrics(full_test_class, full_test_probs, y_test)
      full_train_class <- factor(levels(y_train)[apply(full_train_probs, 1, which.max)], levels = levels(y_train))
      full_eval_train <- calc_metrics(full_train_class, full_train_probs, y_train)
      
      results_metrics[[group_name]][["普通SVM"]][r, ] <- full_eval_test$metrics
      train_metrics[[group_name]][["普通SVM"]][r, ] <- full_eval_train$metrics
      diff_metrics[[group_name]][["普通SVM"]][r, ] <- full_eval_train$metrics - full_eval_test$metrics
    } else {
      warning(paste("特征组", group_name, "无有效模态特征，跳过普通SVM"))
    }
  }
  setTxtProgressBar(pb, r)
}
close(pb)

# ========================== 7. 结果汇总（测试集） ==========================
summary_table <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results_metrics[[group_name]][[m]]
    row <- data.frame(Group = group_name, Method = m)
    for (met in metric_names) {
      if (all(is.na(df[[met]]))) row[[met]] <- "NA"
      else row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                                round(sd(df[[met]], na.rm = TRUE), 4))
    }
    summary_table <- rbind(summary_table, row)
  }
}
write.csv(summary_table, "SVM_model_averaging_summary4.10.csv", row.names = FALSE)

# ========================== 8. 性能指标箱线图（新样式：每个指标一张大图，内分方法子图） ==========================
# 收集所有测试集结果
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results_metrics[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}

# 定义特征组顺序（与交换后的 feature_groups 顺序一致）
group_order <- sapply(feature_groups, function(g) g$name)
plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)

# 将数据转为长格式
plot_long <- plot_data %>%
  pivot_longer(cols = all_of(metric_names), names_to = "Metric", values_to = "Value")

# 自定义指标显示名称（与用户提供的对应）
metric_labels <- c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                   "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                   "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                   "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                   "MCC", "Hamming", "Brier")
names(metric_labels) <- metric_names

# 对每个指标，生成一张图，使用 facet_wrap(~ Method) 分面
for (met in metric_names) {
  sub <- plot_long[plot_long$Metric == met, ]
  p <- ggplot(sub, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(show.legend = FALSE) +
    scale_fill_grey(start = 0.4, end = 0.9) +          # 黑白填充
    facet_wrap(~ Method, nrow = 2, scales = "free_y") +   # 按方法分面，自由 y 轴
    labs(title = paste("Performance Metric:", metric_labels[met]),
         x = "Feature Group", y = metric_labels[met]) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(face = "bold"))
  print(p)
  ggsave(paste0("metric_", met, "_facet.png"), p, width = 14, height = 8)
}

# ========================== 9. CV 模型平均指标折线图（带置信区间） ==========================
cv_summary <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  df_cv <- results_metrics[[group_name]][["CV模型平均"]]
  for (met in metric_names) {
    cv_summary <- rbind(cv_summary, data.frame(
      Group = group_name,
      Metric = met,
      Mean = mean(df_cv[[met]], na.rm = TRUE),
      SD = sd(df_cv[[met]], na.rm = TRUE)
    ))
  }
}
cv_summary$Group <- factor(cv_summary$Group, levels = group_order, ordered = TRUE)

main_metrics <- c("accuracy", "roc_auc", "pr_auc", "macro_f1")
for (met in main_metrics) {
  sub <- cv_summary[cv_summary$Metric == met, ]
  p <- ggplot(sub, aes(x = Group, y = Mean, group = 1)) +
    geom_line(color = "black", size = 1) +
    geom_point(color = "black", size = 2) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), width = 0.2, color = "gray40") +
    labs(title = paste("CV Model Averaging -", metric_labels[met]),
         x = "Feature Group", y = metric_labels[met]) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("cv_trend_", met, ".png"), p, width = 8, height = 5)
}

cat("\n所有分析完成！结果文件已保存。\n")






library(dplyr)
library(tidyr)
library(PRROC)
library(readxl)

# ========================== 1. 数据预处理 ==========================
set.seed(2026)
data <- metabric_data_filtered_107_unscaled_5  # 请根据实际数据调整

sample_id <- data$Sample_ID
y <- data$PAM50
x <- data[, 3:ncol(data)]

y <- as.factor(y)
class_names <- levels(y)
K <- length(class_names)
y_num <- as.numeric(y) - 1

x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
if (any(is.na(x_numeric))) {
  warning("存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 2. 定义各模态特征列 ==========================
all_features <- colnames(data)[3:ncol(data)]

CNA_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
RNA_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

CNA_cols     <- all_features[CNA_idx]
clinical_cols <- all_features[clinical_idx]
RNA_cols    <- all_features[RNA_idx]
snv_cols     <- all_features[snv_idx]

# ========================== 3. 定义特征组（模态组合，交换CNA和SNV顺序） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNA",         modalities = c("Clinical", "CNA")),
  list(name = "Clinical+CNA+SNV",     modalities = c("Clinical", "CNA", "SNV")),
  list(name = "Clinical+RNA",        modalities = c("Clinical", "RNA")),
  list(name = "Clinical+SNV+RNA",    modalities = c("Clinical", "SNV", "RNA")),
  list(name = "Clinical+CNA+RNA",    modalities = c("Clinical", "CNA", "RNA")),
  list(name = "Clinical+CNA+SNV+RNA",modalities = c("Clinical", "CNA", "SNV", "RNA"))
)

# 生成每个特征组的所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

for (i in seq_along(feature_groups)) {
  feature_groups[[i]]$subsets <- get_all_nonempty_subsets(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- length(feature_groups[[i]]$subsets)
}

# 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNA" %in% modality_vec) features <- c(features, CNA_cols)
  if ("RNA" %in% modality_vec) features <- c(features, RNA_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# ========================== 4. 辅助函数定义 ==========================
svm_pred <- function(traindata, testdata, formula, kernel = "linear", cost = 1) {
  model <- svm(formula, data = traindata, 
               kernel = kernel, cost = cost, 
               probability = TRUE, scale = FALSE)
  pred <- predict(model, testdata)
  probabilities <- attr(predict(model, testdata, probability = TRUE), "probabilities")
  return(list(model = model, pred = pred, probabilities = probabilities))
}

weighted_pred <- function(weights, hatp_ijs, true_labels) {
  n_test <- dim(hatp_ijs)[1]
  J <- dim(hatp_ijs)[2]
  S <- dim(hatp_ijs)[3]
  c <- levels(true_labels)
  weighted_probs_test <- matrix(0, n_test, J)
  for(s in 1:S) {
    weighted_probs_test <- weighted_probs_test + weights[s] * hatp_ijs[, , s]
  }
  colnames(weighted_probs_test) <- c
  row_sums <- rowSums(weighted_probs_test)
  weighted_probs_test <- weighted_probs_test / row_sums
  pred_class <- c[apply(weighted_probs_test, 1, which.max)]
  pred_class <- factor(pred_class, levels = c)
  return(list(predictions = pred_class, probabilities = weighted_probs_test))
}

calc_ABIC_cv <- function(cv_probs, y_train, svm_model) {
  n1 <- length(y_train)
  idx <- cbind(1:n1, as.numeric(y_train))
  logL <- sum(log(cv_probs[idx] + 1e-15))
  k <- ncol(svm_model$SV)
  AIC <- 2 * k - 2 * logL
  BIC <- log(n1) * k - 2 * logL
  return(list(AIC = AIC, BIC = BIC))
}

calc_metrics <- function(predictions, probabilities, true_labels) {
  n_test <- length(true_labels)
  K <- ncol(probabilities)
  pred_class <- as.numeric(predictions) - 1
  true_y <- as.numeric(true_labels) - 1
  
  acc <- mean(pred_class == true_y)
  
  cm <- table(predictions, true_labels)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  y_onehot <- model.matrix(~ true_labels - 1)
  colnames(y_onehot) <- NULL
  
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], probabilities[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(probabilities)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  class_weights <- table(true_labels) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(levels(true_labels))])
  
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = probabilities[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(levels(true_labels))])
  
  precision_per_class <- recall_per_class <- specificity_per_class <- f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    precision <- ifelse(tp+fp > 0, tp/(tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp/(tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn/(tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2*precision*recall/(precision+recall), 0)
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  class_weights_vec <- as.vector(class_weights[as.character(levels(true_labels))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator/denominator, 0)
  
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  logloss <- -mean(y_onehot * log(probabilities + 1e-15))
  mse <- mean((y_onehot - probabilities)^2)
  brier_score <- mse
  
  metrics <- c(
    accuracy = acc, kappa = kappa, roc_auc = weighted_roc_auc, pr_auc = weighted_pr_auc,
    logloss = logloss, mse = mse, roc_auc_macro = macro_roc_auc, roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc, pr_auc_micro = micro_pr_auc, macro_precision = macro_precision,
    macro_recall = macro_recall, macro_f1 = macro_f1, macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean, weighted_precision = weighted_precision,
    weighted_recall = weighted_recall, weighted_f1 = weighted_f1, mcc = mcc,
    hamming_loss = hamming_loss, brier_score = brier_score
  )
  return(list(metrics = metrics, cm = cm_mat))
}

# ========================== 5. 外层循环参数 ==========================
R <- 50                     # 重复次数
method_names <- c("AIC选择", "BIC选择", "CV模型平均", "等权重平均", "SAIC", "SBIC", "普通SVM")
metric_names <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                  "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                  "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                  "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                  "mcc", "hamming_loss", "brier_score")

# 存储结果
results_metrics <- list()
train_metrics <- list()
diff_metrics <- list()
weights_cv <- list()
weights_saic <- list()
weights_sbic <- list()

# 新增：存储混淆矩阵（用于平均混淆矩阵）
cm_lists <- list()   # cm_lists[[group_name]][[method]] 是一个列表，每个元素是一个混淆矩阵
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  cm_lists[[group_name]] <- list()
  for (m in method_names) {
    cm_lists[[group_name]][[m]] <- list()
  }
}

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  results_metrics[[group_name]] <- list()
  train_metrics[[group_name]] <- list()
  diff_metrics[[group_name]] <- list()
  for (m in method_names) {
    results_metrics[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
    colnames(results_metrics[[group_name]][[m]]) <- metric_names
    train_metrics[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
    colnames(train_metrics[[group_name]][[m]]) <- metric_names
    diff_metrics[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
    colnames(diff_metrics[[group_name]][[m]]) <- metric_names
  }
  weights_cv[[group_name]] <- matrix(0, nrow = R, ncol = n_models)
  weights_saic[[group_name]] <- matrix(0, nrow = R, ncol = n_models)
  weights_sbic[[group_name]] <- matrix(0, nrow = R, ncol = n_models)
}

pb <- txtProgressBar(min = 0, max = R, style = 3)

# ========================== 6. 外层循环 ==========================
for (r in 1:R) {
  set.seed(r * 12345)
  train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
  y_train <- y[train_idx]
  y_test  <- y[-train_idx]
  
  # 标准化：基于当前训练集
  X_train_raw <- x_numeric[train_idx, , drop = FALSE]
  X_test_raw  <- x_numeric[-train_idx, , drop = FALSE]
  train_mean <- apply(X_train_raw, 2, mean, na.rm = TRUE)
  train_sd   <- apply(X_train_raw, 2, sd, na.rm = TRUE)
  train_sd[train_sd == 0] <- 1
  X_train_scaled <- scale(X_train_raw, center = train_mean, scale = train_sd)
  X_test_scaled  <- scale(X_test_raw,  center = train_mean, scale = train_sd)
  X_train_scaled <- as.data.frame(X_train_scaled)
  X_test_scaled  <- as.data.frame(X_test_scaled)
  colnames(X_train_scaled) <- colnames(x_numeric)
  colnames(X_test_scaled)  <- colnames(x_numeric)
  
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    subsets <- group$subsets
    n_models <- length(subsets)
    
    test_probs <- vector("list", n_models)
    train_probs <- vector("list", n_models)
    svm_models <- vector("list", n_models)
    cv_probs <- vector("list", n_models)
    
    for (s in 1:n_models) {
      feature_names <- get_features_by_modalities(subsets[[s]])
      if (length(feature_names) == 0) next
      
      X_train <- X_train_scaled[, feature_names, drop = FALSE]
      X_test  <- X_test_scaled[, feature_names, drop = FALSE]
      train_df <- data.frame(X_train, label = y_train)
      test_df  <- data.frame(X_test, label = y_test)
      
      svm_fit <- svm_pred(train_df, test_df, label ~ ., kernel = "linear", cost = 1)
      test_probs[[s]] <- svm_fit$probabilities[, levels(y_test), drop = FALSE]
      train_probs[[s]] <- attr(predict(svm_fit$model, train_df, probability = TRUE), "probabilities")
      train_probs[[s]] <- train_probs[[s]][, levels(y_train), drop = FALSE]
      svm_models[[s]] <- svm_fit$model
      
      n_train <- nrow(X_train)
      K_fold <- 5
      folds <- createFolds(y_train, k = K_fold, list = TRUE, returnTrain = FALSE)
      oof_prob <- matrix(0, nrow = n_train, ncol = K)
      for (fold in 1:K_fold) {
        val_idx <- folds[[fold]]
        train_idx_fold <- setdiff(1:n_train, val_idx)
        X_tr <- X_train[train_idx_fold, , drop = FALSE]
        y_tr <- y_train[train_idx_fold]
        X_val <- X_train[val_idx, , drop = FALSE]
        train_df_fold <- data.frame(X_tr, label = y_tr)
        test_df_fold <- data.frame(X_val, label = y_train[val_idx])
        svm_fold <- svm_pred(train_df_fold, test_df_fold, label ~ ., kernel = "linear", cost = 1)
        oof_prob[val_idx, ] <- svm_fold$probabilities[, levels(y_train), drop = FALSE]
      }
      cv_probs[[s]] <- oof_prob
    }
    
    valid_idx <- which(!sapply(test_probs, is.null))
    if (length(valid_idx) == 0) {
      warning(paste("特征组", group_name, "第", r, "次无有效模型"))
      next
    }
    
    test_probs_valid <- test_probs[valid_idx]
    train_probs_valid <- train_probs[valid_idx]
    svm_models_valid <- svm_models[valid_idx]
    cv_probs_valid <- cv_probs[valid_idx]
    n_valid <- length(valid_idx)
    
    n_test <- nrow(test_df)
    hatp_ijs_test <- array(0, dim = c(n_test, K, n_valid))
    for (s in 1:n_valid) hatp_ijs_test[, , s] <- test_probs_valid[[s]]
    
    n_train <- nrow(X_train)
    hatp_ijs_cv <- array(0, dim = c(n_train, K, n_valid))
    for (s in 1:n_valid) hatp_ijs_cv[, , s] <- cv_probs_valid[[s]]
    
    Y_ind <- model.matrix(~ y_train - 1)
    colnames(Y_ind) <- levels(y_train)
    
    aic_vals <- numeric(n_valid)
    bic_vals <- numeric(n_valid)
    for (s in 1:n_valid) {
      abic <- calc_ABIC_cv(cv_probs_valid[[s]], y_train, svm_models_valid[[s]])
      aic_vals[s] <- abic$AIC
      bic_vals[s] <- abic$BIC
    }
    
    get_test_metrics <- function(weights, probs_array, y_true) {
      pred_res <- weighted_pred(weights, probs_array, y_true)
      return(calc_metrics(pred_res$predictions, pred_res$probabilities, y_true))
    }
    
    # AIC选择
    best_aic <- which.min(aic_vals)
    aic_test_class <- factor(levels(y_test)[apply(test_probs_valid[[best_aic]], 1, which.max)], levels = levels(y_test))
    aic_eval_test <- calc_metrics(aic_test_class, test_probs_valid[[best_aic]], y_test)
    aic_train_class <- factor(levels(y_train)[apply(train_probs_valid[[best_aic]], 1, which.max)], levels = levels(y_train))
    aic_eval_train <- calc_metrics(aic_train_class, train_probs_valid[[best_aic]], y_train)
    results_metrics[[group_name]][["AIC选择"]][r, ] <- aic_eval_test$metrics
    train_metrics[[group_name]][["AIC选择"]][r, ] <- aic_eval_train$metrics
    diff_metrics[[group_name]][["AIC选择"]][r, ] <- aic_eval_train$metrics - aic_eval_test$metrics
    cm_lists[[group_name]][["AIC选择"]][[r]] <- aic_eval_test$cm
    
    # BIC选择
    best_bic <- which.min(bic_vals)
    bic_test_class <- factor(levels(y_test)[apply(test_probs_valid[[best_bic]], 1, which.max)], levels = levels(y_test))
    bic_eval_test <- calc_metrics(bic_test_class, test_probs_valid[[best_bic]], y_test)
    bic_train_class <- factor(levels(y_train)[apply(train_probs_valid[[best_bic]], 1, which.max)], levels = levels(y_train))
    bic_eval_train <- calc_metrics(bic_train_class, train_probs_valid[[best_bic]], y_train)
    results_metrics[[group_name]][["BIC选择"]][r, ] <- bic_eval_test$metrics
    train_metrics[[group_name]][["BIC选择"]][r, ] <- bic_eval_train$metrics
    diff_metrics[[group_name]][["BIC选择"]][r, ] <- bic_eval_train$metrics - bic_eval_test$metrics
    cm_lists[[group_name]][["BIC选择"]][[r]] <- bic_eval_test$cm
    
    # CV模型平均
    Q <- matrix(0, n_valid, n_valid)
    b <- numeric(n_valid)
    for (s1 in 1:n_valid) {
      for (s2 in 1:n_valid) Q[s1, s2] <- sum(hatp_ijs_cv[, , s1] * hatp_ijs_cv[, , s2])
      b[s1] <- sum(Y_ind * hatp_ijs_cv[, , s1])
    }
    Q <- Q + diag(1e-8, n_valid)
    Amat <- cbind(rep(1, n_valid), diag(n_valid))
    bvec <- c(1, rep(0, n_valid))
    meq <- 1
    solution <- solve.QP(2 * Q, 2 * b, Amat, bvec, meq)
    cv_weights <- solution$solution
    cv_weights <- pmax(cv_weights, 0)
    cv_weights <- cv_weights / sum(cv_weights)
    
    cv_test_res <- get_test_metrics(cv_weights, hatp_ijs_test, y_test)
    cv_train_res <- get_test_metrics(cv_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["CV模型平均"]][r, ] <- cv_test_res$metrics
    train_metrics[[group_name]][["CV模型平均"]][r, ] <- cv_train_res$metrics
    diff_metrics[[group_name]][["CV模型平均"]][r, ] <- cv_train_res$metrics - cv_test_res$metrics
    cm_lists[[group_name]][["CV模型平均"]][[r]] <- cv_test_res$cm
    
    full_weights_cv <- rep(0, n_models)
    full_weights_cv[valid_idx] <- cv_weights
    weights_cv[[group_name]][r, ] <- full_weights_cv
    
    # 等权重平均
    equal_weights <- rep(1/n_valid, n_valid)
    equal_test_res <- get_test_metrics(equal_weights, hatp_ijs_test, y_test)
    equal_train_res <- get_test_metrics(equal_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["等权重平均"]][r, ] <- equal_test_res$metrics
    train_metrics[[group_name]][["等权重平均"]][r, ] <- equal_train_res$metrics
    diff_metrics[[group_name]][["等权重平均"]][r, ] <- equal_train_res$metrics - equal_test_res$metrics
    cm_lists[[group_name]][["等权重平均"]][[r]] <- equal_test_res$cm
    
    # SAIC
    aic_min <- min(aic_vals)
    saic_weights <- exp(-0.5 * (aic_vals - aic_min))
    saic_weights <- saic_weights / sum(saic_weights)
    saic_test_res <- get_test_metrics(saic_weights, hatp_ijs_test, y_test)
    saic_train_res <- get_test_metrics(saic_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["SAIC"]][r, ] <- saic_test_res$metrics
    train_metrics[[group_name]][["SAIC"]][r, ] <- saic_train_res$metrics
    diff_metrics[[group_name]][["SAIC"]][r, ] <- saic_train_res$metrics - saic_test_res$metrics
    cm_lists[[group_name]][["SAIC"]][[r]] <- saic_test_res$cm
    
    full_weights_saic <- rep(0, n_models)
    full_weights_saic[valid_idx] <- saic_weights
    weights_saic[[group_name]][r, ] <- full_weights_saic
    
    # SBIC
    bic_min <- min(bic_vals)
    sbic_weights <- exp(-0.5 * (bic_vals - bic_min))
    sbic_weights <- sbic_weights / sum(sbic_weights)
    sbic_test_res <- get_test_metrics(sbic_weights, hatp_ijs_test, y_test)
    sbic_train_res <- get_test_metrics(sbic_weights, hatp_ijs_cv, y_train)
    results_metrics[[group_name]][["SBIC"]][r, ] <- sbic_test_res$metrics
    train_metrics[[group_name]][["SBIC"]][r, ] <- sbic_train_res$metrics
    diff_metrics[[group_name]][["SBIC"]][r, ] <- sbic_train_res$metrics - sbic_test_res$metrics
    cm_lists[[group_name]][["SBIC"]][[r]] <- sbic_test_res$cm
    
    full_weights_sbic <- rep(0, n_models)
    full_weights_sbic[valid_idx] <- sbic_weights
    weights_sbic[[group_name]][r, ] <- full_weights_sbic
    
    # 普通SVM
    full_feature_names <- get_features_by_modalities(group$modalities)
    if (length(full_feature_names) > 0) {
      X_train_full <- X_train_scaled[, full_feature_names, drop = FALSE]
      X_test_full  <- X_test_scaled[, full_feature_names, drop = FALSE]
      train_df_full <- data.frame(X_train_full, label = y_train)
      test_df_full  <- data.frame(X_test_full, label = y_test)
      svm_full <- svm_pred(train_df_full, test_df_full, label ~ ., kernel = "linear", cost = 1)
      full_test_probs <- svm_full$probabilities[, levels(y_test), drop = FALSE]
      full_train_probs <- attr(predict(svm_full$model, train_df_full, probability = TRUE), "probabilities")
      full_train_probs <- full_train_probs[, levels(y_train), drop = FALSE]
      full_test_class <- factor(levels(y_test)[apply(full_test_probs, 1, which.max)], levels = levels(y_test))
      full_eval_test <- calc_metrics(full_test_class, full_test_probs, y_test)
      full_train_class <- factor(levels(y_train)[apply(full_train_probs, 1, which.max)], levels = levels(y_train))
      full_eval_train <- calc_metrics(full_train_class, full_train_probs, y_train)
      results_metrics[[group_name]][["普通SVM"]][r, ] <- full_eval_test$metrics
      train_metrics[[group_name]][["普通SVM"]][r, ] <- full_eval_train$metrics
      diff_metrics[[group_name]][["普通SVM"]][r, ] <- full_eval_train$metrics - full_eval_test$metrics
      cm_lists[[group_name]][["普通SVM"]][[r]] <- full_eval_test$cm
    } else {
      warning(paste("特征组", group_name, "无有效模态特征，跳过普通SVM"))
    }
  }
  setTxtProgressBar(pb, r)
}
close(pb)

# ========================== 7. 结果汇总（测试集） ==========================
summary_table <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results_metrics[[group_name]][[m]]
    row <- data.frame(Group = group_name, Method = m)
    for (met in metric_names) {
      if (all(is.na(df[[met]]))) row[[met]] <- "NA"
      else row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                                round(sd(df[[met]], na.rm = TRUE), 4))
    }
    summary_table <- rbind(summary_table, row)
  }
}
write.csv(summary_table, "SVM_model_averaging_summary213.25.csv", row.names = FALSE)

# ========================== 8. 性能指标箱线图（新样式） ==========================
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results_metrics[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}
group_order <- sapply(feature_groups, function(g) g$name)
plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)

plot_long <- plot_data %>%
  pivot_longer(cols = all_of(metric_names), names_to = "Metric", values_to = "Value")

metric_labels <- c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                   "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                   "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                   "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                   "MCC", "Hamming", "Brier")
names(metric_labels) <- metric_names

for (met in metric_names) {
  sub <- plot_long[plot_long$Metric == met, ]
  p <- ggplot(sub, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(show.legend = FALSE) +
    scale_fill_grey(start = 0.4, end = 0.9) +
    facet_wrap(~ Method, nrow = 2, scales = "free_y") +
    labs(title = paste("Performance Metric:", metric_labels[met]),
         x = "Feature Group", y = metric_labels[met]) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(face = "bold"))
  print(p)
  ggsave(paste0("metric_", met, "_facet.png"), p, width = 14, height = 8)
}

# ========================== 9. CV 模型平均指标折线图 ==========================
cv_summary <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  df_cv <- results_metrics[[group_name]][["CV模型平均"]]
  for (met in metric_names) {
    cv_summary <- rbind(cv_summary, data.frame(
      Group = group_name,
      Metric = met,
      Mean = mean(df_cv[[met]], na.rm = TRUE),
      SD = sd(df_cv[[met]], na.rm = TRUE)
    ))
  }
}
cv_summary$Group <- factor(cv_summary$Group, levels = group_order, ordered = TRUE)
main_metrics <- c("roc_auc_macro", "roc_auc", "pr_auc", "roc_auc_micro","pr_auc_macro","pr_auc_micro")
for (met in main_metrics) {
  sub <- cv_summary[cv_summary$Metric == met, ]
  p <- ggplot(sub, aes(x = Group, y = Mean, group = 1)) +
    geom_line(color = "black", size = 1) +
    geom_point(color = "black", size = 2) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), width = 0.2, color = "gray40") +
    labs(title = paste("CV Model Averaging -", metric_labels[met]),
         x = "Feature Group", y = metric_labels[met]) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("cv_trend_", met, ".png"), p, width = 8, height = 5)
}

# ========================== 10. 平均混淆矩阵（全特征组，CV模型平均） ==========================
group_all <- feature_groups[[8]]$name
cm_list_cv <- cm_lists[[group_all]][["CV模型平均"]]
cm_list_cv <- cm_list_cv[!sapply(cm_list_cv, is.null)]
if (length(cm_list_cv) > 0) {
  avg_cm <- Reduce(`+`, cm_list_cv) / length(cm_list_cv)
  
  # 行归一化
  cm_row_norm <- sweep(avg_cm, 1, rowSums(avg_cm), "/")
  cm_row_norm[is.nan(cm_row_norm)] <- 0
  df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() + 
    geom_text(aes(label = round(Proportion, 2)), size = 6) +   # 放大热图内数字
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = paste("CV Model Averaging - Row Normalized (", group_all, ")"),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 14),   # x轴刻度标签放大
      axis.text.y = element_text(size = 14),                           # y轴刻度标签放大
      axis.title.x = element_text(size = 16),                          # x轴标题放大
      axis.title.y = element_text(size = 16),                          # y轴标题放大
      plot.title = element_text(size = 18, hjust = 0.5),               # 图标题放大并居中
      legend.text = element_text(size = 12),                           # 图例文字放大（可选）
      legend.title = element_text(size = 14)                           # 图例标题放大（可选）
    )
  print(p_row)
  ggsave("avg_cm_CV_row_norm.png", p_row, width = 7, height = 6)
  
  # 列归一化
  cm_col_norm <- sweep(avg_cm, 2, colSums(avg_cm), "/")
  cm_col_norm[is.nan(cm_col_norm)] <- 0
  df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() + 
    geom_text(aes(label = round(Proportion, 2)), size = 6) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = paste("CV Model Averaging - Column Normalized (", group_all, ")"),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      axis.title.x = element_text(size = 16),
      axis.title.y = element_text(size = 16),
      plot.title = element_text(size = 18, hjust = 0.5),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)
    )
  print(p_col)
  ggsave("avg_cm_CV_col_norm.png", p_col, width = 7, height = 6)
} else {
  cat("警告：无有效的CV模型平均混淆矩阵，跳过平均混淆矩阵绘制。\n")
}

# ========================== 11. 8个CV组的权重分布图 ==========================
# 对每个特征组，绘制其子模型权重的箱线图（基于 R 次重复）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  weight_mat <- weights_cv[[group_name]]  # R × n_models
  if (is.null(weight_mat) || nrow(weight_mat) == 0 || ncol(weight_mat) == 0) next
  # 转换为长格式
  df_weights <- as.data.frame(weight_mat)
  colnames(df_weights) <- paste0("Model_", 1:ncol(df_weights))
  df_weights$Rep <- 1:nrow(df_weights)
  df_long <- pivot_longer(df_weights, cols = starts_with("Model_"), names_to = "Submodel", values_to = "Weight")
  # 只保留非零权重的子模型（实际参与平均的模型）
  df_long <- df_long[df_long$Weight > 0, ]
  if (nrow(df_long) == 0) next
  p <- ggplot(df_long, aes(x = Submodel, y = Weight, fill = Submodel)) +
    geom_boxplot(show.legend = FALSE) +
    labs(title = paste("CV Model Averaging - Submodel Weights (", group_name, ")"),
         x = "Submodel (ordered by original subset index)", y = "Weight") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("weights_", gsub("[+]", "_", group_name), ".png"), p, width = 8, height = 5)
}

# ========================== 12. 过拟合汇总表 ==========================
summary_overfit <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- diff_metrics[[group_name]][[m]]
    row <- data.frame(Group = group_name, Method = m)
    for (met in c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")) {
      if (all(is.na(df[[met]]))) {
        row[[met]] <- "NA"
      } else {
        row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                             round(sd(df[[met]], na.rm = TRUE), 4))
      }
    }
    summary_overfit <- rbind(summary_overfit, row)
  }
}
write.csv(summary_overfit, "overfit_summary.csv", row.names = FALSE)

cat("\n所有分析完成！结果文件已保存。\n")













# ========================== 17. SHAP 分析：解释全组学 SVM 模型 ==========================
# 确保已安装 shap 包（Python 环境）或使用 R 的 fastshap 包
# 这里使用 R 的 fastshap + kernelshap 组合，或者调用 reticulate + shap（Python）
# 为了便于复现，我们使用 R 包 {fastshap} 和 {kernelshap}

# 检查并安装必要的包
if (!require("fastshap")) install.packages("fastshap")
if (!require("kernelshap")) install.packages("kernelshap")
if (!require("ggplot2")) install.packages("ggplot2")

library(fastshap)
library(kernelshap)
library(ggplot2)

# 17.1 准备全部数据（标准化）
X_all <- x_numeric
y_all <- y

# 标准化（使用之前计算的全局参数，如果没有则重新计算）
if (!exists("global_mean")) {
  global_mean <- apply(X_all, 2, mean, na.rm = TRUE)
  global_sd <- apply(X_all, 2, sd, na.rm = TRUE)
  global_sd[global_sd == 0] <- 1
}
X_all_scaled <- scale(X_all, center = global_mean, scale = global_sd)
X_all_scaled <- as.data.frame(X_all_scaled)
colnames(X_all_scaled) <- colnames(X_all)

# 17.2 训练最终的全组学普通 SVM（线性核，因为原代码使用线性）
full_group <- feature_groups[[8]]
full_features <- get_features_by_modalities(full_group$modalities)  # Clinical, CNV, SNV, mRNA 的所有列
X_full <- X_all_scaled[, full_features, drop = FALSE]
train_df_full <- data.frame(X_full, label = y_all)

# 使用 e1071 的线性 SVM，probability = TRUE（为了后续可能的需要）
final_svm <- svm(label ~ ., data = train_df_full, kernel = "linear", 
                 cost = 1, probability = TRUE, scale = FALSE)

# 17.3 计算 SHAP 值
# 方法：使用 kernelshap 包（适用于任何模型，不需要 Python）
# 注意：对于大数据集，可采样背景数据集（例如 200 个样本）以加速计算
set.seed(123)
bg_X <- X_full[sample(nrow(X_full), min(200, nrow(X_full))), ]  # 背景样本

# 定义预测函数：返回概率矩阵（每类概率）
pred_fun <- function(object, newdata) {
  pred_prob <- attr(predict(object, newdata = newdata, probability = TRUE), "probabilities")
  return(pred_prob)
}

# 计算 SHAP 值（针对全部样本，计算量较大，可以只计算一部分样本）
# 这里选择计算所有样本的 SHAP，如果数据量大可以取子集
cat("开始计算 SHAP 值，可能需要几分钟...\n")
shap_result <- kernelshap(
  object = final_svm,
  X = X_full,
  bg_X = bg_X,
  pred_fun = pred_fun,
  feature_names = colnames(X_full),
  parallel = TRUE  # 并行加速
)

# 提取 SHAP 值（针对所有样本，对于多分类问题，我们取每个样本的最大概率类别的 SHAP 值）
# 或者取所有类别的平均绝对值。为简单，我们使用预测类别的 SHAP 矩阵。
# shap_result$S 是一个数组：样本 × 特征 × 类别
# 我们计算每个特征在所有样本、所有类别上的平均绝对 SHAP 值作为重要性
importance <- apply(abs(shap_result$S), 2, mean, na.rm = TRUE)
names(importance) <- colnames(X_full)

# 排序并取前 30 个
importance_sorted <- sort(importance, decreasing = TRUE)
top_n <- min(30, length(importance_sorted))
top_features <- importance_sorted[1:top_n]

# 输出重要特征列表
cat("\n=== 前 30 个重要特征（按平均绝对 SHAP 值排序）===\n")
print(top_features)

# 保存到 CSV
top_features_df <- data.frame(
  Feature = names(top_features),
  MeanAbsSHAP = top_features
)
write.csv(top_features_df, "shap_top30_features.csv", row.names = FALSE)

# 17.4 可视化：条形图
p_shap <- ggplot(top_features_df, aes(x = reorder(Feature, MeanAbsSHAP), y = MeanAbsSHAP)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(title = "Top 30 Important Features (SHAP) for Full Multi-Omics SVM",
       x = "Feature", y = "Mean |SHAP value|") +
  theme_minimal()
print(p_shap)
ggsave("shap_top30_features.png", p_shap, width = 10, height = 8)

# 17.5 （可选）绘制单个特征的 SHAP 依赖图，例如最重要的特征
# 这里以最重要的特征为例
top1_feature <- names(importance_sorted)[1]
# 提取该特征的所有样本的 SHAP 值和原始特征值
shap_values_top1 <- shap_result$S[, top1_feature, ]  # 样本 × 类别
# 选择预测类别的 SHAP（每个样本的预测类别）
pred_class <- predict(final_svm, X_full)
pred_class_num <- as.numeric(pred_class)
# 对每个样本，取出对应类别的 SHAP 值
shap_selected <- sapply(1:nrow(X_full), function(i) {
  shap_values_top1[i, pred_class_num[i]]
})
df_dependence <- data.frame(
  FeatureValue = X_full[[top1_feature]],
  SHAP = shap_selected
)
p_dep <- ggplot(df_dependence, aes(x = FeatureValue, y = SHAP)) +
  geom_point(alpha = 0.5, color = "darkblue") +
  geom_smooth(method = "loess", se = FALSE, color = "red") +
  labs(title = paste("SHAP Dependence Plot for", top1_feature),
       x = top1_feature, y = "SHAP value (for predicted class)") +
  theme_minimal()
print(p_dep)
ggsave(paste0("shap_dependence_", gsub("[^A-Za-z0-9]", "_", top1_feature), ".png"), p_dep, width = 8, height = 6)

cat("\nSHAP 分析完成。重要特征列表已保存至 shap_top30_features.csv，条形图保存为 shap_top30_features.png。\n")




# ========================== 17. 快速特征重要性分析（排列重要性） ==========================
# 安装 iml 包（如果未安装）
if (!require("iml")) install.packages("iml")
library(iml)

# ========================== 17. 快速特征重要性分析（排列重要性，修正版） ==========================
# 确保已安装 iml 包
if (!require("iml")) install.packages("iml")
library(iml)

# 17.1 准备数据（使用标准化后的全组学特征）
if (!exists("X_full")) {
  full_group <- feature_groups[[8]]
  full_features <- get_features_by_modalities(full_group$modalities)
  X_full <- X_all_scaled[, full_features, drop = FALSE]
}
if (!exists("y_all")) y_all <- y

# 17.2 创建 Predictor 对象（预测函数返回类别标签）
predictor <- Predictor$new(
  model = final_svm,
  data = X_full,
  y = y_all,
  predict.function = function(model, newdata) {
    predict(model, newdata)   # 返回因子
  }
)

# 17.3 计算排列重要性（基于分类误差）
set.seed(123)
cat("计算排列重要性，可能需要几分钟...\n")

# 自定义损失函数：分类错误率（0-1）
misclassification_loss <- function(truth, predicted) {
  mean(truth != predicted)
}

# 计算排列重要性（不使用 parallel 参数，因为 iml 不支持直接传参）
imp <- FeatureImp$new(
  predictor, 
  loss = misclassification_loss,  # 使用自定义损失函数
  n.repetitions = 3               # 每个特征重复3次取平均
)

# 17.4 提取结果并排序
imp_results <- imp$results
colnames(imp_results) <- c("feature", "importance", "repetition")
imp_summary <- aggregate(importance ~ feature, data = imp_results, FUN = mean)
imp_summary <- imp_summary[order(-imp_summary$importance), ]
rownames(imp_summary) <- NULL

# 取前30个特征
top30 <- head(imp_summary, 30)
write.csv(top30, "permutation_importance_top30.csv", row.names = FALSE)

# 17.5 可视化
p_imp <- ggplot(top30, aes(x = reorder(feature, importance), y = importance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(title = "Top 30 Features by Permutation Importance (SVM, full multi-omics)",
       x = "Feature", y = "Increase in Classification Error (importance)") +
  theme_minimal()
print(p_imp)
ggsave("permutation_importance_top30.png", p_imp, width = 10, height = 8)

cat("\n排列重要性分析完成。重要特征列表已保存至 permutation_importance_top30.csv\n")


# ========================== 18. 通路级特征生物学分析 ==========================
# 18.1 加载必要包
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("igraph")) install.packages("igraph")
if (!require("ggraph")) install.packages("ggraph")
if (!require("dplyr")) install.packages("dplyr")
if (!require("tidyr")) install.packages("tidyr")
library(ggplot2)
library(igraph)
library(ggraph)
library(dplyr)
library(tidyr)

# 18.2 读取重要特征列表（假设已从 permutation_importance_top30.csv 读取）
# 如果 top30 变量不存在，重新读取
if (!exists("top30")) {
  top30 <- read.csv("permutation_importance_top30.csv", stringsAsFactors = FALSE)
}
feature_list <- top30$feature
importance <- top30$importance
names(importance) <- feature_list

# 18.3 分类：通路、临床、CNV
hallmark_pattern <- "^MRNA_HALLMARK_"
clinical_pattern <- "ER.Status|HER2.status|PR.Status|Grade|Age|TumorSize|LymphNode"
cnv_pattern <- "^CNV_"

hallmark_features <- feature_list[grepl(hallmark_pattern, feature_list)]
clinical_features <- feature_list[grepl(clinical_pattern, feature_list)]
cnv_features <- feature_list[grepl(cnv_pattern, feature_list)]
other_features <- setdiff(feature_list, c(hallmark_features, clinical_features, cnv_features))

cat("通路特征(Hallmark)数量:", length(hallmark_features), "\n")
cat("临床特征数量:", length(clinical_features), "\n")
cat("CNV特征数量:", length(cnv_features), "\n")
cat("其他特征:", other_features, "\n")

# 18.4 创建注释表：为每个重要通路提供简明的生物学解释（需手动或半自动）
# 这里提供常见的 Hallmark 通路解释（可根据需要扩展）
hallmark_desc <- data.frame(
  Feature = c("MRNA_HALLMARK_E2F_TARGETS_z", "MRNA_HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_z",
              "MRNA_HALLMARK_COMPLEMENT_z", "MRNA_HALLMARK_MYC_TARGETS_V1_z",
              "MRNA_HALLMARK_G2M_CHECKPOINT_z", "MRNA_HALLMARK_INFLAMMATORY_RESPONSE_z",
              "MRNA_HALLMARK_KRAS_SIGNALING_UP_z", "MRNA_HALLMARK_ESTROGEN_RESPONSE_EARLY_z",
              "MRNA_HALLMARK_APICAL_JUNCTION_z", "MRNA_HALLMARK_UV_RESPONSE_DN_z",
              "MRNA_HALLMARK_P53_PATHWAY_z", "MRNA_HALLMARK_IL2_STAT5_SIGNALING_z",
              "MRNA_HALLMARK_ALLOGRAFT_REJECTION_z", "MRNA_HALLMARK_APOPTOSIS_z",
              "MRNA_HALLMARK_INTERFERON_ALPHA_RESPONSE_z", "MRNA_HALLMARK_MYOGENESIS_z",
              "MRNA_HALLMARK_TGF_BETA_SIGNALING_z", "MRNA_HALLMARK_TNFA_SIGNALING_VIA_NFKB_z",
              "MRNA_HALLMARK_HYPOXIA_z", "MRNA_HALLMARK_MITOTIC_SPINDLE_z",
              "MRNA_HALLMARK_ANGIOGENESIS_z", "MRNA_HALLMARK_ESTROGEN_RESPONSE_LATE_z",
              "MRNA_HALLMARK_MTORC1_SIGNALING_z", "MRNA_HALLMARK_PI3K_AKT_MTOR_SIGNALING_z",
              "MRNA_HALLMARK_PEROXISOME_z", "MRNA_HALLMARK_ANDROGEN_RESPONSE_z"),
  Description = c("Cell cycle progression, DNA replication", 
                  "Epithelial-to-mesenchymal transition, metastasis",
                  "Immune complement system, inflammation",
                  "MYC oncogene targets, proliferation",
                  "G2/M cell cycle checkpoint",
                  "Inflammatory response, cytokines",
                  "KRAS signaling upregulated, oncogenic",
                  "Early response to estrogen, hormone sensitivity",
                  "Cell-cell junctions, adhesion",
                  "Response to UV, DNA damage",
                  "p53 pathway, tumor suppression, apoptosis",
                  "IL2-STAT5 signaling, immune regulation",
                  "Immune rejection, T-cell response",
                  "Programmed cell death",
                  "Type I interferon response, antiviral",
                  "Muscle differentiation (often associated with aggressive tumors)",
                  "TGF-beta signaling, EMT, immunosuppression",
                  "TNF-alpha via NF-kB, inflammation",
                  "Hypoxia, angiogenesis, metabolic adaptation",
                  "Mitotic spindle, chromosome segregation",
                  "Angiogenesis, new blood vessel formation",
                  "Late estrogen response",
                  "mTORC1 signaling, metabolism, growth",
                  "PI3K-AKT-mTOR pathway, survival",
                  "Peroxisome, lipid metabolism, oxidative stress",
                  "Androgen response (also relevant in some breast cancers)"),
  stringsAsFactors = FALSE
)

# 合并重要性
hallmark_anno <- hallmark_desc[hallmark_desc$Feature %in% hallmark_features, ]
hallmark_anno <- merge(hallmark_anno, data.frame(Feature = hallmark_features, Importance = importance[hallmark_features]), by = "Feature")
hallmark_anno <- hallmark_anno[order(-hallmark_anno$Importance), ]
write.csv(hallmark_anno, "hallmark_pathways_annotation.csv", row.names = FALSE)

# 18.5 临床变量解读（修正版）
# 假设 clinical_features 已正确提取，包含 "ER.Status" 和 "HER2.status"
clinical_features <- c("ER.Status", "HER2.status")  # 根据您的数据修改，或从之前代码自动获取

# 确保 importance 向量有这些名字
if (!exists("importance")) {
  importance <- setNames(top30$importance, top30$feature)
}

# 使用完全匹配的名字创建解释向量
clinical_interpretations <- c(
  "ER.Status" = "Estrogen receptor status; positive indicates hormone-sensitive subtype, better prognosis",
  "HER2.status" = "HER2/neu amplification; positive indicates aggressive subtype, targeted therapy available"
)

# 只选取 clinical_features 中存在的项
clinical_anno <- data.frame(
  Feature = clinical_features,
  Interpretation = clinical_interpretations[clinical_features],
  Importance = importance[clinical_features],
  row.names = NULL
)

# 删除可能因缺失解释而出现的 NA 行（如果有未预料的临床特征）
clinical_anno <- na.omit(clinical_anno)

# 输出
print(clinical_anno)
write.csv(clinical_anno, "clinical_features_annotation.csv", row.names = FALSE)
# 18.6 CNV 特征解读（需要额外映射，这里仅示例）
# 假设 CNV_V2 和 CNV_V14 代表某些 cytoband 或基因，请根据您的实际数据提供映射表
# 如果没有映射，可注明“待进一步分析”
cnv_anno <- data.frame(
  Feature = cnv_features,
  Description = c("CNV region V2: [需要您补充具体区域]", "CNV region V14: [需要您补充]"),
  Importance = importance[cnv_features]
)
write.csv(cnv_anno, "cnv_features_annotation.csv", row.names = FALSE)

# 18.7 通路相关性网络（基于原始数据中这些通路的相关性）
# 提取这些通路在原始标准化数据中的值（X_full 已包含所有特征）
if (exists("X_full")) {
  pathway_data <- X_full[, hallmark_features, drop = FALSE]
  cor_matrix <- cor(pathway_data, use = "pairwise.complete.obs")
  # 保留 |cor| > 0.6 的边
  cor_thresh <- 0.6
  adj_matrix <- abs(cor_matrix) > cor_thresh
  diag(adj_matrix) <- FALSE
  graph <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected", weighted = TRUE)
  # 添加节点属性：重要性
  V(graph)$importance <- importance[V(graph)$name]
  V(graph)$size <- 5 + 10 * (V(graph)$importance - min(V(graph)$importance)) / (max(V(graph)$importance) - min(V(graph)$importance))
  
  # 绘制网络
  if (ecount(graph) > 0) {
    p_net <- ggraph(graph, layout = "fr") +
      geom_edge_link(aes(alpha = 0.3)) +
      geom_node_point(aes(size = size), color = "steelblue") +
      geom_node_text(aes(label = name), repel = TRUE, size = 3) +
      scale_size_continuous(range = c(3, 8), guide = "none") +
      theme_void() +
      labs(title = "Pathway Correlation Network (|cor| > 0.6)")
    print(p_net)
    ggsave("pathway_correlation_network.png", p_net, width = 12, height = 10)
    
    # 输出 hub 通路（degree 最高的）
    degree_centrality <- degree(graph)
    hub_pathways <- sort(degree_centrality, decreasing = TRUE)[1:5]
    cat("\nHub pathways (high connectivity):\n")
    print(hub_pathways)
  }
}

# 18.8 多组学贡献条形图
group_counts <- data.frame(
  Category = c("Hallmark Pathways", "Clinical", "CNV", "Other"),
  Count = c(length(hallmark_features), length(clinical_features), length(cnv_features), length(other_features))
)
p_bar <- ggplot(group_counts, aes(x = Category, y = Count, fill = Category)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  geom_text(aes(label = Count), vjust = -0.5) +
  labs(title = "Distribution of Top 30 Important Features by Type",
       x = "Feature Type", y = "Count") +
  theme_minimal()
print(p_bar)
ggsave("feature_type_distribution.png", p_bar, width = 6, height = 5)

# 18.9 输出总结报告
sink("pathway_analysis_report.txt")
cat("=== 通路级别特征生物学分析报告 ===\n")
cat("分析日期:", Sys.time(), "\n\n")
cat("总重要特征数:", length(feature_list), "\n")
cat("其中 Hallmark 通路:", length(hallmark_features), "\n")
cat("临床变量:", length(clinical_features), "\n")
cat("CNV 区域:", length(cnv_features), "\n\n")
cat("Top 5 最重要的 Hallmark 通路:\n")
print(head(hallmark_anno[, c("Feature", "Description", "Importance")], 5))
cat("\n临床变量重要性:\n")
print(clinical_anno)
cat("\nCNV 特征列表（需后续映射到基因组区域）:\n")
print(cnv_features)
cat("\n通路相关性网络中的 Hub 通路:\n")
if (exists("hub_pathways")) print(hub_pathways)
sink()

cat("\n生物学分析完成。文件已保存。\n")
