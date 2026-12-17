# ========================== 独立脚本：8个特征组 CV 模型平均 + 外部验证 ==========================
# 使用说明：
# 1. 请确保已安装以下R包：caret, e1071, quadprog, pROC, PRROC, ggplot2, reshape2, dplyr, tidyr
# 2. 准备两个数据框：
#    - data: 训练集，包含列：Sample_ID, PAM50, 以及按顺序排列的特征（CNA 21列, 临床6列, RNA 50列, SNV 30列）
#    - data2: 外部验证集，列结构同 data
# 3. 如果数据列顺序不同，请修改下方“特征列索引”部分。
# 4. 运行脚本后，将输出：
#    - external_validation_all_groups.csv: 各组外部验证的21个指标
#    - external_*_line.png: 每个指标的折线图

# 加载必要包
library(caret)
library(e1071)
library(quadprog)
library(pROC)
library(PRROC)
library(ggplot2)
library(reshape2)
library(dplyr)
library(tidyr)
data<-metabric_data_filtered_107_unscaled_5
data2<-TCGA_data_415_unscaled_5
# ========================== 辅助函数定义 ==========================
svm_pred <- function(traindata, testdata, formula, kernel = "linear", cost = 1) {
  model <- svm(formula, data = traindata, 
               kernel = kernel, cost = cost, 
               probability = TRUE, scale = FALSE)
  pred <- predict(model, testdata)
  probabilities <- attr(predict(model, testdata, probability = TRUE), "probabilities")
  return(list(model = model, pred = pred, probabilities = probabilities))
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

# 根据模态名称获取特征列名
get_features_by_modalities <- function(modality_vec, clinical_cols, CNA_cols, RNA_cols, snv_cols) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNA" %in% modality_vec) features <- c(features, CNA_cols)
  if ("RNA" %in% modality_vec) features <- c(features, RNA_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 生成所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# ========================== 数据输入检查 ==========================
if (!exists("data")) stop("请提供训练数据框 data")
if (!exists("data2")) stop("请提供外部验证数据框 data2")

# 提取标签和特征（假设第1列Sample_ID，第2列PAM50，第3列起为特征）
y <- data$PAM50
x <- data[, 3:ncol(data)]
y <- as.factor(y)

# 数值化特征
x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
if (any(is.na(x_numeric))) {
  warning("训练数据存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 特征列索引（请根据实际列数修改） ==========================
# 默认：CNA 21列 (3-23), 临床6列 (24-29), RNA 50列 (30-79), SNV 30列 (80-109)
all_features <- colnames(data)[3:ncol(data)]
CNA_idx     <- 3:23 - 2      # 对应 all_features 的索引 1:21
clinical_idx <- 24:29 - 2    # 22:27
RNA_idx     <- 30:79 - 2     # 28:77
snv_idx     <- 80:109 - 2    # 78:107

CNA_cols     <- all_features[CNA_idx]
clinical_cols <- all_features[clinical_idx]
RNA_cols    <- all_features[RNA_idx]
snv_cols     <- all_features[snv_idx]

# ========================== 定义8个特征组 ==========================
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

# 为每个特征组生成所有非空子集
for (i in seq_along(feature_groups)) {
  feature_groups[[i]]$subsets <- get_all_nonempty_subsets(feature_groups[[i]]$modalities)
}

# ========================== 训练最终模型（全量数据）与外部验证 ==========================
cat("\n开始训练8个特征组的最终模型（全量数据）并进行外部验证...\n")

# 全量数据标准化
X_all <- x_numeric
y_all <- y
global_mean <- apply(X_all, 2, mean, na.rm = TRUE)
global_sd   <- apply(X_all, 2, sd, na.rm = TRUE)
global_sd[global_sd == 0] <- 1
X_all_scaled <- scale(X_all, center = global_mean, scale = global_sd)
X_all_scaled <- as.data.frame(X_all_scaled)
colnames(X_all_scaled) <- colnames(X_all)

# 外部数据预处理
y2 <- data2$PAM50
x2 <- data2[, 3:ncol(data2)]
y2 <- as.factor(y2)
if (!identical(levels(y2), levels(y_all))) {
  warning("外部数据的标签水平与原数据不一致，将强制对齐")
  y2 <- factor(y2, levels = levels(y_all))
}
x2_numeric <- as.data.frame(lapply(x2, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
if (any(is.na(x2_numeric))) {
  warning("外部数据存在NA值，用0填充")
  x2_numeric[is.na(x2_numeric)] <- 0
}
common_cols <- intersect(colnames(x_numeric), colnames(x2_numeric))
if (length(common_cols) != ncol(x_numeric)) {
  warning("外部数据缺少部分特征列，将用0补充")
  x2_aligned <- matrix(0, nrow = nrow(x2_numeric), ncol = ncol(x_numeric))
  colnames(x2_aligned) <- colnames(x_numeric)
  for (col in common_cols) {
    x2_aligned[, col] <- x2_numeric[, col]
  }
  x2_numeric <- as.data.frame(x2_aligned)
}
X2_scaled <- scale(x2_numeric, center = global_mean, scale = global_sd)
X2_scaled <- as.data.frame(X2_scaled)
colnames(X2_scaled) <- colnames(x_numeric)

K_class <- length(levels(y_all))
n2 <- nrow(X2_scaled)

# 存储外部验证结果
external_results <- list()

# 循环每个特征组
for (g in seq_along(feature_groups)) {
  group <- feature_groups[[g]]
  group_name <- group$name
  cat("\n处理特征组:", group_name, "\n")
  
  subsets <- group$subsets
  n_models <- length(subsets)
  
  cv_probs_list <- vector("list", n_models)
  svm_models_final <- vector("list", n_models)
  
  set.seed(123)
  folds <- createFolds(y_all, k = 5, list = TRUE, returnTrain = FALSE)
  n_all <- nrow(X_all_scaled)
  
  for (s in 1:n_models) {
    feat_names <- get_features_by_modalities(subsets[[s]], clinical_cols, CNA_cols, RNA_cols, snv_cols)
    if (length(feat_names) == 0) next
    
    X_sub <- X_all_scaled[, feat_names, drop = FALSE]
    oof_prob <- matrix(0, nrow = n_all, ncol = K_class)
    
    for (fold in 1:5) {
      val_idx <- folds[[fold]]
      train_idx <- setdiff(1:n_all, val_idx)
      
      X_tr <- X_sub[train_idx, , drop = FALSE]
      y_tr <- y_all[train_idx]
      X_val <- X_sub[val_idx, , drop = FALSE]
      
      train_df <- data.frame(X_tr, label = y_tr)
      test_df  <- data.frame(X_val, label = y_all[val_idx])
      
      svm_fold <- svm_pred(train_df, test_df, label ~ ., kernel = "linear", cost = 1)
      oof_prob[val_idx, ] <- svm_fold$probabilities[, levels(y_all), drop = FALSE]
    }
    cv_probs_list[[s]] <- oof_prob
    
    train_df_full <- data.frame(X_sub, label = y_all)
    svm_full <- svm_pred(train_df_full, train_df_full, label ~ ., kernel = "linear", cost = 1)
    svm_models_final[[s]] <- svm_full$model
  }
  
  valid_idx <- which(!sapply(cv_probs_list, is.null))
  if (length(valid_idx) == 0) {
    warning(paste("特征组", group_name, "无有效子模型，跳过"))
    next
  }
  cv_probs_valid <- cv_probs_list[valid_idx]
  svm_models_valid <- svm_models_final[valid_idx]
  n_valid <- length(valid_idx)
  
  hatp_ijs_cv <- array(0, dim = c(n_all, K_class, n_valid))
  for (s in 1:n_valid) {
    hatp_ijs_cv[, , s] <- cv_probs_valid[[s]]
  }
  Y_ind <- model.matrix(~ y_all - 1)
  colnames(Y_ind) <- levels(y_all)
  
  Q_mat <- matrix(0, n_valid, n_valid)
  b_vec <- numeric(n_valid)
  for (s1 in 1:n_valid) {
    for (s2 in 1:n_valid) {
      Q_mat[s1, s2] <- sum(hatp_ijs_cv[, , s1] * hatp_ijs_cv[, , s2])
    }
    b_vec[s1] <- sum(Y_ind * hatp_ijs_cv[, , s1])
  }
  Q_mat <- Q_mat + diag(1e-8, n_valid)
  Amat <- cbind(rep(1, n_valid), diag(n_valid))
  bvec <- c(1, rep(0, n_valid))
  meq <- 1
  solution <- solve.QP(2 * Q_mat, 2 * b_vec, Amat, bvec, meq)
  cv_weights <- solution$solution
  cv_weights <- pmax(cv_weights, 0)
  cv_weights <- cv_weights / sum(cv_weights)
  
  cat("有效子模型数:", n_valid, "权重已计算\n")
  
  # 外部预测
  test_probs_array <- array(0, dim = c(n2, K_class, n_valid))
  for (s in 1:n_valid) {
    model <- svm_models_valid[[s]]
    feat_names <- get_features_by_modalities(subsets[[valid_idx[s]]], clinical_cols, CNA_cols, RNA_cols, snv_cols)
    X_sub_test <- X2_scaled[, feat_names, drop = FALSE]
    test_df <- data.frame(X_sub_test, label = y2)
    prob <- attr(predict(model, test_df, probability = TRUE), "probabilities")
    test_probs_array[, , s] <- prob[, levels(y_all), drop = FALSE]
  }
  
  weighted_probs <- matrix(0, n2, K_class)
  for (s in 1:n_valid) {
    weighted_probs <- weighted_probs + cv_weights[s] * test_probs_array[, , s]
  }
  row_sums <- rowSums(weighted_probs)
  weighted_probs <- weighted_probs / row_sums
  colnames(weighted_probs) <- levels(y_all)
  pred_class <- factor(levels(y_all)[apply(weighted_probs, 1, which.max)], levels = levels(y_all))
  
  ext_metrics <- calc_metrics(pred_class, weighted_probs, y2)
  external_results[[group_name]] <- ext_metrics$metrics
}

# 整理结果
ext_df <- do.call(rbind, external_results)
ext_df <- as.data.frame(ext_df)
ext_df$FeatureGroup <- rownames(ext_df)
group_order <- sapply(feature_groups, function(g) g$name)
ext_df$FeatureGroup <- factor(ext_df$FeatureGroup, levels = group_order, ordered = TRUE)
ext_df <- ext_df[order(ext_df$FeatureGroup), ]
rownames(ext_df) <- NULL
write.csv(ext_df, "external_validation_all_groups.csv", row.names = FALSE)
cat("\n外部验证指标已保存至 external_validation_all_groups.csv\n")

# 绘制折线图
metric_names_all <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                      "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                      "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                      "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                      "mcc", "hamming_loss", "brier_score")
metric_labels <- c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                   "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                   "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                   "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                   "MCC", "Hamming", "Brier")
names(metric_labels) <- metric_names_all

for (met in metric_names_all) {
  plot_data <- data.frame(
    Group = ext_df$FeatureGroup,
    Value = ext_df[[met]]
  )
  p <- ggplot(plot_data, aes(x = Group, y = Value, group = 1)) +
    geom_line(color = "steelblue", size = 1.2) +
    geom_point(color = "steelblue", size = 2.5) +
    labs(title = paste("External Validation -", metric_labels[met]),
         x = "Feature Group", y = metric_labels[met]) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("external_", met, "_line.png"), p, width = 8, height = 5)
}

cat("\n所有外部验证折线图已保存。\n")


# ========================== 保存标准化后的数据 ==========================
# 训练集标准化数据：原 Sample_ID、PAM50 + 标准化后的特征
train_standardized <- cbind(
  Sample_ID = data$Sample_ID,
  PAM50 = data$PAM50,
  X_all_scaled
)
write.csv(train_standardized, "training_data_standardized.csv", row.names = FALSE)
cat("标准化后的训练集已保存至 training_data_standardized.csv\n")

# 外部验证集标准化数据：原 Sample_ID、PAM50 + 标准化后的特征
external_standardized <- cbind(
  Sample_ID = data2$Sample_ID,
  PAM50 = data2$PAM50,
  X2_scaled
)
write.csv(external_standardized, "external_data_standardized.csv", row.names = FALSE)
cat("标准化后的外部验证集已保存至 external_data_standardized.csv\n")












# ========================== 10. 8个特征组的特征重要性分析（热图+排名表） ==========================
library(kernlab)
library(ggplot2)
library(reshape2)
library(pheatmap)

# 定义8个特征组（模态组合）及其简写（横轴标签）
group_combinations <- list(
  list(name = "Clinical",             modalities = c("Clinical"), short = "Clinical"),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV"), short = "+SNV"),
  list(name = "Clinical+CNA",         modalities = c("Clinical", "CNA"), short = "+CNA"),
  list(name = "Clinical+CNA+SNV",     modalities = c("Clinical", "CNA", "SNV"), short = "+CNA+SNV"),
  list(name = "Clinical+RNA",         modalities = c("Clinical", "RNA"), short = "+RNA"),
  list(name = "Clinical+SNV+RNA",     modalities = c("Clinical", "SNV", "RNA"), short = "+SNV+RNA"),
  list(name = "Clinical+CNA+RNA",     modalities = c("Clinical", "CNA", "RNA"), short = "+CNA+RNA"),
  list(name = "Clinical+CNA+SNV+RNA", modalities = c("Clinical", "CNA", "SNV", "RNA"), short = "+CNA+SNV+RNA")
)

# 存储每个组的重要性结果（向量，特征名为键）
importance_by_group <- list()
group_short_names <- sapply(group_combinations, function(x) x$short)

# 循环每个特征组，训练线性SVM并提取特征重要性
for (g in seq_along(group_combinations)) {
  group <- group_combinations[[g]]
  cat("\n处理特征组:", group$name, "\n")
  
  # 获取该组包含的所有特征列
  features <- get_features_by_modalities(group$modalities, clinical_cols, CNA_cols, RNA_cols, snv_cols)
  if (length(features) == 0) next
  
  X_sub <- X_all_scaled[, features, drop = FALSE]
  train_df <- data.frame(X_sub, label = y)
  
  # 训练线性 SVM（kernlab）
  set.seed(123)
  svm_model <- ksvm(label ~ ., data = train_df, kernel = "vanilladot", 
                    C = 1, prob.model = FALSE, scaled = FALSE)
  
  # 提取特征重要性（与单模态相同的方法）
  alpha_list <- coef(svm_model)              # 每个二分类器的 alpha 向量
  n_cls <- length(alpha_list)
  n_feat <- ncol(X_sub)
  weight_mat <- matrix(0, nrow = n_feat, ncol = n_cls)
  rownames(weight_mat) <- features
  
  for (i in 1:n_cls) {
    alpha_i <- alpha_list[[i]]
    sv_i <- svm_model@xmatrix[[i]]
    w_i <- colSums(alpha_i * sv_i)           # 每个特征一个权重
    weight_mat[, i] <- abs(w_i)
  }
  importance <- rowSums(weight_mat)          # 所有二分类器权重绝对值之和
  importance_df <- data.frame(
    Feature = features,
    Importance = importance,
    stringsAsFactors = FALSE
  )
  importance_df <- importance_df[order(importance_df$Importance, decreasing = TRUE), ]
  
  # 保存该组的特征重要性排名表
  write.csv(importance_df, paste0("feature_importance_group_", g, "_", group$name, ".csv"), row.names = FALSE)
  
  # 存储重要性向量（特征名 -> 重要性）
  importance_by_group[[group$short]] <- setNames(importance, features)
}

# ========================== 绘制每个模态的热图 ==========================
# 四个模态的特征列表
modalites_features <- list(
  Clinical = clinical_cols,
  CNA = CNA_cols,
  SNV = snv_cols,
  RNA = RNA_cols
)

for (mod in names(modalites_features)) {
  feat_list <- modalites_features[[mod]]
  if (length(feat_list) == 0) next
  
  # 构建矩阵：行=特征，列=8个模型组合
  imp_mat <- matrix(0, nrow = length(feat_list), ncol = length(group_short_names))
  rownames(imp_mat) <- feat_list
  colnames(imp_mat) <- group_short_names
  
  for (j in seq_along(group_short_names)) {
    short <- group_short_names[j]
    imp_vec <- importance_by_group[[short]]
    # 对于每个特征，如果该模型包含此特征则取值，否则为0
    for (i in seq_along(feat_list)) {
      feat <- feat_list[i]
      if (feat %in% names(imp_vec)) {
        imp_mat[i, j] <- imp_vec[feat]
      } else {
        imp_mat[i, j] <- 0
      }
    }
  }
  
  # 按第一个模型（Clinical）的重要性降序排列特征（若第一个模型中该特征缺失则按平均排序）
  first_model_imp <- imp_mat[, 1]
  # 对于缺失（0）的特征，其排序会排在后面，但我们希望显示所有特征，可按平均或总和排序
  # 这里按第一个模型排序，缺失的特征按0处理，会排在最后
  order_idx <- order(first_model_imp, decreasing = TRUE)
  imp_mat_sorted <- imp_mat[order_idx, ]
  
  # 使用 pheatmap 绘制热图
  # 动态调整图片高度和字体大小
  n_feat <- nrow(imp_mat_sorted)
  plot_height <- max(6, n_feat / 5)
  fontsize_row <- ifelse(n_feat > 40, 6, ifelse(n_feat > 20, 8, 10))
  
  pheatmap(imp_mat_sorted,
           main = paste("Feature Importance -", mod, "Features across 8 Models"),
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           display_numbers = FALSE,
           fontsize_row = fontsize_row,
           fontsize_col = 10,
           color = colorRampPalette(c("white", "lightblue", "darkblue"))(100),
           filename = paste0("heatmap_importance_", mod, ".png"),
           width = 8,
           height = plot_height)
  
  cat("热图已保存: heatmap_importance_", mod, ".png\n")
  
  # 也可同时输出长格式数据供自定义绘图
  long_df <- melt(imp_mat_sorted, varnames = c("Feature", "Model"), value.name = "Importance")
  write.csv(long_df, paste0("heatmap_data_", mod, ".csv"), row.names = FALSE)
}

cat("\n8个特征组的特征重要性分析和热图绘制完成！\n")


# ========================== 10. 8个特征组的特征重要性分析（热图+排名表，特征重命名，纵轴按自然顺序） ==========================
library(kernlab)
library(ggplot2)
library(reshape2)
library(pheatmap)

# 定义8个特征组（模态组合）及其简写（横轴标签）
group_combinations <- list(
  list(name = "Clinical",             modalities = c("Clinical"), short = "Clinical"),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV"), short = "+SNV"),
  list(name = "Clinical+CNA",         modalities = c("Clinical", "CNA"), short = "+CNA"),
  list(name = "Clinical+CNA+SNV",     modalities = c("Clinical", "CNA", "SNV"), short = "+CNA+SNV"),
  list(name = "Clinical+RNA",         modalities = c("Clinical", "RNA"), short = "+RNA"),
  list(name = "Clinical+SNV+RNA",     modalities = c("Clinical", "SNV", "RNA"), short = "+SNV+RNA"),
  list(name = "Clinical+CNA+RNA",     modalities = c("Clinical", "CNA", "RNA"), short = "+CNA+RNA"),
  list(name = "Clinical+CNA+SNV+RNA", modalities = c("Clinical", "CNA", "SNV", "RNA"), short = "+CNA+SNV+RNA")
)

# 存储每个组的重要性结果（向量，特征名为键）
importance_by_group <- list()
group_short_names <- sapply(group_combinations, function(x) x$short)

# ------------------ 构建特征重命名映射 ------------------
# CNA: 原始列名（按顺序） -> 显示名 CN1, CN2, ..., CN21
if (exists("CNA_cols") && length(CNA_cols) == 21) {
  cna_display <- paste0("CN", 1:21)
  names(cna_display) <- CNA_cols
} else {
  warning("CNA_cols 长度不为21，请检查")
  cna_display <- setNames(CNA_cols, CNA_cols)  # 保持不变
}

# SNV: 原始列名（按顺序） -> 显示名 Signature.1, Signature.2, ..., Signature.30
if (exists("snv_cols") && length(snv_cols) == 30) {
  snv_display <- paste0("Signature.", 1:30)
  names(snv_display) <- snv_cols
} else {
  warning("snv_cols 长度不为30，请检查")
  snv_display <- setNames(snv_cols, snv_cols)
}

# RNA: 原始列名（格式 MRNA_HALLMARK_XXX_z） -> 显示名 XXX（提取中间部分）
if (exists("RNA_cols")) {
  rna_display <- gsub("^MRNA_HALLMARK_|_z$", "", RNA_cols)
  names(rna_display) <- RNA_cols
  # 确保显示名唯一（如果出现重复可加后缀，但通常不会）
} else {
  rna_display <- setNames(RNA_cols, RNA_cols)
}

# Clinical: 保留原始名称
if (exists("clinical_cols")) {
  clinical_display <- setNames(clinical_cols, clinical_cols)
} else {
  clinical_display <- NULL
}

# 合并所有映射
all_display_map <- c(clinical_display, cna_display, snv_display, rna_display)

# ------------------ 循环每个特征组，训练线性SVM并提取特征重要性 ------------------
for (g in seq_along(group_combinations)) {
  group <- group_combinations[[g]]
  cat("\n处理特征组:", group$name, "\n")
  
  features <- get_features_by_modalities(group$modalities, clinical_cols, CNA_cols, RNA_cols, snv_cols)
  if (length(features) == 0) next
  
  X_sub <- X_all_scaled[, features, drop = FALSE]
  train_df <- data.frame(X_sub, label = y)
  
  set.seed(123)
  svm_model <- ksvm(label ~ ., data = train_df, kernel = "vanilladot", 
                    C = 1, prob.model = FALSE, scaled = FALSE)
  
  alpha_list <- coef(svm_model)
  n_cls <- length(alpha_list)
  n_feat <- ncol(X_sub)
  weight_mat <- matrix(0, nrow = n_feat, ncol = n_cls)
  rownames(weight_mat) <- features
  
  for (i in 1:n_cls) {
    alpha_i <- alpha_list[[i]]
    sv_i <- svm_model@xmatrix[[i]]
    w_i <- colSums(alpha_i * sv_i)
    weight_mat[, i] <- abs(w_i)
  }
  importance <- rowSums(weight_mat)
  importance_df <- data.frame(
    Feature = features,
    Importance = importance,
    stringsAsFactors = FALSE
  )
  importance_df <- importance_df[order(importance_df$Importance, decreasing = TRUE), ]
  
  write.csv(importance_df, paste0("feature_importance_group_", g, "_", group$name, ".csv"), row.names = FALSE)
  importance_by_group[[group$short]] <- setNames(importance, features)
}

# ------------------ 绘制每个模态的热图（纵轴按自然顺序，使用显示名称） ------------------
# ------------------ 绘制每个模态的热图（纵轴按自然顺序，使用显示名称，字体更大更粗） ------------------
modalites_features <- list(
  Clinical = clinical_cols,
  CNA = CNA_cols,
  SNV = snv_cols,
  RNA = RNA_cols
)

# 定义每个模态的显示名称顺序函数（同上）
get_sorted_display_names <- function(orig_names, display_map) {
  display <- display_map[orig_names]
  if (all(grepl("^CN[0-9]+$", display))) {
    nums <- as.numeric(gsub("CN", "", display))
    order_idx <- order(nums)
  } else if (all(grepl("^Signature\\.[0-9]+$", display))) {
    nums <- as.numeric(gsub("Signature\\.", "", display))
    order_idx <- order(nums)
  } else {
    order_idx <- order(display)
  }
  return(display[order_idx])
}

for (mod in names(modalites_features)) {
  feat_list_orig <- modalites_features[[mod]]
  if (length(feat_list_orig) == 0) next
  
  if (mod == "Clinical") disp_map <- clinical_display
  else if (mod == "CNA") disp_map <- cna_display
  else if (mod == "SNV") disp_map <- snv_display
  else if (mod == "RNA") disp_map <- rna_display
  else next
  
  imp_mat <- matrix(0, nrow = length(feat_list_orig), ncol = length(group_short_names))
  rownames(imp_mat) <- feat_list_orig
  colnames(imp_mat) <- group_short_names
  
  for (j in seq_along(group_short_names)) {
    short <- group_short_names[j]
    imp_vec <- importance_by_group[[short]]
    for (i in seq_along(feat_list_orig)) {
      feat <- feat_list_orig[i]
      if (feat %in% names(imp_vec)) {
        imp_mat[i, j] <- imp_vec[feat]
      } else {
        imp_mat[i, j] <- 0
      }
    }
  }
  
  rownames_display <- disp_map[feat_list_orig]
  rownames(imp_mat) <- rownames_display
  
  sorted_display <- get_sorted_display_names(feat_list_orig, disp_map)
  imp_mat_sorted <- imp_mat[sorted_display, , drop = FALSE]
  
  n_feat <- nrow(imp_mat_sorted)
  plot_height <- max(7, n_feat / 4)          # 增加高度，留出更多空间
  # 字体大小：特征多时也保持较大，最小12，特征少时最大18
  fontsize_row <- ifelse(n_feat > 40, 12, ifelse(n_feat > 20, 14, 16))
  fontsize_col <- 14                         # 列标签字体统一增大
  
  pheatmap(imp_mat_sorted,
           main = paste("Feature Importance -", mod, "Features across 8 Models"),
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           display_numbers = FALSE,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontface_row = "bold",
           fontface_col = "bold",
           fontsize = 18,                     # 标题字体加大
           color = colorRampPalette(c("white", "lightblue", "darkblue"))(100),
           filename = paste0("heatmap_importance_", mod, ".png"),
           width = 12,                        # 宽度增大，容纳更宽标签
           height = plot_height)
  
  cat("热图已保存: heatmap_importance_", mod, ".png\n")
  
  long_df <- melt(imp_mat_sorted, varnames = c("Feature", "Model"), value.name = "Importance")
  write.csv(long_df, paste0("heatmap_data_", mod, ".csv"), row.names = FALSE)
}

cat("\n8个特征组的特征重要性分析和热图绘制完成！纵轴特征已按自然顺序排列并使用简化名称。\n")





























# ========================== 特征子集相关性热力图（使用重命名后的特征名称，字体进一步增大加粗） ==========================
library(pheatmap)

# 1. 定义用户提供的特征序号（基于各模态原始列向量的顺序）
CNA_indices <- c(1, 3, 7, 10, 12, 13, 14, 17)   # 8个
SNV_indices <- c(3, 7, 9, 10, 13, 20, 26, 28, 29)   # 9个
RNA_indices <- c(2, 5, 11, 13, 14, 15, 23, 29, 32, 37, 45, 47)  # 12个

# 2. 根据序号提取原始列名（假设 CNA_cols, snv_cols, RNA_cols 已定义）
cna_selected_orig <- CNA_cols[CNA_indices]
snv_selected_orig <- snv_cols[SNV_indices]
rna_selected_orig <- RNA_cols[RNA_indices]

# 3. 获取显示名称（使用上一代码中定义的映射）
cna_selected_disp <- cna_display[cna_selected_orig]
snv_selected_disp <- snv_display[snv_selected_orig]
rna_selected_disp <- rna_display[rna_selected_orig]

# 检查是否有缺失
if (any(is.na(cna_selected_disp))) stop("部分CNA显示名缺失，请检查映射")
if (any(is.na(snv_selected_disp))) stop("部分SNV显示名缺失，请检查映射")
if (any(is.na(rna_selected_disp))) stop("部分RNA显示名缺失，请检查映射")

# 4. 按显示名的自然顺序排序（CNA按数字，SNV按数字，RNA按字母）
sort_by_numeric <- function(disp_names) {
  nums <- as.numeric(gsub("[^0-9]", "", disp_names))
  order(nums)
}
cna_order <- sort_by_numeric(cna_selected_disp)
snv_order <- sort_by_numeric(snv_selected_disp)
rna_order <- sort_by_numeric(rna_selected_disp)

cna_selected_disp <- cna_selected_disp[cna_order]
cna_selected_orig <- cna_selected_orig[cna_order]
snv_selected_disp <- snv_selected_disp[snv_order]
snv_selected_orig <- snv_selected_orig[snv_order]
rna_selected_disp <- rna_selected_disp[rna_order]
rna_selected_orig <- rna_selected_orig[rna_order]

# 5. 提取数值矩阵（按排序后的原始列名）
data_cna <- x_numeric[, cna_selected_orig, drop = FALSE]
data_snv <- x_numeric[, snv_selected_orig, drop = FALSE]
data_rna <- x_numeric[, rna_selected_orig, drop = FALSE]
data_snv_rna <- x_numeric[, c(snv_selected_orig, rna_selected_orig), drop = FALSE]

# 6. 计算相关性矩阵
cor_cna <- cor(data_cna, use = "pairwise.complete.obs")
cor_cna_snv_rna <- cor(data_cna, data_snv_rna, use = "pairwise.complete.obs")
cor_snv_snv_rna <- cor(data_snv, data_snv_rna, use = "pairwise.complete.obs")
cor_rna <- cor(data_rna, use = "pairwise.complete.obs")

# 7. 设置行列名为显示名称
rownames(cor_cna) <- colnames(cor_cna) <- cna_selected_disp
rownames(cor_cna_snv_rna) <- cna_selected_disp
colnames(cor_cna_snv_rna) <- c(snv_selected_disp, rna_selected_disp)
rownames(cor_snv_snv_rna) <- snv_selected_disp
colnames(cor_snv_snv_rna) <- c(snv_selected_disp, rna_selected_disp)
rownames(cor_rna) <- colnames(cor_rna) <- rna_selected_disp

# 8. 颜色映射
my_color <- colorRampPalette(c("blue", "white", "red"))(100)
breaks <- seq(-1, 1, length.out = 101)

# 9. 热图绘制函数（字体进一步增大加粗）
draw_heatmap <- function(mat, title, filename, width, height, 
                         cluster_rows = TRUE, cluster_cols = TRUE,
                         is_square = TRUE) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  if (is_square) {
    # 方形图：行列字体都放大加粗
    fontsize_row <- ifelse(n_rows > 20, 14, ifelse(n_rows > 10, 16, 18))
    fontsize_col <- fontsize_row
  } else {
    # 长方形图：横坐标（列标签）字体更大，纵坐标稍小但仍加粗
    fontsize_row <- ifelse(n_rows > 20, 12, ifelse(n_rows > 10, 14, 16))
    fontsize_col <- ifelse(n_cols > 20, 14, ifelse(n_cols > 10, 16, 18))
  }
  
  pheatmap(mat,
           main = title,
           cluster_rows = cluster_rows,
           cluster_cols = cluster_cols,
           display_numbers = FALSE,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontface_row = "bold",
           fontface_col = "bold",
           fontsize = 20,               # 标题字体加大
           color = my_color,
           breaks = breaks,
           filename = filename,
           width = width,
           height = height)
}

# 10. 生成四个热图（指定 is_square 参数）
draw_heatmap(cor_cna, "Correlation: CNA selected features",
             "heatmap_CNA_vs_CNA.png", width = 10, height = 10, is_square = TRUE)

draw_heatmap(cor_cna_snv_rna, "Correlation: CNA vs (SNV+RNA)",
             "heatmap_CNA_vs_SNV_RNA.png", width = 15, height = 8, is_square = FALSE)

draw_heatmap(cor_snv_snv_rna, "Correlation: SNV vs (SNV+RNA)",
             "heatmap_SNV_vs_SNV_RNA.png", width = 15, height = 8, is_square = FALSE)

draw_heatmap(cor_rna, "Correlation: RNA selected features",
             "heatmap_RNA_vs_RNA.png", width = 14, height = 14, is_square = TRUE)

# 11. 保存相关性矩阵（使用显示名称作为行列名）
write.csv(cor_cna, "cor_CNA_selected.csv")
write.csv(cor_cna_snv_rna, "cor_CNA_vs_SNV_RNA.csv")
write.csv(cor_snv_snv_rna, "cor_SNV_vs_SNV_RNA.csv")
write.csv(cor_rna, "cor_RNA_selected.csv")

cat("四个热力图已生成，使用重命名后的特征标签，颜色映射：蓝(-1) → 白(0) → 红(1)，字体已进一步放大加粗，纵轴按自然顺序排列。\n")

# 安装并加载 openxlsx（若未安装）
if (!require(openxlsx)) install.packages("openxlsx")
library(openxlsx)

# 创建一个新工作簿
wb <- createWorkbook()

# 添加四个工作表，分别写入四个矩阵（保留行名和列名）
addWorksheet(wb, "CNA_vs_CNA")
writeData(wb, "CNA_vs_CNA", cor_cna, rowNames = TRUE, colNames = TRUE)

addWorksheet(wb, "CNA_vs_SNV_RNA")
writeData(wb, "CNA_vs_SNV_RNA", cor_cna_snv_rna, rowNames = TRUE, colNames = TRUE)

addWorksheet(wb, "SNV_vs_SNV_RNA")
writeData(wb, "SNV_vs_SNV_RNA", cor_snv_snv_rna, rowNames = TRUE, colNames = TRUE)

addWorksheet(wb, "RNA_vs_RNA")
writeData(wb, "RNA_vs_RNA", cor_rna, rowNames = TRUE, colNames = TRUE)

# 保存文件
saveWorkbook(wb, "correlation_matrices.xlsx", overwrite = TRUE)

cat("四个相关性矩阵已保存至 correlation_matrices.xlsx\n")




#中文版标题

# ------------------ 绘制每个模态的热图（纵轴按自然顺序，使用显示名称，字体更大更粗） ------------------
modalites_features <- list(
  Clinical = clinical_cols,
  CNA = CNA_cols,
  SNV = snv_cols,
  RNA = RNA_cols
)

# 定义每个模态的显示名称顺序函数（同上）
get_sorted_display_names <- function(orig_names, display_map) {
  display <- display_map[orig_names]
  if (all(grepl("^CN[0-9]+$", display))) {
    nums <- as.numeric(gsub("CN", "", display))
    order_idx <- order(nums)
  } else if (all(grepl("^Signature\\.[0-9]+$", display))) {
    nums <- as.numeric(gsub("Signature\\.", "", display))
    order_idx <- order(nums)
  } else {
    order_idx <- order(display)
  }
  return(display[order_idx])
}

for (mod in names(modalites_features)) {
  feat_list_orig <- modalites_features[[mod]]
  if (length(feat_list_orig) == 0) next
  
  if (mod == "Clinical") disp_map <- clinical_display
  else if (mod == "CNA") disp_map <- cna_display
  else if (mod == "SNV") disp_map <- snv_display
  else if (mod == "RNA") disp_map <- rna_display
  else next
  
  imp_mat <- matrix(0, nrow = length(feat_list_orig), ncol = length(group_short_names))
  rownames(imp_mat) <- feat_list_orig
  colnames(imp_mat) <- group_short_names
  
  for (j in seq_along(group_short_names)) {
    short <- group_short_names[j]
    imp_vec <- importance_by_group[[short]]
    for (i in seq_along(feat_list_orig)) {
      feat <- feat_list_orig[i]
      if (feat %in% names(imp_vec)) {
        imp_mat[i, j] <- imp_vec[feat]
      } else {
        imp_mat[i, j] <- 0
      }
    }
  }
  
  rownames_display <- disp_map[feat_list_orig]
  rownames(imp_mat) <- rownames_display
  
  sorted_display <- get_sorted_display_names(feat_list_orig, disp_map)
  imp_mat_sorted <- imp_mat[sorted_display, , drop = FALSE]
  
  n_feat <- nrow(imp_mat_sorted)
  plot_height <- max(7, n_feat / 4)          # 增加高度，留出更多空间
  fontsize_row <- ifelse(n_feat > 40, 12, ifelse(n_feat > 20, 14, 16))
  fontsize_col <- 14
  
  # 中文标题：模态名保留英文缩写，但整体改为中文描述
  title_text <- paste(mod, "组学特征在8个模型中的重要性")
  
  pheatmap(imp_mat_sorted,
           main = title_text,
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           display_numbers = FALSE,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontface_row = "bold",
           fontface_col = "bold",
           fontsize = 18,
           color = colorRampPalette(c("white", "lightblue", "darkblue"))(100),
           filename = paste0("heatmap_importance_", mod, ".png"),
           width = 12,
           height = plot_height)
  
  cat("热图已保存: heatmap_importance_", mod, ".png\n")
  
  long_df <- melt(imp_mat_sorted, varnames = c("Feature", "Model"), value.name = "Importance")
  write.csv(long_df, paste0("heatmap_data_", mod, ".csv"), row.names = FALSE)
}

cat("\n8个特征组的特征重要性分析和热图绘制完成！纵轴特征已按自然顺序排列并使用简化名称。\n")
# ========================== 特征子集相关性热力图（使用重命名后的特征名称，字体进一步增大加粗） ==========================
library(pheatmap)

# 1. 定义用户提供的特征序号（基于各模态原始列向量的顺序）
CNA_indices <- c(1, 3, 7, 10, 12, 13, 14, 17)   # 8个
SNV_indices <- c(3, 7, 9, 10, 13, 20, 26, 28, 29)   # 9个
RNA_indices <- c(2, 5, 11, 13, 14, 15, 23, 29, 32, 37, 45, 47)  # 12个

# 2. 根据序号提取原始列名（假设 CNA_cols, snv_cols, RNA_cols 已定义）
cna_selected_orig <- CNA_cols[CNA_indices]
snv_selected_orig <- snv_cols[SNV_indices]
rna_selected_orig <- RNA_cols[RNA_indices]

# 3. 获取显示名称（使用上一代码中定义的映射）
cna_selected_disp <- cna_display[cna_selected_orig]
snv_selected_disp <- snv_display[snv_selected_orig]
rna_selected_disp <- rna_display[rna_selected_orig]

# 检查是否有缺失
if (any(is.na(cna_selected_disp))) stop("部分CNA显示名缺失，请检查映射")
if (any(is.na(snv_selected_disp))) stop("部分SNV显示名缺失，请检查映射")
if (any(is.na(rna_selected_disp))) stop("部分RNA显示名缺失，请检查映射")

# 4. 按显示名的自然顺序排序（CNA按数字，SNV按数字，RNA按字母）
sort_by_numeric <- function(disp_names) {
  nums <- as.numeric(gsub("[^0-9]", "", disp_names))
  order(nums)
}
cna_order <- sort_by_numeric(cna_selected_disp)
snv_order <- sort_by_numeric(snv_selected_disp)
rna_order <- sort_by_numeric(rna_selected_disp)

cna_selected_disp <- cna_selected_disp[cna_order]
cna_selected_orig <- cna_selected_orig[cna_order]
snv_selected_disp <- snv_selected_disp[snv_order]
snv_selected_orig <- snv_selected_orig[snv_order]
rna_selected_disp <- rna_selected_disp[rna_order]
rna_selected_orig <- rna_selected_orig[rna_order]

# 5. 提取数值矩阵（按排序后的原始列名）
data_cna <- x_numeric[, cna_selected_orig, drop = FALSE]
data_snv <- x_numeric[, snv_selected_orig, drop = FALSE]
data_rna <- x_numeric[, rna_selected_orig, drop = FALSE]
data_snv_rna <- x_numeric[, c(snv_selected_orig, rna_selected_orig), drop = FALSE]

# 6. 计算相关性矩阵
cor_cna <- cor(data_cna, use = "pairwise.complete.obs")
cor_cna_snv_rna <- cor(data_cna, data_snv_rna, use = "pairwise.complete.obs")
cor_snv_snv_rna <- cor(data_snv, data_snv_rna, use = "pairwise.complete.obs")
cor_rna <- cor(data_rna, use = "pairwise.complete.obs")

# 7. 设置行列名为显示名称
rownames(cor_cna) <- colnames(cor_cna) <- cna_selected_disp
rownames(cor_cna_snv_rna) <- cna_selected_disp
colnames(cor_cna_snv_rna) <- c(snv_selected_disp, rna_selected_disp)
rownames(cor_snv_snv_rna) <- snv_selected_disp
colnames(cor_snv_snv_rna) <- c(snv_selected_disp, rna_selected_disp)
rownames(cor_rna) <- colnames(cor_rna) <- rna_selected_disp

# 8. 颜色映射
my_color <- colorRampPalette(c("blue", "white", "red"))(100)
breaks <- seq(-1, 1, length.out = 101)

# 9. 热图绘制函数（字体进一步增大加粗）
draw_heatmap <- function(mat, title, filename, width, height, 
                         cluster_rows = TRUE, cluster_cols = TRUE,
                         is_square = TRUE) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  if (is_square) {
    fontsize_row <- ifelse(n_rows > 20, 14, ifelse(n_rows > 10, 16, 18))
    fontsize_col <- fontsize_row
  } else {
    fontsize_row <- ifelse(n_rows > 20, 12, ifelse(n_rows > 10, 14, 16))
    fontsize_col <- ifelse(n_cols > 20, 14, ifelse(n_cols > 10, 16, 18))
  }
  
  pheatmap(mat,
           main = title,
           cluster_rows = cluster_rows,
           cluster_cols = cluster_cols,
           display_numbers = FALSE,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontface_row = "bold",
           fontface_col = "bold",
           fontsize = 20,
           color = my_color,
           breaks = breaks,
           filename = filename,
           width = width,
           height = height)
}

# 10. 生成四个热图（中文标题）
draw_heatmap(cor_cna, "CNA 选定特征相关性",
             "heatmap_CNA_vs_CNA.png", width = 10, height = 10, is_square = TRUE)

draw_heatmap(cor_cna_snv_rna, "CNA 与 (SNV+RNA) 相关性",
             "heatmap_CNA_vs_SNV_RNA.png", width = 15, height = 8, is_square = FALSE)

draw_heatmap(cor_snv_snv_rna, "SNV 与 (SNV+RNA) 相关性",
             "heatmap_SNV_vs_SNV_RNA.png", width = 15, height = 8, is_square = FALSE)

draw_heatmap(cor_rna, "RNA 选定特征相关性",
             "heatmap_RNA_vs_RNA.png", width = 14, height = 14, is_square = TRUE)

# 11. 保存相关性矩阵
write.csv(cor_cna, "cor_CNA_selected.csv")
write.csv(cor_cna_snv_rna, "cor_CNA_vs_SNV_RNA.csv")
write.csv(cor_snv_snv_rna, "cor_SNV_vs_SNV_RNA.csv")
write.csv(cor_rna, "cor_RNA_selected.csv")

cat("四个热力图已生成，使用重命名后的特征标签，颜色映射：蓝(-1) → 白(0) → 红(1)，字体已进一步放大加粗，纵轴按自然顺序排列。\n")
