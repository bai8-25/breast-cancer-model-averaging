# ========================== 独立运行脚本：全组学CV模型平均 + 外部验证 ==========================
# 使用说明：
# 1. 请确保已安装以下R包：caret, ggplot2, reshape2, pROC, e1071, quadprog, dplyr, tidyr, PRROC, readxl
# 2. 准备数据框 data 和 data2，结构需与示例一致：
#    - 第1列: Sample_ID (字符或因子)
#    - 第2列: PAM50 (因子，类别标签)
#    - 第3列起: 特征，按顺序依次为：CNA特征(21列)、临床特征(6列)、RNA特征(50列)、SNV特征(30列)
#      具体列数可修改下方“特征列索引”部分。
# 3. 若从文件读取，请取消注释相应代码并指定路径。

# 加载必要的包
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
data<-metabric_data_filtered_107_unscaled_5
data2<-TCGA_data_415_unscaled_5
# ========================== 1. 定义辅助函数 ==========================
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

# ========================== 2. 数据准备（用户需提供 data 和 data2） ==========================
# 请确保 data 和 data2 已存在于环境中，或从文件读取
# 示例：data <- read_excel("training_data.xlsx")
#       data2 <- read_excel("external_data.xlsx")

if (!exists("data")) stop("请提供训练数据框 data")
if (!exists("data2")) stop("请提供外部验证数据框 data2")

# 提取标签和特征
y <- data$PAM50
x <- data[, 3:ncol(data)]
y <- as.factor(y)
class_names <- levels(y)
K <- length(class_names)

# 数值化特征
x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
if (any(is.na(x_numeric))) {
  warning("训练数据存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 3. 定义特征列索引（根据您的数据结构调整） ==========================
# 假设：第3-23列：CNA（21列），第24-29列：临床（6列），第30-79列：RNA（50列），第80-109列：SNV（30列）
all_features <- colnames(data)[3:ncol(data)]
CNA_idx     <- 3:23 - 2      # 对应 all_features 的索引 1:21
clinical_idx <- 24:29 - 2    # 22:27
RNA_idx     <- 30:79 - 2     # 28:77
snv_idx     <- 80:109 - 2    # 78:107

CNA_cols     <- all_features[CNA_idx]
clinical_cols <- all_features[clinical_idx]
RNA_cols    <- all_features[RNA_idx]
snv_cols     <- all_features[snv_idx]

# 全组学模态（所有模态组合）
full_modalities <- c("Clinical", "CNA", "SNV", "RNA")
subsets <- get_all_nonempty_subsets(full_modalities)
n_models_total <- length(subsets)

# ========================== 4. 训练最终模型（全组学 CV 模型平均） ==========================
cat("\n开始训练最终模型（全组学 CV 模型平均）...\n")

# 计算全量数据的标准化参数
global_mean <- apply(x_numeric, 2, mean, na.rm = TRUE)
global_sd   <- apply(x_numeric, 2, sd, na.rm = TRUE)
global_sd[global_sd == 0] <- 1

X_all_scaled <- scale(x_numeric, center = global_mean, scale = global_sd)
X_all_scaled <- as.data.frame(X_all_scaled)
colnames(X_all_scaled) <- colnames(x_numeric)

# 5折交叉验证，获得每个子模型的 OOF 概率
set.seed(123)
folds <- createFolds(y, k = 5, list = TRUE, returnTrain = FALSE)
n_all <- nrow(X_all_scaled)
K_class <- K

cv_probs_list <- vector("list", n_models_total)
svm_models_final <- vector("list", n_models_total)

for (s in 1:n_models_total) {
  feat_names <- get_features_by_modalities(subsets[[s]], clinical_cols, CNA_cols, RNA_cols, snv_cols)
  if (length(feat_names) == 0) next
  
  X_sub <- X_all_scaled[, feat_names, drop = FALSE]
  
  oof_prob <- matrix(0, nrow = n_all, ncol = K_class)
  for (fold in 1:5) {
    val_idx <- folds[[fold]]
    train_idx <- setdiff(1:n_all, val_idx)
    
    X_tr <- X_sub[train_idx, , drop = FALSE]
    y_tr <- y[train_idx]
    X_val <- X_sub[val_idx, , drop = FALSE]
    
    train_df <- data.frame(X_tr, label = y_tr)
    test_df  <- data.frame(X_val, label = y[val_idx])
    
    svm_fold <- svm_pred(train_df, test_df, label ~ ., kernel = "linear", cost = 1)
    oof_prob[val_idx, ] <- svm_fold$probabilities[, levels(y), drop = FALSE]
  }
  cv_probs_list[[s]] <- oof_prob
  
  # 全量数据训练最终模型
  train_df_full <- data.frame(X_sub, label = y)
  svm_full <- svm_pred(train_df_full, train_df_full, label ~ ., kernel = "linear", cost = 1)
  svm_models_final[[s]] <- svm_full$model
}

# 筛选有效子模型
valid_idx <- which(!sapply(cv_probs_list, is.null))
cv_probs_valid <- cv_probs_list[valid_idx]
svm_models_valid <- svm_models_final[valid_idx]
n_valid <- length(valid_idx)

# 构建概率数组和标签指示矩阵
hatp_ijs_cv <- array(0, dim = c(n_all, K_class, n_valid))
for (s in 1:n_valid) {
  hatp_ijs_cv[, , s] <- cv_probs_valid[[s]]
}
Y_ind <- model.matrix(~ y - 1)
colnames(Y_ind) <- levels(y)

# 二次规划求解 CV 权重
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

full_weights <- rep(0, n_models_total)
full_weights[valid_idx] <- cv_weights
names(full_weights) <- paste0("Submodel_", 1:n_models_total)

cat("CV模型平均权重计算完成，有效子模型数:", n_valid, "\n")
print(round(cv_weights, 4))

# ========================== 5. 外部验证 ==========================
cat("\n开始外部验证...\n")

# 预处理外部数据
y2 <- data2$PAM50
x2 <- data2[, 3:ncol(data2)]
y2 <- as.factor(y2)
if (!identical(levels(y2), levels(y))) {
  warning("外部数据的标签水平与原数据不一致，将强制对齐")
  y2 <- factor(y2, levels = levels(y))
}

x2_numeric <- as.data.frame(lapply(x2, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
if (any(is.na(x2_numeric))) {
  warning("外部数据存在NA值，用0填充")
  x2_numeric[is.na(x2_numeric)] <- 0
}

# 对齐列名
common_cols <- intersect(colnames(x_numeric), colnames(x2_numeric))
if (length(common_cols) != ncol(x_numeric)) {
  warning("外部数据缺少部分特征列，将用0补充")
  x2_numeric_aligned <- matrix(0, nrow = nrow(x2_numeric), ncol = ncol(x_numeric))
  colnames(x2_numeric_aligned) <- colnames(x_numeric)
  for (col in common_cols) {
    x2_numeric_aligned[, col] <- x2_numeric[, col]
  }
  x2_numeric <- as.data.frame(x2_numeric_aligned)
}

# 使用训练数据的标准化参数
X2_scaled <- scale(x2_numeric, center = global_mean, scale = global_sd)
X2_scaled <- as.data.frame(X2_scaled)
colnames(X2_scaled) <- colnames(x_numeric)

# 预测
n2 <- nrow(X2_scaled)
test_probs_array <- array(0, dim = c(n2, K_class, n_valid))
for (s in 1:n_valid) {
  model <- svm_models_valid[[s]]
  feat_names <- get_features_by_modalities(subsets[[valid_idx[s]]], clinical_cols, CNA_cols, RNA_cols, snv_cols)
  X_sub_test <- X2_scaled[, feat_names, drop = FALSE]
  test_df <- data.frame(X_sub_test, label = y2)
  prob <- attr(predict(model, test_df, probability = TRUE), "probabilities")
  test_probs_array[, , s] <- prob[, levels(y), drop = FALSE]
}

# 加权平均
weighted_probs <- matrix(0, n2, K_class)
for (s in 1:n_valid) {
  weighted_probs <- weighted_probs + cv_weights[s] * test_probs_array[, , s]
}
row_sums <- rowSums(weighted_probs)
weighted_probs <- weighted_probs / row_sums
colnames(weighted_probs) <- levels(y)

pred_class <- factor(levels(y)[apply(weighted_probs, 1, which.max)], levels = levels(y))

# 计算指标
external_metrics <- calc_metrics(pred_class, weighted_probs, y2)
print("外部验证集指标：")
print(external_metrics$metrics)

# 保存结果
external_metrics_df <- data.frame(
  Metric = names(external_metrics$metrics),
  Value = external_metrics$metrics
)
write.csv(external_metrics_df, "external_validation_metrics.csv", row.names = FALSE)

cat("\n外部验证混淆矩阵（计数）：\n")
print(external_metrics$cm)
write.csv(external_metrics$cm, "external_cm.csv")

cat("\n外部验证完成，结果已保存。\n")


# 创建结果数据框：样本ID、预测亚型、各亚型预测概率
prediction_summary <- data.frame(
  Sample_ID = data2$Sample_ID,                # 外部数据中的样本ID列
  Predicted_Subtype = pred_class,             # 预测的亚型
  weighted_probs                              # 各亚型的概率矩阵（列名即为亚型名称）
)

# 保存汇总表
write.csv(prediction_summary, "external_predictions_summary.csv", row.names = FALSE)
cat("\n预测结果汇总表已保存至 external_predictions_summary.csv\n")

# 显示前几行
print(head(prediction_summary))



# 1. 安装并加载必要的包（如果没有安装请先去掉注释运行 install.packages）
# install.packages(c("ggplot2", "reshape2"))
library(ggplot2)
library(reshape2)

# 2. 将你的混淆矩阵数据转换为数据框
# 假设你的混淆矩阵变量名是 external_metrics$cm
cm_table <- external_metrics$cm

# 将 table 转换为 data.frame
df <- as.data.frame(cm_table)

# 重命名列（as.data.frame 转换后默认列名通常是 Var1, Var2, Freq）
colnames(df) <- c("True_Label", "Predicted_Label", "Count")

# 3. 关键步骤：调整行列的顺序
# 必须让真实标签（Y轴）和预测标签（X轴）的顺序与你的原图完全一致
# 原图Y轴从上到下：Normal-like, Luminal B, Luminal A, HER2-enriched, Basal-like
# 原图X轴从左到右：Basal-like, HER2-enriched, Luminal A, Luminal B, Normal-like
df$True_Label <- factor(df$True_Label, 
                        levels = c("Normal-like", "Luminal B", "Luminal A", "HER2-enriched", "Basal-like"))
df$Predicted_Label <- factor(df$Predicted_Label, 
                             levels = c("Basal-like", "HER2-enriched", "Luminal A", "Luminal B", "Normal-like"))

# 4. 绘制混淆矩阵
p <- ggplot(df, aes(x = Predicted_Label, y = True_Label, fill = Count)) +
  # 绘制方块，color="white" 设置方块之间的白色网格线
  geom_tile(color = "white", size = 1) + 
  
  # 添加数字文本，fontface="plain" 对应原图的非粗体
  geom_text(aes(label = Count), color = "black", size = 6) +
  
  # 设置填充颜色渐变：模仿原图的浅蓝到深蓝
  # limit 可以设置颜色映射的最大值，如果不设置会自动适应最大计数值(138)
  scale_fill_gradient(low = "#F0F6FA", high = "#4A8BC3", 
                      name = "Count",
                      # 设置图例的刻度
                      breaks = seq(0, 150, by = 30)) +
  
  # 设置标题和轴标签
  labs(title = "External Validation - Confusion Matrix (Counts)",
       x = "Predicted Label",
       y = "True Label") +
  
  # 设置坐标轴和整体主题样式，使其贴近原图
  theme_minimal(base_size = 16) +
  theme(
    # 标题居中，字号放大
    plot.title = element_text(hjust = 0.5, size = 22, margin = margin(b = 20)),
    
    # 轴标题字体加粗
    axis.title.x = element_text(size = 18, face = "bold", margin = margin(t = 15)),
    axis.title.y = element_text(size = 18, face = "bold", margin = margin(r = 15)),
    
    # X轴标签旋转45度并右对齐，颜色为深灰色
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14, color = "gray30"),
    # Y轴标签颜色为深灰色
    axis.text.y = element_text(size = 14, color = "gray30"),
    
    # 隐藏坐标轴的刻度线
    axis.ticks = element_blank(),
    
    # 调整图例位置和样式，放置在右侧
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    
    # 去除面板背景的灰色，保持纯白
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA)
  )

# 5. 显示图表
print(p)

# 6. 保存图片（可根据需要调整宽高）
# ggsave("confusion_matrix_counts.pdf", plot = p, width = 10, height = 7, dpi = 300)
# ggsave("confusion_matrix_counts.png", plot = p, width = 10, height = 7, dpi = 300)
