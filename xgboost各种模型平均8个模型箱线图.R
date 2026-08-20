data<-data_m8_5_metabric_108
# 方法一：使用 scale 函数（推荐）
data[, 24] <- scale(data[, 24])

# =============================================================================
# =============================================================================
# 基于XGBoost的乳腺癌PAM50亚型分类：模型选择与平均方法比较
# 包含方法：普通XGBoost, XGB+AIC, XGB+BIC, XGB+SAIC, XGB+SBIC, XGB+CV
# 评估指标：PR-AUC, ROC-AUC, Log Loss, MSE, 准确率, Kappa, 混淆矩阵
# 外层：100次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（仅用于CV方法求解权重）
# =============================================================================

# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
# data <- read.csv("your_data.csv", stringsAsFactors = FALSE)

# ========================== 1. 数据预处理 ==========================
# 提取标签和特征
sample_id <- data$Sample_ID
y <- data$PAM50                # 字符型标签
x <- data[, 3:ncol(data)]       # 特征矩阵

# 将标签转换为因子并编号从0开始
y <- as.factor(y)
class_names <- levels(y)        # 例如 c("LumA", "LumB", "Basal", "Her2", "Normal")
K <- length(class_names)        # 类别数
y_num <- as.numeric(y) - 1      # 0-based 数值标签

# 特征数值化
x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
# 填充NA（如有）
if (any(is.na(x_numeric))) {
  warning("存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 2. 特征组定义 ==========================
# 根据文档表3：8种模态组合及候选模型数量
all_features <- colnames(data)[3:ncol(data)]

# 原始列号：CNV:3-23, Clinical:24-29, mRNA:30-79, SNV:80-109
# 在 all_features 中索引需减2
cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]

# 特征组列表（名称、特征列、候选模型数量）
feature_groups <- list(
  list(name = "Clinical",             features = clinical_cols,                    n_models = 1),
  list(name = "Clinical+CNV",         features = c(clinical_cols, cnv_cols),       n_models = 3),
  list(name = "Clinical+SNV",         features = c(clinical_cols, snv_cols),       n_models = 3),
  list(name = "Clinical+CNV+SNV",     features = c(clinical_cols, cnv_cols, snv_cols), n_models = 7),
  list(name = "Clinical+mRNA",        features = c(clinical_cols, mrna_cols),      n_models = 3),
  list(name = "Clinical+CNV+mRNA",    features = c(clinical_cols, cnv_cols, mrna_cols), n_models = 7),
  list(name = "Clinical+SNV+mRNA",    features = c(clinical_cols, snv_cols, mrna_cols), n_models = 7),
  list(name = "Clinical+CNV+SNV+mRNA",features = c(clinical_cols, cnv_cols, snv_cols, mrna_cols), n_models = 15)
)

# ========================== 3. 超参数网格 ==========================
# 定义15种超参数组合（与原代码一致）
param_grid <- expand.grid(
  max_depth = c(3, 5, 7),
  eta = c(0.05, 0.1, 0.2),
  subsample = c(0.7, 0.8),
  colsample_bytree = c(0.7, 0.8),
  gamma = 0,
  min_child_weight = 1
)
# 转为数值
for (col in names(param_grid)) {
  param_grid[[col]] <- as.numeric(as.character(param_grid[[col]]))
}
param_grid <- param_grid[1:15, ]   # 取前15行

# ========================== 4. 辅助函数定义 ==========================

# 4.1 训练单个XGBoost模型并返回最佳迭代次数和预测概率
train_xgb <- function(X_train, y_train, X_test, params, nrounds = 200, early_stop = 10) {
  dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test))
  
  # 交叉验证确定最佳迭代次数
  cv <- xgb.cv(
    params = params,
    data = dtrain,
    nrounds = nrounds,
    nfold = 5,
    early_stopping_rounds = early_stop,
    prediction = TRUE,
    verbose = 0
  )
  best_n <- cv$best_iteration
  if (is.null(best_n) || best_n == 0) best_n <- 50  # 降级方案
  
  # 用全部训练集重新训练
  model <- xgb.train(
    params = params,
    data = dtrain,
    nrounds = best_n,
    verbose = 0
  )
  pred_prob <- predict(model, dtest, reshape = TRUE)  # 矩阵 n_test x K
  return(list(prob = pred_prob, best_iter = best_n, nll = NULL))
}

# 4.2 计算训练集上的负对数似然（NLL）用于AIC/BIC
calc_nll <- function(model, X_train, y_train) {
  dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train)
  pred_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(pred_prob[cbind(1:nrow(X_train), y_train + 1)]))
  return(nll)
}

# 4.3 计算AIC/BIC（使用特征数作为复杂度）
# 输入：n_features（该组特征总数）, n_train, nll
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 4.4 评估指标计算（返回指标向量和混淆矩阵）
calc_metrics <- function(prob, true_y) {
  # prob: n_test x K 概率矩阵, true_y: 0-based数值标签
  n_test <- length(true_y)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # Kappa 和混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- confusionMatrix(pred_factor, true_factor)
  kappa <- cm$overall["Kappa"]
  cm_table <- cm$table  # K x K 混淆矩阵
  
  # 各类别one-hot编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ROC-AUC (加权平均)
  roc_auc_list <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_list[j] <- auc(roc_obj)
  }
  # 加权（按样本比例）
  class_weights <- table(true_y) / n_test
  roc_auc_weighted <- sum(roc_auc_list * class_weights[as.character(0:(K-1))])
  
  # PR-AUC (加权平均)
  pr_auc_list <- numeric(K)
  for (j in 1:K) {
    # 使用PRROC包
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_list[j] <- pr$auc.integral
  }
  pr_auc_weighted <- sum(pr_auc_list * class_weights[as.character(0:(K-1))])
  
  # Log Loss
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  
  # MSE
  mse <- mean((y_onehot - prob)^2)
  
  metrics <- c(accuracy = acc, kappa = kappa, roc_auc = roc_auc_weighted, 
               pr_auc = pr_auc_weighted, logloss = logloss, mse = mse)
  
  return(list(metrics = metrics, cm = cm_table))
}

# 4.5 XGB+CV 内层权重求解（返回权重向量和测试集集成概率）
xgb_cv_ensemble <- function(X_train, y_train, X_test, n_models, params_list) {
  # X_train: 训练特征矩阵
  # y_train: 0-based标签
  # n_models: 该组候选模型数量
  # params_list: 对应候选模型的超参数列表（长度为n_models）
  
  n_train <- nrow(X_train)
  K <- length(unique(y_train))
  
  # 存储每个候选模型的out-of-fold预测概率
  oof_probs <- vector("list", n_models)
  best_rounds <- integer(n_models)
  valid <- rep(TRUE, n_models)
  
  # 内层5折交叉验证，获取每个模型的OOF概率
  for (s in 1:n_models) {
    params <- params_list[[s]]
    params$objective <- "multi:softprob"
    params$num_class <- K
    params$eval_metric <- "merror"
    
    set.seed(123 + s)  # 可重复
    cv_result <- tryCatch(
      xgb.cv(
        params = params,
        data = xgb.DMatrix(as.matrix(X_train), label = y_train),
        nrounds = 200,
        nfold = 5,
        early_stopping_rounds = 10,
        prediction = TRUE,
        verbose = 0
      ),
      error = function(e) NULL
    )
    if (is.null(cv_result) || is.null(cv_result$best_iteration) || cv_result$best_iteration == 0) {
      valid[s] <- FALSE
      next
    }
    best_rounds[s] <- cv_result$best_iteration
    oof_probs[[s]] <- cv_result$pred  # n_train x K
  }
  
  valid_idx <- which(valid)
  V <- length(valid_idx)
  
  if (V == 0) {
    # 无有效模型，返回均匀权重和随机预测（或NA）
    warning("No valid model in CV ensemble")
    w <- rep(1/n_models, n_models)
    # 用第一个模型（如果存在）预测
    if (n_models > 0) {
      params <- params_list[[1]]
      params$objective <- "multi:softprob"; params$num_class <- K
      model <- xgb.train(params, xgb.DMatrix(as.matrix(X_train), label = y_train), nrounds = 100, verbose = 0)
      prob <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
    } else {
      prob <- matrix(1/K, nrow = nrow(X_test), ncol = K)
    }
    return(list(weights = w, prob = prob))
  }
  
  if (V == 1) {
    s <- valid_idx[1]
    w <- rep(0, n_models); w[s] <- 1
    # 训练最终模型
    params <- params_list[[s]]
    params$objective <- "multi:softprob"; params$num_class <- K
    model <- xgb.train(params, xgb.DMatrix(as.matrix(X_train), label = y_train), 
                       nrounds = best_rounds[s], verbose = 0)
    prob <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
    return(list(weights = w, prob = prob))
  }
  
  # V > 1: 构造二次规划问题
  # 构建X矩阵：行 = n_train * K，列 = V
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        s <- valid_idx[v]
        X_mat[row_idx, v] <- oof_probs[[s]][i, j]
      }
    }
  }
  
  # 二次规划求解
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  # 处理负权重（由于数值误差）
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  # 构建完整权重向量
  w_full <- rep(0, n_models)
  w_full[valid_idx] <- w_opt
  
  # 重新训练每个有效模型并集成测试集预测
  prob_list <- vector("list", V)
  for (v in 1:V) {
    s <- valid_idx[v]
    params <- params_list[[s]]
    params$objective <- "multi:softprob"; params$num_class <- K
    model <- xgb.train(params, xgb.DMatrix(as.matrix(X_train), label = y_train), 
                       nrounds = best_rounds[s], verbose = 0)
    prob_list[[v]] <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
  }
  
  # 加权平均
  prob_ensemble <- Reduce(`+`, lapply(1:V, function(v) prob_list[[v]] * w_opt[v]))
  
  return(list(weights = w_full, prob = prob_ensemble))
}

# ========================== 5. 外层100次随机划分 ==========================
set.seed(2026)
R <- 100  # 重复次数

# 结果存储结构
method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV")
n_methods <- length(method_names)

# 初始化：性能指标数据框 + 混淆矩阵列表
results <- list()
weights_cv <- list()      # 存储CV方法的权重向量
cm_lists <- list()        # 存储混淆矩阵

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  
  # 性能指标数据框
  results[[group_name]] <- list()
  for (m in method_names) {
    results[[group_name]][[m]] <- data.frame(
      accuracy = numeric(R),
      kappa = numeric(R),
      roc_auc = numeric(R),
      pr_auc = numeric(R),
      logloss = numeric(R),
      mse = numeric(R)
    )
  }
  
  # 权重矩阵
  weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  
  # 混淆矩阵列表：每个方法一个列表，每个元素是100次的矩阵
  cm_lists[[group_name]] <- list()
  for (m in method_names) {
    cm_lists[[group_name]][[m]] <- vector("list", R)
  }
}

# 外层循环
for (r in 1:R) {
  cat("\n========== 第", r, "次划分 ==========\n")
  
  # 分层抽样：80%训练，20%测试
  train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
  test_idx <- setdiff(1:nrow(x_numeric), train_idx)
  
  X_all <- x_numeric
  y_all <- y_num
  
  # 对每个特征组
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    features <- group$features
    n_models <- group$n_models
    
    # 提取特征子集
    X <- X_all[, features, drop = FALSE]
    X_train <- X[train_idx, , drop = FALSE]
    X_test <- X[test_idx, , drop = FALSE]
    y_train <- y_all[train_idx]
    y_test <- y_all[test_idx]
    
    # 构建候选模型参数列表（取前n_models个超参数）
    params_list <- lapply(1:n_models, function(i) {
      p <- as.list(param_grid[i, , drop = FALSE])
      p <- lapply(p, function(x) if (is.factor(x)) as.numeric(as.character(x)) else x)
      return(p)
    })
    
    # ===== 普通XGBoost（使用第一个超参数） =====
    params_default <- params_list[[1]]
    params_default$objective <- "multi:softprob"
    params_default$num_class <- K
    res_def <- train_xgb(X_train, y_train, X_test, params_default)
    prob_def <- res_def$prob
    metrics_def <- calc_metrics(prob_def, y_test)
    results[[group_name]][["XGB"]][r, ] <- metrics_def$metrics
    cm_lists[[group_name]][["XGB"]][[r]] <- metrics_def$cm
    
    # ===== 准备候选模型的训练结果（用于AIC/BIC等） =====
    models_info <- vector("list", n_models)
    for (s in 1:n_models) {
      params_s <- params_list[[s]]
      params_s$objective <- "multi:softprob"
      params_s$num_class <- K
      
      # 训练模型（带交叉验证确定迭代次数）
      dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train)
      cv_s <- xgb.cv(params_s, dtrain, nrounds = 200, nfold = 5, 
                     early_stopping_rounds = 10, prediction = TRUE, verbose = 0)
      best_n <- cv_s$best_iteration
      if (is.null(best_n) || best_n == 0) best_n <- 50
      
      model <- xgb.train(params_s, dtrain, nrounds = best_n, verbose = 0)
      
      # 训练集NLL
      nll <- calc_nll(model, X_train, y_train)
      
      # 测试集概率
      prob_test <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
      
      models_info[[s]] <- list(
        nll = nll,
        prob_test = prob_test,
        best_iter = best_n,
        model = model
      )
    }
    
    # ===== AIC 模型选择 =====
    n_features <- ncol(X_train)
    aic_vals <- sapply(models_info, function(m) calc_aic(n_features, m$nll))
    best_aic <- which.min(aic_vals)
    prob_aic <- models_info[[best_aic]]$prob_test
    metrics_aic <- calc_metrics(prob_aic, y_test)
    results[[group_name]][["AIC"]][r, ] <- metrics_aic$metrics
    cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic$cm
    
    # ===== BIC 模型选择 =====
    bic_vals <- sapply(models_info, function(m) calc_bic(n_features, length(y_train), m$nll))
    best_bic <- which.min(bic_vals)
    prob_bic <- models_info[[best_bic]]$prob_test
    metrics_bic <- calc_metrics(prob_bic, y_test)
    results[[group_name]][["BIC"]][r, ] <- metrics_bic$metrics
    cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic$cm
    
    # ===== SAIC 模型平均 =====
    aic_min <- min(aic_vals)
    weights_saic <- exp(-0.5 * (aic_vals - aic_min))
    weights_saic <- weights_saic / sum(weights_saic)
    prob_saic <- Reduce(`+`, lapply(1:n_models, function(s) models_info[[s]]$prob_test * weights_saic[s]))
    metrics_saic <- calc_metrics(prob_saic, y_test)
    results[[group_name]][["SAIC"]][r, ] <- metrics_saic$metrics
    cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic$cm
    
    # ===== SBIC 模型平均 =====
    bic_min <- min(bic_vals)
    weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
    weights_sbic <- weights_sbic / sum(weights_sbic)
    prob_sbic <- Reduce(`+`, lapply(1:n_models, function(s) models_info[[s]]$prob_test * weights_sbic[s]))
    metrics_sbic <- calc_metrics(prob_sbic, y_test)
    results[[group_name]][["SBIC"]][r, ] <- metrics_sbic$metrics
    cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic$cm
    
    # ===== CV 模型平均 =====
    cv_res <- xgb_cv_ensemble(X_train, y_train, X_test, n_models, params_list)
    prob_cv <- cv_res$prob
    weights_cv[[group_name]][r, ] <- cv_res$weights
    metrics_cv <- calc_metrics(prob_cv, y_test)
    results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
    cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    
  }  # 结束特征组循环
}  # 结束100次划分

# ========================== 6. 结果汇总 ==========================
# 计算每个特征组每种方法的均值±标准差
summary_table <- data.frame()

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    row <- data.frame(
      Group = group_name,
      Method = m,
      Accuracy = paste0(round(mean(df$accuracy, na.rm = TRUE), 4), " ± ", 
                        round(sd(df$accuracy, na.rm = TRUE), 4)),
      Kappa = paste0(round(mean(df$kappa, na.rm = TRUE), 4), " ± ", 
                     round(sd(df$kappa, na.rm = TRUE), 4)),
      ROC_AUC = paste0(round(mean(df$roc_auc, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$roc_auc, na.rm = TRUE), 4)),
      PR_AUC = paste0(round(mean(df$pr_auc, na.rm = TRUE), 4), " ± ", 
                      round(sd(df$pr_auc, na.rm = TRUE), 4)),
      LogLoss = paste0(round(mean(df$logloss, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$logloss, na.rm = TRUE), 4)),
      MSE = paste0(round(mean(df$mse, na.rm = TRUE), 4), " ± ", 
                   round(sd(df$mse, na.rm = TRUE), 4))
    )
    summary_table <- rbind(summary_table, row)
  }
}

write.csv(summary_table, "XGBoost_model_averaging_summary.csv", row.names = FALSE)

# ========================== 7. 可视化 ==========================

# 7.1 权重箱线图（仅CV方法）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_cv[[group_name]]
  if (n_models > 1) {
    colnames(w_mat) <- paste0("M", 1:n_models)
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight")
    
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "skyblue", outlier.shape = NA) +
      labs(title = paste("CV Weights Distribution -", group_name),
           x = "Candidate Model", y = "Weight") +
      theme_minimal()
    print(p)
    ggsave(paste0("weights_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 8, height = 5)
  }
}

# 7.2 性能指标箱线图（每个指标一张图，分面按特征组和方法）
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}

metrics <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
metric_labels <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")

for (i in seq_along(metrics)) {
  met <- metrics[i]
  lab <- metric_labels[i]
  
  p <- ggplot(plot_data, aes(x = Method, y = .data[[met]], fill = Method)) +
    geom_boxplot() +
    facet_wrap(~ Group, nrow = 2, scales = "free_y") +
    labs(title = paste(lab, "by Feature Group and Method"),
         y = lab) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("boxplot_", met, ".png"), p, width = 14, height = 8)
}

# 7.3 平均混淆矩阵（为全部特征组+CV方法绘制）
# 选择全部特征组（第8组）和CV方法
group_all <- feature_groups[[8]]$name
method_cv <- "CV"

# 计算平均混淆矩阵
cm_list_all <- cm_lists[[group_all]][[method_cv]]
# 过滤NULL（如果有）
cm_list_all <- cm_list_all[!sapply(cm_list_all, is.null)]
if (length(cm_list_all) > 0) {
  # 将所有矩阵相加
  avg_cm <- Reduce(`+`, cm_list_all) / length(cm_list_all)
  # 转为数据框用于绘图
  cm_melt <- melt(avg_cm, varnames = c("Predicted", "Reference"), value.name = "Count")
  
  p_cm <- ggplot(cm_melt, aes(x = Reference, y = Predicted, fill = Count)) +
    geom_tile() +
    geom_text(aes(label = round(Count, 1)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = paste("Average Confusion Matrix -", group_all, method_cv),
         x = "True Label", y = "Predicted Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_cm)
  ggsave("avg_cm_CV_full.png", p_cm, width = 7, height = 6)
}

# 可选：为其他特征组或其他方法也绘制平均混淆矩阵
# 例如为所有特征组的CV方法绘制（需要循环）
cat("\n所有结果已保存。\n")









# =============================================================================
# 基于XGBoost的乳腺癌PAM50亚型分类：模型选择与平均方法比较
# 复现文档：刘芳菲(2026) 中的实验设计，将CAGMF-Net替换为XGBoost
# 包含方法：普通XGBoost, XGB+AIC, XGB+BIC, XGB+SAIC, XGB+SBIC, XGB+CV
# 评估指标：PR-AUC, ROC-AUC, Log Loss, MSE, 准确率, Kappa, 混淆矩阵
# 外层：30次随机分层抽样（80%训练，20%测试）   # 修改为30次
# 内层：5折交叉验证（仅用于CV方法求解权重）
# =============================================================================

# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
# data <- read.csv("your_data.csv", stringsAsFactors = FALSE)
data<-data_m8_5_metabric_108
# ========================== 1. 数据预处理 ==========================
# 提取标签和特征
sample_id <- data$Sample_ID
y <- data$PAM50                # 字符型标签
x <- data[, 3:ncol(data)]       # 特征矩阵

# 将标签转换为因子并编号从0开始
y <- as.factor(y)
class_names <- levels(y)        # 例如 c("LumA", "LumB", "Basal", "Her2", "Normal")
K <- length(class_names)        # 类别数
y_num <- as.numeric(y) - 1      # 0-based 数值标签

# 特征数值化
x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
# 填充NA（如有）
if (any(is.na(x_numeric))) {
  warning("存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 2. 特征组定义 ==========================
# 根据文档表3：8种模态组合及候选模型数量
all_features <- colnames(data)[3:ncol(data)]

# 原始列号：CNV:3-23, Clinical:24-29, mRNA:30-79, SNV:80-109
# 在 all_features 中索引需减2
cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]

# 特征组列表（名称、特征列、候选模型数量）
feature_groups <- list(
  list(name = "Clinical",             features = clinical_cols,                    n_models = 1),
  list(name = "Clinical+CNV",         features = c(clinical_cols, cnv_cols),       n_models = 3),
  list(name = "Clinical+SNV",         features = c(clinical_cols, snv_cols),       n_models = 3),
  list(name = "Clinical+CNV+SNV",     features = c(clinical_cols, cnv_cols, snv_cols), n_models = 7),
  list(name = "Clinical+mRNA",        features = c(clinical_cols, mrna_cols),      n_models = 3),
  list(name = "Clinical+CNV+mRNA",    features = c(clinical_cols, cnv_cols, mrna_cols), n_models = 7),
  list(name = "Clinical+SNV+mRNA",    features = c(clinical_cols, snv_cols, mrna_cols), n_models = 7),
  list(name = "Clinical+CNV+SNV+mRNA",features = c(clinical_cols, cnv_cols, snv_cols, mrna_cols), n_models = 15)
)

# ========================== 3. 超参数网格 ==========================
# 定义15种超参数组合（与原代码一致）
param_grid <- expand.grid(
  max_depth = c(3, 5, 7),
  eta = c(0.05, 0.1, 0.2),
  subsample = c(0.7, 0.8),
  colsample_bytree = c(0.7, 0.8),
  gamma = 0,
  min_child_weight = 1
)
# 转为数值
for (col in names(param_grid)) {
  param_grid[[col]] <- as.numeric(as.character(param_grid[[col]]))
}
param_grid <- param_grid[1:15, ]   # 取前15行

# ========================== 4. 辅助函数定义 ==========================

# 4.1 训练单个XGBoost模型并返回最佳迭代次数和预测概率
train_xgb <- function(X_train, y_train, X_test, params, nrounds = 200, early_stop = 10) {
  dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test))
  
  # 交叉验证确定最佳迭代次数
  cv <- xgb.cv(
    params = params,
    data = dtrain,
    nrounds = nrounds,
    nfold = 5,
    early_stopping_rounds = early_stop,
    prediction = TRUE,
    verbose = 0
  )
  best_n <- cv$best_iteration
  if (is.null(best_n) || best_n == 0) best_n <- 50  # 降级方案
  
  # 用全部训练集重新训练
  model <- xgb.train(
    params = params,
    data = dtrain,
    nrounds = best_n,
    verbose = 0
  )
  pred_prob <- predict(model, dtest, reshape = TRUE)  # 矩阵 n_test x K
  return(list(prob = pred_prob, best_iter = best_n, nll = NULL))
}

# 4.2 计算训练集上的负对数似然（NLL）用于AIC/BIC
calc_nll <- function(model, X_train, y_train) {
  dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train)
  pred_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(pred_prob[cbind(1:nrow(X_train), y_train + 1)]))
  return(nll)
}

# 4.3 计算AIC/BIC（使用特征数作为复杂度）
# 输入：n_features（该组特征总数）, n_train, nll
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 4.4 评估指标计算（返回指标向量和混淆矩阵）
calc_metrics <- function(prob, true_y) {
  # prob: n_test x K 概率矩阵, true_y: 0-based数值标签
  n_test <- length(true_y)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # Kappa 和混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- confusionMatrix(pred_factor, true_factor)
  kappa <- cm$overall["Kappa"]
  cm_table <- cm$table  # K x K 混淆矩阵
  
  # 各类别one-hot编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ROC-AUC (加权平均)
  roc_auc_list <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_list[j] <- auc(roc_obj)
  }
  # 加权（按样本比例）
  class_weights <- table(true_y) / n_test
  roc_auc_weighted <- sum(roc_auc_list * class_weights[as.character(0:(K-1))])
  
  # PR-AUC (加权平均)
  pr_auc_list <- numeric(K)
  for (j in 1:K) {
    # 使用PRROC包
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_list[j] <- pr$auc.integral
  }
  pr_auc_weighted <- sum(pr_auc_list * class_weights[as.character(0:(K-1))])
  
  # Log Loss
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  
  # MSE
  mse <- mean((y_onehot - prob)^2)
  
  metrics <- c(accuracy = acc, kappa = kappa, roc_auc = roc_auc_weighted, 
               pr_auc = pr_auc_weighted, logloss = logloss, mse = mse)
  
  return(list(metrics = metrics, cm = cm_table))
}

# 4.5 XGB+CV 内层权重求解（返回权重向量和测试集集成概率）
xgb_cv_ensemble <- function(X_train, y_train, X_test, n_models, params_list) {
  # X_train: 训练特征矩阵
  # y_train: 0-based标签
  # n_models: 该组候选模型数量
  # params_list: 对应候选模型的超参数列表（长度为n_models）
  
  n_train <- nrow(X_train)
  K <- length(unique(y_train))
  
  # 存储每个候选模型的out-of-fold预测概率
  oof_probs <- vector("list", n_models)
  best_rounds <- integer(n_models)
  valid <- rep(TRUE, n_models)
  
  # 内层5折交叉验证，获取每个模型的OOF概率
  for (s in 1:n_models) {
    params <- params_list[[s]]
    params$objective <- "multi:softprob"
    params$num_class <- K
    params$eval_metric <- "merror"
    
    set.seed(123 + s)  # 可重复
    cv_result <- tryCatch(
      xgb.cv(
        params = params,
        data = xgb.DMatrix(as.matrix(X_train), label = y_train),
        nrounds = 200,
        nfold = 5,
        early_stopping_rounds = 10,
        prediction = TRUE,
        verbose = 0
      ),
      error = function(e) NULL
    )
    if (is.null(cv_result) || is.null(cv_result$best_iteration) || cv_result$best_iteration == 0) {
      valid[s] <- FALSE
      next
    }
    best_rounds[s] <- cv_result$best_iteration
    oof_probs[[s]] <- cv_result$pred  # n_train x K
  }
  
  valid_idx <- which(valid)
  V <- length(valid_idx)
  
  if (V == 0) {
    # 无有效模型，返回均匀权重和随机预测（或NA）
    warning("No valid model in CV ensemble")
    w <- rep(1/n_models, n_models)
    # 用第一个模型（如果存在）预测
    if (n_models > 0) {
      params <- params_list[[1]]
      params$objective <- "multi:softprob"; params$num_class <- K
      model <- xgb.train(params, xgb.DMatrix(as.matrix(X_train), label = y_train), nrounds = 100, verbose = 0)
      prob <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
    } else {
      prob <- matrix(1/K, nrow = nrow(X_test), ncol = K)
    }
    return(list(weights = w, prob = prob))
  }
  
  if (V == 1) {
    s <- valid_idx[1]
    w <- rep(0, n_models); w[s] <- 1
    # 训练最终模型
    params <- params_list[[s]]
    params$objective <- "multi:softprob"; params$num_class <- K
    model <- xgb.train(params, xgb.DMatrix(as.matrix(X_train), label = y_train), 
                       nrounds = best_rounds[s], verbose = 0)
    prob <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
    return(list(weights = w, prob = prob))
  }
  
  # V > 1: 构造二次规划问题
  # 构建X矩阵：行 = n_train * K，列 = V
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        s <- valid_idx[v]
        X_mat[row_idx, v] <- oof_probs[[s]][i, j]
      }
    }
  }
  
  # 二次规划求解
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  # 处理负权重（由于数值误差）
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  # 构建完整权重向量
  w_full <- rep(0, n_models)
  w_full[valid_idx] <- w_opt
  
  # 重新训练每个有效模型并集成测试集预测
  prob_list <- vector("list", V)
  for (v in 1:V) {
    s <- valid_idx[v]
    params <- params_list[[s]]
    params$objective <- "multi:softprob"; params$num_class <- K
    model <- xgb.train(params, xgb.DMatrix(as.matrix(X_train), label = y_train), 
                       nrounds = best_rounds[s], verbose = 0)
    prob_list[[v]] <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
  }
  
  # 加权平均
  prob_ensemble <- Reduce(`+`, lapply(1:V, function(v) prob_list[[v]] * w_opt[v]))
  
  return(list(weights = w_full, prob = prob_ensemble))
}

# ========================== 5. 外层30次随机划分 ==========================
set.seed(2026)
R <- 5  # 重复次数（修改为30次）

# 结果存储结构
method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV")
n_methods <- length(method_names)

# 初始化：性能指标数据框 + 混淆矩阵列表
results <- list()
weights_cv <- list()      # 存储CV方法的权重向量
cm_lists <- list()        # 存储混淆矩阵

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  
  # 性能指标数据框
  results[[group_name]] <- list()
  for (m in method_names) {
    results[[group_name]][[m]] <- data.frame(
      accuracy = numeric(R),
      kappa = numeric(R),
      roc_auc = numeric(R),
      pr_auc = numeric(R),
      logloss = numeric(R),
      mse = numeric(R)
    )
  }
  
  # 权重矩阵
  weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  
  # 混淆矩阵列表：每个方法一个列表，每个元素是R次的矩阵
  cm_lists[[group_name]] <- list()
  for (m in method_names) {
    cm_lists[[group_name]][[m]] <- vector("list", R)
  }
}

# 外层循环
for (r in 1:R) {
  cat("\n========== 第", r, "次划分 ==========\n")
  
  # 分层抽样：80%训练，20%测试
  train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
  test_idx <- setdiff(1:nrow(x_numeric), train_idx)
  
  X_all <- x_numeric
  y_all <- y_num
  
  # 对每个特征组
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    features <- group$features
    n_models <- group$n_models
    
    # 提取特征子集
    X <- X_all[, features, drop = FALSE]
    X_train <- X[train_idx, , drop = FALSE]
    X_test <- X[test_idx, , drop = FALSE]
    y_train <- y_all[train_idx]
    y_test <- y_all[test_idx]
    
    # 构建候选模型参数列表（取前n_models个超参数）
    params_list <- lapply(1:n_models, function(i) {
      p <- as.list(param_grid[i, , drop = FALSE])
      p <- lapply(p, function(x) if (is.factor(x)) as.numeric(as.character(x)) else x)
      return(p)
    })
    
    # ===== 普通XGBoost（使用第一个超参数） =====
    params_default <- params_list[[1]]
    params_default$objective <- "multi:softprob"
    params_default$num_class <- K
    res_def <- train_xgb(X_train, y_train, X_test, params_default)
    prob_def <- res_def$prob
    metrics_def <- calc_metrics(prob_def, y_test)
    results[[group_name]][["XGB"]][r, ] <- metrics_def$metrics
    cm_lists[[group_name]][["XGB"]][[r]] <- metrics_def$cm
    
    # ===== 准备候选模型的训练结果（用于AIC/BIC等） =====
    models_info <- vector("list", n_models)
    for (s in 1:n_models) {
      params_s <- params_list[[s]]
      params_s$objective <- "multi:softprob"
      params_s$num_class <- K
      
      # 训练模型（带交叉验证确定迭代次数）
      dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train)
      cv_s <- xgb.cv(params_s, dtrain, nrounds = 200, nfold = 5, 
                     early_stopping_rounds = 10, prediction = TRUE, verbose = 0)
      best_n <- cv_s$best_iteration
      if (is.null(best_n) || best_n == 0) best_n <- 50
      
      model <- xgb.train(params_s, dtrain, nrounds = best_n, verbose = 0)
      
      # 训练集NLL
      nll <- calc_nll(model, X_train, y_train)
      
      # 测试集概率
      prob_test <- predict(model, xgb.DMatrix(as.matrix(X_test)), reshape = TRUE)
      
      models_info[[s]] <- list(
        nll = nll,
        prob_test = prob_test,
        best_iter = best_n,
        model = model
      )
    }
    
    # ===== AIC 模型选择 =====
    n_features <- ncol(X_train)
    aic_vals <- sapply(models_info, function(m) calc_aic(n_features, m$nll))
    best_aic <- which.min(aic_vals)
    prob_aic <- models_info[[best_aic]]$prob_test
    metrics_aic <- calc_metrics(prob_aic, y_test)
    results[[group_name]][["AIC"]][r, ] <- metrics_aic$metrics
    cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic$cm
    
    # ===== BIC 模型选择 =====
    bic_vals <- sapply(models_info, function(m) calc_bic(n_features, length(y_train), m$nll))
    best_bic <- which.min(bic_vals)
    prob_bic <- models_info[[best_bic]]$prob_test
    metrics_bic <- calc_metrics(prob_bic, y_test)
    results[[group_name]][["BIC"]][r, ] <- metrics_bic$metrics
    cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic$cm
    
    # ===== SAIC 模型平均 =====
    aic_min <- min(aic_vals)
    weights_saic <- exp(-0.5 * (aic_vals - aic_min))
    weights_saic <- weights_saic / sum(weights_saic)
    prob_saic <- Reduce(`+`, lapply(1:n_models, function(s) models_info[[s]]$prob_test * weights_saic[s]))
    metrics_saic <- calc_metrics(prob_saic, y_test)
    results[[group_name]][["SAIC"]][r, ] <- metrics_saic$metrics
    cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic$cm
    
    # ===== SBIC 模型平均 =====
    bic_min <- min(bic_vals)
    weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
    weights_sbic <- weights_sbic / sum(weights_sbic)
    prob_sbic <- Reduce(`+`, lapply(1:n_models, function(s) models_info[[s]]$prob_test * weights_sbic[s]))
    metrics_sbic <- calc_metrics(prob_sbic, y_test)
    results[[group_name]][["SBIC"]][r, ] <- metrics_sbic$metrics
    cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic$cm
    
    # ===== CV 模型平均 =====
    cv_res <- xgb_cv_ensemble(X_train, y_train, X_test, n_models, params_list)
    prob_cv <- cv_res$prob
    weights_cv[[group_name]][r, ] <- cv_res$weights
    metrics_cv <- calc_metrics(prob_cv, y_test)
    results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
    cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    
  }  # 结束特征组循环
}  # 结束30次划分

# ========================== 6. 结果汇总 ==========================
# 计算每个特征组每种方法的均值±标准差
summary_table <- data.frame()

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    row <- data.frame(
      Group = group_name,
      Method = m,
      Accuracy = paste0(round(mean(df$accuracy, na.rm = TRUE), 4), " ± ", 
                        round(sd(df$accuracy, na.rm = TRUE), 4)),
      Kappa = paste0(round(mean(df$kappa, na.rm = TRUE), 4), " ± ", 
                     round(sd(df$kappa, na.rm = TRUE), 4)),
      ROC_AUC = paste0(round(mean(df$roc_auc, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$roc_auc, na.rm = TRUE), 4)),
      PR_AUC = paste0(round(mean(df$pr_auc, na.rm = TRUE), 4), " ± ", 
                      round(sd(df$pr_auc, na.rm = TRUE), 4)),
      LogLoss = paste0(round(mean(df$logloss, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$logloss, na.rm = TRUE), 4)),
      MSE = paste0(round(mean(df$mse, na.rm = TRUE), 4), " ± ", 
                   round(sd(df$mse, na.rm = TRUE), 4))
    )
    summary_table <- rbind(summary_table, row)
  }
}

write.csv(summary_table, "XGBoost_model_averaging_summary.csv", row.names = FALSE)

# ========================== 7. 可视化 ==========================

# 7.1 权重箱线图（仅CV方法）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_cv[[group_name]]
  if (n_models > 1) {
    colnames(w_mat) <- paste0("M", 1:n_models)
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight")
    
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "skyblue", outlier.shape = NA) +
      labs(title = paste("CV Weights Distribution -", group_name),
           x = "Candidate Model", y = "Weight") +
      theme_minimal()
    print(p)
    ggsave(paste0("weights_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 8, height = 5)
  }
}

# 7.2 性能指标箱线图（每个指标一张图，分面按特征组和方法）
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}

metrics <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
metric_labels <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")

for (i in seq_along(metrics)) {
  met <- metrics[i]
  lab <- metric_labels[i]
  
  p <- ggplot(plot_data, aes(x = Method, y = .data[[met]], fill = Method)) +
    geom_boxplot() +
    facet_wrap(~ Group, nrow = 2, scales = "free_y") +
    labs(title = paste(lab, "by Feature Group and Method"),
         y = lab) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("boxplot_", met, ".png"), p, width = 14, height = 8)
}

# 7.3 平均混淆矩阵（为全部特征组+CV方法绘制）
# 选择全部特征组（第8组）和CV方法
group_all <- feature_groups[[8]]$name
method_cv <- "CV"

# 计算平均混淆矩阵
cm_list_all <- cm_lists[[group_all]][[method_cv]]
# 过滤NULL（如果有）
cm_list_all <- cm_list_all[!sapply(cm_list_all, is.null)]
if (length(cm_list_all) > 0) {
  # 将所有矩阵相加
  avg_cm <- Reduce(`+`, cm_list_all) / length(cm_list_all)
  # 转为数据框用于绘图
  cm_melt <- melt(avg_cm, varnames = c("Predicted", "Reference"), value.name = "Count")
  
  p_cm <- ggplot(cm_melt, aes(x = Reference, y = Predicted, fill = Count)) +
    geom_tile() +
    geom_text(aes(label = round(Count, 1)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = paste("Average Confusion Matrix -", group_all, method_cv),
         x = "True Label", y = "Predicted Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_cm)
  ggsave("avg_cm_CV_full.png", p_cm, width = 7, height = 6)
}

# 可选：为其他特征组或其他方法也绘制平均混淆矩阵
cat("\n所有结果已保存。\n")
# ========================== 8. 可视化 ==========================
# 8.1 CV权重箱线图（保持不变）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_cv[[group_name]]
  if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
    subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
    model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
    colnames(w_mat) <- model_names
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      filter(!is.na(Weight))
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "skyblue", outlier.shape = NA) +
      labs(title = paste("CV Weights Distribution -", group_name),
           x = "Feature Subset", y = "Weight") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("weights_cv_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
  }
}

# 8.2 KL权重箱线图（保持不变）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_kl[[group_name]]
  if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
    subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
    model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
    colnames(w_mat) <- model_names
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      filter(!is.na(Weight))
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "lightgreen", outlier.shape = NA) +
      labs(title = paste("KL Weights Distribution -", group_name),
           x = "Feature Subset", y = "Weight") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("weights_kl_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
  }
}

# ========================== 8.3 性能指标箱线图（修改版） ==========================
# 每个方法一个图，分面展示6个指标，横轴为8个特征组（按复杂度递增）

# 首先构建 plot_data（从 results 中提取）
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}

# 定义特征组的顺序（按您的列表顺序）
group_order <- c("Clinical", "Clinical+CNV", "Clinical+SNV", "Clinical+CNV+SNV",
                 "Clinical+mRNA", "Clinical+CNV+mRNA", "Clinical+SNV+mRNA", 
                 "Clinical+CNV+SNV+mRNA")
plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)

# 定义指标及其标签
metrics <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
metric_labels <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")

# 循环每个方法，生成一个图
for (m in method_names) {
  sub_data <- plot_data[plot_data$Method == m, ]
  
  # 转换为长格式，便于分面
  sub_long <- sub_data %>%
    pivot_longer(cols = all_of(metrics), names_to = "Metric", values_to = "Value")
  sub_long$Metric <- factor(sub_long$Metric, levels = metrics, labels = metric_labels)
  
  p <- ggplot(sub_long, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(show.legend = FALSE) +
    facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
    labs(title = paste("Method:", m, "- Performance Metrics across Feature Groups"),
         x = "Feature Group", y = "Value") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  ggsave(paste0("method_", m, "_all_metrics.png"), p, width = 14, height = 10)
}

# ========================== 8.4 平均混淆矩阵（以全特征组为例，CV和KL方法） ==========================
group_all <- feature_groups[[8]]$name

# CV方法
cm_list_cv <- cm_lists[[group_all]][["CV"]]
cm_list_cv <- cm_list_cv[!sapply(cm_list_cv, is.null)]
if (length(cm_list_cv) > 0) {
  avg_cm_cv <- Reduce(`+`, cm_list_cv) / length(cm_list_cv)
  
  # 按行归一化
  cm_row_norm <- sweep(avg_cm_cv, 1, rowSums(avg_cm_cv), "/")
  cm_row_norm[is.nan(cm_row_norm)] <- 0
  df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("CV: Row Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_CV_row_norm.png", p_row, width = 7, height = 6)
  
  # 按列归一化
  cm_col_norm <- sweep(avg_cm_cv, 2, colSums(avg_cm_cv), "/")
  cm_col_norm[is.nan(cm_col_norm)] <- 0
  df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("CV: Column Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_CV_col_norm.png", p_col, width = 7, height = 6)
}

# KL方法
cm_list_kl <- cm_lists[[group_all]][["KL"]]
cm_list_kl <- cm_list_kl[!sapply(cm_list_kl, is.null)]
if (length(cm_list_kl) > 0) {
  avg_cm_kl <- Reduce(`+`, cm_list_kl) / length(cm_list_kl)
  
  # 按行归一化
  cm_row_norm <- sweep(avg_cm_kl, 1, rowSums(avg_cm_kl), "/")
  cm_row_norm[is.nan(cm_row_norm)] <- 0
  df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("KL: Row Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_KL_row_norm.png", p_row, width = 7, height = 6)
  
  # 按列归一化
  cm_col_norm <- sweep(avg_cm_kl, 2, colSums(avg_cm_kl), "/")
  cm_col_norm[is.nan(cm_col_norm)] <- 0
  df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("KL: Column Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_KL_col_norm.png", p_col, width = 7, height = 6)
}

cat("\n所有可视化已完成，图片已保存。\n")




























# =============================================================================
# 基于XGBoost的乳腺癌PAM50亚型分类：模型选择与平均方法比较（特征子集版本）
# 外层：30次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（仅用于CV方法求解权重）
# 候选模型：每个特征组内模态的所有非空子集（固定默认超参数）
# 方法：普通XGBoost（全集），XGB+AIC，XGB+BIC，XGB+SAIC，XGB+SBIC，XGB+CV
# =============================================================================
data<-data_m8_5_metabric_108
# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# ========================== 1. 数据预处理 ==========================
# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
# data <- read.csv("your_data.csv", stringsAsFactors = FALSE)
# 示例数据（请根据实际数据修改）
# data <- data_m8_5_metabric_108

# 提取标签和特征
sample_id <- data$Sample_ID
y <- data$PAM50                # 字符型标签
x <- data[, 3:ncol(data)]       # 特征矩阵

# 将标签转换为因子并编号从0开始
y <- as.factor(y)
class_names <- levels(y)        # 例如 c("LumA", "LumB", "Basal", "Her2", "Normal")
K <- length(class_names)        # 类别数
y_num <- as.numeric(y) - 1      # 0-based 数值标签

# 特征数值化
x_numeric <- as.data.frame(lapply(x, function(col) {
  if (is.numeric(col)) col else as.numeric(as.character(col))
}))
# 填充NA（如有）
if (any(is.na(x_numeric))) {
  warning("存在NA值，用0填充")
  x_numeric[is.na(x_numeric)] <- 0
}

# ========================== 2. 定义各模态特征列 ==========================
# 根据原始列号：CNV:3-23, Clinical:24-29, mRNA:30-79, SNV:80-109
# 在 all_features 中索引需减2（因为前两列是Sample_ID和PAM50）
all_features <- colnames(data)[3:ncol(data)]

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]

# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

# 为每个特征组添加候选模型数量（非空子集数）
for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 4. 固定默认超参数 ==========================
default_params <- list(
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  gamma = 0,
  min_child_weight = 1,
  objective = "multi:softprob",
  eval_metric = "merror"
  # num_class 将在训练时动态添加
)

# ========================== 5. 辅助函数定义 ==========================

# 5.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 5.2 生成所有非空子集（返回列表，每个元素为模态向量）
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 5.3 训练单个候选模型（返回测试概率、OOF概率、NLL、特征数等）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123) {
  # 准备数据
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  # 设置目标函数和类别数
  params$num_class <- length(unique(y_train))
  
  # 交叉验证获取OOF概率和最佳迭代次数
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    # 交叉验证失败，返回NULL
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  oof_prob <- cv$pred  # n_train x K
  
  # 用全部训练数据训练最终模型
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  
  # 计算训练集NLL
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 5.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 5.5 评估指标计算（返回指标向量和混淆矩阵）
calc_metrics <- function(prob, true_y) {
  # prob: n_test x K 概率矩阵, true_y: 0-based数值标签
  n_test <- length(true_y)
  pred_class <- max.col(prob) - 1
  
  acc <- mean(pred_class == true_y)
  
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- confusionMatrix(pred_factor, true_factor)
  kappa <- cm$overall["Kappa"]
  cm_table <- cm$table
  
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ROC-AUC (加权)
  roc_auc_list <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_list[j] <- auc(roc_obj)
  }
  class_weights <- table(true_y) / n_test
  roc_auc_weighted <- sum(roc_auc_list * class_weights[as.character(0:(K-1))])
  
  # PR-AUC (加权)
  pr_auc_list <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_list[j] <- pr$auc.integral
  }
  pr_auc_weighted <- sum(pr_auc_list * class_weights[as.character(0:(K-1))])
  
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  
  metrics <- c(accuracy = acc, kappa = kappa, roc_auc = roc_auc_weighted,
               pr_auc = pr_auc_weighted, logloss = logloss, mse = mse)
  
  return(list(metrics = metrics, cm = cm_table))
}

# 5.6 CV集成函数（基于OOF概率）
ensemble_by_cv <- function(oof_probs, test_probs, y_train) {
  # oof_probs: 有效候选模型的OOF概率列表（每个元素 n_train x K）
  # test_probs: 对应测试概率列表（每个元素 n_test x K）
  # y_train: 0-based训练标签
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for CV ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob = test_probs[[1]]))
  }
  
  # 构造二次规划矩阵
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        X_mat[row_idx, v] <- oof_probs[[v]][i, j]
      }
    }
  }
  
  # 二次规划求解
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  # 加权平均测试概率
  prob_ensemble <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_ensemble <- prob_ensemble + w_opt[v] * test_probs[[v]]
  }
  
  return(list(weights = w_opt, prob = prob_ensemble))
}

# ========================== 6. 外层30次随机划分 ==========================
set.seed(2026)
R <- 5  # 重复次数

method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV")
n_methods <- length(method_names)

# 初始化结果存储
results <- list()
weights_cv <- list()      # 存储CV方法的权重向量
cm_lists <- list()        # 存储混淆矩阵

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  
  results[[group_name]] <- list()
  for (m in method_names) {
    results[[group_name]][[m]] <- data.frame(
      accuracy = numeric(R),
      kappa = numeric(R),
      roc_auc = numeric(R),
      pr_auc = numeric(R),
      logloss = numeric(R),
      mse = numeric(R)
    )
  }
  
  weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  
  cm_lists[[group_name]] <- list()
  for (m in method_names) {
    cm_lists[[group_name]][[m]] <- vector("list", R)
  }
}

# 外层循环
for (r in 1:R) {
  cat("\n========== 第", r, "次划分 ==========\n")
  
  # 分层抽样
  train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
  test_idx <- setdiff(1:nrow(x_numeric), train_idx)
  
  X_all <- x_numeric
  y_all <- y_num
  
  # 对每个特征组
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    modalities <- group$modalities
    n_models <- group$n_models
    
    # 生成所有非空子集
    subsets <- get_all_nonempty_subsets(modalities)
    
    # 训练所有候选模型，收集结果
    candidates <- vector("list", n_models)
    valid_idx <- logical(n_models)
    
    for (s in 1:n_models) {
      sub_mod <- subsets[[s]]
      feature_names <- get_features_by_modalities(sub_mod)
      
      # 训练候选模型
      res <- tryCatch(
        train_candidate(X_all[train_idx, ], y_all[train_idx],
                        X_all[test_idx, ], feature_names,
                        params = default_params, seed = 123 + s),
        error = function(e) NULL
      )
      
      if (!is.null(res)) {
        candidates[[s]] <- res
        valid_idx[s] <- TRUE
      } else {
        candidates[[s]] <- NULL
        valid_idx[s] <- FALSE
      }
    }
    
    # 提取有效候选模型的信息
    valid_candidates <- which(valid_idx)
    n_valid <- length(valid_candidates)
    
    # 如果没有有效模型，跳过该组（理论上不应发生）
    if (n_valid == 0) {
      warning(paste("No valid candidate models for group", group_name, "in repetition", r))
      next
    }
    
    # 获取全集模态的索引（用于普通XGBoost基线）
    full_modality_str <- paste(sort(modalities), collapse = ",")
    full_idx <- which(sapply(subsets, function(x) paste(sort(x), collapse = ",")) == full_modality_str)
    # 确保full_idx在有效候选内
    if (!(full_idx %in% valid_candidates)) {
      warning("Full modality model is not valid, using first valid candidate for XGB baseline")
      full_idx <- valid_candidates[1]
    }
    
    # ===== 普通XGBoost（全集模型） =====
    prob_xgb <- candidates[[full_idx]]$test_prob
    metrics_xgb <- calc_metrics(prob_xgb, y_all[test_idx])
    results[[group_name]][["XGB"]][r, ] <- metrics_xgb$metrics
    cm_lists[[group_name]][["XGB"]][[r]] <- metrics_xgb$cm
    
    # ===== AIC 模型选择 =====
    aic_vals <- sapply(valid_candidates, function(i) {
      calc_aic(candidates[[i]]$n_features, candidates[[i]]$nll)
    })
    best_aic_idx <- valid_candidates[which.min(aic_vals)]
    prob_aic <- candidates[[best_aic_idx]]$test_prob
    metrics_aic <- calc_metrics(prob_aic, y_all[test_idx])
    results[[group_name]][["AIC"]][r, ] <- metrics_aic$metrics
    cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic$cm
    
    # ===== BIC 模型选择 =====
    n_train <- length(train_idx)
    bic_vals <- sapply(valid_candidates, function(i) {
      calc_bic(candidates[[i]]$n_features, n_train, candidates[[i]]$nll)
    })
    best_bic_idx <- valid_candidates[which.min(bic_vals)]
    prob_bic <- candidates[[best_bic_idx]]$test_prob
    metrics_bic <- calc_metrics(prob_bic, y_all[test_idx])
    results[[group_name]][["BIC"]][r, ] <- metrics_bic$metrics
    cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic$cm
    
    # ===== SAIC 模型平均 =====
    aic_min <- min(aic_vals)
    weights_saic <- exp(-0.5 * (aic_vals - aic_min))
    weights_saic <- weights_saic / sum(weights_saic)
    # 构建完整权重向量（对应所有候选模型，无效的权重为0）
    w_saic_full <- rep(0, n_models)
    w_saic_full[valid_candidates] <- weights_saic
    # 加权平均测试概率
    prob_saic <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
    for (idx in seq_along(valid_candidates)) {
      i <- valid_candidates[idx]
      prob_saic <- prob_saic + w_saic_full[i] * candidates[[i]]$test_prob
    }
    metrics_saic <- calc_metrics(prob_saic, y_all[test_idx])
    results[[group_name]][["SAIC"]][r, ] <- metrics_saic$metrics
    cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic$cm
    
    # ===== SBIC 模型平均 =====
    bic_min <- min(bic_vals)
    weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
    weights_sbic <- weights_sbic / sum(weights_sbic)
    w_sbic_full <- rep(0, n_models)
    w_sbic_full[valid_candidates] <- weights_sbic
    prob_sbic <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
    for (idx in seq_along(valid_candidates)) {
      i <- valid_candidates[idx]
      prob_sbic <- prob_sbic + w_sbic_full[i] * candidates[[i]]$test_prob
    }
    metrics_sbic <- calc_metrics(prob_sbic, y_all[test_idx])
    results[[group_name]][["SBIC"]][r, ] <- metrics_sbic$metrics
    cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic$cm
    
    # ===== CV 模型平均 =====
    # 收集有效候选模型的OOF概率和测试概率
    oof_list <- lapply(valid_candidates, function(i) candidates[[i]]$oof_prob)
    test_list <- lapply(valid_candidates, function(i) candidates[[i]]$test_prob)
    
    if (length(oof_list) > 0) {
      cv_res <- ensemble_by_cv(oof_list, test_list, y_all[train_idx])
      prob_cv <- cv_res$prob
      # 构建完整权重向量
      w_cv_full <- rep(0, n_models)
      w_cv_full[valid_candidates] <- cv_res$weights
      weights_cv[[group_name]][r, ] <- w_cv_full
      
      metrics_cv <- calc_metrics(prob_cv, y_all[test_idx])
      results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
      cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    } else {
      # 无有效候选，用均匀权重和第一个模型（理论上不应发生）
      warning("No valid candidates for CV, using first candidate with weight 1")
      weights_cv[[group_name]][r, ] <- rep(0, n_models)
      weights_cv[[group_name]][r, valid_candidates[1]] <- 1
      prob_cv <- candidates[[valid_candidates[1]]]$test_prob
      metrics_cv <- calc_metrics(prob_cv, y_all[test_idx])
      results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
      cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    }
    
  }  # 结束特征组循环
}  # 结束30次划分

# ========================== 7. 结果汇总 ==========================
summary_table <- data.frame()

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    row <- data.frame(
      Group = group_name,
      Method = m,
      Accuracy = paste0(round(mean(df$accuracy, na.rm = TRUE), 4), " ± ", 
                        round(sd(df$accuracy, na.rm = TRUE), 4)),
      Kappa = paste0(round(mean(df$kappa, na.rm = TRUE), 4), " ± ", 
                     round(sd(df$kappa, na.rm = TRUE), 4)),
      ROC_AUC = paste0(round(mean(df$roc_auc, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$roc_auc, na.rm = TRUE), 4)),
      PR_AUC = paste0(round(mean(df$pr_auc, na.rm = TRUE), 4), " ± ", 
                      round(sd(df$pr_auc, na.rm = TRUE), 4)),
      LogLoss = paste0(round(mean(df$logloss, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$logloss, na.rm = TRUE), 4)),
      MSE = paste0(round(mean(df$mse, na.rm = TRUE), 4), " ± ", 
                   round(sd(df$mse, na.rm = TRUE), 4))
    )
    summary_table <- rbind(summary_table, row)
  }
}

write.csv(summary_table, "XGBoost_model_averaging_summary.csv", row.names = FALSE)

# ========================== 8. 可视化 ==========================

# 8.1 权重箱线图（仅CV方法）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_cv[[group_name]]
  if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
    # 为每个候选模型命名（用其模态组合）
    subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
    model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
    colnames(w_mat) <- model_names
    
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      filter(!is.na(Weight))
    
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "skyblue", outlier.shape = NA) +
      labs(title = paste("CV Weights Distribution -", group_name),
           x = "Feature Subset", y = "Weight") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("weights_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
  }
}

# 8.2 性能指标箱线图
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}

metrics <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
metric_labels <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")

for (i in seq_along(metrics)) {
  met <- metrics[i]
  lab <- metric_labels[i]
  
  p <- ggplot(plot_data, aes_string(x = "Method", y = met, fill = "Method")) +
    geom_boxplot() +
    facet_wrap(~ Group, nrow = 2, scales = "free_y") +
    labs(title = paste(lab, "by Feature Group and Method"),
         y = lab) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("boxplot_", met, ".png"), p, width = 14, height = 8)
}

# 8.3 平均混淆矩阵（为全部特征组+CV方法绘制）
group_all <- feature_groups[[8]]$name
method_cv <- "CV"

cm_list_all <- cm_lists[[group_all]][[method_cv]]
cm_list_all <- cm_list_all[!sapply(cm_list_all, is.null)]
if (length(cm_list_all) > 0) {
  avg_cm <- Reduce(`+`, cm_list_all) / length(cm_list_all)
  cm_melt <- melt(avg_cm, varnames = c("Predicted", "Reference"), value.name = "Count")
  
  p_cm <- ggplot(cm_melt, aes(x = Reference, y = Predicted, fill = Count)) +
    geom_tile() +
    geom_text(aes(label = round(Count, 1)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = paste("Average Confusion Matrix -", group_all, method_cv),
         x = "True Label", y = "Predicted Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_cm)
  ggsave("avg_cm_CV_full.png", p_cm, width = 7, height = 6)
}

cat("\n所有结果已保存。\n")

# ========================== 9. 输出外层五个混淆矩阵（全部特征组 + CV方法） ==========================
group_all <- feature_groups[[8]]$name          # "Clinical+CNV+SNV+mRNA"
method_cv <- "CV"

for (r in 1:R) {
  cm <- cm_lists[[group_all]][[method_cv]][[r]]
  if (!is.null(cm)) {
    # 将混淆矩阵转换为长格式用于绘图
    cm_df <- as.data.frame(as.table(cm))
    colnames(cm_df) <- c("Predicted", "Reference", "Freq")
    
    p <- ggplot(cm_df, aes(x = Reference, y = Predicted, fill = Freq)) +
      geom_tile() +
      geom_text(aes(label = Freq), size = 4) +
      scale_fill_gradient(low = "white", high = "steelblue") +
      labs(title = paste("Confusion Matrix - Rep", r, "-", group_all, method_cv),
           x = "True Label", y = "Predicted Label") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    print(p)  # 显示在控制台
    ggsave(paste0("cm_rep", r, "_", gsub("[^A-Za-z0-9]", "_", group_all), "_", method_cv, ".png"),
           p, width = 7, height = 6)
  }
}
getwd()  # 显示当前工作目录的完整路径


# =============================================================================
# 基于XGBoost的乳腺癌PAM50亚型分类：模型选择与平均方法比较（特征子集版本）
# 外层：30次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（用于确定最佳迭代次数及CV/KL方法的OOF概率）
# 候选模型：每个特征组内模态的所有非空子集（固定默认超参数）
# 方法：普通XGBoost（全集），XGB+AIC，XGB+BIC，XGB+SAIC，XGB+SBIC，XGB+CV，XGB+KL
# =============================================================================

# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划（用于CV）
library(nloptr)       # 用于KL损失优化
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# ========================== 1. 数据预处理 ==========================
# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
# data <- read.csv("your_data.csv", stringsAsFactors = FALSE)
# 示例数据（请根据实际数据修改）
data <- data_m8_5_metabric_108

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

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]

# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

# 为每个特征组添加候选模型数量（非空子集数）
for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 4. 固定默认超参数 ==========================
default_params <- list(
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  gamma = 0,
  min_child_weight = 1,
  objective = "multi:softprob",
  eval_metric = "merror"
  # num_class 将在训练时动态添加
)

# ========================== 5. 辅助函数定义 ==========================

# 5.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 5.2 生成所有非空子集（返回列表，每个元素为模态向量）
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 5.3 训练单个候选模型（返回测试概率、OOF概率、NLL、特征数等）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123) {
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  params$num_class <- length(unique(y_train))
  
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  oof_prob <- cv$pred
  
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 5.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 5.5 评估指标计算（返回指标向量和混淆矩阵）
calc_metrics <- function(prob, true_y) {
  n_test <- length(true_y)
  pred_class <- max.col(prob) - 1
  
  acc <- mean(pred_class == true_y)
  
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- confusionMatrix(pred_factor, true_factor)
  kappa <- cm$overall["Kappa"]
  cm_table <- cm$table
  
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  roc_auc_list <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_list[j] <- auc(roc_obj)
  }
  class_weights <- table(true_y) / n_test
  roc_auc_weighted <- sum(roc_auc_list * class_weights[as.character(0:(K-1))])
  
  pr_auc_list <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_list[j] <- pr$auc.integral
  }
  pr_auc_weighted <- sum(pr_auc_list * class_weights[as.character(0:(K-1))])
  
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  
  metrics <- c(accuracy = acc, kappa = kappa, roc_auc = roc_auc_weighted,
               pr_auc = pr_auc_weighted, logloss = logloss, mse = mse)
  
  return(list(metrics = metrics, cm = cm_table))
}

# 5.6 CV集成函数（基于OOF概率，二次规划）
ensemble_by_cv <- function(oof_probs, test_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for CV ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob = test_probs[[1]]))
  }
  
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        X_mat[row_idx, v] <- oof_probs[[v]][i, j]
      }
    }
  }
  
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_ensemble <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_ensemble <- prob_ensemble + w_opt[v] * test_probs[[v]]
  }
  
  return(list(weights = w_opt, prob = prob_ensemble))
}

# 5.7 KL损失集成函数（基于OOF概率，KL损失优化）
ensemble_by_kl <- function(oof_probs, test_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for KL ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob = test_probs[[1]]))
  }
  
  # KL损失函数
  kl_loss <- function(w, oof_list, y) {
    # w: 权重向量 (V)
    # oof_list: 每个候选模型的OOF概率列表 (每个元素 n_train x K)
    # y: 训练标签 (0-based)
    p_ensemble <- Reduce(`+`, lapply(seq_along(w), function(v) oof_list[[v]] * w[v]))
    idx <- cbind(1:n_train, y + 1)
    prob_true <- p_ensemble[idx]
    -mean(log(prob_true + 1e-15))
  }
  
  # 等式约束 sum(w) = 1
  eval_g_eq <- function(w, oof_list, y) sum(w) - 1
  
  # 初始值（均匀）
  w0 <- rep(1/V, V)
  
  # 使用 COBYLA 算法优化
  res <- nloptr(
    x0 = w0,
    eval_f = kl_loss,
    lb = rep(0, V),
    ub = rep(1, V),
    eval_g_eq = eval_g_eq,
    opts = list(algorithm = "NLOPT_LN_COBYLA", 
                maxeval = 1000, 
                ftol_rel = 1e-8),
    oof_list = oof_probs,
    y = y_train
  )
  
  if (res$status < 0) {
    warning("KL optimization failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- res$solution
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_ensemble <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_ensemble <- prob_ensemble + w_opt[v] * test_probs[[v]]
  }
  
  return(list(weights = w_opt, prob = prob_ensemble))
}

# ========================== 6. 外层30次随机划分 ==========================
set.seed(2026)
R <- 5  # 重复次数

method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV", "KL")
n_methods <- length(method_names)

# 初始化结果存储
results <- list()
weights_cv <- list()      # 存储CV方法的权重向量
weights_kl <- list()      # 存储KL方法的权重向量
cm_lists <- list()        # 存储混淆矩阵

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  
  results[[group_name]] <- list()
  for (m in method_names) {
    results[[group_name]][[m]] <- data.frame(
      accuracy = numeric(R),
      kappa = numeric(R),
      roc_auc = numeric(R),
      pr_auc = numeric(R),
      logloss = numeric(R),
      mse = numeric(R)
    )
  }
  
  weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  weights_kl[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  
  cm_lists[[group_name]] <- list()
  for (m in method_names) {
    cm_lists[[group_name]][[m]] <- vector("list", R)
  }
}

# 外层循环
for (r in 1:R) {
  cat("\n========== 第", r, "次划分 ==========\n")
  
  train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
  test_idx <- setdiff(1:nrow(x_numeric), train_idx)
  
  X_all <- x_numeric
  y_all <- y_num
  
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    modalities <- group$modalities
    n_models <- group$n_models
    
    subsets <- get_all_nonempty_subsets(modalities)
    
    candidates <- vector("list", n_models)
    valid_idx <- logical(n_models)
    
    for (s in 1:n_models) {
      sub_mod <- subsets[[s]]
      feature_names <- get_features_by_modalities(sub_mod)
      
      res <- tryCatch(
        train_candidate(X_all[train_idx, ], y_all[train_idx],
                        X_all[test_idx, ], feature_names,
                        params = default_params, seed = 123 + s),
        error = function(e) NULL
      )
      
      if (!is.null(res)) {
        candidates[[s]] <- res
        valid_idx[s] <- TRUE
      } else {
        candidates[[s]] <- NULL
        valid_idx[s] <- FALSE
      }
    }
    
    valid_candidates <- which(valid_idx)
    n_valid <- length(valid_candidates)
    
    if (n_valid == 0) {
      warning(paste("No valid candidate models for group", group_name, "in repetition", r))
      next
    }
    
    full_modality_str <- paste(sort(modalities), collapse = ",")
    full_idx <- which(sapply(subsets, function(x) paste(sort(x), collapse = ",")) == full_modality_str)
    if (!(full_idx %in% valid_candidates)) {
      warning("Full modality model is not valid, using first valid candidate for XGB baseline")
      full_idx <- valid_candidates[1]
    }
    
    # ===== 普通XGBoost =====
    prob_xgb <- candidates[[full_idx]]$test_prob
    metrics_xgb <- calc_metrics(prob_xgb, y_all[test_idx])
    results[[group_name]][["XGB"]][r, ] <- metrics_xgb$metrics
    cm_lists[[group_name]][["XGB"]][[r]] <- metrics_xgb$cm
    
    # ===== AIC 模型选择 =====
    aic_vals <- sapply(valid_candidates, function(i) {
      calc_aic(candidates[[i]]$n_features, candidates[[i]]$nll)
    })
    best_aic_idx <- valid_candidates[which.min(aic_vals)]
    prob_aic <- candidates[[best_aic_idx]]$test_prob
    metrics_aic <- calc_metrics(prob_aic, y_all[test_idx])
    results[[group_name]][["AIC"]][r, ] <- metrics_aic$metrics
    cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic$cm
    
    # ===== BIC 模型选择 =====
    n_train <- length(train_idx)
    bic_vals <- sapply(valid_candidates, function(i) {
      calc_bic(candidates[[i]]$n_features, n_train, candidates[[i]]$nll)
    })
    best_bic_idx <- valid_candidates[which.min(bic_vals)]
    prob_bic <- candidates[[best_bic_idx]]$test_prob
    metrics_bic <- calc_metrics(prob_bic, y_all[test_idx])
    results[[group_name]][["BIC"]][r, ] <- metrics_bic$metrics
    cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic$cm
    
    # ===== SAIC 模型平均 =====
    aic_min <- min(aic_vals)
    weights_saic <- exp(-0.5 * (aic_vals - aic_min))
    weights_saic <- weights_saic / sum(weights_saic)
    w_saic_full <- rep(0, n_models)
    w_saic_full[valid_candidates] <- weights_saic
    prob_saic <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
    for (idx in seq_along(valid_candidates)) {
      i <- valid_candidates[idx]
      prob_saic <- prob_saic + w_saic_full[i] * candidates[[i]]$test_prob
    }
    metrics_saic <- calc_metrics(prob_saic, y_all[test_idx])
    results[[group_name]][["SAIC"]][r, ] <- metrics_saic$metrics
    cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic$cm
    
    # ===== SBIC 模型平均 =====
    bic_min <- min(bic_vals)
    weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
    weights_sbic <- weights_sbic / sum(weights_sbic)
    w_sbic_full <- rep(0, n_models)
    w_sbic_full[valid_candidates] <- weights_sbic
    prob_sbic <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
    for (idx in seq_along(valid_candidates)) {
      i <- valid_candidates[idx]
      prob_sbic <- prob_sbic + w_sbic_full[i] * candidates[[i]]$test_prob
    }
    metrics_sbic <- calc_metrics(prob_sbic, y_all[test_idx])
    results[[group_name]][["SBIC"]][r, ] <- metrics_sbic$metrics
    cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic$cm
    
    # ===== CV 模型平均 =====
    oof_list <- lapply(valid_candidates, function(i) candidates[[i]]$oof_prob)
    test_list <- lapply(valid_candidates, function(i) candidates[[i]]$test_prob)
    
    if (length(oof_list) > 0) {
      cv_res <- ensemble_by_cv(oof_list, test_list, y_all[train_idx])
      prob_cv <- cv_res$prob
      w_cv_full <- rep(0, n_models)
      w_cv_full[valid_candidates] <- cv_res$weights
      weights_cv[[group_name]][r, ] <- w_cv_full
      
      metrics_cv <- calc_metrics(prob_cv, y_all[test_idx])
      results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
      cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    } else {
      # 无有效候选，用均匀权重和第一个模型（防御）
      warning("No valid candidates for CV, using first candidate with weight 1")
      w_cv_full <- rep(0, n_models)
      w_cv_full[valid_candidates[1]] <- 1
      weights_cv[[group_name]][r, ] <- w_cv_full
      prob_cv <- candidates[[valid_candidates[1]]]$test_prob
      metrics_cv <- calc_metrics(prob_cv, y_all[test_idx])
      results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
      cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    }
    
    # ===== KL 模型平均 =====
    if (length(oof_list) > 0) {
      kl_res <- ensemble_by_kl(oof_list, test_list, y_all[train_idx])
      prob_kl <- kl_res$prob
      w_kl_full <- rep(0, n_models)
      w_kl_full[valid_candidates] <- kl_res$weights
      weights_kl[[group_name]][r, ] <- w_kl_full
      
      metrics_kl <- calc_metrics(prob_kl, y_all[test_idx])
      results[[group_name]][["KL"]][r, ] <- metrics_kl$metrics
      cm_lists[[group_name]][["KL"]][[r]] <- metrics_kl$cm
    } else {
      warning("No valid candidates for KL, using first candidate with weight 1")
      w_kl_full <- rep(0, n_models)
      w_kl_full[valid_candidates[1]] <- 1
      weights_kl[[group_name]][r, ] <- w_kl_full
      prob_kl <- candidates[[valid_candidates[1]]]$test_prob
      metrics_kl <- calc_metrics(prob_kl, y_all[test_idx])
      results[[group_name]][["KL"]][r, ] <- metrics_kl$metrics
      cm_lists[[group_name]][["KL"]][[r]] <- metrics_kl$cm
    }
    
  }  # 结束特征组循环
}  # 结束30次划分

# ========================== 7. 结果汇总 ==========================
summary_table <- data.frame()

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    row <- data.frame(
      Group = group_name,
      Method = m,
      Accuracy = paste0(round(mean(df$accuracy, na.rm = TRUE), 4), " ± ", 
                        round(sd(df$accuracy, na.rm = TRUE), 4)),
      Kappa = paste0(round(mean(df$kappa, na.rm = TRUE), 4), " ± ", 
                     round(sd(df$kappa, na.rm = TRUE), 4)),
      ROC_AUC = paste0(round(mean(df$roc_auc, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$roc_auc, na.rm = TRUE), 4)),
      PR_AUC = paste0(round(mean(df$pr_auc, na.rm = TRUE), 4), " ± ", 
                      round(sd(df$pr_auc, na.rm = TRUE), 4)),
      LogLoss = paste0(round(mean(df$logloss, na.rm = TRUE), 4), " ± ", 
                       round(sd(df$logloss, na.rm = TRUE), 4)),
      MSE = paste0(round(mean(df$mse, na.rm = TRUE), 4), " ± ", 
                   round(sd(df$mse, na.rm = TRUE), 4))
    )
    summary_table <- rbind(summary_table, row)
  }
}

write.csv(summary_table, "XGBoost_model_averaging_summary.csv", row.names = FALSE)

# ========================== 8. 可视化 ==========================

# 8.1 CV权重箱线图
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_cv[[group_name]]
  if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
    subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
    model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
    colnames(w_mat) <- model_names
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      filter(!is.na(Weight))
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "skyblue", outlier.shape = NA) +
      labs(title = paste("CV Weights Distribution -", group_name),
           x = "Feature Subset", y = "Weight") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("weights_cv_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
  }
}

# 8.2 KL权重箱线图
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_kl[[group_name]]
  if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
    subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
    model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
    colnames(w_mat) <- model_names
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      filter(!is.na(Weight))
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "lightgreen", outlier.shape = NA) +
      labs(title = paste("KL Weights Distribution -", group_name),
           x = "Feature Subset", y = "Weight") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("weights_kl_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
  }
}

# 8.3 性能指标箱线图
plot_data <- data.frame()
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  for (m in method_names) {
    df <- results[[group_name]][[m]]
    tmp <- df
    tmp$Group <- group_name
    tmp$Method <- m
    plot_data <- rbind(plot_data, tmp)
  }
}

metrics <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
metric_labels <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")

for (i in seq_along(metrics)) {
  met <- metrics[i]
  lab <- metric_labels[i]
  
  # 注意：使用 aes_string 避免 .data 兼容性问题
  p <- ggplot(plot_data, aes_string(x = "Method", y = met, fill = "Method")) +
    geom_boxplot() +
    facet_wrap(~ Group, nrow = 2, scales = "free_y") +
    labs(title = paste(lab, "by Feature Group and Method"),
         y = lab) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("boxplot_", met, ".png"), p, width = 14, height = 8)
}

# 8.4 平均混淆矩阵（以全特征组为例，为CV和KL方法绘制）
group_all <- feature_groups[[8]]$name

# CV方法
cm_list_cv <- cm_lists[[group_all]][["CV"]]
cm_list_cv <- cm_list_cv[!sapply(cm_list_cv, is.null)]
if (length(cm_list_cv) > 0) {
  avg_cm_cv <- Reduce(`+`, cm_list_cv) / length(cm_list_cv)
  
  # 按行归一化
  cm_row_norm <- sweep(avg_cm_cv, 1, rowSums(avg_cm_cv), "/")
  cm_row_norm[is.nan(cm_row_norm)] <- 0
  df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("CV: Row Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_CV_row_norm.png", p_row, width = 7, height = 6)
  
  # 按列归一化
  cm_col_norm <- sweep(avg_cm_cv, 2, colSums(avg_cm_cv), "/")
  cm_col_norm[is.nan(cm_col_norm)] <- 0
  df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("CV: Column Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_CV_col_norm.png", p_col, width = 7, height = 6)
}

# KL方法
cm_list_kl <- cm_lists[[group_all]][["KL"]]
cm_list_kl <- cm_list_kl[!sapply(cm_list_kl, is.null)]
if (length(cm_list_kl) > 0) {
  avg_cm_kl <- Reduce(`+`, cm_list_kl) / length(cm_list_kl)
  
  # 按行归一化
  cm_row_norm <- sweep(avg_cm_kl, 1, rowSums(avg_cm_kl), "/")
  cm_row_norm[is.nan(cm_row_norm)] <- 0
  df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("KL: Row Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_KL_row_norm.png", p_row, width = 7, height = 6)
  
  # 按列归一化
  cm_col_norm <- sweep(avg_cm_kl, 2, colSums(avg_cm_kl), "/")
  cm_col_norm[is.nan(cm_col_norm)] <- 0
  df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("KL: Column Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_KL_col_norm.png", p_col, width = 7, height = 6)
}

cat("\n所有结果已保存。\n")



# =============================================================================
# 基于XGBoost的乳腺癌PAM50亚型分类：模型选择与平均方法比较（特征子集版本）
# 外层：30次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（用于确定最佳迭代次数及CV/KL方法的OOF概率）
# 候选模型：每个特征组内模态的所有非空子集（固定默认超参数 + 最优超参数）
# 方法：普通XGBoost（全集），XGB+AIC，XGB+BIC，XGB+SAIC，XGB+SBIC，XGB+CV，XGB+KL
# =============================================================================

# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划（用于CV）
library(nloptr)       # 用于KL损失优化
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# ========================== 1. 数据预处理 ==========================
# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
data <- data_m8_5_metabric_108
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

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]

# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 4. 默认参数与参数调优 ==========================
default_params <- list(
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  gamma = 0,
  min_child_weight = 1,
  objective = "multi:softprob",
  eval_metric = "merror"
)

# ---------- 参数调优（基于全组学+全数据，避免泄露测试集） ----------
cat("\n========== 参数调优：使用全组学+全部数据进行5折CV ==========\n")
# 使用全组学特征（Clinical+CNV+SNV+mRNA）进行调优
full_modalities <- c("Clinical", "CNV", "SNV", "mRNA")
full_features <- c()
if ("Clinical" %in% full_modalities) full_features <- c(full_features, clinical_cols)
if ("CNV" %in% full_modalities) full_features <- c(full_features, cnv_cols)
if ("mRNA" %in% full_modalities) full_features <- c(full_features, mrna_cols)
if ("SNV" %in% full_modalities) full_features <- c(full_features, snv_cols)

X_full <- as.matrix(x_numeric[, full_features])
y_full <- y_num

# 创建调参网格
param_grid <- expand.grid(
  max_depth = c(3, 6, 9),
  eta = c(0.01, 0.1, 0.3),
  subsample = c(0.6, 0.8, 1.0),
  colsample_bytree = c(0.6, 0.8, 1.0),
  gamma = c(0, 0.1, 0.5),
  min_child_weight = c(1, 3, 5)
)
# 随机选取10组参数进行搜索（可增加）
set.seed(2026)
param_grid <- param_grid[sample(nrow(param_grid), 10), ]

best_params <- default_params
best_merror <- Inf

for (i in 1:nrow(param_grid)) {
  params <- default_params
  params$max_depth <- param_grid$max_depth[i]
  params$eta <- param_grid$eta[i]
  params$subsample <- param_grid$subsample[i]
  params$colsample_bytree <- param_grid$colsample_bytree[i]
  params$gamma <- param_grid$gamma[i]
  params$min_child_weight <- param_grid$min_child_weight[i]
  params$num_class <- K
  
  dtrain <- xgb.DMatrix(X_full, label = y_full)
  cv_result <- xgb.cv(
    params = params,
    data = dtrain,
    nrounds = 200,
    nfold = 5,
    early_stopping_rounds = 10,
    verbose = 0
  )
  merror <- min(cv_result$evaluation_log$test_merror_mean)
  if (merror < best_merror) {
    best_merror <- merror
    best_params <- params
    best_nrounds <- cv_result$best_iteration
  }
}
cat("最优参数:\n")
print(best_params)
cat("最优迭代次数:", best_nrounds, "\n")

# ========================== 5. 辅助函数定义 ==========================

# 5.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 5.2 生成所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 5.3 训练单个候选模型（支持参数选择）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123, nrounds = NULL) {
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  params$num_class <- K
  
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  if (!is.null(nrounds) && nrounds > 0) best_n <- nrounds  # 使用外部传入的最优迭代次数（用于调优后的模型）
  
  oof_prob <- cv$pred
  
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    train_prob = train_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 5.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 5.5 增强版评估指标计算函数（21个指标）
calc_metrics <- function(prob, true_y) {
  n_test <- length(true_y)
  K <- ncol(prob)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # 混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- table(pred_factor, true_factor)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  # Kappa
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  # One-hot 编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ========== ROC-AUC ==========
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  # 微平均 ROC-AUC
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(prob)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  # 加权平均 ROC-AUC（原 roc_auc 保留为加权平均）
  class_weights <- table(true_y) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== PR-AUC ==========
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  
  # 微平均 PR-AUC
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  
  # 加权平均 PR-AUC（原 pr_auc 保留为加权平均）
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== 按类别指标 ==========
  precision_per_class <- numeric(K)
  recall_per_class <- numeric(K)
  specificity_per_class <- numeric(K)
  f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    
    precision <- ifelse(tp+fp > 0, tp / (tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp / (tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn / (tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2 * precision * recall / (precision+recall), 0)
    
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  # 宏平均
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  # 加权平均
  class_weights_vec <- as.vector(class_weights[as.character(0:(K-1))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  # ========== MCC ==========
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator / denominator, 0)
  
  # ========== Hamming Loss ==========
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  # ========== LogLoss, MSE, Brier ==========
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  brier_score <- mse
  
  # 构建返回向量
  metrics <- c(
    accuracy = acc,
    kappa = kappa,
    roc_auc = weighted_roc_auc,
    pr_auc = weighted_pr_auc,
    logloss = logloss,
    mse = mse,
    roc_auc_macro = macro_roc_auc,
    roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc,
    pr_auc_micro = micro_pr_auc,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1,
    macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean,
    weighted_precision = weighted_precision,
    weighted_recall = weighted_recall,
    weighted_f1 = weighted_f1,
    mcc = mcc,
    hamming_loss = hamming_loss,
    brier_score = brier_score
  )
  
  return(list(metrics = metrics, cm = cm))
}

# 5.6 CV集成函数（返回训练概率）
ensemble_by_cv <- function(oof_probs, test_probs, train_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for CV ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob_test = test_probs[[1]], prob_train = train_probs[[1]]))
  }
  
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        X_mat[row_idx, v] <- oof_probs[[v]][i, j]
      }
    }
  }
  
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_test <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  prob_train <- matrix(0, nrow = nrow(train_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_test <- prob_test + w_opt[v] * test_probs[[v]]
    prob_train <- prob_train + w_opt[v] * train_probs[[v]]
  }
  
  return(list(weights = w_opt, prob_test = prob_test, prob_train = prob_train))
}

# 5.7 KL损失集成函数（返回训练概率）
ensemble_by_kl <- function(oof_probs, test_probs, train_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for KL ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob_test = test_probs[[1]], prob_train = train_probs[[1]]))
  }
  
  kl_loss <- function(w, oof_list, y) {
    p_ensemble <- Reduce(`+`, lapply(seq_along(w), function(v) oof_list[[v]] * w[v]))
    idx <- cbind(1:n_train, y + 1)
    prob_true <- p_ensemble[idx]
    -mean(log(prob_true + 1e-15))
  }
  
  eval_g_eq <- function(w, oof_list, y) sum(w) - 1
  
  w0 <- rep(1/V, V)
  
  res <- nloptr(
    x0 = w0,
    eval_f = kl_loss,
    lb = rep(0, V),
    ub = rep(1, V),
    eval_g_eq = eval_g_eq,
    opts = list(algorithm = "NLOPT_LN_COBYLA", 
                maxeval = 1000, 
                ftol_rel = 1e-8),
    oof_list = oof_probs,
    y = y_train
  )
  
  if (res$status < 0) {
    warning("KL optimization failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- res$solution
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_test <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  prob_train <- matrix(0, nrow = nrow(train_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_test <- prob_test + w_opt[v] * test_probs[[v]]
    prob_train <- prob_train + w_opt[v] * train_probs[[v]]
  }
  
  return(list(weights = w_opt, prob_test = prob_test, prob_train = prob_train))
}

# ========================== 6. 外层30次随机划分 ==========================
set.seed(2026)
R <- 5  # 重复次数

method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV", "KL")
n_methods <- length(method_names)

# 定义所有指标名称（21个）
metric_names <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                  "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                  "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                  "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                  "mcc", "hamming_loss", "brier_score")

# 初始化结果存储（分为默认参数和调优参数两组）
param_configs <- list(
  list(name = "default", params = default_params, nrounds = NULL),
  list(name = "tuned", params = best_params, nrounds = best_nrounds)
)

for (pc in param_configs) {
  cfg_name <- pc$name
  cat("\n========== 参数配置:", cfg_name, " ==========\n")
  params_use <- pc$params
  nrounds_use <- pc$nrounds
  
  results <- list()
  train_results <- list()   # 过拟合检验用
  diff_results <- list()
  weights_cv <- list()
  weights_kl <- list()
  cm_lists <- list()
  
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    
    results[[group_name]] <- list()
    train_results[[group_name]] <- list()
    diff_results[[group_name]] <- list()
    for (m in method_names) {
      results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(results[[group_name]][[m]]) <- metric_names
      train_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(train_results[[group_name]][[m]]) <- metric_names
      diff_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(diff_results[[group_name]][[m]]) <- metric_names
    }
    
    weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
    weights_kl[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
    
    cm_lists[[group_name]] <- list()
    for (m in method_names) {
      cm_lists[[group_name]][[m]] <- vector("list", R)
    }
  }
  
  # 外层循环
  for (r in 1:R) {
    set.seed(r * 12345)  # 每次重复使用不同种子
    cat("\n  ", cfg_name, " | 第", r, "次划分\n")
    
    train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
    test_idx <- setdiff(1:nrow(x_numeric), train_idx)
    
    X_all <- x_numeric
    y_all <- y_num
    
    for (g in seq_along(feature_groups)) {
      group <- feature_groups[[g]]
      group_name <- group$name
      modalities <- group$modalities
      n_models <- group$n_models
      
      subsets <- get_all_nonempty_subsets(modalities)
      
      candidates <- vector("list", n_models)
      valid_idx <- logical(n_models)
      
      for (s in 1:n_models) {
        sub_mod <- subsets[[s]]
        feature_names <- get_features_by_modalities(sub_mod)
        
        res <- tryCatch(
          train_candidate(X_all[train_idx, ], y_all[train_idx],
                          X_all[test_idx, ], feature_names,
                          params = params_use, seed = 123 + s, nrounds = nrounds_use),
          error = function(e) NULL
        )
        
        if (!is.null(res)) {
          candidates[[s]] <- res
          valid_idx[s] <- TRUE
        } else {
          candidates[[s]] <- NULL
          valid_idx[s] <- FALSE
        }
      }
      
      valid_candidates <- which(valid_idx)
      n_valid <- length(valid_candidates)
      
      if (n_valid == 0) {
        warning(paste("No valid candidate models for group", group_name, "in repetition", r))
        next
      }
      
      full_modality_str <- paste(sort(modalities), collapse = ",")
      full_idx <- which(sapply(subsets, function(x) paste(sort(x), collapse = ",")) == full_modality_str)
      if (!(full_idx %in% valid_candidates)) {
        warning("Full modality model is not valid, using first valid candidate for XGB baseline")
        full_idx <- valid_candidates[1]
      }
      
      # ===== 普通XGBoost =====
      prob_xgb <- candidates[[full_idx]]$test_prob
      metrics_xgb_test <- calc_metrics(prob_xgb, y_all[test_idx])
      results[[group_name]][["XGB"]][r, ] <- metrics_xgb_test$metrics
      cm_lists[[group_name]][["XGB"]][[r]] <- metrics_xgb_test$cm
      
      prob_xgb_train <- candidates[[full_idx]]$train_prob
      metrics_xgb_train <- calc_metrics(prob_xgb_train, y_all[train_idx])
      train_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics
      diff_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics - metrics_xgb_test$metrics
      
      # ===== AIC 模型选择 =====
      aic_vals <- sapply(valid_candidates, function(i) {
        calc_aic(candidates[[i]]$n_features, candidates[[i]]$nll)
      })
      best_aic_idx <- valid_candidates[which.min(aic_vals)]
      prob_aic <- candidates[[best_aic_idx]]$test_prob
      metrics_aic_test <- calc_metrics(prob_aic, y_all[test_idx])
      results[[group_name]][["AIC"]][r, ] <- metrics_aic_test$metrics
      cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic_test$cm
      
      prob_aic_train <- candidates[[best_aic_idx]]$train_prob
      metrics_aic_train <- calc_metrics(prob_aic_train, y_all[train_idx])
      train_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics
      diff_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics - metrics_aic_test$metrics
      
      # ===== BIC 模型选择 =====
      n_train <- length(train_idx)
      bic_vals <- sapply(valid_candidates, function(i) {
        calc_bic(candidates[[i]]$n_features, n_train, candidates[[i]]$nll)
      })
      best_bic_idx <- valid_candidates[which.min(bic_vals)]
      prob_bic <- candidates[[best_bic_idx]]$test_prob
      metrics_bic_test <- calc_metrics(prob_bic, y_all[test_idx])
      results[[group_name]][["BIC"]][r, ] <- metrics_bic_test$metrics
      cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic_test$cm
      
      prob_bic_train <- candidates[[best_bic_idx]]$train_prob
      metrics_bic_train <- calc_metrics(prob_bic_train, y_all[train_idx])
      train_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics
      diff_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics - metrics_bic_test$metrics
      
      # ===== SAIC 模型平均 =====
      aic_min <- min(aic_vals)
      weights_saic <- exp(-0.5 * (aic_vals - aic_min))
      weights_saic <- weights_saic / sum(weights_saic)
      w_saic_full <- rep(0, n_models)
      w_saic_full[valid_candidates] <- weights_saic
      prob_saic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_saic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_saic_test <- prob_saic_test + w_saic_full[i] * candidates[[i]]$test_prob
        prob_saic_train <- prob_saic_train + w_saic_full[i] * candidates[[i]]$train_prob
      }
      metrics_saic_test <- calc_metrics(prob_saic_test, y_all[test_idx])
      results[[group_name]][["SAIC"]][r, ] <- metrics_saic_test$metrics
      cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic_test$cm
      
      metrics_saic_train <- calc_metrics(prob_saic_train, y_all[train_idx])
      train_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics
      diff_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics - metrics_saic_test$metrics
      
      # ===== SBIC 模型平均 =====
      bic_min <- min(bic_vals)
      weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
      weights_sbic <- weights_sbic / sum(weights_sbic)
      w_sbic_full <- rep(0, n_models)
      w_sbic_full[valid_candidates] <- weights_sbic
      prob_sbic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_sbic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_sbic_test <- prob_sbic_test + w_sbic_full[i] * candidates[[i]]$test_prob
        prob_sbic_train <- prob_sbic_train + w_sbic_full[i] * candidates[[i]]$train_prob
      }
      metrics_sbic_test <- calc_metrics(prob_sbic_test, y_all[test_idx])
      results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_test$metrics
      cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic_test$cm
      
      metrics_sbic_train <- calc_metrics(prob_sbic_train, y_all[train_idx])
      train_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics
      diff_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics - metrics_sbic_test$metrics
      
      # ===== CV 模型平均 =====
      oof_list <- lapply(valid_candidates, function(i) candidates[[i]]$oof_prob)
      test_list <- lapply(valid_candidates, function(i) candidates[[i]]$test_prob)
      train_list <- lapply(valid_candidates, function(i) candidates[[i]]$train_prob)
      
      if (length(oof_list) > 0) {
        cv_res <- ensemble_by_cv(oof_list, test_list, train_list, y_all[train_idx])
        prob_cv_test <- cv_res$prob_test
        prob_cv_train <- cv_res$prob_train
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates] <- cv_res$weights
        weights_cv[[group_name]][r, ] <- w_cv_full
        
        metrics_cv_test <- calc_metrics(prob_cv_test, y_all[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_all[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      } else {
        warning("No valid candidates for CV, using first candidate with weight 1")
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates[1]] <- 1
        weights_cv[[group_name]][r, ] <- w_cv_full
        prob_cv_test <- candidates[[valid_candidates[1]]]$test_prob
        prob_cv_train <- candidates[[valid_candidates[1]]]$train_prob
        metrics_cv_test <- calc_metrics(prob_cv_test, y_all[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_all[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      }
      
      # ===== KL 模型平均 =====
      if (length(oof_list) > 0) {
        kl_res <- ensemble_by_kl(oof_list, test_list, train_list, y_all[train_idx])
        prob_kl_test <- kl_res$prob_test
        prob_kl_train <- kl_res$prob_train
        w_kl_full <- rep(0, n_models)
        w_kl_full[valid_candidates] <- kl_res$weights
        weights_kl[[group_name]][r, ] <- w_kl_full
        
        metrics_kl_test <- calc_metrics(prob_kl_test, y_all[test_idx])
        results[[group_name]][["KL"]][r, ] <- metrics_kl_test$metrics
        cm_lists[[group_name]][["KL"]][[r]] <- metrics_kl_test$cm
        
        metrics_kl_train <- calc_metrics(prob_kl_train, y_all[train_idx])
        train_results[[group_name]][["KL"]][r, ] <- metrics_kl_train$metrics
        diff_results[[group_name]][["KL"]][r, ] <- metrics_kl_train$metrics - metrics_kl_test$metrics
      } else {
        warning("No valid candidates for KL, using first candidate with weight 1")
        w_kl_full <- rep(0, n_models)
        w_kl_full[valid_candidates[1]] <- 1
        weights_kl[[group_name]][r, ] <- w_kl_full
        prob_kl_test <- candidates[[valid_candidates[1]]]$test_prob
        prob_kl_train <- candidates[[valid_candidates[1]]]$train_prob
        metrics_kl_test <- calc_metrics(prob_kl_test, y_all[test_idx])
        results[[group_name]][["KL"]][r, ] <- metrics_kl_test$metrics
        cm_lists[[group_name]][["KL"]][[r]] <- metrics_kl_test$cm
        
        metrics_kl_train <- calc_metrics(prob_kl_train, y_all[train_idx])
        train_results[[group_name]][["KL"]][r, ] <- metrics_kl_train$metrics
        diff_results[[group_name]][["KL"]][r, ] <- metrics_kl_train$metrics - metrics_kl_test$metrics
      }
      
    }  # 结束特征组循环
  }  # 结束外层循环
  
  # ========================== 7. 结果汇总（测试集） ==========================
  summary_table <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metric_names) {
        if (all(is.na(df[[met]]))) {
          row[[met]] <- "NA"
        } else {
          row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                               round(sd(df[[met]], na.rm = TRUE), 4))
        }
      }
      summary_table <- rbind(summary_table, row)
    }
  }
  write.csv(summary_table, paste0("XGBoost_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  # ========================== 8. 可视化（CV/KL权重、性能箱线图、混淆矩阵） ==========================
  # 8.1 CV权重箱线图（与原代码相同）
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    w_mat <- weights_cv[[group_name]]
    if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
      subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
      model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
      colnames(w_mat) <- model_names
      df_weights <- as.data.frame(w_mat) %>%
        pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
        filter(!is.na(Weight))
      p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
        geom_boxplot(fill = "skyblue", outlier.shape = NA) +
        labs(title = paste(cfg_name, "- CV Weights Distribution -", group_name),
             x = "Feature Subset", y = "Weight") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("weights_cv_", cfg_name, "_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
    }
  }
  
  # 8.2 KL权重箱线图
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    w_mat <- weights_kl[[group_name]]
    if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
      subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
      model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
      colnames(w_mat) <- model_names
      df_weights <- as.data.frame(w_mat) %>%
        pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
        filter(!is.na(Weight))
      p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
        geom_boxplot(fill = "lightgreen", outlier.shape = NA) +
        labs(title = paste(cfg_name, "- KL Weights Distribution -", group_name),
             x = "Feature Subset", y = "Weight") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("weights_kl_", cfg_name, "_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
    }
  }
  
  # 8.3 性能指标箱线图（21个指标，每个方法一个图，分面展示所有指标）
  plot_data <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      tmp <- df
      tmp$Group <- group_name
      tmp$Method <- m
      plot_data <- rbind(plot_data, tmp)
    }
  }
  
  group_order <- c("Clinical", "Clinical+CNV", "Clinical+SNV", "Clinical+CNV+SNV",
                   "Clinical+mRNA", "Clinical+CNV+mRNA", "Clinical+SNV+mRNA", 
                   "Clinical+CNV+SNV+mRNA")
  plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)
  
  # 定义需要绘制的指标（21个，但可只选主要部分，避免图太大，这里全部绘制）
  metrics_plot <- metric_names  # 全部21个
  
  for (m in method_names) {
    sub_data <- plot_data[plot_data$Method == m, ]
    sub_long <- sub_data %>%
      pivot_longer(cols = all_of(metrics_plot), names_to = "Metric", values_to = "Value")
    # 自定义指标显示名称（保持简洁）
    sub_long$Metric <- factor(sub_long$Metric, levels = metrics_plot, 
                              labels = c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                                         "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                                         "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                                         "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                                         "MCC", "Hamming", "Brier"))
    p <- ggplot(sub_long, aes(x = Group, y = Value, fill = Group)) +
      geom_boxplot(show.legend = FALSE) +
      facet_wrap(~ Metric, scales = "free_y", nrow = 3) +
      labs(title = paste(cfg_name, "- Method:", m, "- Performance Metrics across Feature Groups"),
           x = "Feature Group", y = "Value") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("method_", cfg_name, "_", m, "_all_metrics.png"), p, width = 16, height = 12)
  }
  
  # 8.4 平均混淆矩阵（全特征组，CV和KL方法）
  group_all <- feature_groups[[8]]$name
  for (ens_method in c("CV", "KL")) {
    cm_list <- cm_lists[[group_all]][[ens_method]]
    cm_list <- cm_list[!sapply(cm_list, is.null)]
    if (length(cm_list) > 0) {
      avg_cm <- Reduce(`+`, cm_list) / length(cm_list)
      
      # 按行归一化
      cm_row_norm <- sweep(avg_cm, 1, rowSums(avg_cm), "/")
      cm_row_norm[is.nan(cm_row_norm)] <- 0
      df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
      p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
        geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
        scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
        labs(title = paste(cfg_name, "-", ens_method, ": Row Normalized -", group_all),
             x = "Predicted Label", y = "True Label") +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p_row)
      ggsave(paste0("avg_cm_", cfg_name, "_", ens_method, "_row_norm.png"), p_row, width = 7, height = 6)
      
      # 按列归一化
      cm_col_norm <- sweep(avg_cm, 2, colSums(avg_cm), "/")
      cm_col_norm[is.nan(cm_col_norm)] <- 0
      df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
      p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
        geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
        scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
        labs(title = paste(cfg_name, "-", ens_method, ": Column Normalized -", group_all),
             x = "Predicted Label", y = "True Label") +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p_col)
      ggsave(paste0("avg_cm_", cfg_name, "_", ens_method, "_col_norm.png"), p_col, width = 7, height = 6)
    }
  }
  
  # ========================== 9. 过拟合检验（所有方法） ==========================
  cat("\n  ", cfg_name, " - 过拟合检验：训练集 vs 测试集性能对比\n")
  plot_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      test_df <- results[[group_name]][[m]]
      train_df <- train_results[[group_name]][[m]]
      
      test_df$Set <- "Test"
      train_df$Set <- "Train"
      test_df$Group <- group_name
      train_df$Group <- group_name
      test_df$Method <- m
      train_df$Method <- m
      
      plot_overfit <- rbind(plot_overfit, train_df, test_df)
    }
  }
  
  # 仅绘制6个主要指标避免图过多
  metrics_main <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
  metric_labels_main <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")
  
  for (m in method_names) {
    sub_data <- plot_overfit[plot_overfit$Method == m, ]
    for (i in seq_along(metrics_main)) {
      met <- metrics_main[i]
      lab <- metric_labels_main[i]
      p <- ggplot(sub_data, aes(x = Group, y = !!sym(met), fill = Set)) +
        geom_boxplot(position = position_dodge(0.8), alpha = 0.7) +
        labs(title = paste(cfg_name, "- Method:", m, "-", lab, "on Train vs Test"),
             x = "Feature Group", y = lab) +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("overfit_", cfg_name, "_", m, "_", met, ".png"), p, width = 12, height = 6)
    }
  }
  
  # 绘制差异箱线图
  plot_diff <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      df$Group <- group_name
      df$Method <- m
      plot_diff <- rbind(plot_diff, df)
    }
  }
  for (i in seq_along(metrics_main)) {
    met <- metrics_main[i]
    lab <- metric_labels_main[i]
    p <- ggplot(plot_diff, aes(x = Group, y = !!sym(met), fill = Method)) +
      geom_boxplot() +
      labs(title = paste(cfg_name, "- Train - Test Difference for", lab),
           x = "Feature Group", y = paste("Δ", lab)) +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("diff_", cfg_name, "_", met, ".png"), p, width = 12, height = 6)
  }
  
  # 输出差异汇总表
  summary_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metrics_main) {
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
  write.csv(summary_overfit, paste0("overfit_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  cat("\n  ", cfg_name, " 所有结果已保存。\n")
}

cat("\n全部完成。\n")





















# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划（用于CV）
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# ========================== 1. 数据预处理 ==========================
# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
data <-metabric_data_filtered_107_unscaled_5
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

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]

# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 4. 默认参数与参数调优（将调优移到外层循环内部，基于标准化后的训练集） ==========================
default_params <- list(
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  gamma = 0,
  min_child_weight = 1,
  objective = "multi:softprob",
  eval_metric = "merror"
)

# 创建调参网格（随机选取10组，可调整）
param_grid <- expand.grid(
  max_depth = c(3, 6, 9),
  eta = c(0.01, 0.1, 0.3),
  subsample = c(0.6, 0.8, 1.0),
  colsample_bytree = c(0.6, 0.8, 1.0),
  gamma = c(0, 0.1, 0.5),
  min_child_weight = c(1, 3, 5)
)
set.seed(2026)
param_grid <- param_grid[sample(nrow(param_grid), 10), ]

# ========================== 5. 辅助函数定义 ==========================

# 5.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 5.2 生成所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 5.3 训练单个候选模型（支持参数选择）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123, nrounds = NULL) {
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  params$num_class <- K
  
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  if (!is.null(nrounds) && nrounds > 0) best_n <- nrounds  # 使用外部传入的最优迭代次数（用于调优后的模型）
  
  oof_prob <- cv$pred
  
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    train_prob = train_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 5.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 5.5 增强版评估指标计算函数（21个指标）
calc_metrics <- function(prob, true_y) {
  n_test <- length(true_y)
  K <- ncol(prob)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # 混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- table(pred_factor, true_factor)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  # Kappa
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  # One-hot 编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ========== ROC-AUC ==========
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  # 微平均 ROC-AUC
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(prob)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  # 加权平均 ROC-AUC（原 roc_auc 保留为加权平均）
  class_weights <- table(true_y) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== PR-AUC ==========
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  
  # 微平均 PR-AUC
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  
  # 加权平均 PR-AUC（原 pr_auc 保留为加权平均）
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== 按类别指标 ==========
  precision_per_class <- numeric(K)
  recall_per_class <- numeric(K)
  specificity_per_class <- numeric(K)
  f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    
    precision <- ifelse(tp+fp > 0, tp / (tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp / (tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn / (tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2 * precision * recall / (precision+recall), 0)
    
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  # 宏平均
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  # 加权平均
  class_weights_vec <- as.vector(class_weights[as.character(0:(K-1))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  # ========== MCC ==========
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator / denominator, 0)
  
  # ========== Hamming Loss ==========
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  # ========== LogLoss, MSE, Brier ==========
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  brier_score <- mse
  
  # 构建返回向量
  metrics <- c(
    accuracy = acc,
    kappa = kappa,
    roc_auc = weighted_roc_auc,
    pr_auc = weighted_pr_auc,
    logloss = logloss,
    mse = mse,
    roc_auc_macro = macro_roc_auc,
    roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc,
    pr_auc_micro = micro_pr_auc,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1,
    macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean,
    weighted_precision = weighted_precision,
    weighted_recall = weighted_recall,
    weighted_f1 = weighted_f1,
    mcc = mcc,
    hamming_loss = hamming_loss,
    brier_score = brier_score
  )
  
  return(list(metrics = metrics, cm = cm))
}









# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划（用于CV）
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# ========================== 1. 数据预处理 ==========================
# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
data <-metabric_data_filtered_107_unscaled_5_c8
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

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]
print(cnv_cols)
print(snv_cols)
# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 4. 默认参数与参数调优（将调优移到外层循环内部，基于标准化后的训练集） ==========================
default_params <- list(
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  gamma = 0,
  min_child_weight = 1,
  objective = "multi:softprob",
  eval_metric = "merror"
)

# 创建调参网格（随机选取10组，可调整）
param_grid <- expand.grid(
  max_depth = c(3, 6, 9),
  eta = c(0.01, 0.1, 0.3),
  subsample = c(0.6, 0.8, 1.0),
  colsample_bytree = c(0.6, 0.8, 1.0),
  gamma = c(0, 0.1, 0.5),
  min_child_weight = c(1, 3, 5)
)
set.seed(2026)
param_grid <- param_grid[sample(nrow(param_grid), 10), ]

# ========================== 5. 辅助函数定义 ==========================

# 5.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 5.2 生成所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 5.3 训练单个候选模型（支持参数选择）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123, nrounds = NULL) {
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  params$num_class <- K
  
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  if (!is.null(nrounds) && nrounds > 0) best_n <- nrounds  # 使用外部传入的最优迭代次数（用于调优后的模型）
  
  oof_prob <- cv$pred
  
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    train_prob = train_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 5.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 5.5 增强版评估指标计算函数（21个指标）
calc_metrics <- function(prob, true_y) {
  n_test <- length(true_y)
  K <- ncol(prob)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # 混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- table(pred_factor, true_factor)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  # Kappa
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  # One-hot 编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ========== ROC-AUC ==========
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  # 微平均 ROC-AUC
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(prob)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  # 加权平均 ROC-AUC（原 roc_auc 保留为加权平均）
  class_weights <- table(true_y) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== PR-AUC ==========
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  
  # 微平均 PR-AUC
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  
  # 加权平均 PR-AUC（原 pr_auc 保留为加权平均）
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== 按类别指标 ==========
  precision_per_class <- numeric(K)
  recall_per_class <- numeric(K)
  specificity_per_class <- numeric(K)
  f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    
    precision <- ifelse(tp+fp > 0, tp / (tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp / (tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn / (tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2 * precision * recall / (precision+recall), 0)
    
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  # 宏平均
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  # 加权平均
  class_weights_vec <- as.vector(class_weights[as.character(0:(K-1))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  # ========== MCC ==========
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator / denominator, 0)
  
  # ========== Hamming Loss ==========
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  # ========== LogLoss, MSE, Brier ==========
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  brier_score <- mse
  
  # 构建返回向量
  metrics <- c(
    accuracy = acc,
    kappa = kappa,
    roc_auc = weighted_roc_auc,
    pr_auc = weighted_pr_auc,
    logloss = logloss,
    mse = mse,
    roc_auc_macro = macro_roc_auc,
    roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc,
    pr_auc_micro = micro_pr_auc,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1,
    macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean,
    weighted_precision = weighted_precision,
    weighted_recall = weighted_recall,
    weighted_f1 = weighted_f1,
    mcc = mcc,
    hamming_loss = hamming_loss,
    brier_score = brier_score
  )
  
  return(list(metrics = metrics, cm = cm))
}

# 5.6 CV集成函数（返回训练概率）
ensemble_by_cv <- function(oof_probs, test_probs, train_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for CV ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob_test = test_probs[[1]], prob_train = train_probs[[1]]))
  }
  
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        X_mat[row_idx, v] <- oof_probs[[v]][i, j]
      }
    }
  }
  
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_test <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  prob_train <- matrix(0, nrow = nrow(train_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_test <- prob_test + w_opt[v] * test_probs[[v]]
    prob_train <- prob_train + w_opt[v] * train_probs[[v]]
  }
  
  return(list(weights = w_opt, prob_test = prob_test, prob_train = prob_train))
}

# ========================== 6. 外层随机划分 ==========================
R <- 50 # 重复次数

method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV")  # 删除 KL
n_methods <- length(method_names)

# 定义所有指标名称（21个）
metric_names <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                  "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                  "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                  "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                  "mcc", "hamming_loss", "brier_score")

# 初始化结果存储（分为默认参数和调优参数两组，但调优参数将在第一次划分时确定）
param_configs <- list(
  list(name = "default", params = default_params, nrounds = NULL),
  list(name = "tuned", params = NULL, nrounds = NULL)  # 将在第一次划分时填充
)

# 存储最优参数（用于所有划分）
tuned_params <- NULL
tuned_nrounds <- NULL

for (pc in param_configs) {
  cfg_name <- pc$name
  
  # 如果是 tuned 配置且尚未获取最优参数，则在第一次划分时计算
  if (cfg_name == "tuned" && is.null(tuned_params)) {
    # 暂时跳过，等到第一次划分时计算
    next
  }
  
  # 对于 default 配置或 tuned 配置（已获得参数），执行实验
  cat("\n========== 参数配置:", cfg_name, " ==========\n")
  
  if (cfg_name == "tuned") {
    params_use <- tuned_params
    nrounds_use <- tuned_nrounds
  } else {
    params_use <- default_params
    nrounds_use <- NULL
  }
  
  results <- list()
  train_results <- list()   # 过拟合检验用
  diff_results <- list()
  weights_cv <- list()
  cm_lists <- list()
  
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    
    results[[group_name]] <- list()
    train_results[[group_name]] <- list()
    diff_results[[group_name]] <- list()
    for (m in method_names) {
      results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(results[[group_name]][[m]]) <- metric_names
      train_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(train_results[[group_name]][[m]]) <- metric_names
      diff_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(diff_results[[group_name]][[m]]) <- metric_names
    }
    
    weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
    
    cm_lists[[group_name]] <- list()
    for (m in method_names) {
      cm_lists[[group_name]][[m]] <- vector("list", R)
    }
  }
  
  # 外层循环
  for (r in 1:R) {
    set.seed(r * 12345)  # 每次重复使用不同种子
    cat("\n  ", cfg_name, " | 第", r, "次划分\n")
    
    # 划分训练集和测试集索引
    train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
    test_idx <- setdiff(1:nrow(x_numeric), train_idx)
    
    # ===== 修改点：基于训练集标准化所有特征 =====
    X_train_raw <- x_numeric[train_idx, , drop = FALSE]
    X_test_raw  <- x_numeric[test_idx, , drop = FALSE]
    
    # 计算训练集的均值和标准差（按列）
    train_mean <- apply(X_train_raw, 2, mean, na.rm = TRUE)
    train_sd   <- apply(X_train_raw, 2, sd, na.rm = TRUE)
    # 处理标准差为0的列（避免除以0）
    train_sd[train_sd == 0] <- 1
    
    # 标准化训练集和测试集
    X_train_scaled <- scale(X_train_raw, center = train_mean, scale = train_sd)
    X_test_scaled  <- scale(X_test_raw,  center = train_mean, scale = train_sd)
    
    # 转换为数据框，保持列名
    X_train_scaled <- as.data.frame(X_train_scaled)
    X_test_scaled  <- as.data.frame(X_test_scaled)
    colnames(X_train_scaled) <- colnames(x_numeric)
    colnames(X_test_scaled)  <- colnames(x_numeric)
    
    # 如果是第一次划分且配置为 tuned，进行参数调优（基于标准化后的训练集）
    if (cfg_name == "tuned" && r == 1) {
      cat("    开始参数调优（基于本次划分的训练集）...\n")
      
      # 使用全组学特征（Clinical+CNV+SNV+mRNA）进行调优
      full_modalities <- c("Clinical", "CNV", "SNV", "mRNA")
      full_features <- get_features_by_modalities(full_modalities)
      X_train_tune <- X_train_scaled[, full_features, drop = FALSE]
      y_train_tune <- y_num[train_idx]
      
      dtune <- xgb.DMatrix(as.matrix(X_train_tune), label = y_train_tune)
      
      best_merror <- Inf
      best_params_tmp <- default_params
      best_nrounds_tmp <- 200
      
      for (i in 1:nrow(param_grid)) {
        params <- default_params
        params$max_depth <- param_grid$max_depth[i]
        params$eta <- param_grid$eta[i]
        params$subsample <- param_grid$subsample[i]
        params$colsample_bytree <- param_grid$colsample_bytree[i]
        params$gamma <- param_grid$gamma[i]
        params$min_child_weight <- param_grid$min_child_weight[i]
        params$num_class <- K
        
        cv_result <- xgb.cv(
          params = params,
          data = dtune,
          nrounds = 200,
          nfold = 5,
          early_stopping_rounds = 10,
          verbose = 0
        )
        merror <- min(cv_result$evaluation_log$test_merror_mean)
        if (merror < best_merror) {
          best_merror <- merror
          best_params_tmp <- params
          best_nrounds_tmp <- cv_result$best_iteration
        }
      }
      tuned_params <- best_params_tmp
      tuned_nrounds <- best_nrounds_tmp
      cat("    最优参数:\n")
      print(tuned_params)
      cat("    最优迭代次数:", tuned_nrounds, "\n")
      
      # 更新当前使用的参数
      params_use <- tuned_params
      nrounds_use <- tuned_nrounds
    }
    
    # 现在 X_train_scaled, X_test_scaled 是标准化后的数据
    for (g in seq_along(feature_groups)) {
      group <- feature_groups[[g]]
      group_name <- group$name
      modalities <- group$modalities
      n_models <- group$n_models
      
      subsets <- get_all_nonempty_subsets(modalities)
      
      candidates <- vector("list", n_models)
      valid_idx <- logical(n_models)
      
      for (s in 1:n_models) {
        sub_mod <- subsets[[s]]
        feature_names <- get_features_by_modalities(sub_mod)
        
        res <- tryCatch(
          train_candidate(X_train_scaled, y_num[train_idx],
                          X_test_scaled, feature_names,
                          params = params_use, seed = 123 + s, nrounds = nrounds_use),
          error = function(e) NULL
        )
        
        if (!is.null(res)) {
          candidates[[s]] <- res
          valid_idx[s] <- TRUE
        } else {
          candidates[[s]] <- NULL
          valid_idx[s] <- FALSE
        }
      }
      
      valid_candidates <- which(valid_idx)
      n_valid <- length(valid_candidates)
      
      if (n_valid == 0) {
        warning(paste("No valid candidate models for group", group_name, "in repetition", r))
        next
      }
      
      full_modality_str <- paste(sort(modalities), collapse = ",")
      full_idx <- which(sapply(subsets, function(x) paste(sort(x), collapse = ",")) == full_modality_str)
      if (!(full_idx %in% valid_candidates)) {
        warning("Full modality model is not valid, using first valid candidate for XGB baseline")
        full_idx <- valid_candidates[1]
      }
      
      # ===== 普通XGBoost =====
      prob_xgb <- candidates[[full_idx]]$test_prob
      metrics_xgb_test <- calc_metrics(prob_xgb, y_num[test_idx])
      results[[group_name]][["XGB"]][r, ] <- metrics_xgb_test$metrics
      cm_lists[[group_name]][["XGB"]][[r]] <- metrics_xgb_test$cm
      
      prob_xgb_train <- candidates[[full_idx]]$train_prob
      metrics_xgb_train <- calc_metrics(prob_xgb_train, y_num[train_idx])
      train_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics
      diff_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics - metrics_xgb_test$metrics
      
      # ===== AIC 模型选择 =====
      aic_vals <- sapply(valid_candidates, function(i) {
        calc_aic(candidates[[i]]$n_features, candidates[[i]]$nll)
      })
      best_aic_idx <- valid_candidates[which.min(aic_vals)]
      prob_aic <- candidates[[best_aic_idx]]$test_prob
      metrics_aic_test <- calc_metrics(prob_aic, y_num[test_idx])
      results[[group_name]][["AIC"]][r, ] <- metrics_aic_test$metrics
      cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic_test$cm
      
      prob_aic_train <- candidates[[best_aic_idx]]$train_prob
      metrics_aic_train <- calc_metrics(prob_aic_train, y_num[train_idx])
      train_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics
      diff_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics - metrics_aic_test$metrics
      
      # ===== BIC 模型选择 =====
      n_train <- length(train_idx)
      bic_vals <- sapply(valid_candidates, function(i) {
        calc_bic(candidates[[i]]$n_features, n_train, candidates[[i]]$nll)
      })
      best_bic_idx <- valid_candidates[which.min(bic_vals)]
      prob_bic <- candidates[[best_bic_idx]]$test_prob
      metrics_bic_test <- calc_metrics(prob_bic, y_num[test_idx])
      results[[group_name]][["BIC"]][r, ] <- metrics_bic_test$metrics
      cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic_test$cm
      
      prob_bic_train <- candidates[[best_bic_idx]]$train_prob
      metrics_bic_train <- calc_metrics(prob_bic_train, y_num[train_idx])
      train_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics
      diff_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics - metrics_bic_test$metrics
      
      # ===== SAIC 模型平均 =====
      aic_min <- min(aic_vals)
      weights_saic <- exp(-0.5 * (aic_vals - aic_min))
      weights_saic <- weights_saic / sum(weights_saic)
      w_saic_full <- rep(0, n_models)
      w_saic_full[valid_candidates] <- weights_saic
      prob_saic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_saic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_saic_test <- prob_saic_test + w_saic_full[i] * candidates[[i]]$test_prob
        prob_saic_train <- prob_saic_train + w_saic_full[i] * candidates[[i]]$train_prob
      }
      metrics_saic_test <- calc_metrics(prob_saic_test, y_num[test_idx])
      results[[group_name]][["SAIC"]][r, ] <- metrics_saic_test$metrics
      cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic_test$cm
      
      metrics_saic_train <- calc_metrics(prob_saic_train, y_num[train_idx])
      train_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics
      diff_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics - metrics_saic_test$metrics
      
      # ===== SBIC 模型平均 =====
      bic_min <- min(bic_vals)
      weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
      weights_sbic <- weights_sbic / sum(weights_sbic)
      w_sbic_full <- rep(0, n_models)
      w_sbic_full[valid_candidates] <- weights_sbic
      prob_sbic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_sbic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_sbic_test <- prob_sbic_test + w_sbic_full[i] * candidates[[i]]$test_prob
        prob_sbic_train <- prob_sbic_train + w_sbic_full[i] * candidates[[i]]$train_prob
      }
      metrics_sbic_test <- calc_metrics(prob_sbic_test, y_num[test_idx])
      results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_test$metrics
      cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic_test$cm
      
      metrics_sbic_train <- calc_metrics(prob_sbic_train, y_num[train_idx])
      train_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics
      diff_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics - metrics_sbic_test$metrics
      
      # ===== CV 模型平均 =====
      oof_list <- lapply(valid_candidates, function(i) candidates[[i]]$oof_prob)
      test_list <- lapply(valid_candidates, function(i) candidates[[i]]$test_prob)
      train_list <- lapply(valid_candidates, function(i) candidates[[i]]$train_prob)
      
      if (length(oof_list) > 0) {
        cv_res <- ensemble_by_cv(oof_list, test_list, train_list, y_num[train_idx])
        prob_cv_test <- cv_res$prob_test
        prob_cv_train <- cv_res$prob_train
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates] <- cv_res$weights
        weights_cv[[group_name]][r, ] <- w_cv_full
        
        metrics_cv_test <- calc_metrics(prob_cv_test, y_num[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_num[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      } else {
        warning("No valid candidates for CV, using first candidate with weight 1")
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates[1]] <- 1
        weights_cv[[group_name]][r, ] <- w_cv_full
        prob_cv_test <- candidates[[valid_candidates[1]]]$test_prob
        prob_cv_train <- candidates[[valid_candidates[1]]]$train_prob
        metrics_cv_test <- calc_metrics(prob_cv_test, y_num[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_num[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      }
    }  # 结束特征组循环
  }  # 结束外层循环
  
  # ========================== 7. 结果汇总（测试集） ==========================
  summary_table <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metric_names) {
        if (all(is.na(df[[met]]))) {
          row[[met]] <- "NA"
        } else {
          row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                               round(sd(df[[met]], na.rm = TRUE), 4))
        }
      }
      summary_table <- rbind(summary_table, row)
    }
  }
  write.csv(summary_table, paste0("XGBoost_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  # ========================== 8. 可视化（CV权重、性能箱线图、混淆矩阵） ==========================
  # 8.1 CV权重箱线图
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    w_mat <- weights_cv[[group_name]]
    if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
      subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
      model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
      colnames(w_mat) <- model_names
      df_weights <- as.data.frame(w_mat) %>%
        pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
        filter(!is.na(Weight))
      p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
        geom_boxplot(fill = "skyblue", outlier.shape = NA) +
        labs(title = paste(cfg_name, "- CV Weights Distribution -", group_name),
             x = "Feature Subset", y = "Weight") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("weights_cv_", cfg_name, "_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
    }
  }
  
  # 8.2 性能指标箱线图（21个指标，每个方法一个图，分面展示所有指标）
  plot_data <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      tmp <- df
      tmp$Group <- group_name
      tmp$Method <- m
      plot_data <- rbind(plot_data, tmp)
    }
  }
  
  group_order <- c("Clinical", "Clinical+CNV", "Clinical+SNV", "Clinical+CNV+SNV",
                   "Clinical+mRNA", "Clinical+CNV+mRNA", "Clinical+SNV+mRNA", 
                   "Clinical+CNV+SNV+mRNA")
  plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)
  
  # 定义需要绘制的指标（21个）
  metrics_plot <- metric_names
  
  for (m in method_names) {
    sub_data <- plot_data[plot_data$Method == m, ]
    sub_long <- sub_data %>%
      pivot_longer(cols = all_of(metrics_plot), names_to = "Metric", values_to = "Value")
    # 自定义指标显示名称（保持简洁）
    sub_long$Metric <- factor(sub_long$Metric, levels = metrics_plot, 
                              labels = c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                                         "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                                         "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                                         "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                                         "MCC", "Hamming", "Brier"))
    p <- ggplot(sub_long, aes(x = Group, y = Value, fill = Group)) +
      geom_boxplot(show.legend = FALSE) +
      facet_wrap(~ Metric, scales = "free_y", nrow = 3) +
      labs(title = paste(cfg_name, "- Method:", m, "- Performance Metrics across Feature Groups"),
           x = "Feature Group", y = "Value") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("method_", cfg_name, "_", m, "_all_metrics.png"), p, width = 16, height = 12)
  }
  
  # 8.3 平均混淆矩阵（全特征组，CV方法）
  group_all <- feature_groups[[8]]$name
  cm_list_cv <- cm_lists[[group_all]][["CV"]]
  cm_list_cv <- cm_list_cv[!sapply(cm_list_cv, is.null)]
  if (length(cm_list_cv) > 0) {
    avg_cm <- Reduce(`+`, cm_list_cv) / length(cm_list_cv)
    
    # 按行归一化
    cm_row_norm <- sweep(avg_cm, 1, rowSums(avg_cm), "/")
    cm_row_norm[is.nan(cm_row_norm)] <- 0
    df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
    p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
      geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
      scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
      labs(title = paste(cfg_name, "- CV: Row Normalized -", group_all),
           x = "Predicted Label", y = "True Label") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p_row)
    ggsave(paste0("avg_cm_", cfg_name, "_CV_row_norm.png"), p_row, width = 7, height = 6)
    
    # 按列归一化
    cm_col_norm <- sweep(avg_cm, 2, colSums(avg_cm), "/")
    cm_col_norm[is.nan(cm_col_norm)] <- 0
    df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
    p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
      geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
      scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
      labs(title = paste(cfg_name, "- CV: Column Normalized -", group_all),
           x = "Predicted Label", y = "True Label") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p_col)
    ggsave(paste0("avg_cm_", cfg_name, "_CV_col_norm.png"), p_col, width = 7, height = 6)
  }
  
  # ========================== 9. 过拟合检验（所有方法） ==========================
  cat("\n  ", cfg_name, " - 过拟合检验：训练集 vs 测试集性能对比\n")
  plot_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      test_df <- results[[group_name]][[m]]
      train_df <- train_results[[group_name]][[m]]
      
      test_df$Set <- "Test"
      train_df$Set <- "Train"
      test_df$Group <- group_name
      train_df$Group <- group_name
      test_df$Method <- m
      train_df$Method <- m
      
      plot_overfit <- rbind(plot_overfit, train_df, test_df)
    }
  }
  
  # 仅绘制6个主要指标避免图过多
  metrics_main <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
  metric_labels_main <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")
  
  for (m in method_names) {
    sub_data <- plot_overfit[plot_overfit$Method == m, ]
    for (i in seq_along(metrics_main)) {
      met <- metrics_main[i]
      lab <- metric_labels_main[i]
      p <- ggplot(sub_data, aes(x = Group, y = !!sym(met), fill = Set)) +
        geom_boxplot(position = position_dodge(0.8), alpha = 0.7) +
        labs(title = paste(cfg_name, "- Method:", m, "-", lab, "on Train vs Test"),
             x = "Feature Group", y = lab) +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("overfit_", cfg_name, "_", m, "_", met, ".png"), p, width = 12, height = 6)
    }
  }
  
  # 绘制差异箱线图
  plot_diff <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      df$Group <- group_name
      df$Method <- m
      plot_diff <- rbind(plot_diff, df)
    }
  }
  for (i in seq_along(metrics_main)) {
    met <- metrics_main[i]
    lab <- metric_labels_main[i]
    p <- ggplot(plot_diff, aes(x = Group, y = !!sym(met), fill = Method)) +
      geom_boxplot() +
      labs(title = paste(cfg_name, "- Train - Test Difference for", lab),
           x = "Feature Group", y = paste("Δ", lab)) +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("diff_", cfg_name, "_", met, ".png"), p, width = 12, height = 6)
  }
  
  # 输出差异汇总表
  summary_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metrics_main) {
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
  write.csv(summary_overfit, paste0("overfit_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  cat("\n  ", cfg_name, " 所有结果已保存。\n")
}

cat("\n全部完成。\n")
 






# 加载必要包
library(xgboost)
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)         # 二次规划（用于CV）
library(reshape2)     # 混淆矩阵热图
library(gridExtra)    # 拼图

# ========================== 1. 数据预处理 ==========================
# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
data <- metabric_data_filtered_107_unscaled_5_c8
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

cnv_idx     <- 3:23 - 2
clinical_idx <- 24:29 - 2
mrna_idx    <- 30:79 - 2
snv_idx     <- 80:109 - 2

cnv_cols     <- all_features[cnv_idx]
clinical_cols <- all_features[clinical_idx]
mrna_cols    <- all_features[mrna_idx]
snv_cols     <- all_features[snv_idx]
print(cnv_cols)
print(snv_cols)

# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 4. 默认参数与参数调优 ==========================
default_params <- list(
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  gamma = 0,
  min_child_weight = 1,
  objective = "multi:softprob",
  eval_metric = "merror"
)

# 创建调参网格（随机选取10组，可调整）
param_grid <- expand.grid(
  max_depth = c(3, 6, 9),
  eta = c(0.01, 0.1, 0.3),
  subsample = c(0.6, 0.8, 1.0),
  colsample_bytree = c(0.6, 0.8, 1.0),
  gamma = c(0, 0.1, 0.5),
  min_child_weight = c(1, 3, 5)
)
set.seed(2026)
param_grid <- param_grid[sample(nrow(param_grid), 10), ]

# ========================== 5. 辅助函数定义 ==========================

# 5.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 5.2 生成所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 5.3 训练单个候选模型（支持参数选择）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123, nrounds = NULL) {
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  params$num_class <- K
  
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  if (!is.null(nrounds) && nrounds > 0) best_n <- nrounds  # 使用外部传入的最优迭代次数（用于调优后的模型）
  
  oof_prob <- cv$pred
  
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    train_prob = train_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 5.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 5.5 增强版评估指标计算函数（21个指标）
calc_metrics <- function(prob, true_y) {
  n_test <- length(true_y)
  K <- ncol(prob)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # 混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- table(pred_factor, true_factor)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  # Kappa
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  # One-hot 编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ========== ROC-AUC ==========
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  # 微平均 ROC-AUC
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(prob)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  # 加权平均 ROC-AUC（原 roc_auc 保留为加权平均）
  class_weights <- table(true_y) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== PR-AUC ==========
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  
  # 微平均 PR-AUC
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  
  # 加权平均 PR-AUC（原 pr_auc 保留为加权平均）
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== 按类别指标 ==========
  precision_per_class <- numeric(K)
  recall_per_class <- numeric(K)
  specificity_per_class <- numeric(K)
  f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    
    precision <- ifelse(tp+fp > 0, tp / (tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp / (tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn / (tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2 * precision * recall / (precision+recall), 0)
    
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  # 宏平均
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  # 加权平均
  class_weights_vec <- as.vector(class_weights[as.character(0:(K-1))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  # ========== MCC ==========
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator / denominator, 0)
  
  # ========== Hamming Loss ==========
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  # ========== LogLoss, MSE, Brier ==========
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  brier_score <- mse
  
  # 构建返回向量
  metrics <- c(
    accuracy = acc,
    kappa = kappa,
    roc_auc = weighted_roc_auc,
    pr_auc = weighted_pr_auc,
    logloss = logloss,
    mse = mse,
    roc_auc_macro = macro_roc_auc,
    roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc,
    pr_auc_micro = micro_pr_auc,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1,
    macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean,
    weighted_precision = weighted_precision,
    weighted_recall = weighted_recall,
    weighted_f1 = weighted_f1,
    mcc = mcc,
    hamming_loss = hamming_loss,
    brier_score = brier_score
  )
  
  return(list(metrics = metrics, cm = cm))
}

# 5.6 CV集成函数（返回训练概率）
ensemble_by_cv <- function(oof_probs, test_probs, train_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for CV ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob_test = test_probs[[1]], prob_train = train_probs[[1]]))
  }
  
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        X_mat[row_idx, v] <- oof_probs[[v]][i, j]
      }
    }
  }
  
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_test <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  prob_train <- matrix(0, nrow = nrow(train_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_test <- prob_test + w_opt[v] * test_probs[[v]]
    prob_train <- prob_train + w_opt[v] * train_probs[[v]]
  }
  
  return(list(weights = w_opt, prob_test = prob_test, prob_train = prob_train))
}

# ========================== 6. 外层随机划分 ==========================
R <- 3 # 重复次数

method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV")  # 删除 KL
n_methods <- length(method_names)

# 定义所有指标名称（21个）
metric_names <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                  "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                  "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                  "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                  "mcc", "hamming_loss", "brier_score")

# 初始化结果存储（分为默认参数和调优参数两组）
param_configs <- list(
  list(name = "default", params = default_params, nrounds = NULL),
  list(name = "tuned", params = NULL, nrounds = NULL)  # 将在第一次划分时填充
)

# 存储最优参数（用于所有划分）
tuned_params <- NULL
tuned_nrounds <- NULL

for (pc in param_configs) {
  cfg_name <- pc$name
  
  # 如果是 tuned 配置且尚未获取最优参数，则在第一次划分时计算
  if (cfg_name == "tuned" && is.null(tuned_params)) {
    # 暂时跳过，等到第一次划分时计算
    next
  }
  
  # 对于 default 配置或 tuned 配置（已获得参数），执行实验
  cat("\n========== 参数配置:", cfg_name, " ==========\n")
  
  if (cfg_name == "tuned") {
    params_use <- tuned_params
    nrounds_use <- tuned_nrounds
  } else {
    params_use <- default_params
    nrounds_use <- NULL
  }
  
  results <- list()
  train_results <- list()   # 过拟合检验用
  diff_results <- list()
  weights_cv <- list()
  cm_lists <- list()
  
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    
    results[[group_name]] <- list()
    train_results[[group_name]] <- list()
    diff_results[[group_name]] <- list()
    for (m in method_names) {
      results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(results[[group_name]][[m]]) <- metric_names
      train_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(train_results[[group_name]][[m]]) <- metric_names
      diff_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(diff_results[[group_name]][[m]]) <- metric_names
    }
    
    weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
    
    cm_lists[[group_name]] <- list()
    for (m in method_names) {
      cm_lists[[group_name]][[m]] <- vector("list", R)
    }
  }
  
  # 外层循环
  for (r in 1:R) {
    set.seed(r * 12345)  # 每次重复使用不同种子
    cat("\n  ", cfg_name, " | 第", r, "次划分\n")
    
    # 划分训练集和测试集索引
    train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
    test_idx <- setdiff(1:nrow(x_numeric), train_idx)
    
    # ========== 修改点：标准化（临床特征不进行标准化）==========
    X_train_raw <- x_numeric[train_idx, , drop = FALSE]
    X_test_raw  <- x_numeric[test_idx, , drop = FALSE]
    
    # 分离临床特征和其他特征
    clinical_feats <- clinical_cols
    other_feats <- setdiff(colnames(x_numeric), clinical_feats)
    
    # 处理临床特征：直接复制原始值
    X_train_clinical <- X_train_raw[, clinical_feats, drop = FALSE]
    X_test_clinical <- X_test_raw[, clinical_feats, drop = FALSE]
    
    # 处理其他特征：标准化
    if (length(other_feats) > 0) {
      X_train_other <- X_train_raw[, other_feats, drop = FALSE]
      X_test_other <- X_test_raw[, other_feats, drop = FALSE]
      
      # 计算训练集的均值和标准差（按列）
      train_mean_other <- apply(X_train_other, 2, mean, na.rm = TRUE)
      train_sd_other <- apply(X_train_other, 2, sd, na.rm = TRUE)
      train_sd_other[train_sd_other == 0] <- 1
      
      # 标准化
      X_train_other_scaled <- scale(X_train_other, center = train_mean_other, scale = train_sd_other)
      X_test_other_scaled <- scale(X_test_other, center = train_mean_other, scale = train_sd_other)
    } else {
      X_train_other_scaled <- NULL
      X_test_other_scaled <- NULL
    }
    
    # 合并临床特征和标准化后的其他特征
    if (length(other_feats) > 0) {
      X_train_scaled <- as.data.frame(cbind(X_train_clinical, X_train_other_scaled))
      X_test_scaled <- as.data.frame(cbind(X_test_clinical, X_test_other_scaled))
    } else {
      X_train_scaled <- as.data.frame(X_train_clinical)
      X_test_scaled <- as.data.frame(X_test_clinical)
    }
    
    # 确保列名正确
    colnames(X_train_scaled) <- c(clinical_feats, other_feats)
    colnames(X_test_scaled) <- c(clinical_feats, other_feats)
    # ========== 标准化修改结束 ==========
    
    # 如果是第一次划分且配置为 tuned，进行参数调优（基于标准化后的训练集）
    if (cfg_name == "tuned" && r == 1) {
      cat("    开始参数调优（基于本次划分的训练集）...\n")
      
      # 使用全组学特征（Clinical+CNV+SNV+mRNA）进行调优
      full_modalities <- c("Clinical", "CNV", "SNV", "mRNA")
      full_features <- get_features_by_modalities(full_modalities)
      X_train_tune <- X_train_scaled[, full_features, drop = FALSE]
      y_train_tune <- y_num[train_idx]
      
      dtune <- xgb.DMatrix(as.matrix(X_train_tune), label = y_train_tune)
      
      best_merror <- Inf
      best_params_tmp <- default_params
      best_nrounds_tmp <- 200
      
      for (i in 1:nrow(param_grid)) {
        params <- default_params
        params$max_depth <- param_grid$max_depth[i]
        params$eta <- param_grid$eta[i]
        params$subsample <- param_grid$subsample[i]
        params$colsample_bytree <- param_grid$colsample_bytree[i]
        params$gamma <- param_grid$gamma[i]
        params$min_child_weight <- param_grid$min_child_weight[i]
        params$num_class <- K
        
        cv_result <- xgb.cv(
          params = params,
          data = dtune,
          nrounds = 200,
          nfold = 5,
          early_stopping_rounds = 10,
          verbose = 0
        )
        merror <- min(cv_result$evaluation_log$test_merror_mean)
        if (merror < best_merror) {
          best_merror <- merror
          best_params_tmp <- params
          best_nrounds_tmp <- cv_result$best_iteration
        }
      }
      tuned_params <- best_params_tmp
      tuned_nrounds <- best_nrounds_tmp
      cat("    最优参数:\n")
      print(tuned_params)
      cat("    最优迭代次数:", tuned_nrounds, "\n")
      
      # 更新当前使用的参数
      params_use <- tuned_params
      nrounds_use <- tuned_nrounds
    }
    
    # 现在 X_train_scaled, X_test_scaled 是标准化后的数据（临床特征未缩放）
    for (g in seq_along(feature_groups)) {
      group <- feature_groups[[g]]
      group_name <- group$name
      modalities <- group$modalities
      n_models <- group$n_models
      
      subsets <- get_all_nonempty_subsets(modalities)
      
      candidates <- vector("list", n_models)
      valid_idx <- logical(n_models)
      
      for (s in 1:n_models) {
        sub_mod <- subsets[[s]]
        feature_names <- get_features_by_modalities(sub_mod)
        
        res <- tryCatch(
          train_candidate(X_train_scaled, y_num[train_idx],
                          X_test_scaled, feature_names,
                          params = params_use, seed = 123 + s, nrounds = nrounds_use),
          error = function(e) NULL
        )
        
        if (!is.null(res)) {
          candidates[[s]] <- res
          valid_idx[s] <- TRUE
        } else {
          candidates[[s]] <- NULL
          valid_idx[s] <- FALSE
        }
      }
      
      valid_candidates <- which(valid_idx)
      n_valid <- length(valid_candidates)
      
      if (n_valid == 0) {
        warning(paste("No valid candidate models for group", group_name, "in repetition", r))
        next
      }
      
      full_modality_str <- paste(sort(modalities), collapse = ",")
      full_idx <- which(sapply(subsets, function(x) paste(sort(x), collapse = ",")) == full_modality_str)
      if (!(full_idx %in% valid_candidates)) {
        warning("Full modality model is not valid, using first valid candidate for XGB baseline")
        full_idx <- valid_candidates[1]
      }
      
      # ===== 普通XGBoost =====
      prob_xgb <- candidates[[full_idx]]$test_prob
      metrics_xgb_test <- calc_metrics(prob_xgb, y_num[test_idx])
      results[[group_name]][["XGB"]][r, ] <- metrics_xgb_test$metrics
      cm_lists[[group_name]][["XGB"]][[r]] <- metrics_xgb_test$cm
      
      prob_xgb_train <- candidates[[full_idx]]$train_prob
      metrics_xgb_train <- calc_metrics(prob_xgb_train, y_num[train_idx])
      train_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics
      diff_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics - metrics_xgb_test$metrics
      
      # ===== AIC 模型选择 =====
      aic_vals <- sapply(valid_candidates, function(i) {
        calc_aic(candidates[[i]]$n_features, candidates[[i]]$nll)
      })
      best_aic_idx <- valid_candidates[which.min(aic_vals)]
      prob_aic <- candidates[[best_aic_idx]]$test_prob
      metrics_aic_test <- calc_metrics(prob_aic, y_num[test_idx])
      results[[group_name]][["AIC"]][r, ] <- metrics_aic_test$metrics
      cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic_test$cm
      
      prob_aic_train <- candidates[[best_aic_idx]]$train_prob
      metrics_aic_train <- calc_metrics(prob_aic_train, y_num[train_idx])
      train_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics
      diff_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics - metrics_aic_test$metrics
      
      # ===== BIC 模型选择 =====
      n_train <- length(train_idx)
      bic_vals <- sapply(valid_candidates, function(i) {
        calc_bic(candidates[[i]]$n_features, n_train, candidates[[i]]$nll)
      })
      best_bic_idx <- valid_candidates[which.min(bic_vals)]
      prob_bic <- candidates[[best_bic_idx]]$test_prob
      metrics_bic_test <- calc_metrics(prob_bic, y_num[test_idx])
      results[[group_name]][["BIC"]][r, ] <- metrics_bic_test$metrics
      cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic_test$cm
      
      prob_bic_train <- candidates[[best_bic_idx]]$train_prob
      metrics_bic_train <- calc_metrics(prob_bic_train, y_num[train_idx])
      train_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics
      diff_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics - metrics_bic_test$metrics
      
      # ===== SAIC 模型平均 =====
      aic_min <- min(aic_vals)
      weights_saic <- exp(-0.5 * (aic_vals - aic_min))
      weights_saic <- weights_saic / sum(weights_saic)
      w_saic_full <- rep(0, n_models)
      w_saic_full[valid_candidates] <- weights_saic
      prob_saic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_saic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_saic_test <- prob_saic_test + w_saic_full[i] * candidates[[i]]$test_prob
        prob_saic_train <- prob_saic_train + w_saic_full[i] * candidates[[i]]$train_prob
      }
      metrics_saic_test <- calc_metrics(prob_saic_test, y_num[test_idx])
      results[[group_name]][["SAIC"]][r, ] <- metrics_saic_test$metrics
      cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic_test$cm
      
      metrics_saic_train <- calc_metrics(prob_saic_train, y_num[train_idx])
      train_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics
      diff_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics - metrics_saic_test$metrics
      
      # ===== SBIC 模型平均 =====
      bic_min <- min(bic_vals)
      weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
      weights_sbic <- weights_sbic / sum(weights_sbic)
      w_sbic_full <- rep(0, n_models)
      w_sbic_full[valid_candidates] <- weights_sbic
      prob_sbic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_sbic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_sbic_test <- prob_sbic_test + w_sbic_full[i] * candidates[[i]]$test_prob
        prob_sbic_train <- prob_sbic_train + w_sbic_full[i] * candidates[[i]]$train_prob
      }
      metrics_sbic_test <- calc_metrics(prob_sbic_test, y_num[test_idx])
      results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_test$metrics
      cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic_test$cm
      
      metrics_sbic_train <- calc_metrics(prob_sbic_train, y_num[train_idx])
      train_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics
      diff_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics - metrics_sbic_test$metrics
      
      # ===== CV 模型平均 =====
      oof_list <- lapply(valid_candidates, function(i) candidates[[i]]$oof_prob)
      test_list <- lapply(valid_candidates, function(i) candidates[[i]]$test_prob)
      train_list <- lapply(valid_candidates, function(i) candidates[[i]]$train_prob)
      
      if (length(oof_list) > 0) {
        cv_res <- ensemble_by_cv(oof_list, test_list, train_list, y_num[train_idx])
        prob_cv_test <- cv_res$prob_test
        prob_cv_train <- cv_res$prob_train
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates] <- cv_res$weights
        weights_cv[[group_name]][r, ] <- w_cv_full
        
        metrics_cv_test <- calc_metrics(prob_cv_test, y_num[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_num[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      } else {
        warning("No valid candidates for CV, using first candidate with weight 1")
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates[1]] <- 1
        weights_cv[[group_name]][r, ] <- w_cv_full
        prob_cv_test <- candidates[[valid_candidates[1]]]$test_prob
        prob_cv_train <- candidates[[valid_candidates[1]]]$train_prob
        metrics_cv_test <- calc_metrics(prob_cv_test, y_num[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_num[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      }
    }  # 结束特征组循环
  }  # 结束外层循环
  
  # ========================== 7. 结果汇总（测试集） ==========================
  summary_table <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metric_names) {
        if (all(is.na(df[[met]]))) {
          row[[met]] <- "NA"
        } else {
          row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                               round(sd(df[[met]], na.rm = TRUE), 4))
        }
      }
      summary_table <- rbind(summary_table, row)
    }
  }
  write.csv(summary_table, paste0("XGBoost_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  # ========================== 8. 可视化（CV权重、性能箱线图、混淆矩阵） ==========================
  # 8.1 CV权重箱线图
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    w_mat <- weights_cv[[group_name]]
    if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
      subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
      model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
      colnames(w_mat) <- model_names
      df_weights <- as.data.frame(w_mat) %>%
        pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
        filter(!is.na(Weight))
      p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
        geom_boxplot(fill = "skyblue", outlier.shape = NA) +
        labs(title = paste(cfg_name, "- CV Weights Distribution -", group_name),
             x = "Feature Subset", y = "Weight") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("weights_cv_", cfg_name, "_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
    }
  }
  
  # 8.2 性能指标箱线图（21个指标，每个方法一个图，分面展示所有指标）
  plot_data <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      tmp <- df
      tmp$Group <- group_name
      tmp$Method <- m
      plot_data <- rbind(plot_data, tmp)
    }
  }
  
  group_order <- c("Clinical", "Clinical+CNV", "Clinical+SNV", "Clinical+CNV+SNV",
                   "Clinical+mRNA", "Clinical+CNV+mRNA", "Clinical+SNV+mRNA", 
                   "Clinical+CNV+SNV+mRNA")
  plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)
  
  # 定义需要绘制的指标（21个）
  metrics_plot <- metric_names
  
  for (m in method_names) {
    sub_data <- plot_data[plot_data$Method == m, ]
    sub_long <- sub_data %>%
      pivot_longer(cols = all_of(metrics_plot), names_to = "Metric", values_to = "Value")
    # 自定义指标显示名称（保持简洁）
    sub_long$Metric <- factor(sub_long$Metric, levels = metrics_plot, 
                              labels = c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                                         "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                                         "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                                         "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                                         "MCC", "Hamming", "Brier"))
    p <- ggplot(sub_long, aes(x = Group, y = Value, fill = Group)) +
      geom_boxplot(show.legend = FALSE) +
      facet_wrap(~ Metric, scales = "free_y", nrow = 3) +
      labs(title = paste(cfg_name, "- Method:", m, "- Performance Metrics across Feature Groups"),
           x = "Feature Group", y = "Value") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("method_", cfg_name, "_", m, "_all_metrics.png"), p, width = 16, height = 12)
  }
  
  # 8.3 平均混淆矩阵（全特征组，CV方法）
  group_all <- feature_groups[[8]]$name
  cm_list_cv <- cm_lists[[group_all]][["CV"]]
  cm_list_cv <- cm_list_cv[!sapply(cm_list_cv, is.null)]
  if (length(cm_list_cv) > 0) {
    avg_cm <- Reduce(`+`, cm_list_cv) / length(cm_list_cv)
    
    # 按行归一化
    cm_row_norm <- sweep(avg_cm, 1, rowSums(avg_cm), "/")
    cm_row_norm[is.nan(cm_row_norm)] <- 0
    df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
    p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
      geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
      scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
      labs(title = paste(cfg_name, "- CV: Row Normalized -", group_all),
           x = "Predicted Label", y = "True Label") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p_row)
    ggsave(paste0("avg_cm_", cfg_name, "_CV_row_norm.png"), p_row, width = 7, height = 6)
    
    # 按列归一化
    cm_col_norm <- sweep(avg_cm, 2, colSums(avg_cm), "/")
    cm_col_norm[is.nan(cm_col_norm)] <- 0
    df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
    p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
      geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
      scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
      labs(title = paste(cfg_name, "- CV: Column Normalized -", group_all),
           x = "Predicted Label", y = "True Label") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p_col)
    ggsave(paste0("avg_cm_", cfg_name, "_CV_col_norm.png"), p_col, width = 7, height = 6)
  }
  
  # ========================== 9. 过拟合检验（所有方法） ==========================
  cat("\n  ", cfg_name, " - 过拟合检验：训练集 vs 测试集性能对比\n")
  plot_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      test_df <- results[[group_name]][[m]]
      train_df <- train_results[[group_name]][[m]]
      
      test_df$Set <- "Test"
      train_df$Set <- "Train"
      test_df$Group <- group_name
      train_df$Group <- group_name
      test_df$Method <- m
      train_df$Method <- m
      
      plot_overfit <- rbind(plot_overfit, train_df, test_df)
    }
  }
  
  # 仅绘制6个主要指标避免图过多
  metrics_main <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
  metric_labels_main <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")
  
  for (m in method_names) {
    sub_data <- plot_overfit[plot_overfit$Method == m, ]
    for (i in seq_along(metrics_main)) {
      met <- metrics_main[i]
      lab <- metric_labels_main[i]
      p <- ggplot(sub_data, aes(x = Group, y = !!sym(met), fill = Set)) +
        geom_boxplot(position = position_dodge(0.8), alpha = 0.7) +
        labs(title = paste(cfg_name, "- Method:", m, "-", lab, "on Train vs Test"),
             x = "Feature Group", y = lab) +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("overfit_", cfg_name, "_", m, "_", met, ".png"), p, width = 12, height = 6)
    }
  }
  
  # 绘制差异箱线图
  plot_diff <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      df$Group <- group_name
      df$Method <- m
      plot_diff <- rbind(plot_diff, df)
    }
  }
  for (i in seq_along(metrics_main)) {
    met <- metrics_main[i]
    lab <- metric_labels_main[i]
    p <- ggplot(plot_diff, aes(x = Group, y = !!sym(met), fill = Method)) +
      geom_boxplot() +
      labs(title = paste(cfg_name, "- Train - Test Difference for", lab),
           x = "Feature Group", y = paste("Δ", lab)) +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("diff_", cfg_name, "_", met, ".png"), p, width = 12, height = 6)
  }
  
  # 输出差异汇总表
  summary_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metrics_main) {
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
  write.csv(summary_overfit, paste0("overfit_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  cat("\n  ", cfg_name, " 所有结果已保存。\n")
}

cat("\n全部完成。\n")




# ========================== 0. 加载必要的包 ==========================
library(xgboost)
library(caret)
library(pROC)
library(PRROC)
library(reshape2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(CVXR)

# 假设以下对象已存在（由前面的特征筛选步骤生成）：
# - clinical_cols, cnv_cols, mrna_cols, snv_cols: 各模态的特征名
# - x_numeric: 所有特征的数据框（样本×特征）
# - y_num: 标签（0-based 整数）
# - K: 类别数（PAM50 有 5 类）

# 如果这些对象不存在，请先运行你的特征筛选代码（此处略）

# ========================== 1. 定义特征组 ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = c("Clinical")),
  list(name = "Clinical+CNV",         modalities = c("Clinical", "CNV")),
  list(name = "Clinical+SNV",         modalities = c("Clinical", "SNV")),
  list(name = "Clinical+CNV+SNV",     modalities = c("Clinical", "CNV", "SNV")),
  list(name = "Clinical+mRNA",        modalities = c("Clinical", "mRNA")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("Clinical", "CNV", "mRNA")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("Clinical", "SNV", "mRNA")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("Clinical", "CNV", "SNV", "mRNA"))
)

for (i in seq_along(feature_groups)) {
  m <- length(feature_groups[[i]]$modalities)
  feature_groups[[i]]$n_models <- 2^m - 1
}

# ========================== 2. 默认参数（加强正则化） ==========================
default_params <- list(
  max_depth = 3,                 # 降低树深
  eta = 0.05,                    # 降低学习率
  subsample = 0.7,               # 降低采样比例
  colsample_bytree = 0.7,
  gamma = 0.1,                   # 分裂所需的最小损失下降
  min_child_weight = 3,          # 提高叶子节点最小样本权重
  reg_alpha = 0.1,               # L1 正则化（新增）
  reg_lambda = 2,                # L2 正则化（提高）
  objective = "multi:softprob",
  eval_metric = "merror"
)

# ========================== 3. 调参网格（加强正则化） ==========================
param_grid <- expand.grid(
  max_depth = c(2, 3, 4),
  eta = c(0.01, 0.05, 0.1),
  subsample = c(0.6, 0.7, 0.8),
  colsample_bytree = c(0.6, 0.7, 0.8),
  gamma = c(0, 0.1, 0.2),
  min_child_weight = c(3, 5, 7),
  reg_alpha = c(0, 0.1, 0.5),
  reg_lambda = c(1, 2, 3)
)
set.seed(2026)
param_grid <- param_grid[sample(nrow(param_grid), 10), ]

# ========================== 4. 辅助函数（保持不变） ==========================
# 4.1 获取模态对应的特征列
get_features_by_modalities <- function(modality_vec) {
  features <- c()
  if ("Clinical" %in% modality_vec) features <- c(features, clinical_cols)
  if ("CNV" %in% modality_vec) features <- c(features, cnv_cols)
  if ("mRNA" %in% modality_vec) features <- c(features, mrna_cols)
  if ("SNV" %in% modality_vec) features <- c(features, snv_cols)
  return(features)
}

# 4.2 生成所有非空子集
get_all_nonempty_subsets <- function(modalities) {
  n <- length(modalities)
  subsets <- list()
  for (len in 1:n) {
    comb <- combn(modalities, len, simplify = FALSE)
    subsets <- c(subsets, comb)
  }
  return(subsets)
}

# 4.3 训练单个候选模型（支持参数选择）
train_candidate <- function(X_train, y_train, X_test, feature_names, params, seed = 123, nrounds = NULL) {
  dtrain <- xgb.DMatrix(as.matrix(X_train[, feature_names, drop = FALSE]), label = y_train)
  dtest <- xgb.DMatrix(as.matrix(X_test[, feature_names, drop = FALSE]))
  
  params$num_class <- K
  
  set.seed(seed)
  cv <- tryCatch(
    xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 200,
      nfold = 5,
      early_stopping_rounds = 10,
      prediction = TRUE,
      verbose = 0
    ),
    error = function(e) NULL
  )
  
  if (is.null(cv) || is.null(cv$best_iteration) || cv$best_iteration == 0) {
    return(NULL)
  }
  
  best_n <- cv$best_iteration
  if (!is.null(nrounds) && nrounds > 0) best_n <- nrounds  # 使用外部传入的最优迭代次数（用于调优后的模型）
  
  oof_prob <- cv$pred
  
  model <- xgb.train(params, dtrain, nrounds = best_n, verbose = 0)
  test_prob <- predict(model, dtest, reshape = TRUE)
  train_prob <- predict(model, dtrain, reshape = TRUE)
  nll <- -sum(log(train_prob[cbind(1:nrow(X_train), y_train + 1)]))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = test_prob,
    oof_prob = oof_prob,
    train_prob = train_prob,
    best_n = best_n,
    nll = nll,
    n_features = n_features,
    model = model
  ))
}

# 4.4 计算AIC/BIC
calc_aic <- function(n_features, nll) {
  2 * n_features + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  n_features * log(n_train) + 2 * nll
}

# 4.5 增强版评估指标计算函数（21个指标，保持不变）
calc_metrics <- function(prob, true_y) {
  n_test <- length(true_y)
  K <- ncol(prob)
  pred_class <- max.col(prob) - 1
  
  # 准确率
  acc <- mean(pred_class == true_y)
  
  # 混淆矩阵
  pred_factor <- factor(pred_class, levels = 0:(K-1))
  true_factor <- factor(true_y, levels = 0:(K-1))
  cm <- table(pred_factor, true_factor)
  cm_mat <- as.matrix(cm)
  total <- sum(cm_mat)
  
  # Kappa
  po <- sum(diag(cm_mat)) / total
  pe <- sum(rowSums(cm_mat) * colSums(cm_mat)) / total^2
  kappa <- (po - pe) / (1 - pe)
  
  # One-hot 编码
  y_onehot <- model.matrix(~ factor(true_y) - 1)
  colnames(y_onehot) <- NULL
  
  # ========== ROC-AUC ==========
  roc_auc_per_class <- numeric(K)
  for (j in 1:K) {
    roc_obj <- roc(y_onehot[, j], prob[, j], quiet = TRUE, levels = c(0,1), direction = "<")
    roc_auc_per_class[j] <- auc(roc_obj)
  }
  macro_roc_auc <- mean(roc_auc_per_class)
  
  # 微平均 ROC-AUC
  flat_y <- as.vector(y_onehot)
  flat_prob <- as.vector(prob)
  micro_roc_obj <- roc(flat_y, flat_prob, quiet = TRUE, levels = c(0,1), direction = "<")
  micro_roc_auc <- auc(micro_roc_obj)
  
  # 加权平均 ROC-AUC（原 roc_auc 保留为加权平均）
  class_weights <- table(true_y) / n_test
  weighted_roc_auc <- sum(roc_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== PR-AUC ==========
  pr_auc_per_class <- numeric(K)
  for (j in 1:K) {
    pr <- pr.curve(scores.class0 = prob[, j], weights.class0 = y_onehot[, j], curve = FALSE)
    pr_auc_per_class[j] <- pr$auc.integral
  }
  macro_pr_auc <- mean(pr_auc_per_class)
  
  # 微平均 PR-AUC
  micro_pr <- pr.curve(scores.class0 = flat_prob, weights.class0 = flat_y, curve = FALSE)
  micro_pr_auc <- micro_pr$auc.integral
  
  # 加权平均 PR-AUC（原 pr_auc 保留为加权平均）
  weighted_pr_auc <- sum(pr_auc_per_class * class_weights[as.character(0:(K-1))])
  
  # ========== 按类别指标 ==========
  precision_per_class <- numeric(K)
  recall_per_class <- numeric(K)
  specificity_per_class <- numeric(K)
  f1_per_class <- numeric(K)
  for (j in 1:K) {
    tp <- cm_mat[j, j]
    fp <- sum(cm_mat[, j]) - tp
    fn <- sum(cm_mat[j, ]) - tp
    tn <- total - tp - fp - fn
    
    precision <- ifelse(tp+fp > 0, tp / (tp+fp), 0)
    recall <- ifelse(tp+fn > 0, tp / (tp+fn), 0)
    specificity <- ifelse(tn+fp > 0, tn / (tn+fp), 0)
    f1 <- ifelse(precision+recall > 0, 2 * precision * recall / (precision+recall), 0)
    
    precision_per_class[j] <- precision
    recall_per_class[j] <- recall
    specificity_per_class[j] <- specificity
    f1_per_class[j] <- f1
  }
  
  # 宏平均
  macro_precision <- mean(precision_per_class)
  macro_recall <- mean(recall_per_class)
  macro_f1 <- mean(f1_per_class)
  macro_specificity <- mean(specificity_per_class)
  macro_g_mean <- mean(sqrt(recall_per_class * specificity_per_class))
  
  # 加权平均
  class_weights_vec <- as.vector(class_weights[as.character(0:(K-1))])
  weighted_precision <- sum(precision_per_class * class_weights_vec)
  weighted_recall <- sum(recall_per_class * class_weights_vec)
  weighted_f1 <- sum(f1_per_class * class_weights_vec)
  
  # ========== MCC ==========
  p_k <- rowSums(cm_mat)
  t_k <- colSums(cm_mat)
  numerator <- total * sum(diag(cm_mat)) - sum(p_k * t_k)
  denominator <- sqrt((total^2 - sum(p_k^2)) * (total^2 - sum(t_k^2)))
  mcc <- ifelse(denominator > 0, numerator / denominator, 0)
  
  # ========== Hamming Loss ==========
  n_misclass <- sum(pred_class != true_y)
  hamming_loss <- (2 * n_misclass) / (n_test * K)
  
  # ========== LogLoss, MSE, Brier ==========
  logloss <- -mean(y_onehot * log(prob + 1e-15))
  mse <- mean((y_onehot - prob)^2)
  brier_score <- mse
  
  # 构建返回向量
  metrics <- c(
    accuracy = acc,
    kappa = kappa,
    roc_auc = weighted_roc_auc,
    pr_auc = weighted_pr_auc,
    logloss = logloss,
    mse = mse,
    roc_auc_macro = macro_roc_auc,
    roc_auc_micro = micro_roc_auc,
    pr_auc_macro = macro_pr_auc,
    pr_auc_micro = micro_pr_auc,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1,
    macro_specificity = macro_specificity,
    macro_g_mean = macro_g_mean,
    weighted_precision = weighted_precision,
    weighted_recall = weighted_recall,
    weighted_f1 = weighted_f1,
    mcc = mcc,
    hamming_loss = hamming_loss,
    brier_score = brier_score
  )
  
  return(list(metrics = metrics, cm = cm))
}

# 4.6 CV集成函数（返回训练概率）
ensemble_by_cv <- function(oof_probs, test_probs, train_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for CV ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob_test = test_probs[[1]], prob_train = train_probs[[1]]))
  }
  
  X_mat <- matrix(0, nrow = n_train * K, ncol = V)
  y_vec <- numeric(n_train * K)
  for (i in 1:n_train) {
    true_class <- y_train[i] + 1
    for (j in 1:K) {
      row_idx <- (i-1)*K + j
      y_vec[row_idx] <- ifelse(j == true_class, 1, 0)
      for (v in 1:V) {
        X_mat[row_idx, v] <- oof_probs[[v]][i, j]
      }
    }
  }
  
  w_var <- Variable(V)
  objective <- Minimize(sum_squares(X_mat %*% w_var - y_vec))
  constraints <- list(w_var >= 0, sum(w_var) == 1)
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  w_opt <- result$getValue(w_var)
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  prob_test <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  prob_train <- matrix(0, nrow = nrow(train_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_test <- prob_test + w_opt[v] * test_probs[[v]]
    prob_train <- prob_train + w_opt[v] * train_probs[[v]]
  }
  
  return(list(weights = w_opt, prob_test = prob_test, prob_train = prob_train))
}

# ========================== 5. 外层随机划分 ==========================
R <- 3 # 重复次数（可根据需要调整）

method_names <- c("XGB", "AIC", "BIC", "SAIC", "SBIC", "CV")  # 删除 KL
n_methods <- length(method_names)

# 定义所有指标名称（21个）
metric_names <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse",
                  "roc_auc_macro", "roc_auc_micro", "pr_auc_macro", "pr_auc_micro",
                  "macro_precision", "macro_recall", "macro_f1", "macro_specificity",
                  "macro_g_mean", "weighted_precision", "weighted_recall", "weighted_f1",
                  "mcc", "hamming_loss", "brier_score")

# 初始化结果存储（分为默认参数和调优参数两组）
param_configs <- list(
  list(name = "default", params = default_params, nrounds = NULL),
  list(name = "tuned", params = NULL, nrounds = NULL)  # 将在第一次划分时填充
)

# 存储最优参数（用于所有划分）
tuned_params <- NULL
tuned_nrounds <- NULL

for (pc in param_configs) {
  cfg_name <- pc$name
  
  # 如果是 tuned 配置且尚未获取最优参数，则在第一次划分时计算
  if (cfg_name == "tuned" && is.null(tuned_params)) {
    # 暂时跳过，等到第一次划分时计算
    next
  }
  
  # 对于 default 配置或 tuned 配置（已获得参数），执行实验
  cat("\n========== 参数配置:", cfg_name, " ==========\n")
  
  if (cfg_name == "tuned") {
    params_use <- tuned_params
    nrounds_use <- tuned_nrounds
  } else {
    params_use <- default_params
    nrounds_use <- NULL
  }
  
  results <- list()
  train_results <- list()   # 过拟合检验用
  diff_results <- list()
  weights_cv <- list()
  cm_lists <- list()
  
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    
    results[[group_name]] <- list()
    train_results[[group_name]] <- list()
    diff_results[[group_name]] <- list()
    for (m in method_names) {
      results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(results[[group_name]][[m]]) <- metric_names
      train_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(train_results[[group_name]][[m]]) <- metric_names
      diff_results[[group_name]][[m]] <- as.data.frame(matrix(NA, nrow = R, ncol = length(metric_names)))
      colnames(diff_results[[group_name]][[m]]) <- metric_names
    }
    
    weights_cv[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
    
    cm_lists[[group_name]] <- list()
    for (m in method_names) {
      cm_lists[[group_name]][[m]] <- vector("list", R)
    }
  }
  
  # 外层循环
  for (r in 1:R) {
    set.seed(r * 12345)  # 每次重复使用不同种子
    cat("\n  ", cfg_name, " | 第", r, "次划分\n")
    
    # 划分训练集和测试集索引
    train_idx <- createDataPartition(y_num, p = 0.8, list = FALSE)
    test_idx <- setdiff(1:nrow(x_numeric), train_idx)
    
    # ========== 标准化（临床特征不进行标准化）==========
    X_train_raw <- x_numeric[train_idx, , drop = FALSE]
    X_test_raw  <- x_numeric[test_idx, , drop = FALSE]
    
    # 分离临床特征和其他特征
    clinical_feats <- clinical_cols
    other_feats <- setdiff(colnames(x_numeric), clinical_feats)
    
    # 处理临床特征：直接复制原始值
    X_train_clinical <- X_train_raw[, clinical_feats, drop = FALSE]
    X_test_clinical <- X_test_raw[, clinical_feats, drop = FALSE]
    
    # 处理其他特征：标准化
    if (length(other_feats) > 0) {
      X_train_other <- X_train_raw[, other_feats, drop = FALSE]
      X_test_other <- X_test_raw[, other_feats, drop = FALSE]
      
      # 计算训练集的均值和标准差（按列）
      train_mean_other <- apply(X_train_other, 2, mean, na.rm = TRUE)
      train_sd_other <- apply(X_train_other, 2, sd, na.rm = TRUE)
      train_sd_other[train_sd_other == 0] <- 1
      
      # 标准化
      X_train_other_scaled <- scale(X_train_other, center = train_mean_other, scale = train_sd_other)
      X_test_other_scaled <- scale(X_test_other, center = train_mean_other, scale = train_sd_other)
    } else {
      X_train_other_scaled <- NULL
      X_test_other_scaled <- NULL
    }
    
    # 合并临床特征和标准化后的其他特征
    if (length(other_feats) > 0) {
      X_train_scaled <- as.data.frame(cbind(X_train_clinical, X_train_other_scaled))
      X_test_scaled <- as.data.frame(cbind(X_test_clinical, X_test_other_scaled))
    } else {
      X_train_scaled <- as.data.frame(X_train_clinical)
      X_test_scaled <- as.data.frame(X_test_clinical)
    }
    
    # 确保列名正确
    colnames(X_train_scaled) <- c(clinical_feats, other_feats)
    colnames(X_test_scaled) <- c(clinical_feats, other_feats)
    # ========== 标准化修改结束 ==========
    
    # 如果是第一次划分且配置为 tuned，进行参数调优（基于标准化后的训练集）
    if (cfg_name == "tuned" && r == 1) {
      cat("    开始参数调优（基于本次划分的训练集）...\n")
      
      # 使用全组学特征（Clinical+CNV+SNV+mRNA）进行调优
      full_modalities <- c("Clinical", "CNV", "SNV", "mRNA")
      full_features <- get_features_by_modalities(full_modalities)
      X_train_tune <- X_train_scaled[, full_features, drop = FALSE]
      y_train_tune <- y_num[train_idx]
      
      dtune <- xgb.DMatrix(as.matrix(X_train_tune), label = y_train_tune)
      
      best_merror <- Inf
      best_params_tmp <- default_params
      best_nrounds_tmp <- 200
      
      for (i in 1:nrow(param_grid)) {
        params <- default_params
        params$max_depth <- param_grid$max_depth[i]
        params$eta <- param_grid$eta[i]
        params$subsample <- param_grid$subsample[i]
        params$colsample_bytree <- param_grid$colsample_bytree[i]
        params$gamma <- param_grid$gamma[i]
        params$min_child_weight <- param_grid$min_child_weight[i]
        params$reg_alpha <- param_grid$reg_alpha[i]
        params$reg_lambda <- param_grid$reg_lambda[i]
        params$num_class <- K
        
        cv_result <- xgb.cv(
          params = params,
          data = dtune,
          nrounds = 200,
          nfold = 5,
          early_stopping_rounds = 10,
          verbose = 0
        )
        merror <- min(cv_result$evaluation_log$test_merror_mean)
        if (merror < best_merror) {
          best_merror <- merror
          best_params_tmp <- params
          best_nrounds_tmp <- cv_result$best_iteration
        }
      }
      tuned_params <- best_params_tmp
      tuned_nrounds <- best_nrounds_tmp
      cat("    最优参数:\n")
      print(tuned_params)
      cat("    最优迭代次数:", tuned_nrounds, "\n")
      
      # 更新当前使用的参数
      params_use <- tuned_params
      nrounds_use <- tuned_nrounds
    }
    
    # 现在 X_train_scaled, X_test_scaled 是标准化后的数据（临床特征未缩放）
    for (g in seq_along(feature_groups)) {
      group <- feature_groups[[g]]
      group_name <- group$name
      modalities <- group$modalities
      n_models <- group$n_models
      
      subsets <- get_all_nonempty_subsets(modalities)
      
      candidates <- vector("list", n_models)
      valid_idx <- logical(n_models)
      
      for (s in 1:n_models) {
        sub_mod <- subsets[[s]]
        feature_names <- get_features_by_modalities(sub_mod)
        
        res <- tryCatch(
          train_candidate(X_train_scaled, y_num[train_idx],
                          X_test_scaled, feature_names,
                          params = params_use, seed = 123 + s, nrounds = nrounds_use),
          error = function(e) NULL
        )
        
        if (!is.null(res)) {
          candidates[[s]] <- res
          valid_idx[s] <- TRUE
        } else {
          candidates[[s]] <- NULL
          valid_idx[s] <- FALSE
        }
      }
      
      valid_candidates <- which(valid_idx)
      n_valid <- length(valid_candidates)
      
      if (n_valid == 0) {
        warning(paste("No valid candidate models for group", group_name, "in repetition", r))
        next
      }
      
      full_modality_str <- paste(sort(modalities), collapse = ",")
      full_idx <- which(sapply(subsets, function(x) paste(sort(x), collapse = ",")) == full_modality_str)
      if (!(full_idx %in% valid_candidates)) {
        warning("Full modality model is not valid, using first valid candidate for XGB baseline")
        full_idx <- valid_candidates[1]
      }
      
      # ===== 普通XGBoost =====
      prob_xgb <- candidates[[full_idx]]$test_prob
      metrics_xgb_test <- calc_metrics(prob_xgb, y_num[test_idx])
      results[[group_name]][["XGB"]][r, ] <- metrics_xgb_test$metrics
      cm_lists[[group_name]][["XGB"]][[r]] <- metrics_xgb_test$cm
      
      prob_xgb_train <- candidates[[full_idx]]$train_prob
      metrics_xgb_train <- calc_metrics(prob_xgb_train, y_num[train_idx])
      train_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics
      diff_results[[group_name]][["XGB"]][r, ] <- metrics_xgb_train$metrics - metrics_xgb_test$metrics
      
      # ===== AIC 模型选择 =====
      aic_vals <- sapply(valid_candidates, function(i) {
        calc_aic(candidates[[i]]$n_features, candidates[[i]]$nll)
      })
      best_aic_idx <- valid_candidates[which.min(aic_vals)]
      prob_aic <- candidates[[best_aic_idx]]$test_prob
      metrics_aic_test <- calc_metrics(prob_aic, y_num[test_idx])
      results[[group_name]][["AIC"]][r, ] <- metrics_aic_test$metrics
      cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic_test$cm
      
      prob_aic_train <- candidates[[best_aic_idx]]$train_prob
      metrics_aic_train <- calc_metrics(prob_aic_train, y_num[train_idx])
      train_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics
      diff_results[[group_name]][["AIC"]][r, ] <- metrics_aic_train$metrics - metrics_aic_test$metrics
      
      # ===== BIC 模型选择 =====
      n_train <- length(train_idx)
      bic_vals <- sapply(valid_candidates, function(i) {
        calc_bic(candidates[[i]]$n_features, n_train, candidates[[i]]$nll)
      })
      best_bic_idx <- valid_candidates[which.min(bic_vals)]
      prob_bic <- candidates[[best_bic_idx]]$test_prob
      metrics_bic_test <- calc_metrics(prob_bic, y_num[test_idx])
      results[[group_name]][["BIC"]][r, ] <- metrics_bic_test$metrics
      cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic_test$cm
      
      prob_bic_train <- candidates[[best_bic_idx]]$train_prob
      metrics_bic_train <- calc_metrics(prob_bic_train, y_num[train_idx])
      train_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics
      diff_results[[group_name]][["BIC"]][r, ] <- metrics_bic_train$metrics - metrics_bic_test$metrics
      
      # ===== SAIC 模型平均 =====
      aic_min <- min(aic_vals)
      weights_saic <- exp(-0.5 * (aic_vals - aic_min))
      weights_saic <- weights_saic / sum(weights_saic)
      w_saic_full <- rep(0, n_models)
      w_saic_full[valid_candidates] <- weights_saic
      prob_saic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_saic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_saic_test <- prob_saic_test + w_saic_full[i] * candidates[[i]]$test_prob
        prob_saic_train <- prob_saic_train + w_saic_full[i] * candidates[[i]]$train_prob
      }
      metrics_saic_test <- calc_metrics(prob_saic_test, y_num[test_idx])
      results[[group_name]][["SAIC"]][r, ] <- metrics_saic_test$metrics
      cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic_test$cm
      
      metrics_saic_train <- calc_metrics(prob_saic_train, y_num[train_idx])
      train_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics
      diff_results[[group_name]][["SAIC"]][r, ] <- metrics_saic_train$metrics - metrics_saic_test$metrics
      
      # ===== SBIC 模型平均 =====
      bic_min <- min(bic_vals)
      weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
      weights_sbic <- weights_sbic / sum(weights_sbic)
      w_sbic_full <- rep(0, n_models)
      w_sbic_full[valid_candidates] <- weights_sbic
      prob_sbic_test <- matrix(0, nrow = nrow(prob_xgb), ncol = K)
      prob_sbic_train <- matrix(0, nrow = nrow(prob_xgb_train), ncol = K)
      for (idx in seq_along(valid_candidates)) {
        i <- valid_candidates[idx]
        prob_sbic_test <- prob_sbic_test + w_sbic_full[i] * candidates[[i]]$test_prob
        prob_sbic_train <- prob_sbic_train + w_sbic_full[i] * candidates[[i]]$train_prob
      }
      metrics_sbic_test <- calc_metrics(prob_sbic_test, y_num[test_idx])
      results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_test$metrics
      cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic_test$cm
      
      metrics_sbic_train <- calc_metrics(prob_sbic_train, y_num[train_idx])
      train_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics
      diff_results[[group_name]][["SBIC"]][r, ] <- metrics_sbic_train$metrics - metrics_sbic_test$metrics
      
      # ===== CV 模型平均 =====
      oof_list <- lapply(valid_candidates, function(i) candidates[[i]]$oof_prob)
      test_list <- lapply(valid_candidates, function(i) candidates[[i]]$test_prob)
      train_list <- lapply(valid_candidates, function(i) candidates[[i]]$train_prob)
      
      if (length(oof_list) > 0) {
        cv_res <- ensemble_by_cv(oof_list, test_list, train_list, y_num[train_idx])
        prob_cv_test <- cv_res$prob_test
        prob_cv_train <- cv_res$prob_train
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates] <- cv_res$weights
        weights_cv[[group_name]][r, ] <- w_cv_full
        
        metrics_cv_test <- calc_metrics(prob_cv_test, y_num[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_num[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      } else {
        warning("No valid candidates for CV, using first candidate with weight 1")
        w_cv_full <- rep(0, n_models)
        w_cv_full[valid_candidates[1]] <- 1
        weights_cv[[group_name]][r, ] <- w_cv_full
        prob_cv_test <- candidates[[valid_candidates[1]]]$test_prob
        prob_cv_train <- candidates[[valid_candidates[1]]]$train_prob
        metrics_cv_test <- calc_metrics(prob_cv_test, y_num[test_idx])
        results[[group_name]][["CV"]][r, ] <- metrics_cv_test$metrics
        cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv_test$cm
        
        metrics_cv_train <- calc_metrics(prob_cv_train, y_num[train_idx])
        train_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics
        diff_results[[group_name]][["CV"]][r, ] <- metrics_cv_train$metrics - metrics_cv_test$metrics
      }
    }  # 结束特征组循环
  }  # 结束外层循环
  
  # ========================== 6. 结果汇总（测试集） ==========================
  summary_table <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metric_names) {
        if (all(is.na(df[[met]]))) {
          row[[met]] <- "NA"
        } else {
          row[[met]] <- paste0(round(mean(df[[met]], na.rm = TRUE), 4), " ± ", 
                               round(sd(df[[met]], na.rm = TRUE), 4))
        }
      }
      summary_table <- rbind(summary_table, row)
    }
  }
  write.csv(summary_table, paste0("XGBoost_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  # ========================== 7. 可视化（CV权重箱线图） ==========================
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    n_models <- feature_groups[[g]]$n_models
    w_mat <- weights_cv[[group_name]]
    if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
      subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
      model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
      colnames(w_mat) <- model_names
      df_weights <- as.data.frame(w_mat) %>%
        pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
        filter(!is.na(Weight))
      p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
        geom_boxplot(fill = "gray80", color = "black", outlier.shape = NA) +
        labs(title = paste(cfg_name, "- CV Weights Distribution -", group_name),
             x = "Feature Subset", y = "Weight") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("weights_cv_", cfg_name, "_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
    }
  }
  
  # ========================== 8. 性能指标箱线图（黑白主题，按指标分面） ==========================
  plot_data <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- results[[group_name]][[m]]
      tmp <- df
      tmp$Group <- group_name
      tmp$Method <- m
      plot_data <- rbind(plot_data, tmp)
    }
  }
  
  group_order <- c("Clinical", "Clinical+CNV", "Clinical+SNV", "Clinical+CNV+SNV",
                   "Clinical+mRNA", "Clinical+CNV+mRNA", "Clinical+SNV+mRNA", 
                   "Clinical+CNV+SNV+mRNA")
  plot_data$Group <- factor(plot_data$Group, levels = group_order, ordered = TRUE)
  
  # 将数据转为长格式，保留所有指标
  plot_long <- plot_data %>%
    pivot_longer(cols = all_of(metric_names), names_to = "Metric", values_to = "Value")
  
  # 自定义指标显示名称
  metric_labels <- c("Acc", "Kappa", "ROC", "PR", "LogLoss", "MSE",
                     "ROC_macro", "ROC_micro", "PR_macro", "PR_micro",
                     "Prec_macro", "Rec_macro", "F1_macro", "Spec_macro",
                     "Gmean_macro", "Prec_w", "Rec_w", "F1_w",
                     "MCC", "Hamming", "Brier")
  names(metric_labels) <- metric_names
  
  # 对每个指标单独绘图，所有方法并排（按特征组分面）
  for (met in metric_names) {
    sub <- plot_long[plot_long$Metric == met, ]
    p <- ggplot(sub, aes(x = Group, y = Value, fill = Method)) +
      geom_boxplot(position = position_dodge(0.8)) +
      scale_fill_grey(start = 0.3, end = 0.8) +          # 黑白填充
      labs(title = paste("Performance Metric:", metric_labels[met]),
           x = "Feature Group", y = metric_labels[met]) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
    print(p)
    ggsave(paste0("metric_", cfg_name, "_", met, ".png"), p, width = 12, height = 6)
  }
  
  # ========================== 9. CV 模型平均指标折线图（带置信区间） ==========================
  # 提取 CV 方法在所有特征组、所有指标上的均值和标准差
  cv_summary <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    df_cv <- results[[group_name]][["CV"]]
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
  
  # 只绘制几个主要指标（可自定义）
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
    ggsave(paste0("cv_trend_", cfg_name, "_", met, ".png"), p, width = 8, height = 5)
  }
  
  # ========================== 10. 平均混淆矩阵（全特征组，CV方法） ==========================
  group_all <- feature_groups[[8]]$name
  cm_list_cv <- cm_lists[[group_all]][["CV"]]
  cm_list_cv <- cm_list_cv[!sapply(cm_list_cv, is.null)]
  if (length(cm_list_cv) > 0) {
    avg_cm <- Reduce(`+`, cm_list_cv) / length(cm_list_cv)
    
    # 按行归一化
    cm_row_norm <- sweep(avg_cm, 1, rowSums(avg_cm), "/")
    cm_row_norm[is.nan(cm_row_norm)] <- 0
    df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
    p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
      geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
      scale_fill_gradient(low = "white", high = "gray40") +   # 黑白渐变
      labs(title = paste(cfg_name, "- CV: Row Normalized -", group_all),
           x = "Predicted Label", y = "True Label") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p_row)
    ggsave(paste0("avg_cm_", cfg_name, "_CV_row_norm.png"), p_row, width = 7, height = 6)
    
    # 按列归一化
    cm_col_norm <- sweep(avg_cm, 2, colSums(avg_cm), "/")
    cm_col_norm[is.nan(cm_col_norm)] <- 0
    df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
    p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
      geom_tile() + geom_text(aes(label = round(Proportion, 2)), size = 3) +
      scale_fill_gradient(low = "white", high = "gray40") +
      labs(title = paste(cfg_name, "- CV: Column Normalized -", group_all),
           x = "Predicted Label", y = "True Label") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p_col)
    ggsave(paste0("avg_cm_", cfg_name, "_CV_col_norm.png"), p_col, width = 7, height = 6)
  }
  
  # ========================== 11. 过拟合检验（可选，保持原有结构） ==========================
  cat("\n  ", cfg_name, " - 过拟合检验：训练集 vs 测试集性能对比\n")
  plot_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      test_df <- results[[group_name]][[m]]
      train_df <- train_results[[group_name]][[m]]
      
      test_df$Set <- "Test"
      train_df$Set <- "Train"
      test_df$Group <- group_name
      train_df$Group <- group_name
      test_df$Method <- m
      train_df$Method <- m
      
      plot_overfit <- rbind(plot_overfit, train_df, test_df)
    }
  }
  
  # 仅绘制6个主要指标避免图过多
  metrics_main <- c("accuracy", "kappa", "roc_auc", "pr_auc", "logloss", "mse")
  metric_labels_main <- c("Accuracy", "Kappa", "ROC-AUC", "PR-AUC", "Log Loss", "MSE")
  
  for (m in method_names) {
    sub_data <- plot_overfit[plot_overfit$Method == m, ]
    for (i in seq_along(metrics_main)) {
      met <- metrics_main[i]
      lab <- metric_labels_main[i]
      p <- ggplot(sub_data, aes(x = Group, y = !!sym(met), fill = Set)) +
        geom_boxplot(position = position_dodge(0.8), alpha = 0.7) +
        scale_fill_grey(start = 0.4, end = 0.8) +
        labs(title = paste(cfg_name, "- Method:", m, "-", lab, "on Train vs Test"),
             x = "Feature Group", y = lab) +
        theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      print(p)
      ggsave(paste0("overfit_", cfg_name, "_", m, "_", met, ".png"), p, width = 12, height = 6)
    }
  }
  
  # 绘制差异箱线图
  plot_diff <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      df$Group <- group_name
      df$Method <- m
      plot_diff <- rbind(plot_diff, df)
    }
  }
  for (i in seq_along(metrics_main)) {
    met <- metrics_main[i]
    lab <- metric_labels_main[i]
    p <- ggplot(plot_diff, aes(x = Group, y = !!sym(met), fill = Method)) +
      geom_boxplot() +
      scale_fill_grey(start = 0.3, end = 0.8) +
      labs(title = paste(cfg_name, "- Train - Test Difference for", lab),
           x = "Feature Group", y = paste("Δ", lab)) +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("diff_", cfg_name, "_", met, ".png"), p, width = 12, height = 6)
  }
  
  # 输出差异汇总表
  summary_overfit <- data.frame()
  for (g in seq_along(feature_groups)) {
    group_name <- feature_groups[[g]]$name
    for (m in method_names) {
      df <- diff_results[[group_name]][[m]]
      row <- data.frame(Group = group_name, Method = m)
      for (met in metrics_main) {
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
  write.csv(summary_overfit, paste0("overfit_", cfg_name, "_summary.csv"), row.names = FALSE)
  
  cat("\n  ", cfg_name, " 所有结果已保存。\n")
}

cat("\n全部完成。\n")