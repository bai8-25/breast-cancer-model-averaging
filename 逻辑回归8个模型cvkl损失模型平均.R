# =============================================================================
# 基于逻辑回归的乳腺癌PAM50亚型分类：模型选择与平均方法比较
# 包含方法：普通逻辑回归, AIC, BIC, SAIC, SBIC, CV, KL
# 外层：5次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（用于CV和KL方法求解权重）
# 评估指标：PR-AUC, ROC-AUC, Log Loss, MSE, 准确率, Kappa
# 最后绘制按行归一化和按列归一化的混淆矩阵（CV和KL各两个）
# =============================================================================

# 加载必要包
library(nnet)         # 多分类逻辑回归
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(nloptr)       # 用于KL损失优化
library(reshape2)     # 混淆矩阵热图

# =============================================================================
# 基于逻辑回归的乳腺癌PAM50亚型分类：模型选择与平均方法比较
# 包含方法：普通逻辑回归, AIC, BIC, SAIC, SBIC, CV, KL
# 外层：5次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（用于CV和KL方法求解权重）
# 评估指标：PR-AUC, ROC-AUC, Log Loss, MSE, 准确率, Kappa
# 最后绘制按行归一化和按列归一化的混淆矩阵（CV和KL各两个）
# =============================================================================

# 加载必要包
library(nnet)         # 多分类逻辑回归
library(caret)        # 分层抽样、混淆矩阵
library(pROC)         # ROC-AUC
library(PRROC)        # PR-AUC
library(ggplot2)
library(dplyr)
library(tidyr)
library(nloptr)       # 用于KL损失优化
library(reshape2)     # 混淆矩阵热图
library(CVXR)         # 二次规划（用于CV方法）

# 假设数据已读入变量 data，格式：第一列Sample_ID，第二列PAM50，其余为特征
# data <- read.csv("your_data.csv", stringsAsFactors = FALSE)
data<-data_m8_5_metabric_108
# ========================== 1. 数据预处理 ==========================
sample_id <- data$Sample_ID
y <- data$PAM50
x <- data[, 3:ncol(data)]

y <- as.factor(y)
class_names <- levels(y)
K <- length(class_names)
y_num <- as.numeric(y) - 1  # 0-based

# 特征数值化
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

modal_features <- list(
  clinical = clinical_cols,
  cnv = cnv_cols,
  snv = snv_cols,
  mrna = mrna_cols
)

# ========================== 3. 定义特征组（模态组合） ==========================
feature_groups <- list(
  list(name = "Clinical",             modalities = "clinical"),
  list(name = "Clinical+CNV",         modalities = c("clinical", "cnv")),
  list(name = "Clinical+SNV",         modalities = c("clinical", "snv")),
  list(name = "Clinical+CNV+SNV",     modalities = c("clinical", "cnv", "snv")),
  list(name = "Clinical+mRNA",        modalities = c("clinical", "mrna")),
  list(name = "Clinical+CNV+mRNA",    modalities = c("clinical", "cnv", "mrna")),
  list(name = "Clinical+SNV+mRNA",    modalities = c("clinical", "snv", "mrna")),
  list(name = "Clinical+CNV+SNV+mRNA",modalities = c("clinical", "cnv", "snv", "mrna"))
)

# ========================== 4. 辅助函数 ==========================

# 生成给定模态列表的所有非空子集
generate_subsets <- function(modals) {
  n <- length(modals)
  all_combn <- unlist(lapply(1:n, function(m) combn(modals, m, simplify = FALSE)), recursive = FALSE)
  return(all_combn)
}

# 根据模态子集提取特征列
get_features_from_subset <- function(subset) {
  unlist(modal_features[subset])
}

# 训练单个逻辑回归模型并返回测试集概率、模型及标准化参数
train_logreg <- function(X_train, y_train, X_test, maxit = 200) {
  # 标准化：使用训练集的均值和标准差
  mean_train <- apply(X_train, 2, mean, na.rm = TRUE)
  sd_train <- apply(X_train, 2, sd, na.rm = TRUE)
  sd_train[sd_train == 0] <- 1  # 避免除以0
  X_train_scaled <- scale(X_train, center = mean_train, scale = sd_train)
  X_test_scaled <- scale(X_test, center = mean_train, scale = sd_train)
  
  train_data <- data.frame(y = factor(y_train, levels = 0:(K-1)), X_train_scaled)
  # 增加迭代次数和收敛容差
  model <- multinom(y ~ ., data = train_data, trace = FALSE, 
                    MaxNWts = 5000, maxit = maxit, reltol = 1e-8)
  
  prob <- predict(model, newdata = as.data.frame(X_test_scaled), type = "probs")
  if (is.null(dim(prob))) prob <- matrix(prob, nrow = 1)
  
  # 返回列表，包含概率、模型和标准化参数
  return(list(prob = prob, model = model, mean = mean_train, sd = sd_train))
}

# 计算负对数似然（NLL），需要传入标准化参数
calc_nll <- function(model, X_train, y_train, mean_train, sd_train) {
  X_train_scaled <- scale(X_train, center = mean_train, scale = sd_train)
  prob_train <- predict(model, newdata = as.data.frame(X_train_scaled), type = "probs")
  if (is.null(dim(prob_train))) prob_train <- matrix(prob_train, nrow = 1)
  idx <- cbind(1:nrow(X_train), y_train + 1)
  prob_true <- prob_train[idx]
  -sum(log(prob_true + 1e-15))
}

# 计算AIC/BIC（参数个数 = (特征数+1)*(K-1)）
calc_aic <- function(n_features, nll) {
  2 * (n_features + 1) * (K - 1) + 2 * nll
}
calc_bic <- function(n_features, n_train, nll) {
  (n_features + 1) * (K - 1) * log(n_train) + 2 * nll
}

# 计算评估指标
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

# 逻辑回归 + CV 模型平均
logreg_cv_ensemble <- function(X_train, y_train, X_test, subsets) {
  # subsets: 模态子集列表
  n_models <- length(subsets)
  n_train <- nrow(X_train)
  K <- length(unique(y_train))
  
  # 存储每个候选模型的OOF概率
  oof_probs <- vector("list", n_models)
  valid <- rep(TRUE, n_models)
  
  # 内层5折交叉验证
  set.seed(456)  # 固定内层种子，可重复
  fold_id <- createFolds(y_train, k = 5, list = FALSE)  # 生成折标签
  for (s in 1:n_models) {
    subset <- subsets[[s]]
    features <- get_features_from_subset(subset)
    X <- X_train[, features, drop = FALSE]
    oof <- matrix(NA, nrow = n_train, ncol = K)
    for (f in 1:5) {
      val_idx <- which(fold_id == f)
      train_f <- setdiff(1:n_train, val_idx)
      X_tr <- X[train_f, , drop = FALSE]
      y_tr <- y_train[train_f]
      X_val <- X[val_idx, , drop = FALSE]
      
      # 对当前折的训练集进行标准化
      mean_tr <- apply(X_tr, 2, mean, na.rm = TRUE)
      sd_tr <- apply(X_tr, 2, sd, na.rm = TRUE)
      sd_tr[sd_tr == 0] <- 1
      X_tr_scaled <- scale(X_tr, center = mean_tr, scale = sd_tr)
      X_val_scaled <- scale(X_val, center = mean_tr, scale = sd_tr)
      
      train_data <- data.frame(y = factor(y_tr, levels = 0:(K-1)), X_tr_scaled)
      model <- tryCatch(
        multinom(y ~ ., data = train_data, trace = FALSE, MaxNWts = 5000, maxit = 200),
        error = function(e) NULL
      )
      if (is.null(model)) {
        oof[val_idx, ] <- matrix(1/K, nrow = length(val_idx), ncol = K)
      } else {
        prob_val <- predict(model, newdata = as.data.frame(X_val_scaled), type = "probs")
        if (is.null(dim(prob_val))) prob_val <- matrix(prob_val, nrow = 1)
        oof[val_idx, ] <- prob_val
      }
    }
    oof_probs[[s]] <- oof
  }
  
  valid_idx <- which(valid)
  V <- length(valid_idx)
  
  if (V == 0) {
    warning("No valid model in CV ensemble")
    w <- rep(1/n_models, n_models)
    # 用第一个模型预测
    subset <- subsets[[1]]
    features <- get_features_from_subset(subset)
    X_tr <- X_train[, features, drop = FALSE]
    X_te <- X_test[, features, drop = FALSE]
    res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
    return(list(weights = w, prob = res$prob))
  }
  
  if (V == 1) {
    s <- valid_idx[1]
    w <- rep(0, n_models); w[s] <- 1
    subset <- subsets[[s]]
    features <- get_features_from_subset(subset)
    X_tr <- X_train[, features, drop = FALSE]
    X_te <- X_test[, features, drop = FALSE]
    res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
    return(list(weights = w, prob = res$prob))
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
  
  if (any(is.na(w_opt)) || any(w_opt < -1e-6)) {
    warning("QP failed, using equal weights")
    w_opt <- rep(1/V, V)
  } else {
    w_opt <- pmax(w_opt, 0)
    w_opt <- w_opt / sum(w_opt)
  }
  
  w_full <- rep(0, n_models)
  w_full[valid_idx] <- w_opt
  
  # 重新训练每个有效模型并集成测试集预测
  prob_list <- vector("list", V)
  for (v in 1:V) {
    s <- valid_idx[v]
    subset <- subsets[[s]]
    features <- get_features_from_subset(subset)
    X_tr <- X_train[, features, drop = FALSE]
    X_te <- X_test[, features, drop = FALSE]
    res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
    prob_list[[v]] <- res$prob
  }
  
  prob_ensemble <- Reduce(`+`, lapply(1:V, function(v) prob_list[[v]] * w_opt[v]))
  return(list(weights = w_full, prob = prob_ensemble))
}

# 逻辑回归 + KL损失 模型平均
logreg_kl_ensemble <- function(X_train, y_train, X_test, subsets) {
  n_models <- length(subsets)
  n_train <- nrow(X_train)
  K <- length(unique(y_train))
  
  # 获取OOF概率（与CV相同）
  set.seed(456)
  fold_id <- createFolds(y_train, k = 5, list = FALSE)
  oof_probs <- vector("list", n_models)
  valid <- rep(TRUE, n_models)
  
  for (s in 1:n_models) {
    subset <- subsets[[s]]
    features <- get_features_from_subset(subset)
    X <- X_train[, features, drop = FALSE]
    oof <- matrix(NA, nrow = n_train, ncol = K)
    for (f in 1:5) {
      val_idx <- which(fold_id == f)
      train_f <- setdiff(1:n_train, val_idx)
      X_tr <- X[train_f, , drop = FALSE]
      y_tr <- y_train[train_f]
      X_val <- X[val_idx, , drop = FALSE]
      
      # 标准化
      mean_tr <- apply(X_tr, 2, mean, na.rm = TRUE)
      sd_tr <- apply(X_tr, 2, sd, na.rm = TRUE)
      sd_tr[sd_tr == 0] <- 1
      X_tr_scaled <- scale(X_tr, center = mean_tr, scale = sd_tr)
      X_val_scaled <- scale(X_val, center = mean_tr, scale = sd_tr)
      
      train_data <- data.frame(y = factor(y_tr, levels = 0:(K-1)), X_tr_scaled)
      model <- tryCatch(
        multinom(y ~ ., data = train_data, trace = FALSE, MaxNWts = 5000, maxit = 200),
        error = function(e) NULL
      )
      if (is.null(model)) {
        oof[val_idx, ] <- matrix(1/K, nrow = length(val_idx), ncol = K)
      } else {
        prob_val <- predict(model, newdata = as.data.frame(X_val_scaled), type = "probs")
        if (is.null(dim(prob_val))) prob_val <- matrix(prob_val, nrow = 1)
        oof[val_idx, ] <- prob_val
      }
    }
    oof_probs[[s]] <- oof
  }
  
  valid_idx <- which(valid)
  V <- length(valid_idx)
  
  if (V == 0) {
    warning("No valid model in KL ensemble")
    w <- rep(1/n_models, n_models)
    subset <- subsets[[1]]
    features <- get_features_from_subset(subset)
    X_tr <- X_train[, features, drop = FALSE]
    X_te <- X_test[, features, drop = FALSE]
    res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
    return(list(weights = w, prob = res$prob))
  }
  
  if (V == 1) {
    s <- valid_idx[1]
    w <- rep(0, n_models); w[s] <- 1
    subset <- subsets[[s]]
    features <- get_features_from_subset(subset)
    X_tr <- X_train[, features, drop = FALSE]
    X_te <- X_test[, features, drop = FALSE]
    res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
    return(list(weights = w, prob = res$prob))
  }
  
  # V > 1: 使用KL损失优化
  oof_valid <- oof_probs[valid_idx]
  
  # KL损失函数
  kl_loss <- function(w, oof_list, y) {
    n <- length(y)
    p_ensemble <- Reduce(`+`, lapply(seq_along(w), function(v) oof_list[[v]] * w[v]))
    idx <- cbind(1:n, y + 1)
    prob_true <- p_ensemble[idx]
    -mean(log(prob_true + 1e-15))
  }
  
  # 等式约束
  eval_g_eq <- function(w, oof_list, y) sum(w) - 1
  
  w0 <- rep(1/V, V)
  
  res <- nloptr(
    x0 = w0,
    eval_f = kl_loss,
    lb = rep(0, V),
    ub = rep(1, V),
    eval_g_eq = eval_g_eq,
    opts = list(algorithm = "NLOPT_LN_COBYLA", maxeval = 1000, ftol_rel = 1e-8),
    oof_list = oof_valid,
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
  
  w_full <- rep(0, n_models)
  w_full[valid_idx] <- w_opt
  
  # 重新训练每个有效模型并集成
  prob_list <- vector("list", V)
  for (v in 1:V) {
    s <- valid_idx[v]
    subset <- subsets[[s]]
    features <- get_features_from_subset(subset)
    X_tr <- X_train[, features, drop = FALSE]
    X_te <- X_test[, features, drop = FALSE]
    res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
    prob_list[[v]] <- res$prob
  }
  
  prob_ensemble <- Reduce(`+`, lapply(1:V, function(v) prob_list[[v]] * w_opt[v]))
  return(list(weights = w_full, prob = prob_ensemble))
}

# ========================== 5. 外层5次随机划分 ==========================
set.seed(2026)
R <- 5

# 方法名称
method_names <- c("LR", "AIC", "BIC", "SAIC", "SBIC", "CV", "KL")

# 存储结构
results <- list()
weights_cv <- list()
weights_kl <- list()
cm_lists <- list()  # 用于存储混淆矩阵，每个方法一个列表

for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  modalities <- feature_groups[[g]]$modalities
  subsets <- generate_subsets(modalities)
  n_models <- length(subsets)
  
  # 初始化性能数据框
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
  weights_kl[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  
  # 混淆矩阵列表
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
  y_train <- y_all[train_idx]
  y_test <- y_all[test_idx]
  
  for (g in seq_along(feature_groups)) {
    group <- feature_groups[[g]]
    group_name <- group$name
    modalities <- group$modalities
    subsets <- generate_subsets(modalities)
    n_models <- length(subsets)
    
    # 提取该组所有模态的特征（用于普通LR）
    all_features_this <- unlist(modal_features[modalities])
    X_train_all <- X_all[train_idx, all_features_this, drop = FALSE]
    X_test_all  <- X_all[test_idx, all_features_this, drop = FALSE]
    
    # ===== 普通逻辑回归（使用全部模态） =====
    lr_res <- train_logreg(X_train_all, y_train, X_test_all, maxit = 200)
    prob_lr <- lr_res$prob
    metrics_lr <- calc_metrics(prob_lr, y_test)
    results[[group_name]][["LR"]][r, ] <- metrics_lr$metrics
    cm_lists[[group_name]][["LR"]][[r]] <- metrics_lr$cm
    
    # ===== 准备所有候选子集的信息 =====
    # 存储每个子集的：训练结果（含标准化参数）、测试概率、NLL等
    subset_models <- vector("list", n_models)
    subset_probs_test <- vector("list", n_models)
    subset_nll <- numeric(n_models)
    subset_n_features <- numeric(n_models)
    subset_mean <- vector("list", n_models)
    subset_sd <- vector("list", n_models)
    
    for (s in 1:n_models) {
      subset <- subsets[[s]]
      features <- get_features_from_subset(subset)
      nf <- length(features)
      subset_n_features[s] <- nf
      
      X_tr <- X_all[train_idx, features, drop = FALSE]
      X_te <- X_all[test_idx, features, drop = FALSE]
      
      # 训练模型（已包含标准化）
      res <- train_logreg(X_tr, y_train, X_te, maxit = 200)
      subset_models[[s]] <- res$model
      subset_probs_test[[s]] <- res$prob
      subset_mean[[s]] <- res$mean
      subset_sd[[s]] <- res$sd
      
      # 计算NLL（需传入标准化参数）
      subset_nll[s] <- calc_nll(res$model, X_tr, y_train, res$mean, res$sd)
    }
    
    # ===== AIC 模型选择 =====
    aic_vals <- sapply(1:n_models, function(s) calc_aic(subset_n_features[s], subset_nll[s]))
    best_aic <- which.min(aic_vals)
    prob_aic <- subset_probs_test[[best_aic]]
    metrics_aic <- calc_metrics(prob_aic, y_test)
    results[[group_name]][["AIC"]][r, ] <- metrics_aic$metrics
    cm_lists[[group_name]][["AIC"]][[r]] <- metrics_aic$cm
    
    # ===== BIC 模型选择 =====
    bic_vals <- sapply(1:n_models, function(s) calc_bic(subset_n_features[s], length(y_train), subset_nll[s]))
    best_bic <- which.min(bic_vals)
    prob_bic <- subset_probs_test[[best_bic]]
    metrics_bic <- calc_metrics(prob_bic, y_test)
    results[[group_name]][["BIC"]][r, ] <- metrics_bic$metrics
    cm_lists[[group_name]][["BIC"]][[r]] <- metrics_bic$cm
    
    # ===== SAIC 模型平均 =====
    aic_min <- min(aic_vals)
    weights_saic <- exp(-0.5 * (aic_vals - aic_min))
    weights_saic <- weights_saic / sum(weights_saic)
    prob_saic <- Reduce(`+`, lapply(1:n_models, function(s) subset_probs_test[[s]] * weights_saic[s]))
    metrics_saic <- calc_metrics(prob_saic, y_test)
    results[[group_name]][["SAIC"]][r, ] <- metrics_saic$metrics
    cm_lists[[group_name]][["SAIC"]][[r]] <- metrics_saic$cm
    
    # ===== SBIC 模型平均 =====
    bic_min <- min(bic_vals)
    weights_sbic <- exp(-0.5 * (bic_vals - bic_min))
    weights_sbic <- weights_sbic / sum(weights_sbic)
    prob_sbic <- Reduce(`+`, lapply(1:n_models, function(s) subset_probs_test[[s]] * weights_sbic[s]))
    metrics_sbic <- calc_metrics(prob_sbic, y_test)
    results[[group_name]][["SBIC"]][r, ] <- metrics_sbic$metrics
    cm_lists[[group_name]][["SBIC"]][[r]] <- metrics_sbic$cm
    
    # ===== CV 模型平均 =====
    cv_res <- logreg_cv_ensemble(X_all[train_idx, , drop = FALSE], y_train, 
                                 X_all[test_idx, , drop = FALSE], subsets)
    prob_cv <- cv_res$prob
    weights_cv[[group_name]][r, ] <- cv_res$weights
    metrics_cv <- calc_metrics(prob_cv, y_test)
    results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
    cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    
    # ===== KL 模型平均 =====
    kl_res <- logreg_kl_ensemble(X_all[train_idx, , drop = FALSE], y_train,
                                 X_all[test_idx, , drop = FALSE], subsets)
    prob_kl <- kl_res$prob
    weights_kl[[group_name]][r, ] <- kl_res$weights
    metrics_kl <- calc_metrics(prob_kl, y_test)
    results[[group_name]][["KL"]][r, ] <- metrics_kl$metrics
    cm_lists[[group_name]][["KL"]][[r]] <- metrics_kl$cm
  }
}

# ========================== 6. 结果汇总 ==========================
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
write.csv(summary_table, "LogReg_model_averaging_summary.csv", row.names = FALSE)

# ========================== 7. 可视化 ==========================

# 7.1 权重箱线图（CV和KL）
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  modalities <- feature_groups[[g]]$modalities
  n_models <- length(generate_subsets(modalities))
  
  # CV权重
  w_mat_cv <- weights_cv[[group_name]]
  if (n_models > 1 && ncol(w_mat_cv) == n_models) {
    colnames(w_mat_cv) <- paste0("M", 1:n_models)
    df_cv <- as.data.frame(w_mat_cv) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      mutate(Method = "CV")
    
    p_cv <- ggplot(df_cv, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "skyblue", outlier.shape = NA) +
      labs(title = paste("CV Weights -", group_name), x = "Candidate Model", y = "Weight") +
      theme_minimal()
    print(p_cv)
    ggsave(paste0("weights_CV_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p_cv, width = 8, height = 5)
  }
  
  # KL权重
  w_mat_kl <- weights_kl[[group_name]]
  if (n_models > 1 && ncol(w_mat_kl) == n_models) {
    colnames(w_mat_kl) <- paste0("M", 1:n_models)
    df_kl <- as.data.frame(w_mat_kl) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      mutate(Method = "KL")
    
    p_kl <- ggplot(df_kl, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "lightgreen", outlier.shape = NA) +
      labs(title = paste("KL Weights -", group_name), x = "Candidate Model", y = "Weight") +
      theme_minimal()
    print(p_kl)
    ggsave(paste0("weights_KL_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p_kl, width = 8, height = 5)
  }
}

# 7.2 性能指标箱线图（所有方法，分特征组）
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
    labs(title = paste(lab, "by Feature Group and Method (Logistic Regression)"),
         y = lab) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
  ggsave(paste0("boxplot_logreg_", met, ".png"), p, width = 14, height = 8)
}

# 7.3 归一化混淆矩阵（取最后一个特征组，CV和KL）
group_all <- feature_groups[[8]]$name
cm_cv_all <- cm_lists[[group_all]][["CV"]]
cm_kl_all <- cm_lists[[group_all]][["KL"]]

# 过滤NULL
cm_cv_all <- cm_cv_all[!sapply(cm_cv_all, is.null)]
cm_kl_all <- cm_kl_all[!sapply(cm_kl_all, is.null)]

if (length(cm_cv_all) > 0) {
  avg_cm_cv <- Reduce(`+`, cm_cv_all) / length(cm_cv_all)
  
  # 行归一化
  cm_row <- sweep(avg_cm_cv, 1, rowSums(avg_cm_cv), "/")
  cm_row[is.nan(cm_row)] <- 0
  df_row <- melt(cm_row, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("CV - Row Normalized (Recall) -", group_all),
         x = "Predicted", y = "True") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_CV_row_norm.png", p_row, width = 7, height = 6)
  
  # 列归一化
  cm_col <- sweep(avg_cm_cv, 2, colSums(avg_cm_cv), "/")
  cm_col[is.nan(cm_col)] <- 0
  df_col <- melt(cm_col, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("CV - Column Normalized (Precision) -", group_all),
         x = "Predicted", y = "True") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_CV_col_norm.png", p_col, width = 7, height = 6)
}

if (length(cm_kl_all) > 0) {
  avg_cm_kl <- Reduce(`+`, cm_kl_all) / length(cm_kl_all)
  
  cm_row <- sweep(avg_cm_kl, 1, rowSums(avg_cm_kl), "/")
  cm_row[is.nan(cm_row)] <- 0
  df_row <- melt(cm_row, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("KL - Row Normalized (Recall) -", group_all),
         x = "Predicted", y = "True") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_KL_row_norm.png", p_row, width = 7, height = 6)
  
  cm_col <- sweep(avg_cm_kl, 2, colSums(avg_cm_kl), "/")
  cm_col[is.nan(cm_col)] <- 0
  df_col <- melt(cm_col, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("KL - Column Normalized (Precision) -", group_all),
         x = "Predicted", y = "True") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_KL_col_norm.png", p_col, width = 7, height = 6)
}

cat("\n所有结果已保存。\n")

# =============================================================================
# 基于逻辑回归的乳腺癌PAM50亚型分类：模型选择与平均方法比较（特征子集版本）
# 外层：30次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（用于OOF概率及CV/KL方法）
# 候选模型：每个特征组内模态的所有非空子集（固定逻辑回归超参数）
# 方法：普通Logistic（全集），AIC，BIC，SAIC，SBIC，CV，KL（普通），KL_pen（带惩罚）
# =============================================================================
# =============================================================================
# 基于逻辑回归的乳腺癌PAM50亚型分类：模型选择与平均方法比较（特征子集版本）
# 外层：30次随机分层抽样（80%训练，20%测试）
# 内层：5折交叉验证（用于OOF概率及CV/KL方法）
# 候选模型：每个特征组内模态的所有非空子集（固定逻辑回归超参数）
# 方法：普通Logistic（全集），AIC，BIC，SAIC，SBIC，CV，KL（普通），KL_pen（带惩罚）
# =============================================================================

# 加载必要包
library(glmnet)       # 逻辑回归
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
# data <- data_m8_5_metabric_108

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

# ========================== 4. 固定逻辑回归超参数 ==========================
# 使用带L2正则化的glmnet（alpha=0），固定lambda=0.01（可调整）
logistic_params <- list(
  alpha = 0,          # 岭回归
  lambda = 0.01,      # 正则化强度
  family = "multinomial"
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

# 5.3 训练单个逻辑回归候选模型（返回测试概率、OOF概率、NLL、特征数等）
train_candidate_logistic <- function(X_train, y_train, X_test, feature_names, params, seed = 123) {
  # 准备数据矩阵（glmnet要求矩阵形式）
  X_train_mat <- as.matrix(X_train[, feature_names, drop = FALSE])
  X_test_mat <- as.matrix(X_test[, feature_names, drop = FALSE])
  
  n_train <- nrow(X_train_mat)
  n_test <- nrow(X_test_mat)
  K <- length(unique(y_train))
  
  # 创建5折交叉验证索引
  set.seed(seed)
  folds <- createFolds(y_train, k = 5, list = TRUE, returnTrain = FALSE)
  
  # 初始化OOF概率矩阵
  oof_prob <- matrix(0, nrow = n_train, ncol = K)
  
  # 5折交叉验证
  for (fold_idx in 1:5) {
    valid_idx <- folds[[fold_idx]]
    train_idx <- setdiff(1:n_train, valid_idx)
    
    # 训练子集
    fit <- tryCatch(
      glmnet(
        x = X_train_mat[train_idx, , drop = FALSE],
        y = y_train[train_idx],
        family = params$family,
        alpha = params$alpha,
        lambda = params$lambda
      ),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      # 若拟合失败，则用均匀概率填充验证集
      oof_prob[valid_idx, ] <- matrix(1/K, nrow = length(valid_idx), ncol = K)
      next
    }
    
    # 预测验证集概率
    prob_valid <- predict(fit, newx = X_train_mat[valid_idx, , drop = FALSE], 
                          type = "response", s = params$lambda)
    # 处理 predict.glmnet 输出格式
    if (is.array(prob_valid) && length(dim(prob_valid)) == 3) {
      prob_valid <- prob_valid[, , 1]  # 取第一个lambda
    }
    if (is.null(dim(prob_valid))) {
      # 若返回向量（如只有一个样本），转换为矩阵
      prob_valid <- matrix(prob_valid, nrow = length(valid_idx), ncol = K, byrow = TRUE)
    }
    # 检查并替换NA
    if (any(is.na(prob_valid))) {
      prob_valid[is.na(prob_valid)] <- 1/K
    }
    # 确保概率矩阵行数正确（有时predict可能返回转置）
    if (nrow(prob_valid) != length(valid_idx)) {
      prob_valid <- t(prob_valid)
    }
    oof_prob[valid_idx, ] <- prob_valid
  }
  
  # 在整个训练集上拟合最终模型
  final_fit <- tryCatch(
    glmnet(
      x = X_train_mat,
      y = y_train,
      family = params$family,
      alpha = params$alpha,
      lambda = params$lambda
    ),
    error = function(e) NULL
  )
  
  if (is.null(final_fit)) {
    return(NULL)
  }
  
  # 预测测试集概率
  prob_test <- predict(final_fit, newx = X_test_mat, type = "response", s = params$lambda)
  if (is.array(prob_test) && length(dim(prob_test)) == 3) {
    prob_test <- prob_test[, , 1]
  }
  if (is.null(dim(prob_test))) {
    prob_test <- matrix(prob_test, nrow = n_test, ncol = K, byrow = TRUE)
  }
  if (any(is.na(prob_test))) {
    prob_test[is.na(prob_test)] <- 1/K
  }
  if (nrow(prob_test) != n_test) {
    prob_test <- t(prob_test)
  }
  
  # 计算训练集NLL（使用最终模型在训练集上的预测）
  prob_train <- predict(final_fit, newx = X_train_mat, type = "response", s = params$lambda)
  if (is.array(prob_train) && length(dim(prob_train)) == 3) {
    prob_train <- prob_train[, , 1]
  }
  if (is.null(dim(prob_train))) {
    prob_train <- matrix(prob_train, nrow = n_train, ncol = K, byrow = TRUE)
  }
  if (any(is.na(prob_train))) {
    prob_train[is.na(prob_train)] <- 1/K
  }
  if (nrow(prob_train) != n_train) {
    prob_train <- t(prob_train)
  }
  
  idx <- cbind(1:n_train, y_train + 1)
  nll <- -sum(log(prob_train[idx] + 1e-15))
  
  n_features <- length(feature_names)
  
  return(list(
    test_prob = prob_test,
    oof_prob = oof_prob,
    nll = nll,
    n_features = n_features,
    model = final_fit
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
  # 检查并处理NA
  if (any(is.na(prob))) {
    warning("prob contains NA, filling with 1/K")
    prob[is.na(prob)] <- 1/K
  }
  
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

# 5.7 普通KL集成函数（基于OOF概率，无惩罚）
ensemble_by_kl <- function(oof_probs, test_probs, y_train) {
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for KL ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob = test_probs[[1]]))
  }
  
  # KL损失函数（负对数似然）
  kl_loss <- function(w, oof_list, y) {
    p_ensemble <- Reduce(`+`, lapply(seq_along(w), function(v) oof_list[[v]] * w[v]))
    idx <- cbind(1:n_train, y + 1)
    prob_true <- p_ensemble[idx]
    -mean(log(prob_true + 1e-15))
  }
  
  # 等式约束 sum(w) = 1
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
  
  prob_ensemble <- matrix(0, nrow = nrow(test_probs[[1]]), ncol = K)
  for (v in 1:V) {
    prob_ensemble <- prob_ensemble + w_opt[v] * test_probs[[v]]
  }
  
  return(list(weights = w_opt, prob = prob_ensemble))
}

# 5.8 带惩罚的KL集成函数（基于OOF概率，加特征数惩罚）
ensemble_by_kl_penalized <- function(oof_probs, test_probs, y_train, feature_counts, lambda_pen = 0.1) {
  # feature_counts: 每个候选模型的特征数向量（长度V）
  V <- length(oof_probs)
  if (V == 0) stop("No valid candidates for KL penalized ensemble")
  
  K <- ncol(oof_probs[[1]])
  n_train <- length(y_train)
  
  if (V == 1) {
    return(list(weights = 1, prob = test_probs[[1]]))
  }
  
  # 带惩罚的损失函数：负对数似然 + lambda_pen * sum(w * feature_counts)
  penalized_loss <- function(w, oof_list, y, feat_cnt) {
    p_ensemble <- Reduce(`+`, lapply(seq_along(w), function(v) oof_list[[v]] * w[v]))
    idx <- cbind(1:n_train, y + 1)
    prob_true <- p_ensemble[idx]
    nll <- -mean(log(prob_true + 1e-15))
    penalty <- lambda_pen * sum(w * feat_cnt)
    nll + penalty
  }
  
  eval_g_eq <- function(w, oof_list, y, feat_cnt) sum(w) - 1
  
  w0 <- rep(1/V, V)
  res <- nloptr(
    x0 = w0,
    eval_f = penalized_loss,
    lb = rep(0, V),
    ub = rep(1, V),
    eval_g_eq = eval_g_eq,
    opts = list(algorithm = "NLOPT_LN_COBYLA", 
                maxeval = 1000, 
                ftol_rel = 1e-8),
    oof_list = oof_probs,
    y = y_train,
    feat_cnt = feature_counts
  )
  
  if (res$status < 0) {
    warning("KL penalized optimization failed, using equal weights")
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

method_names <- c("Logistic", "AIC", "BIC", "SAIC", "SBIC", "CV", "KL", "KL_pen")
n_methods <- length(method_names)

# 初始化结果存储
results <- list()
weights_cv <- list()      # CV方法权重
weights_kl <- list()      # 普通KL权重
weights_kl_pen <- list()  # 带惩罚KL权重
cm_lists <- list()        # 混淆矩阵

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
  weights_kl_pen[[group_name]] <- matrix(NA, nrow = R, ncol = n_models)
  
  cm_lists[[group_name]] <- list()
  for (m in method_names) {
    cm_lists[[group_name]][[m]] <- vector("list", R)
  }
}

# 外层循环
for (r in 1:R) {
  cat("\n========== 第", r, "次划分 ==========\n")
  
  # 确保y_num无NA
  if (any(is.na(y_num))) stop("y_num contains NA")
  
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
        train_candidate_logistic(
          X_train = X_all[train_idx, ],
          y_train = y_all[train_idx],
          X_test = X_all[test_idx, ],
          feature_names = feature_names,
          params = logistic_params,
          seed = 123 + s
        ),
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
      warning("Full modality model is not valid, using first valid candidate for Logistic baseline")
      full_idx <- valid_candidates[1]
    }
    
    # ===== 普通逻辑回归（全集） =====
    prob_logistic <- candidates[[full_idx]]$test_prob
    metrics_logistic <- calc_metrics(prob_logistic, y_all[test_idx])
    results[[group_name]][["Logistic"]][r, ] <- metrics_logistic$metrics
    cm_lists[[group_name]][["Logistic"]][[r]] <- metrics_logistic$cm
    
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
    prob_saic <- matrix(0, nrow = nrow(prob_logistic), ncol = K)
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
    prob_sbic <- matrix(0, nrow = nrow(prob_logistic), ncol = K)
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
      warning("No valid candidates for CV, using first candidate with weight 1")
      w_cv_full <- rep(0, n_models)
      w_cv_full[valid_candidates[1]] <- 1
      weights_cv[[group_name]][r, ] <- w_cv_full
      prob_cv <- candidates[[valid_candidates[1]]]$test_prob
      metrics_cv <- calc_metrics(prob_cv, y_all[test_idx])
      results[[group_name]][["CV"]][r, ] <- metrics_cv$metrics
      cm_lists[[group_name]][["CV"]][[r]] <- metrics_cv$cm
    }
    
    # ===== 普通KL 模型平均 =====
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
    
    # ===== 带惩罚KL 模型平均 =====
    if (length(oof_list) > 0) {
      # 提取每个有效候选模型的特征数
      feat_counts <- sapply(valid_candidates, function(i) candidates[[i]]$n_features)
      # 固定惩罚参数lambda_pen（可根据需要调整）
      lambda_pen <- 0.1
      kl_pen_res <- ensemble_by_kl_penalized(oof_list, test_list, y_all[train_idx], 
                                             feat_counts, lambda_pen = lambda_pen)
      prob_kl_pen <- kl_pen_res$prob
      w_kl_pen_full <- rep(0, n_models)
      w_kl_pen_full[valid_candidates] <- kl_pen_res$weights
      weights_kl_pen[[group_name]][r, ] <- w_kl_pen_full
      
      metrics_kl_pen <- calc_metrics(prob_kl_pen, y_all[test_idx])
      results[[group_name]][["KL_pen"]][r, ] <- metrics_kl_pen$metrics
      cm_lists[[group_name]][["KL_pen"]][[r]] <- metrics_kl_pen$cm
    } else {
      warning("No valid candidates for KL_pen, using first candidate with weight 1")
      w_kl_pen_full <- rep(0, n_models)
      w_kl_pen_full[valid_candidates[1]] <- 1
      weights_kl_pen[[group_name]][r, ] <- w_kl_pen_full
      prob_kl_pen <- candidates[[valid_candidates[1]]]$test_prob
      metrics_kl_pen <- calc_metrics(prob_kl_pen, y_all[test_idx])
      results[[group_name]][["KL_pen"]][r, ] <- metrics_kl_pen$metrics
      cm_lists[[group_name]][["KL_pen"]][[r]] <- metrics_kl_pen$cm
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

write.csv(summary_table, "Logistic_model_averaging_summary.csv", row.names = FALSE)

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

# 8.2 普通KL权重箱线图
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

# 8.3 带惩罚KL权重箱线图
for (g in seq_along(feature_groups)) {
  group_name <- feature_groups[[g]]$name
  n_models <- feature_groups[[g]]$n_models
  w_mat <- weights_kl_pen[[group_name]]
  if (n_models > 1 && sum(!is.na(w_mat)) > 0) {
    subsets <- get_all_nonempty_subsets(feature_groups[[g]]$modalities)
    model_names <- sapply(subsets, function(x) paste(x, collapse = "+"))
    colnames(w_mat) <- model_names
    df_weights <- as.data.frame(w_mat) %>%
      pivot_longer(everything(), names_to = "Model", values_to = "Weight") %>%
      filter(!is.na(Weight))
    p <- ggplot(df_weights, aes(x = Model, y = Weight)) +
      geom_boxplot(fill = "coral", outlier.shape = NA) +
      labs(title = paste("KL Penalized Weights Distribution -", group_name),
           x = "Feature Subset", y = "Weight") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(p)
    ggsave(paste0("weights_kl_pen_", gsub("[^A-Za-z0-9]", "_", group_name), ".png"), p, width = 10, height = 5)
  }
}

# 8.4 性能指标箱线图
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

# 8.5 平均混淆矩阵（以全特征组为例，为CV、KL、KL_pen方法绘制）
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

# 普通KL方法
cm_list_kl <- cm_lists[[group_all]][["KL"]]
cm_list_kl <- cm_list_kl[!sapply(cm_list_kl, is.null)]
if (length(cm_list_kl) > 0) {
  avg_cm_kl <- Reduce(`+`, cm_list_kl) / length(cm_list_kl)
  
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

# 带惩罚KL方法
cm_list_kl_pen <- cm_lists[[group_all]][["KL_pen"]]
cm_list_kl_pen <- cm_list_kl_pen[!sapply(cm_list_kl_pen, is.null)]
if (length(cm_list_kl_pen) > 0) {
  avg_cm_kl_pen <- Reduce(`+`, cm_list_kl_pen) / length(cm_list_kl_pen)
  
  cm_row_norm <- sweep(avg_cm_kl_pen, 1, rowSums(avg_cm_kl_pen), "/")
  cm_row_norm[is.nan(cm_row_norm)] <- 0
  df_row <- melt(cm_row_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_row <- ggplot(df_row, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,1)) +
    labs(title = paste("KL Penalized: Row Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_row)
  ggsave("avg_cm_KL_pen_row_norm.png", p_row, width = 7, height = 6)
  
  cm_col_norm <- sweep(avg_cm_kl_pen, 2, colSums(avg_cm_kl_pen), "/")
  cm_col_norm[is.nan(cm_col_norm)] <- 0
  df_col <- melt(cm_col_norm, varnames = c("True", "Predicted"), value.name = "Proportion")
  p_col <- ggplot(df_col, aes(x = Predicted, y = True, fill = Proportion)) +
    geom_tile() +
    geom_text(aes(label = round(Proportion, 2)), size = 3) +
    scale_fill_gradient(low = "white", high = "coral", limits = c(0,1)) +
    labs(title = paste("KL Penalized: Column Normalized -", group_all),
         x = "Predicted Label", y = "True Label") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_col)
  ggsave("avg_cm_KL_pen_col_norm.png", p_col, width = 7, height = 6)
}

cat("\n所有结果已保存。\n")
