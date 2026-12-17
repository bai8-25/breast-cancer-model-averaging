# ==================== 使用已保存的 CSV 重新绘制热力图（显示相关系数） ====================
library(pheatmap)

# 1. 定义颜色与断点（同原代码）
my_color <- colorRampPalette(c("blue", "white", "red"))(100)
breaks   <- seq(-1, 1, length.out = 101)

# 2. 辅助函数：从 CSV 读取矩阵（保留行名、列名）
read_cor_matrix <- function(file) {
  mat <- read.csv(file, row.names = 1, check.names = FALSE)
  as.matrix(mat)
}

# 3. 辅助函数：绘制带数字的热力图
draw_heatmap_with_numbers <- function(mat, title, filename, width, height,
                                      cluster_rows = TRUE, cluster_cols = TRUE) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  
  # 动态调整字体大小（行数/列数越多，字体适当缩小）
  base_size <- 14
  if (n_rows > 20) base_size <- 10
  if (n_rows > 30) base_size <- 8
  if (n_cols > 20) base_size <- min(base_size, 10)
  
  pheatmap(mat,
           main = title,
           cluster_rows = cluster_rows,
           cluster_cols = cluster_cols,
           display_numbers = TRUE,          # 关键：显示数字
           number_format = "%.2f",          # 保留两位小数
           number_color = "black",          # 数字颜色
           fontsize_number = base_size * 0.8, # 数字字体大小（相对标签稍小）
           fontsize_row = base_size,
           fontsize_col = base_size,
           fontface_row = "bold",
           fontface_col = "bold",
           color = my_color,
           breaks = breaks,
           filename = filename,
           width = width,
           height = height,
           silent = TRUE)                   # 避免自动打印
}

# 4. 读取四个 CSV 文件
cor_cna           <- read_cor_matrix("cor_CNA_selected.csv")
cor_cna_snv_rna   <- read_cor_matrix("cor_CNA_vs_SNV_RNA.csv")
cor_snv_snv_rna   <- read_cor_matrix("cor_SNV_vs_SNV_RNA.csv")
cor_rna           <- read_cor_matrix("cor_RNA_selected.csv")

# 5. 绘制热力图（可根据原始矩阵形状调整聚类和尺寸）
# 5.1 CNA vs CNA（方阵）
draw_heatmap_with_numbers(cor_cna,
                          title = "CNA 选定特征相关性（含相关系数）",
                          filename = "heatmap_CNA_vs_CNA_with_numbers.png",
                          width = 10, height = 10,
                          cluster_rows = TRUE, cluster_cols = TRUE)

# 5.2 CNA vs (SNV+RNA)（矩形）
draw_heatmap_with_numbers(cor_cna_snv_rna,
                          title = "CNA 与 (SNV+RNA) 相关性（含相关系数）",
                          filename = "heatmap_CNA_vs_SNV_RNA_with_numbers.png",
                          width = 15, height = 8,
                          cluster_rows = TRUE, cluster_cols = TRUE)

# 5.3 SNV vs (SNV+RNA)（矩形）
draw_heatmap_with_numbers(cor_snv_snv_rna,
                          title = "SNV 与 (SNV+RNA) 相关性（含相关系数）",
                          filename = "heatmap_SNV_vs_SNV_RNA_with_numbers.png",
                          width = 15, height = 8,
                          cluster_rows = TRUE, cluster_cols = TRUE)

# 5.4 RNA vs RNA（方阵）
draw_heatmap_with_numbers(cor_rna,
                          title = "RNA 选定特征相关性（含相关系数）",
                          filename = "heatmap_RNA_vs_RNA_with_numbers.png",
                          width = 14, height = 14,
                          cluster_rows = TRUE, cluster_cols = TRUE)

cat("四个带相关系数标注的热力图已生成，文件保存在当前工作目录下。\n")




# ========== 从已保存的 CSV 绘制热力图：保持顺序、显示系数、放大加粗字体 ==========
library(pheatmap)

# 1. 读取 CSV 矩阵（自动保留行名、列名及原始顺序）
read_cor_matrix <- function(file) {
  mat <- read.csv(file, row.names = 1, check.names = FALSE)
  as.matrix(mat)
}

# 2. 颜色与断点（蓝 → 白 → 红）
my_color <- colorRampPalette(c("blue", "white", "red"))(100)
breaks   <- seq(-1, 1, length.out = 101)

# 3. 绘制函数（强制不聚类，保持顺序；字体放大加粗）
draw_heatmap_ordered <- function(mat, title, filename, width, height) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  
  # 根据矩阵大小动态调整标签字体，但整体偏大加粗
  if (n_rows > 30) {
    fontsize_row <- 12
  } else if (n_rows > 15) {
    fontsize_row <- 14
  } else {
    fontsize_row <- 16
  }
  
  if (n_cols > 30) {
    fontsize_col <- 12
  } else if (n_cols > 15) {
    fontsize_col <- 14
  } else {
    fontsize_col <- 16
  }
  
  # 数字字体大小（约为标签字体的 0.9 倍，保证清晰）
  fontsize_number <- min(fontsize_row, fontsize_col) * 0.9
  
  pheatmap(mat,
           main = title,
           cluster_rows = FALSE,    # 关键：按原始顺序不聚类
           cluster_cols = FALSE,    # 关键：按原始顺序不聚类
           display_numbers = TRUE,
           number_format = "%.2f",
           number_color = "black",
           fontsize_number = fontsize_number,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontface_row = "bold",
           fontface_col = "bold",
           color = my_color,
           breaks = breaks,
           filename = filename,
           width = width,
           height = height,
           silent = TRUE)
}

# 4. 读取四个矩阵
cor_cna           <- read_cor_matrix("cor_CNA_selected.csv")
cor_cna_snv_rna   <- read_cor_matrix("cor_CNA_vs_SNV_RNA.csv")
cor_snv_snv_rna   <- read_cor_matrix("cor_SNV_vs_SNV_RNA.csv")
cor_rna           <- read_cor_matrix("cor_RNA_selected.csv")

# 5. 绘制并保存（尺寸与原代码保持一致，顺序固定）
draw_heatmap_ordered(cor_cna,
                     title = "CNA 选定特征相关性",
                     filename = "heatmap_CNA_vs_CNA_ordered_with_numbers.png",
                     width = 10, height = 10)

draw_heatmap_ordered(cor_cna_snv_rna,
                     title = "CNA 与 (SNV+RNA) 相关性",
                     filename = "heatmap_CNA_vs_SNV_RNA_ordered_with_numbers.png",
                     width = 15, height = 8)

draw_heatmap_ordered(cor_snv_snv_rna,
                     title = "SNV 与 (SNV+RNA) 相关性",
                     filename = "heatmap_SNV_vs_SNV_RNA_ordered_with_numbers.png",
                     width = 15, height = 8)

draw_heatmap_ordered(cor_rna,
                     title = "RNA 选定特征相关性",
                     filename = "heatmap_RNA_vs_RNA_ordered_with_numbers.png",
                     width = 14, height = 14)

cat("✅ 四个热力图已生成，严格保持 CSV 中的原始顺序（未聚类），所有字体已加粗放大，相关系数已标注两位小数。\n")


# ========== 从已保存的 CSV 绘制热力图：保持顺序、显示系数、放大加粗所有字体（含标题、图注） ==========
library(pheatmap)

# 1. 读取 CSV 矩阵（自动保留行名、列名及原始顺序）
read_cor_matrix <- function(file) {
  mat <- read.csv(file, row.names = 1, check.names = FALSE)
  as.matrix(mat)
}

# 2. 颜色与断点（蓝 → 白 → 红）
my_color <- colorRampPalette(c("blue", "white", "red"))(100)
breaks   <- seq(-1, 1, length.out = 101)

# 3. 绘制函数（强制不聚类，保持顺序；标题、图注、标签、数字全部放大加粗）
draw_heatmap_ordered <- function(mat, title, filename, width, height) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  
  # 行列标签字体：根据矩阵大小微调，但整体保留足够大且加粗
  if (n_rows > 30) {
    fontsize_row <- 13
  } else if (n_rows > 15) {
    fontsize_row <- 15
  } else {
    fontsize_row <- 17
  }
  
  if (n_cols > 30) {
    fontsize_col <- 13
  } else if (n_cols > 15) {
    fontsize_col <- 15
  } else {
    fontsize_col <- 17
  }
  
  # 数字字体大小（略小于标签，但仍清晰）
  fontsize_number <- min(fontsize_row, fontsize_col) * 0.85
  
  pheatmap(mat,
           main = title,
           cluster_rows = FALSE,    # 严格保持 CSV 中的原始行顺序
           cluster_cols = FALSE,    # 严格保持 CSV 中的原始列顺序
           display_numbers = TRUE,
           number_format = "%.2f",
           number_color = "black",
           fontsize_number = fontsize_number,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontsize = 18,           # 关键：增大标题和图例（图注）字体
           fontface_row = "bold",
           fontface_col = "bold",
           main_cex = 1.2,          # pheatmap 中 main_cex 无效，实际用 fontsize 控制；保留无影响
           color = my_color,
           breaks = breaks,
           filename = filename,
           width = width,
           height = height,
           silent = TRUE)
}

# 4. 读取四个矩阵
cor_cna           <- read_cor_matrix("cor_CNA_selected.csv")
cor_cna_snv_rna   <- read_cor_matrix("cor_CNA_vs_SNV_RNA.csv")
cor_snv_snv_rna   <- read_cor_matrix("cor_SNV_vs_SNV_RNA.csv")
cor_rna           <- read_cor_matrix("cor_RNA_selected.csv")

# 5. 绘制并保存（尺寸与原代码保持一致，顺序固定）
draw_heatmap_ordered(cor_cna,
                     title = "CNA 选定特征相关性",
                     filename = "heatmap_CNA_vs_CNA_ordered_with_numbers.png",
                     width = 10, height = 10)

draw_heatmap_ordered(cor_cna_snv_rna,
                     title = "CNA 与 (SNV+RNA) 相关性",
                     filename = "heatmap_CNA_vs_SNV_RNA_ordered_with_numbers.png",
                     width = 15, height = 8)

draw_heatmap_ordered(cor_snv_snv_rna,
                     title = "SNV 与 (SNV+RNA) 相关性",
                     filename = "heatmap_SNV_vs_SNV_RNA_ordered_with_numbers.png",
                     width = 15, height = 8)

draw_heatmap_ordered(cor_rna,
                     title = "RNA 选定特征相关性",
                     filename = "heatmap_RNA_vs_RNA_ordered_with_numbers.png",
                     width = 14, height = 14)

cat("✅ 四个热力图已生成：\n",
    " - 严格保持 CSV 中的原始顺序（未聚类）\n",
    " - 所有字体（标题、图例、行名、列名、数字）均已放大加粗\n",
    " - 每个格子内显示相关系数（保留两位小数）\n")




# ========== 从 CSV 绘制热力图：弱相关不标数字，字体放大加粗，保持顺序 ==========
library(pheatmap)

# 1. 读取 CSV 矩阵（自动保留行名、列名及原始顺序）
read_cor_matrix <- function(file) {
  mat <- read.csv(file, row.names = 1, check.names = FALSE)
  as.matrix(mat)
}

# 2. 颜色与断点（蓝 → 白 → 红）
my_color <- colorRampPalette(c("blue", "white", "red"))(100)
breaks   <- seq(-1, 1, length.out = 101)

# 3. 生成显示数字的矩阵：仅当 |r| >= threshold 时才显示数字（保留两位小数），否则显示空字符串
make_label_matrix <- function(mat, threshold = 0.3) {
  label_mat <- matrix("", nrow = nrow(mat), ncol = ncol(mat))
  for (i in 1:nrow(mat)) {
    for (j in 1:ncol(mat)) {
      r <- mat[i, j]
      if (!is.na(r) && abs(r) >= threshold) {
        label_mat[i, j] <- sprintf("%.2f", r)
      }
    }
  }
  rownames(label_mat) <- rownames(mat)
  colnames(label_mat) <- colnames(mat)
  return(label_mat)
}

# 4. 绘制函数（强制不聚类，保持顺序；弱相关不显示数字；所有字体放大加粗）
draw_heatmap_ordered <- function(mat, title, filename, width, height, threshold = 0.3) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  
  # 行列标签字体：根据矩阵大小微调，但整体保留足够大且加粗
  if (n_rows > 30) {
    fontsize_row <- 13
  } else if (n_rows > 15) {
    fontsize_row <- 15
  } else {
    fontsize_row <- 17
  }
  
  if (n_cols > 30) {
    fontsize_col <- 13
  } else if (n_cols > 15) {
    fontsize_col <- 15
  } else {
    fontsize_col <- 17
  }
  
  # 数字字体大小（略小于标签，但仍清晰）
  fontsize_number <- min(fontsize_row, fontsize_col) * 0.85
  
  # 生成仅显示强相关的数字矩阵
  label_mat <- make_label_matrix(mat, threshold)
  
  pheatmap(mat,
           main = title,
           cluster_rows = FALSE,    # 严格保持 CSV 中的原始行顺序
           cluster_cols = FALSE,    # 严格保持 CSV 中的原始列顺序
           display_numbers = label_mat,   # 使用自定义标签矩阵
           number_format = NULL,           # 因为 label_mat 已经是格式化字符串
           number_color = "black",
           fontsize_number = fontsize_number,
           fontsize_row = fontsize_row,
           fontsize_col = fontsize_col,
           fontsize = 18,            # 增大标题和图例（图注）字体
           fontface_row = "bold",
           fontface_col = "bold",
           color = my_color,
           breaks = breaks,
           filename = filename,
           width = width,
           height = height,
           silent = TRUE)
}

# 5. 读取四个矩阵
cor_cna           <- read_cor_matrix("cor_CNA_selected.csv")
cor_cna_snv_rna   <- read_cor_matrix("cor_CNA_vs_SNV_RNA.csv")
cor_snv_snv_rna   <- read_cor_matrix("cor_SNV_vs_SNV_RNA.csv")
cor_rna           <- read_cor_matrix("cor_RNA_selected.csv")

# 6. 设置弱相关阈值（绝对值小于此值时不显示数字）
THRESHOLD <- 0.2   # 您可以根据需要调整，例如 0.2、0.35 等

# 7. 绘制并保存（尺寸与原代码保持一致，顺序固定）
draw_heatmap_ordered(cor_cna,
                     title = "CNA 选定特征相关性（弱相关不标数字）",
                     filename = "heatmap_CNA_vs_CNA_threshold.png",
                     width = 10, height = 10,
                     threshold = THRESHOLD)

draw_heatmap_ordered(cor_cna_snv_rna,
                     title = "CNA 与 (SNV+RNA) 相关性（弱相关不标数字）",
                     filename = "heatmap_CNA_vs_SNV_RNA_threshold.png",
                     width = 15, height = 8,
                     threshold = THRESHOLD)

draw_heatmap_ordered(cor_snv_snv_rna,
                     title = "SNV 与 (SNV+RNA) 相关性（弱相关不标数字）",
                     filename = "heatmap_SNV_vs_SNV_RNA_threshold.png",
                     width = 15, height = 8,
                     threshold = THRESHOLD)

draw_heatmap_ordered(cor_rna,
                     title = "RNA 选定特征相关性（弱相关不标数字）",
                     filename = "heatmap_RNA_vs_RNA_threshold.png",
                     width = 14, height = 14,
                     threshold = THRESHOLD)

cat("✅ 四个热力图已生成：\n",
    " - 严格保持 CSV 中的原始顺序（未聚类）\n",
    " - 所有字体（标题、图例、行名、列名、数字）均已放大加粗\n",
    " - 仅显示 |相关系数| >= ", THRESHOLD, " 的数字（弱相关格子留白）\n", sep = "")




# ========== 使用 corrplot（基于 CSV 矩阵 + 阈值筛选弱相关），缩小方格内字体 ==========
library(corrplot)

# 1. 读取 CSV 矩阵
read_cor_matrix <- function(file) {
  mat <- read.csv(file, row.names = 1, check.names = FALSE)
  as.matrix(mat)
}

cor_cna           <- read_cor_matrix("cor_CNA_selected.csv")
cor_cna_snv_rna   <- read_cor_matrix("cor_CNA_vs_SNV_RNA.csv")
cor_snv_snv_rna   <- read_cor_matrix("cor_SNV_vs_SNV_RNA.csv")
cor_rna           <- read_cor_matrix("cor_RNA_selected.csv")

# 2. 阈值设定（绝对值低于此值的不显示数字）
THRESHOLD <- 0.1

# 3. 构造假 p 值矩阵（|r|>=阈值 → 显著；否则不显著）
make_fake_pmat <- function(cor_mat, threshold) {
  p_mat <- matrix(0.10, nrow = nrow(cor_mat), ncol = ncol(cor_mat))
  p_mat[abs(cor_mat) >= threshold] <- 0.01
  rownames(p_mat) <- rownames(cor_mat)
  colnames(p_mat) <- colnames(cor_mat)
  p_mat
}

# 4. 绘图函数（增加 number.cex 控制数字大小）
draw_corrplot_from_csv <- function(cor_mat, title, filename, width, height,
                                   is_square = TRUE, is_upper = TRUE, diag_hide = TRUE,
                                   number.cex = 0.6) {
  fake_p <- make_fake_pmat(cor_mat, THRESHOLD)
  
  pdf(file = filename, width = width, height = height)
  
  if (is_square) {
    corrplot(cor_mat, method = "color", type = ifelse(is_upper, "upper", "lower"),
             diag = !diag_hide,
             addCoef.col = "black",
             number.cex = number.cex,   # 缩小数字字体
             tl.col = "black", tl.srt = 45,
             p.mat = fake_p, sig.level = 0.05, insig = "blank",
             col = colorRampPalette(c("blue", "white", "red"))(100),
             mar = c(0, 0, 1, 0))
  } else {
    corrplot(cor_mat, method = "color", type = "full",
             addCoef.col = "black",
             number.cex = number.cex,   # 缩小数字字体
             tl.col = "black", tl.srt = 45,
             p.mat = fake_p, sig.level = 0.05, insig = "blank",
             col = colorRampPalette(c("blue", "white", "red"))(100),
             mar = c(0, 0, 1, 0))
  }
  title(main = title, cex.main = 1.5, font.main = 2)
  dev.off()
}

# 5. 绘制四个图（数字字体大小设为 0.6）
draw_corrplot_from_csv(cor_cna,
                       title = paste0("CNA 选定特征相关性（|r| ≥ ", THRESHOLD, " 显示数字）"),
                       filename = "heatmap_CNA_vs_CNA_corrplot_threshold.pdf",
                       width = 6, height = 6, is_square = TRUE, is_upper = TRUE, diag_hide = TRUE,
                       number.cex = 1)

draw_corrplot_from_csv(cor_rna,
                       title = paste0("RNA 选定特征相关性（|r| ≥ ", THRESHOLD, " 显示数字）"),
                       filename = "heatmap_RNA_vs_RNA_corrplot_threshold.pdf",
                       width = 10, height = 10, is_square = TRUE, is_upper = TRUE, diag_hide = TRUE,
                       number.cex = 0.6)

draw_corrplot_from_csv(cor_cna_snv_rna,
                       title = paste0("CNA 与 (SNV+RNA) 相关性（|r| ≥ ", THRESHOLD, " 显示数字）"),
                       filename = "heatmap_CNA_vs_SNV_RNA_corrplot_threshold.pdf",
                       width = 12, height = 6, is_square = FALSE,
                       number.cex = 0.6)

draw_corrplot_from_csv(cor_snv_snv_rna,
                       title = paste0("SNV 与 (SNV+RNA) 相关性（|r| ≥ ", THRESHOLD, " 显示数字）"),
                       filename = "heatmap_SNV_vs_SNV_RNA_corrplot_threshold.pdf",
                       width = 12, height = 5, is_square = FALSE,
                       number.cex = 0.6)

cat("✅ 四个热力图已生成，方格内数字字体已缩小（number.cex = 0.6），样式与 corrplot 示例一致。\n")
