# 加载包
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

# 读取数据
tcga <- TCGA_data_415_unscaled_xin_CNA
metabric <- metabric_data_filtered_107_unscaled_5_CNA

tcga$Dataset <- "TCGA"
metabric$Dataset <- "METABRIC"

# CNA 特征映射（CNA1~CNA21 -> CNV_V2~CNV_V22）
feature_map <- c(
  "CNA1" = "CNV_V2", "CNA2" = "CNV_V3", "CNA3" = "CNV_V4",
  "CNA4" = "CNV_V5", "CNA5" = "CNV_V6", "CNA6" = "CNV_V7",
  "CNA7" = "CNV_V8", "CNA8" = "CNV_V9", "CNA9" = "CNV_V10",
  "CNA10" = "CNV_V11", "CNA11" = "CNV_V12", "CNA12" = "CNV_V13",
  "CNA13" = "CNV_V14", "CNA14" = "CNV_V15", "CNA15" = "CNV_V16",
  "CNA16" = "CNV_V17", "CNA17" = "CNV_V18", "CNA18" = "CNV_V19",
  "CNA19" = "CNV_V20", "CNA20" = "CNV_V21", "CNA21" = "CNV_V22"
)
selected_cols <- unname(feature_map)

# 转换为数值型（避免类型错误）
tcga <- tcga %>% mutate(across(all_of(selected_cols), as.numeric))
metabric <- metabric %>% mutate(across(all_of(selected_cols), as.numeric))

# 提取并合并
tcga_sub <- tcga %>% select(Sample_ID, PAM50, all_of(selected_cols), Dataset)
metabric_sub <- metabric %>% select(Sample_ID, PAM50, all_of(selected_cols), Dataset)
combined <- bind_rows(tcga_sub, metabric_sub)

# 转为长格式
long_data <- combined %>%
  pivot_longer(cols = all_of(selected_cols),
               names_to = "CNV_col",
               values_to = "Exposure") %>%
  mutate(Feature = names(feature_map)[match(CNV_col, feature_map)]) %>%
  select(-CNV_col)

# 设置特征顺序（CNA1~CNA21）
long_data$Feature <- factor(long_data$Feature, levels = paste0("CNA", 1:21))

# 箱线图
p_cna <- ggplot(long_data, aes(x = Feature, y = Exposure, fill = Dataset)) +
  geom_boxplot(outlier.size = 0.5, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("TCGA" = "#8DB6CE", "METABRIC" = "#E6B8B8"), name = "数据集") +
  labs(title = "CNA特征暴露度分布比较",
       x = "拷贝数变异特征", y = "暴露度 (Count)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5))

print(p_cna)
ggsave("CNA_boxplot.png", p_cna, width = 12, height = 6, dpi = 300)




# 加载包
library(dplyr)
library(tidyr)
library(ggplot2)

# 使用已存在的数据框（无需再读取）
tcga <- TCGA_data_415_unscaled_xin_snv
metabric <- metabric_data_filtered_107_unscaled_5_snv


tcga$Dataset <- "TCGA"
metabric$Dataset <- "METABRIC"

# SNV 特征映射（SNV1~SNV30 -> SNV_COSMIC_1~SNV_COSMIC_30）
feature_map <- setNames(paste0("SNV_COSMIC_", 1:30), paste0("SNV", 1:30))
selected_cols <- unname(feature_map)

# 数值转换
tcga <- tcga %>% mutate(across(all_of(selected_cols), as.numeric))
metabric <- metabric %>% mutate(across(all_of(selected_cols), as.numeric))

# 提取并合并
tcga_sub <- tcga %>% select(Sample_ID, PAM50, all_of(selected_cols), Dataset)
metabric_sub <- metabric %>% select(Sample_ID, PAM50, all_of(selected_cols), Dataset)
combined <- bind_rows(tcga_sub, metabric_sub)

# 长格式
long_data <- combined %>%
  pivot_longer(cols = all_of(selected_cols),
               names_to = "SNV_col",
               values_to = "Exposure") %>%
  mutate(Feature = names(feature_map)[match(SNV_col, feature_map)]) %>%
  select(-SNV_col)

# 因子顺序
long_data$Feature <- factor(long_data$Feature, levels = paste0("SNV", 1:30))

# 箱线图
p_snv <- ggplot(long_data, aes(x = Feature, y = Exposure, fill = Dataset)) +
  geom_boxplot(outlier.size = 0.5, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("TCGA" = "#8DB6CE", "METABRIC" = "#E6B8B8"), name = "数据集") +
  labs(title = "SNV特征暴露度分布比较",
       x = "SNV特征", y = "暴露度 (Count)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5))

print(p_snv)
ggsave("SNV_boxplot.png", p_snv, width = 14, height = 6, dpi = 300)





# 读取数据（请替换为实际 RNA 数据文件）
tcga <- TCGA_data_415_unscaled_xin_RNA       # 修改为您的 RNA 文件
metabric <- metabric_data_filtered_107_unscaled_5_RNA

tcga$Dataset <- "TCGA"
metabric$Dataset <- "METABRIC"

# 自动识别 RNA 特征列（格式 MRNA_HALLMARK_XXX_z）
rna_cols_original <- grep("^MRNA_HALLMARK_.*_z$", names(tcga), value = TRUE)
new_names <- gsub("^MRNA_HALLMARK_|_z$", "", rna_cols_original)
feature_map <- setNames(rna_cols_original, new_names)
selected_cols <- unname(feature_map)

# 数值转换
tcga <- tcga %>% mutate(across(all_of(selected_cols), as.numeric))
metabric <- metabric %>% mutate(across(all_of(selected_cols), as.numeric))

# 提取并合并
tcga_sub <- tcga %>% select(Sample_ID, PAM50, all_of(selected_cols), Dataset)
metabric_sub <- metabric %>% select(Sample_ID, PAM50, all_of(selected_cols), Dataset)
combined <- bind_rows(tcga_sub, metabric_sub)

# 长格式
long_data <- combined %>%
  pivot_longer(cols = all_of(selected_cols),
               names_to = "RNA_col",
               values_to = "Exposure") %>%
  mutate(Feature = names(feature_map)[match(RNA_col, feature_map)]) %>%
  select(-RNA_col)

# 因子顺序（按照原始列出现顺序）
long_data$Feature <- factor(long_data$Feature, levels = new_names)

# 箱线图（横轴标签较多，进一步倾斜并缩小字体）
p_rna <- ggplot(long_data, aes(x = Feature, y = Exposure, fill = Dataset)) +
  geom_boxplot(outlier.size = 0.3, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("TCGA" = "#8DB6CE", "METABRIC" = "#E6B8B8"), name = "数据集") +
  labs(title = "RNA特征暴露度分布比较",
       x = "RNA特征", y = "暴露度 (Count)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5))

print(p_rna)
ggsave("RNA_boxplot.png", p_rna, width = 18, height = 6, dpi = 300)
