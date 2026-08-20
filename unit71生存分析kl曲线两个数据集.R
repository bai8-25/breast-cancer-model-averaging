# 加载所需包（若未安装，请先运行 install.packages(c("readxl", "survival", "survminer", "ggplot2")))
library(readxl)
library(survival)
library(survminer)
library(ggplot2)

# 1. 读取数据（请确保文件路径正确）
dat <-TCGA_KLxlsx

library(readxl)
library(survival)
library(survminer)
library(ggplot2)

dat<- TCGA_external_kl
dat<-TCGA_KLxlsx
dat$PAM50 <- factor(dat$PAM50,
                    levels = c("Basal-like", "HER2-enriched", 
                               "Luminal A", "Luminal B", "Normal-like"))

surv_obj <- Surv(time = dat$OS.time, event = dat$OS.event)
fit <- survfit(surv_obj ~ PAM50, data = dat)
p <- ggsurvplot(
  fit,
  data = dat,
  conf.int = TRUE,
  conf.int.alpha = 0.1,
  pval = TRUE,
  pval.method = TRUE,
  legend.title = "PAM50亚型,
  legend.labs = levels(dat$PAM50),
  palette = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"),
  xlab = "时间 (天)",
  ylab = "生存概率",
  break.time.by = 500,               # 改为500（原50）
  surv.scale = "percent",
  title = "基于PAM50亚型的Kaplan-Meier生存曲线 (TCGA)",
  ggtheme = theme_bw() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      plot.title = element_text(hjust = 0.5, size = 14)
    )
)
print(p)
ggsave("TCGA_KM_curves_with_title_p.png", plot = p$plot, width = 8, height = 6, dpi = 300)












# 1. 重新读取原始文件（请确认文件路径正确）
library(readxl)
METABRIC_clean <-METABRIC_KL   # 替换为您的实际文件名

# 7. 创建生存对象并拟合
library(survival)
surv_obj <- Surv(time = METABRIC_clean$OS.time, event = METABRIC_clean$OS.event)
fit <- survfit(surv_obj ~ PAM50, data = METABRIC_clean)

library(survminer)

p <- ggsurvplot(
  fit, data = METABRIC_clean,
  conf.int = TRUE,
  conf.int.alpha = 0.1,
  pval = TRUE,
  pval.method = TRUE,
  legend.title = "PAM50 Subtype",
  legend.labs = c("Basal-like", "HER2-enriched", 
                  "Luminal A", "Luminal B", "Normal-like"),  # 手动指定图例标签，去掉"PAM50="前缀
  palette = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"),
  xlab = "Time (Days)",
  ylab = "Survival Probability",
  break.time.by = 500,
  surv.scale = "percent",
  title = "Kaplan-Meier Survival Curves by PAM50 Subtype (METABRIC)",
  ggtheme = theme_bw() + theme(plot.title = element_text(hjust = 0.5))
)

print(p)
ggsave("METABR_KM_curves_with_title.png", plot = p$plot, width = 8, height = 6, dpi = 300)




# ============================== TCGA 数据 ==============================
dat <- TCGA_KLxlsx
dat$PAM50 <- factor(dat$PAM50,
                    levels = c("Basal-like", "HER2-enriched", 
                               "Luminal A", "Luminal B", "Normal-like"))

surv_obj <- Surv(time = dat$OS.time, event = dat$OS.event)
fit <- survfit(surv_obj ~ PAM50, data = dat)
p <- ggsurvplot(
  fit,
  data = dat,
  conf.int = TRUE,
  conf.int.alpha = 0.1,
  pval = TRUE,
  pval.method = TRUE,
  legend.title = "PAM50亚型",                      # 图例标题中文
  legend.labs = levels(dat$PAM50),
  palette = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"),
  xlab = "时间 (天)",                              # 横坐标中文
  ylab = "生存概率",                               # 纵坐标中文
  break.time.by = 500,
  surv.scale = "percent",
  title = "基于PAM50亚型的Kaplan-Meier生存曲线 (TCGA)",  # 标题中文
  ggtheme = theme_bw() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      plot.title = element_text(hjust = 0.5, size = 14)
    )
)
print(p)
ggsave("TCGA_KM_curves_with_title_p.png", plot = p$plot, width = 8, height = 6, dpi = 300)

# ============================== METABRIC 数据 ==============================
library(readxl)
METABRIC_clean <- METABRIC_KL   # 请确保对象名正确

surv_obj <- Surv(time = METABRIC_clean$OS.time, event = METABRIC_clean$OS.event)
fit <- survfit(surv_obj ~ PAM50, data = METABRIC_clean)

p <- ggsurvplot(
  fit, data = METABRIC_clean,
  conf.int = TRUE,
  conf.int.alpha = 0.1,
  pval = TRUE,
  pval.method = TRUE,
  legend.title = "PAM50亚型",                      # 图例标题中文
  legend.labs = c("Basal-like", "HER2-enriched", 
                  "Luminal A", "Luminal B", "Normal-like"),
  palette = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"),
  xlab = "时间 (天)",                              # 横坐标中文
  ylab = "生存概率",                               # 纵坐标中文
  break.time.by = 500,
  surv.scale = "percent",
  title = "基于PAM50亚型的Kaplan-Meier生存曲线 (METABRIC)",  # 标题中文
  ggtheme = theme_bw() + theme(plot.title = element_text(hjust = 0.5))
)

print(p)
ggsave("METABR_KM_curves_with_title.png", plot = p$plot, width = 8, height = 6, dpi = 300)