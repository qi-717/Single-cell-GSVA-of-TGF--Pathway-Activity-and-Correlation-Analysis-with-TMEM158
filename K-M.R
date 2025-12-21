exp <- read.csv("TP53-USP14.csv")
OS <- read.csv("TCGA-SARC-T-OS.csv")
exp1 <- merge(exp,OS,by.x = "SYMBOL",by.y = "SYMBOL")

exp1$gene1_group <- ifelse(exp1$TP53 > median(exp1$TP53), "TP53-High", "TP53-Low")
exp1$gene2_group <- ifelse(exp1$USP14 > median(exp1$USP14), "USP14-High", "USP14-Low")

exp1$group <- paste(exp1$gene1_group, exp1$gene2_group, sep = "_")  
rownames(exp1) <- exp1$SYMBOL
exp1 <- exp1[,-1]

# 加载必要的包
library(survival)
library(survminer)

# 构建生存对象
surv_obj <- Surv(time = exp1$OS.time, event = exp1$OS)

# 拟合生存模型
fit <- survfit(surv_obj ~ group, data = exp1)

# 绘制KM曲线
ggsurvplot(
  fit,
  data = exp1,
  risk.table = TRUE,             # 显示风险表
  pval = TRUE,                   # 显示 p 值
  conf.int = TRUE,               # 显示置信区间
  xlab = "Time (days)",          # 横轴标签
  ylab = "Survival Probability", # 纵轴标签
  palette = "Dark2",             # 配色方案
  title = "Kaplan-Meier Survival Curve by TP53 and USP14 Expression",
  legend.title = "Group",
  legend.labs = levels(factor(exp1$group))
)


pairwise_survdiff(Surv(OS.time, OS) ~ group, data = exp1, p.adjust.method = "BH")
coxph(Surv(OS.time, OS) ~ group, data = exp1) %>% summary()
fit.cox <- coxph(Surv(OS.time, OS) ~ group, data = exp1)
ggforest(fit.cox, data = exp1)
