library(GSVA)
library(Hmisc) # rcorr
library(Seurat)

Pathway_gs <- read.csv("TGFb_gene.csv")
sce <- readRDS("Step3.seurat.data_after_celltype.rds")

# —— 1. 取出 Malignant cells ——
Idents(sce) <- "celltype"
sce_sub <- subset(sce, idents = " ")
table(sce$sample)
# —— 2. 提取表达矩阵 & 运行 GSVA ——
# 推荐用 GetAssayData 取 normalized data
counts <- sce_sub@assays$integrated@data
counts <- as.matrix(counts)
Pathway_gsva <- gsva(gsvaParam(
  expr = counts,
  Pathway_gs,
  kcdf = "Gaussian"
))

# GSVA 直接返回一个 matrix：行是基因集，列是细胞
# 取“Lactate_Metabolism”这一路径在每个细胞上的分数
Pathway_score <- Pathway_gsva["SYMBOL", ]

tmem158_expr <- FetchData(sce_sub, vars = "TMEM158")
tmem158_expr <- tmem158_expr$TMEM158

cor_result <- rcorr(Pathway_score, tmem158_expr, type = "spearman")
cor_result

rho <- cor_result$r[1, 2]
pvalue <- cor_result$P[1, 2]
rho
pvalue

library(ggplot2)

df <- data.frame(
  Pathway_score = Pathway_score,
  TMEM158 = tmem158_expr
)

ggplot(df, aes(TMEM158,Pathway_score)) +
  geom_point(alpha = 0.4, size = 1) +
  geom_smooth(method = "lm", color = "red") +
  theme_classic() +
  ggtitle(paste0("Spearman rho = ", round(rho, 3),
                 ", p = ", signif(pvalue, 3)))
