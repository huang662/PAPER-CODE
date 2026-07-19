# ============================================================================
# 小鼠大脑皮层 bulk RNA TPM 数据分析流程（最终版本）
# GSE298938 - TBI vs Sham
# 处理ID匹配问题：支持ENSRNOG + 重复基因名
# ============================================================================

library(tidyverse)
library(readr)
library(limma)

# ============================================================================
# 第1部分：数据加载
# ============================================================================

cat("▶ 正在加载数据...\n")

# 读取TPM数据
tpm_data <- read.csv("C:/Users/Admin/Desktop/TBI1D/GSE298938bluk/GSE298938TPM.csv") %>%
  column_to_rownames("Name") %>%
  as.matrix()

# 读取注释文件（不转为rownames，避免重复问题）
annotation_raw <- read.csv("C:/Users/Admin/Desktop/TBI1D/GSE298938bluk/zhushi.csv")
colnames(annotation_raw) <- c("ENSRNID", "GeneName")

cat("✓ 数据加载完成\n\n")

# ============================================================================
# 第2部分：ID注释匹配（处理重复基因名）
# ============================================================================

cat("▶ 正在构建ID映射关系...\n")

# 创建注释匹配函数（使用向量化操作，避免重复问题）
get_gene_annotation <- function(tpm_ids, annotation_df) {
  # 输入：TPM中的基因ID列表
  # 输出：对应的标准化基因名
  
  result <- character(length(tpm_ids))
  
  for(i in seq_along(tpm_ids)) {
    id <- tpm_ids[i]
    
    # 方法1：直接在ENSRNOG列中查找
    match_idx <- which(annotation_df$ENSRNID == id)
    if(length(match_idx) > 0) {
      # 如果有多条匹配，取第一条
      result[i] <- annotation_df$GeneName[match_idx[1]]
      next
    }
    
    # 方法2：在基因名列中查找
    match_idx <- which(annotation_df$GeneName == id)
    if(length(match_idx) > 0) {
      result[i] <- id  # 如果本身就是基因名，保留
      next
    }
    
    # 都找不到，保留原ID
    result[i] <- id
  }
  
  return(result)
}

# 应用注释函数
gene_names <- get_gene_annotation(rownames(tpm_data), annotation_raw)

# 创建基因信息表
gene_info <- data.frame(
  GeneID = rownames(tpm_data),
  GeneName = gene_names,
  IDType = ifelse(grepl("^ENSRNOG", rownames(tpm_data)), "ENSRNOG", "Other"),
  IsAnnotated = rownames(tpm_data) != gene_names,
  stringsAsFactors = FALSE
)

cat("✓ ID映射完成\n\n")

# 显示映射统计
cat("═══════════════════════════════════════\n")
cat("ID类型统计\n")
cat("═══════════════════════════════════════\n")
cat(sprintf("ENSRNOG IDs: %d\n", sum(gene_info$IDType == "ENSRNOG")))
cat(sprintf("其他类型IDs: %d\n", sum(gene_info$IDType == "Other")))
cat(sprintf("已注释的基因数: %d (%.1f%%)\n",
            sum(gene_info$IsAnnotated),
            sum(gene_info$IsAnnotated) / nrow(gene_info) * 100))
cat("\n")

# 显示注释成功的基因示例
cat("注释成功的基因示例 (前15个):\n")
annotated_examples <- gene_info %>%
  filter(IsAnnotated) %>%
  head(15)
print(annotated_examples)
cat("\n")

# ============================================================================
# 第3部分：样本信息和基本统计
# ============================================================================

group <- data.frame(
  Sample = colnames(tpm_data),
  Group = c(rep("Sham", 8), rep("TBI", 8)),
  Replicate = rep(1:8, 2),
  stringsAsFactors = FALSE
)

cat("═══════════════════════════════════════\n")
cat("基本数据信息\n")
cat("═══════════════════════════════════════\n")
cat(sprintf("TPM数据: %d 个基因 × %d 个样本\n", nrow(tpm_data), ncol(tpm_data)))
cat(sprintf("  - Sham 组: %d 个样本\n", sum(sample_info$Group == "Sham")))
cat(sprintf("  - TBI 组: %d 个样本\n", sum(sample_info$Group == "TBI")))
cat("\n")
print(sample_info)
cat("\n")

# ============================================================================
# 第4部分：创建带注释的完整表达矩阵
# ============================================================================

cat("▶ 正在创建注释表达矩阵...\n")

tpm_annotated <- tpm_data %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  cbind(GeneName = gene_info$GeneName, .) %>%
  select(GeneID, GeneName, everything()) %>%
  as.data.frame()

cat("✓ 注释矩阵创建完成\n\n")

# 显示前20行
cat("表达矩阵示例 (前20行):\n")
print(tpm_annotated %>%
        select(GeneID, GeneName, Sham1:Sham3, TBI1:TBI3) %>%
        head(20))
cat("\n")


tpm_annotated <- tpm_annotated[!duplicated(tpm_annotated$GeneName), ]

rownames(tpm_annotated)=tpm_annotated$GeneName
tpm_annotated <- tpm_annotated[, -c(1, 2)]

exp=tpm_annotated

################################################################
#   General expression data visualization
boxplot(exp,outline=FALSE, notch=T,col=F, las=2)
range(exp)
exp <- log2(exp+1)
range(exp)

exp=normalizeBetweenArrays(exp)
boxplot(exp,outline=FALSE, notch=T,col=F, las=2)
write.csv(exp, file = "exp.csv")

##质控箱图

par(mar = c(5, 5, 4, 3), font.main = 3, cex.main = 1.8, cex.axis = 1.2, cex.lab = 1.4)

bp <- boxplot(exp, 
              outline = FALSE, 
              notch = TRUE,
              col = c(rep("steelblue", 8), rep("orangered", 8)),
              las = 2,
              ylab = "log2(TPM + 1)",
              main = "GSE298938",
              cex.lab = 1.4,
              ylim = c(min(exp), max(exp) * 1.12))

abline(v = 8.5, lty = 2, col = "black", lwd = 3)

text(4, max(exp) * 1.08, "Sham (n=8)", 
     cex = 1.5, font = 2, col = "steelblue", xpd = TRUE)
text(12, max(exp) * 1.08, "TBI (n=8)", 
     cex = 1.5, font = 2, col = "orangered", xpd = TRUE)

abline(h = median(as.matrix(exp)), lty = 2, col = "gray50", lwd = 2)

grid(NA, NULL, col = "gray90")
##PCA#####
# 过滤零方差基因
gene_vars <- apply(exp, 1, var)
exp_filtered <- exp[gene_vars > 0, ]  # 只保留方差大于0的基因

cat(sprintf("过滤前基因数: %d\n", nrow(exp)))
cat(sprintf("过滤后基因数: %d\n", nrow(exp_filtered)))

cat("▶ 计算PCA...\n")

# 标准化：中心化和标准差
pca_result <- prcomp(t(exp_filtered), scale. = TRUE, center = TRUE)
summary(pca_result)

# 提取主成分
pca_data <- as.data.frame(pca_result$x[, 1:5])
pca_data$Sample <- rownames(pca_data)
pca_data <- left_join(pca_data, group, by = c("Sample" = "Sample"))

# 计算方差解释
var_explained <- (pca_result$sdev^2 / sum(pca_result$sdev^2)) * 100
cumsum_var <- cumsum(var_explained)
par(mar = c(5, 5, 4, 2), font.main = 2, cex.main = 1.5, cex.axis = 1.2, cex.lab = 1.3)

# 定义颜色和符号
colors <- ifelse(pca_data$Group == "Sham", "steelblue", "orangered")
shapes <- ifelse(pca_data$Group == "Sham", 16, 17)

plot(pca_data$PC1, pca_data$PC2,
     main = "A. Principal Component Analysis: PC1 vs PC2",
     xlab = sprintf("PC1 (%.2f%% variance)", var_explained[1]),
     ylab = sprintf("PC2 (%.2f%% variance)", var_explained[2]),
     col = colors,
     pch = shapes,
     cex = 3,
     cex.main = 1.5,
     cex.lab = 1.3,
     cex.axis = 1.2)

# 添加参考线
abline(h = 0, v = 0, lty = 2, col = "gray70", lwd = 1.5)

# 图例
legend("bottomright",
       legend = c("Sham", "TBI"),
       col = c("steelblue", "orangered"),
       pch = c(16, 17),
       cex = 1.3,
       pt.cex = 2)

# 网格
grid(col = "gray90")


# ============================================================================
# 差异表达分析 (limma)
# ============================================================================

cat("▶ 进行差异表达分析...\n")

# 构建设计矩阵
design <- model.matrix(~factor(group$Group))
colnames(design) <- c("Intercept", "TBI")

# 进行线性模型拟合
fit <- lmFit(exp_filtered, design)
fit2 <- eBayes(fit)

# 获取结果
deg_result <- topTable(fit2, coef = 2, number = Inf, adjust.method = "BH")
deg_result$GeneName <- rownames(deg_result)
deg_result$GeneID <- rownames(deg_result)

# 添加表达水平信息
sham_mean <- rowMeans(exp_filtered[, 1:8])
tbi_mean <- rowMeans(exp_filtered[, 9:16])

deg_result <- deg_result %>%
  mutate(
    Sham_Mean = sham_mean[rownames(deg_result)],
    TBI_Mean = tbi_mean[rownames(deg_result)],
    logFC = logFC,
    P.Value = P.Value,
    adj.P.Val = adj.P.Val,
    Direction = ifelse(logFC > 0, "Up", "Down")
  ) %>%
  select(GeneID, GeneName, logFC, Sham_Mean, TBI_Mean, P.Value, adj.P.Val, Direction, everything())
write.csv(deg_result, file = "deg_result.csv")

cat("✓ 差异分析完成\n\n")

# 显示统计信息
cat("═══════════════════════════════════════\n")
cat("差异基因统计 (FDR < 0.05, |logFC| > 1)\n")
cat("═══════════════════════════════════════\n")

deg_sig <- deg_result %>%
  filter(adj.P.Val < 0.05 & abs(logFC) > 1)

deg_up <- deg_sig %>% filter(logFC > 1)
deg_down <- deg_sig %>% filter(logFC < -1)

cat(sprintf("上调基因: %d\n", nrow(deg_up)))
cat(sprintf("下调基因: %d\n", nrow(deg_down)))
cat(sprintf("总计差异基因: %d\n\n", nrow(deg_sig)))

# 显示Top 10差异基因
cat("Top 10 上调基因:\n")
print(deg_up %>% 
        arrange(desc(logFC)) %>% 
        select(GeneName, logFC, Sham_Mean, TBI_Mean, P.Value, adj.P.Val) %>%
        head(10) %>%
        mutate(across(where(is.numeric), round, 4)))

cat("\nTop 10 下调基因:\n")
print(deg_down %>% 
        arrange(logFC) %>% 
        select(GeneName, logFC, Sham_Mean, TBI_Mean, P.Value, adj.P.Val) %>%
        head(10) %>%
        mutate(across(where(is.numeric), round, 4)))

# ============================================================================
# 图1：火山图 (传统风格)
# ============================================================================

cat("\n▶ 生成图表 1: 火山图 (传统风格)\n")


par(mar = c(5, 5, 4, 2), font.main = 2, cex.main = 1.6, cex.axis = 1.2, cex.lab = 1.3)

# 定义阈值
logfc_threshold <- 1
pval_threshold <- 0.05

# 定义颜色
colors <- ifelse(deg_result$adj.P.Val < pval_threshold & abs(deg_result$logFC) > logfc_threshold,
                 ifelse(deg_result$logFC > 0, "orangered", "steelblue"),
                 "gray70")

plot(deg_result$logFC, 
     -log10(deg_result$P.Value),
     main = "Volcano Plot: TBI vs Sham",
     xlab = "log2(Fold Change)",
     ylab = "-log10(P-value)",
     col = colors,
     pch = 16,
     cex = 1.2,
     cex.main = 1.6,
     cex.lab = 1.3,
     cex.axis = 1.2)

# 添加参考线
abline(v = c(-logfc_threshold, logfc_threshold), lty = 2, col = "gray", lwd = 2)
abline(h = -log10(pval_threshold), lty = 2, col = "gray", lwd = 2)

# 标注Top 10基因
top_up <- deg_up %>% arrange(desc(logFC)) %>% head(5)
top_down <- deg_down %>% arrange(logFC) %>% head(5)
top_genes <- rbind(top_up, top_down)

text(top_genes$logFC, -log10(top_genes$P.Value),
     labels = top_genes$GeneName,
     cex = 0.85,
     pos = c(2, 4)[((top_genes$logFC > 0) + 1)],
     offset = 0.5,
     col = ifelse(top_genes$logFC > 0, "darkred", "darkblue"),
     font = 2)

# 图例
legend("topleft",
       legend = c(sprintf("Up (n=%d)", nrow(deg_up)), 
                  sprintf("Down (n=%d)", nrow(deg_down)),
                  "Not significant"),
       col = c("orangered", "steelblue", "gray70"),
       pch = 16,
       cex = 1.2,
       pt.cex = 1.8)

grid(col = "gray90")

dev.off()

########热图
# ============================================================================
# 图4：Top 25 DEG热图
# ============================================================================

cat("▶ 生成图表 4: Top 25 DEG热图\n")

# 选择Top 25差异基因
top25_deg <- deg_sig %>%
  arrange(desc(abs(logFC))) %>%
  head(25)

heatmap_data <- exp[top25_deg$GeneName, ]

# 注释信息
ann_col <- data.frame(
  Group = group$Group,
  row.names = colnames(heatmap_data)
)

ann_colors <- list(
  Group = c(Sham = "steelblue", TBI = "orangered")
)

# 样本聚类
sample_order <- hclust(dist(t(heatmap_data)))$order
library(pheatmap)
par(mar = c(5, 5, 10, 2), font.main = 2, cex.main = 1.6, cex.axis = 1.2, cex.lab = 1.3)

pheatmap(heatmap_data[, sample_order],
         main = "Top 25 DEGs Heatmap",
         color = colorRampPalette(c("steelblue", "white", "orangered"))(50),
         breaks = seq(-3, 3, length.out = 51),
         scale = "row",
         cluster_cols = FALSE,
         cluster_rows = TRUE,
         annotation_col = ann_col,
         annotation_colors = ann_colors,
         fontsize = 12,
         fontsize_row = 12,
         cellwidth = 10,
         cellheight = 12,
         legend = TRUE)

dev.off()

cat("✓ 完成：04_Top25_DEG_Heatmap.png\n")



###cibersort#####
library(e1071)
library(parallel)
library(preprocessCore)
library(tidyverse)
library(ggplot2)
library(tinyarray)
library(tidyverse)

exp <- read.table("exp.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
exp1 = rownames_to_column(exp)
write.table(exp1,file = "exp1.txt",row.names = F,quote = F,sep = "\t")

exp2 = exp1

source("CIBERSORT.R")
sig_matrix <- "LM22.txt"   
mixture_file = 'exp1.txt'

res_cibersort <- CIBERSORT(sig_matrix, mixture_file, perm=1000, QN=TRUE)
save(res_cibersort,file = "res_cibersort.Rdata")   #保存中间文件
write.table(res_cibersort,file = "CIBERSORT-Results.txt",row.names = T,quote = F,sep = "\t")
res_cibersort <- read.table("CIBERSORT-Results1.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)


TME.results <- res_cibersort
TME.results[1:4,1:4]
re <- TME.results[,-(26:28)]
library(pheatmap)
k <- apply(re,2,function(x) {sum(x == 0) < nrow(TME.results)/2})
table(k)

re2 <- as.data.frame(t(re[,k]))

#####热图
group <- read.csv("group.csv",row.names = 1)###1列

an = data.frame(group = group,
                row.names = colnames(exp))
pheatmap(re2,scale = "row",
         show_colnames = F,
         annotation_col = an,
         color = colorRampPalette(c("steelblue", "white", "orangered"))(50))
dev.off()
#柱状图可视化细胞占比预测（注意需要把正常和异常区分）
library(RColorBrewer)
mypalette <- colorRampPalette(brewer.pal(8,"Set1"))

dat <- re %>% as.data.frame() %>%
  rownames_to_column("Sample") %>% 
  gather(key = Cell_type,value = Proportion,-Sample)

ggplot(dat,aes(Sample,Proportion,fill = Cell_type)) + 
  geom_bar(stat = "identity") +
  labs(fill = "Cell Type",x = "",y = "Estiamted Proportion") + 
  theme_bw() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "right") + 
  scale_y_continuous(expand = c(0.01,0)) +
  scale_fill_manual(values = mypalette(25))
####箱线图：展示免疫细胞之间的比较。
ggplot(dat,aes(Cell_type,Proportion,fill = Cell_type)) + 
  geom_boxplot(outlier.shape = 21,color = "black") + 
  theme_bw() + 
  labs(x = "Cell Type", y = "Estimated Proportion") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "bottom") + 
  scale_fill_manual(values = mypalette(25))
##让箱线图拥有顺序吧
a = dat %>% 
  group_by(Cell_type) %>% 
  summarise(m = median(Proportion)) %>% 
  arrange(desc(m)) %>% 
  pull(Cell_type)

dat$Cell_type = factor(dat$Cell_type,levels = a)

ggplot(dat,aes(Cell_type,Proportion,fill = Cell_type)) + 
  geom_boxplot(outlier.shape = 21,color = "black") + 
  theme_bw() + 
  labs(x = "Cell Type", y = "Estimated Proportion") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "bottom") + 
  scale_fill_manual(values = mypalette(25))

###既然我们已经把正常样本也算了，那就做个比较
group <- read.csv("group.csv")###2列
dat <- dat %>% inner_join(group,by="Sample") 

library(ggpubr)
library(ggplot2)
library(ggpubr) # 用于stat_compare_means

# 假设dat是你的数据框，包含Cell_type和Proportion两列，Group是分组变量
# mypalette是一个颜色向量，包含你希望使用的颜色

ggplot(dat, aes(x = Cell_type, y = Proportion, fill = group)) +
  geom_boxplot(outlier.shape = 21, color = "black") +
  theme_bw(base_size = 12) +
  labs(x = "Cell Type", y = "Estimated Proportion", fill = "Group") +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 70, vjust = 0.5, size = 14),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 13)
  ) +
  scale_fill_manual(values = c("steelblue", "orangered")) +
  stat_compare_means(
    aes(group = group, label = ..p.signif..),
    method = "kruskal.test"
  ) +
  coord_flip()




##WGCNA#######

rm(list = ls())  
options(stringsAsFactors = F)
Sys.setenv(LANGUAGE = "en")
library(WGCNA)
library(FactoMineR)
library(factoextra)  
library(tidyverse) # ggplot2 stringer dplyr tidyr readr purrr  tibble forcats
library(data.table) #多核读取文件
##3加载表达数据
data<-read.table("exp.txt",row.names = 1,sep = "\t",check.names = F,stringsAsFactors = F,header = T)

### 筛选MAD前5000的基因
keep_data <- data[order(apply(data,1,mad), decreasing = T)[1:5000],]
### 转置
datExpr0 <- as.data.frame(t(keep_data))
###加载性状数据
datTraits = read.csv("group.csv",row.names = 1)###1列


### 判断数据质量--缺失值
gsg <- goodSamplesGenes(datExpr0,verbose = 3)
gsg$allOK
if (!gsg$allOK){
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes],
                                              collapse = ", ")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:",
                     paste(rownames(datExpr0)[!gsg$goodSamples], collapse = ", ")));
  # Remove the offending genes and samples from the data:
  datExpr0 = datExpr0[gsg$goodSamples, gsg$goodGenes]
}
gsg <- goodSamplesGenes(datExpr0,verbose = 3)
gsg$allOK

### 绘制样品的系统聚类树
if(T){
  #针对样本做聚类树
  sampleTree <- hclust(dist(datExpr0), method = "average")
  par(mar = c(0,5,2,0))
  plot(sampleTree, main = "Sample clustering", sub="", xlab="", cex.lab = 2, 
       cex.axis = 1, cex.main = 1,cex.lab=1)
  ## 若样本有性状、表型，可以添加对应颜色，查看是否聚类合理
  sample_colors <- numbers2colors(as.numeric(factor(datTraits$group)), 
                                  colors = rainbow(length(table(datTraits$group))), 
                                  signed = FALSE)
  ## 绘制样品的系统聚类树及对应性状
  par(mar = c(1,4,3,1),cex=0.8)
  plotDendroAndColors(sampleTree, sample_colors,
                      groupLabels = "trait",
                      cex.dendroLabels = 0.8,
                      marAll = c(1, 4, 3, 1),
                      cex.rowText = 0.01,
                      main = "Sample dendrogram and trait" )
  ## Plot a line to show the cut
  # abline(h = 23500, col = "red") #根据实际情况而定
  
}
dev.off()
##若存在显著离群点；剔除掉
if(F){
  clust <- cutreeStatic(sampleTree, cutHeight = 100, minSize = 10) # cutHeight根据实际情况而定
  table(clust)
  keepSamples <- (clust==1)
  datExpr0 <- datExpr0[keepSamples, ]
  datTraits <- datTraits[keepSamples,]
  dim(datExpr0) 
}

### 判断数据质量 : PCA进行分组查看

group_list <- datTraits$group
dat.pca <- PCA(datExpr0, graph = F) 
pca <- fviz_pca_ind(dat.pca,
                    title = "Principal Component Analysis",
                    legend.title = "Groups",
                    geom.ind = c("point","text"), #"point","text"
                    pointsize = 2,
                    labelsize = 4,
                    repel = TRUE, #标签不重叠
                    col.ind = group_list, # 分组上色
                    axes.linetype=NA,  # remove axeslines
                    mean.point=F#去除分组中心点
) +
  theme(legend.position = "none")+  # "none" REMOVE legend
  coord_fixed(ratio = 1) #坐标轴的纵横比
pca
ggsave(pca,filename= "step1_Sample PCA analysis.PNG", width = 5, height = 5)

##保存数据
datExpr <- datExpr0
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)
save(nGenes,nSamples,datExpr,datTraits,file="step1_input.Rdata")


####挑选最佳阈值power ###################################

R.sq_cutoff = 0.8  #设置R^2 cut-off，默认为0.85
if(T){
  # Call the network topology analysis function
  #设置power参数选择范围
  powers <- c(seq(1,20,by = 1), seq(22,30,by = 2)) 
  sft <- pickSoftThreshold(datExpr, 
                           networkType = "unsigned",
                           powerVector = powers, 
                           RsquaredCut = R.sq_cutoff,  
                           verbose = 5)
  #SFT.R.sq > 0.8 , slope ≈ -1
  pdf("step2_power-value.pdf",width = 8,height = 5)
  # Plot the results: 寻找拐点，确认最终power取值
  par(mfrow = c(1,2));
  cex1 = 0.5;
  # Scale-free topology fit index as a function of the soft-thresholding power
  plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
       xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n")
  text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
       labels=powers,cex=cex1,col="red")
  # this line corresponds to using an R^2 cut-off of h
  abline(h=R.sq_cutoff ,col="red")
  # Mean connectivity as a function of the soft-thresholding power
  plot(sft$fitIndices[,1], sft$fitIndices[,5],
       xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n")
  text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
  abline(h=100,col="red")
  dev.off()
}

sft$powerEstimate  #查看估计的最佳power
power = sft$powerEstimate

##绘制选择软阈值的参考图
par(mfrow = c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=0.85,col="red")

save(sft, power, file = "step2_power_value.Rdata")

####一步法构建加权共表达网络，识别基因模块 ####################
load(file = "step1_input.Rdata")
load(file = "step2_power_value.Rdata")
if(T){
  net <- blockwiseModules(
    datExpr,
    power = power,
    maxBlockSize = ncol(datExpr),
    corType = "bicor", #默认为"pearson","bicor"则更能考虑离群点的影响
    networkType = "unsigned",
    TOMType = "unsigned", 
    minModuleSize = 200,    ##越大模块越少
    mergeCutHeight = 0.3, ##越大模块越少
    numericLabels = TRUE, 
    saveTOMs = F,
    verbose = 3
  )
  table(net$colors) 
  # power: 上一步计算的软阈值
  # maxBlockSize:计算机能处理的最大模块的基因数量(默认5000),16G内存可以处理2万个，
  # 计算资源允许的情况下最好放在一个block里面。
  # corType：计算相关性的方法；可选pearson(默认)，bicor。后者更能考虑离群点的影响。
  # networkType:计算邻接矩阵时，是否考虑正负相关性；默认为"unsigned",可选"signed", "signed hybrid"
  # TOMType：计算TOM矩阵时，是否考虑正负相关性；默认为"signed",可选"unsigned"。但是根据幂律转换的邻接矩阵(权重)的非负性，所以认为这里选择"signed"也没有太多的意义。
  # numericLabels: 返回数字而不是颜色作为模块的名字，后面可以再转换为颜色
  # saveTOMs：最耗费时间的计算，可存储起来供后续使用，
  # mergeCutHeight: 合并模块的阈值，越大模块越少,一般为0.25
  # minModuleSize: 每个模块里最少放多少个基因，设定越大模块越少
  # 输出结果根据模块中基因数目的多少，降序排列，依次编号为 `1-最大模块数`。
  # **0 (grey)**表示**未**分入任何模块的基因。
}

## 模块可视化，层级聚类树展示各个模块
if(T){
  # Convert labels to colors for plotting
  moduleColors <- labels2colors(net$colors)
  table(moduleColors)
  # Plot the dendrogram and the module colors underneath
  pdf("step3_genes-modules_ClusterDendrogram.pdf",width = 5,height = 5)
  plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                      "Module colors",
                      dendroLabels = FALSE, hang = 0.03,
                      addGuide = TRUE, guideHang = 0.05)
  dev.off()
}
save(net, moduleColors, file = "step3_genes_modules.Rdata")
save(sft, power, file = "step2_power_value.Rdata")


##关联基因模块与表型#####


load(file = "step1_input.Rdata")
load(file = "step2_power_value.Rdata")
load(file = "step3_genes_modules.Rdata")

## 模块与表型的相关性热图
if(T){
  datTraits$group <- as.factor(datTraits$group)
  design <- model.matrix(~0+datTraits$group)
  colnames(design) <- levels(datTraits$group) #get the group
  MES0 <- moduleEigengenes(datExpr,moduleColors)$eigengenes  #Calculate module eigengenes.
  MEs <- orderMEs(MES0)  #Put close eigenvectors next to each other
  moduleTraitCor <- cor(MEs,design,use = "p")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor,nSamples)
  textMatrix <- paste0(signif(moduleTraitCor,2),"\n(",
                       signif(moduleTraitPvalue,1),")")
  dim(textMatrix) <- dim(moduleTraitCor)
  
  pdf("step4_Module-trait-relationship_heatmap.pdf",
      width = 2*length(colnames(design)), 
      height = 2*length(names(MEs)) )
  par(mar=c(6, 8, 3, 3)) #留白：下、左、上、右
  labeledHeatmap(Matrix = moduleTraitCor,
                 xLabels = colnames(design),
                 yLabels = names(MEs),
                 ySymbols = names(MEs),
                 colorLabels = F,
                 colors = blueWhiteRed(50),
                 textMatrix = textMatrix,
                 setStdMargins = F,
                 cex.text = 1,
                 zlim = c(-1,1), 
                 main = "Module-trait relationships")
  dev.off()
  save(design, file = "step4_design.Rdata")
}


### 模块与表型的相关性boxplot图 
if(T){
  mes_group <- merge(MEs,datTraits,by="row.names") 
  library(gplots)
  library(ggpubr)
  library(grid)
  library(gridExtra) 
  draw_ggboxplot <- function(data,Module="Module",group="group"){
    ggboxplot(data,x=group, y=Module,
              ylab = paste0(Module),
              xlab = group,
              fill = group,
              palette = "jco",
              #add="jitter",
              legend = "") +stat_compare_means()
  }
  # 批量画boxplot
  colorNames <- names(MEs)
  pdf("step4_Module-trait-relationship_boxplot.pdf", width = 7.5,height = 1.6*ncol(MEs))
  p <- lapply(colorNames,function(x) {
    draw_ggboxplot(mes_group, Module = x, group = "group")
  })
  do.call(grid.arrange,c(p,ncol=2)) #排布为每行2个
  dev.off()
}


### 基因与模块、表型的相关性散点图
#所有的模块都可以跟基因算出相关系数，所有的连续型性状也可以跟基因算出相关系数， 
#如果跟性状显著相关的基因也跟某个模块显著相关，那么这些基因可能就非常重要。

# 选择离散性状的表型
levels(datTraits$group)
choose_group <- "TBI"  

if(T){
  modNames <- substring(names(MEs), 3)
  
  ### 计算模块与基因的相关性矩阵 
  ## Module Membership: 模块内基因表达与模块特征值的相关性
  geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
  MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
  names(geneModuleMembership) <- paste0("MM", modNames)
  names(MMPvalue) <- paste0("p.MM", modNames)
  
  ###  计算性状与基因的相关性矩阵 
  ## Gene significance，GS：比较样本某个基因与对应表型的相关性
  ## 连续型性状
  # trait <- datTraits$GroupNo  
  ## 非连续型性状，需转为0-1矩阵, 已存于design中
  trait <- as.data.frame(design[,choose_group])
  geneTraitSignificance <- as.data.frame(cor(datExpr,trait,use = "p"))
  GSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance),nSamples))
  names(geneTraitSignificance) <- paste0("GS")
  names(GSPvalue) <- paste0("GS")
  
  ### 可视化基因与模块、表型的相关性.
  #selectModule<-c("blue","green","purple","grey")  ##可以选择自己想要的模块
  selectModule <- modNames  ## 全部模块批量作图
  pdf("step4_gene-Module-trait-significance.pdf",width=7, height=2*ncol(MEs))
  par(mfrow=c(ceiling(length(selectModule)/2),2)) #批量作图开始
  for(module in selectModule){
    column <- match(module,selectModule)
    print(module)
    moduleGenes <- moduleColors==module
    verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                       abs(geneTraitSignificance[moduleGenes, 1]),
                       xlab = paste("Module Membership in", module, "module"),
                       ylab = "Gene significance for trait",
                       main = paste("Module membership vs. gene significance\n"),
                       cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
  }
  dev.off()
}

###对感兴趣模块的基因进行GO分析


### 条件设置
OrgDb = "org.Hs.eg.db"  # "org.Mm.eg.db"  "org.Hs.eg.db"
genetype = "SYMBOL"    # "SYMBOL"   "ENSEMBL"
table(moduleColors)
choose_module <- c("blue")

if(T){
  library(clusterProfiler)
  library(org.Hs.eg.db)
  
  gene_module <- data.frame(gene=colnames(datExpr),
                            module=moduleColors)
  write.csv(gene_module,file = "step6_gene_moduleColors.csv",row.names = F, quote = F) 
  tmp <- bitr(gene_module$gene,fromType = genetype,  # "SYMBOL"   "ENSEMBL"
              toType = "ENTREZID",
              OrgDb = OrgDb )
  gene_module_entrz <- merge(tmp,gene_module, by.x=genetype, by.y="gene")
  
  choose_gene_module_entrz <- gene_module_entrz[gene_module_entrz$module %in% choose_module,]
  
  ###run go analysis
  formula_res <- compareCluster(
    ENTREZID~module,
    data = choose_gene_module_entrz,
    fun = "enrichGO",
    OrgDb = OrgDb,
    ont = "ALL",  #One of "BP", "MF", and "CC"  or "ALL"
    pAdjustMethod = "BH",
    pvalueCutoff = 0.25,
    qvalueCutoff = 0.25
  )
  
  ###精简GO富集的结果,去冗余
  lineage1_ego <- simplify( 
    formula_res,
    cutoff=0.5,
    by="p.adjust",
    select_fun=min
  )
  save(gene_module, formula_res, lineage1_ego, file="step6_module_GO_term.Rdata")
  write.csv(lineage1_ego@compareClusterResult,
            file="step6_module_GO_term.csv")
  ### 绘制dotplot图
  dotp <- dotplot(lineage1_ego,
                  showCategory=10,
                  includeAll = TRUE, #将有overlap的结果也展示出来
                  label_format=90)
  ggsave(dotp,filename= "step6_module_GO_term.pdf", #device = cairo_pdf,
         width = 8, 
         height =5)
}
