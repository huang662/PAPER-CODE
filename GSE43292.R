library(tidyverse)
library(GEOquery)
library(limma)
library(AnnoProbe)
###下载数据，如果文件夹中有会直接读入
gset = getGEO('GSE43292', destdir=".", AnnotGPL = F, getGPL = T)
class(gset)
###提取子集
gset[[1]]
#通过pData函数获取分组信息
pdata <- pData(gset[[1]])
table(pdata$title)

library(stringr)
group_list <- ifelse(str_detect(pdata$title, "Atheroma plaque"), "Unstable plaque",
                     "Stable plaques")##按title自定义，如包含‘bladder’定义为‘cancer’

group_list = factor(group_list,
                    levels = c("Stable plaques","Unstable plaque"))

table(group_list)

write.csv(pdata, file = "pdata.csv",row.names = T)
library(Biobase)
library(GEOquery)
gpl <- getGEO('GPL6244',destdir = '.')
colnames(Table(gpl)) #找到需要的列
ids=Table(gpl)[,c(1,10)]
head(ids)

# 定义一个函数来提取第一个和第二个斜杠之间的内容
extract_between_slashes <- function(text) {
  # 使用正则表达式提取第一个和第二个斜杠之间的内容
  result <- sub("^[^/]*//([^/]+)//.*", "\\1", text)
  return(result)
}

# 使用dplyr包中的mutate函数对gene_assignment列进行处理
library(dplyr)

ids <- ids %>%
  mutate(gene_assignment = sapply(gene_assignment, extract_between_slashes))

# 打印结果
print(ids)
write.csv(ids, file = "ZHUSHI.csv")

##注释

ids <- read.csv("ZHUSHI.csv")


###新的注释办法

exprSet <- exprs(gset[[1]])
exp <-exprSet
exp <- as.data.frame(exp)
exp <- exp %>% mutate(ID=rownames(exp))
exp <- exp %>% inner_join(ids,by="ID") 
exp <- exp[!duplicated(exp$gene_assignment),]
exp <- exp[!is.na(exp$gene_assignment), ]
rownames(exp) <- exp$gene_assignment
exp <- exp[,-c(65:66)]




################################################################
#   General expression data visualization
boxplot(exp,outline=FALSE, notch=T,col=F, las=2)
range(exp)
#exp <- log2(exp+1)
#range(exp)
boxplot(exp,outline=FALSE, notch=T,col=F, las=2)
exp=normalizeBetweenArrays(exp)
boxplot(exp,outline=FALSE, notch=T,col=F, las=2)
write.csv(exp, file = "exp.csv")
# box-and-whisker plot
groups <- make.names(c("Stable plaques","Unstable plaque"))
palette(c("#4DBBD5", "#E64B35"))

# 调整边界
par(mar=c(1, 4, 3, 3), xpd=TRUE, cex.main=2)

# 绘制箱线图
boxplot(exp, boxwex=0.6, notch=TRUE, main="GSE43292", ylab="lg(norm.counts)", outline=FALSE, las=3, col=group_list,xaxt='n')

# 获取颜色调色板
palette_colors <- palette()

# 添加图例在右侧，并与标题等高度
legend(x="topright", inset=c(0.0, -0.2), legend=groups, fill=palette_colors, bty="n", pt.cex=2)
write.table(exp, file = "exp.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

####若没有删除样本直接进入design
design=model.matrix(~factor(group_list))
fit=lmFit(exp,design)
fit=eBayes(fit)
DEG=topTable(fit,coef=2,n=Inf)
DEG=na.omit(DEG)
write.csv(DEG, file = "DEG.csv",row.names = T)
head(DEG)





# volcano plot
old.pal <- palette(c("#4DBBD5", "#E64B35")) # low-hi colors
par(mar=c(4,4,2,1), cex.main=1.5)
plot(DEG$logFC, -log10(DEG$P.Value), main=paste(groups[1], "vs", groups[2]),
     xlab="log2FC", ylab="-log10(Padj)", pch=20, cex=0.5)
with(subset(DEG, P.Value<0.05 & abs(logFC) >= 1),
     points(logFC, -log10(P.Value), pch=20, col=(sign(logFC) + 3)/2, cex=1))
legend("bottomright", title=paste("Padj<", 0.05, sep=""), legend=c("down", "up"), pch=20,col=1:2)






####输出热图
library(pheatmap)
choose_gene = head(row.names(DEG),50)
choose_matrix = exp[choose_gene,]
choose_matrix = t(scale(t(choose_matrix))) #归一化效果最好
pheatmap(choose_matrix,show_colnames = F,color = (grDevices::colorRampPalette(c("#4DBBD5", "white", "#E64B35")))(100),color_an =c("#ffa500", "#003472"))




## PCA

dat=as.data.frame(t(exp))
library(FactoMineR)
library(factoextra)
dat.pca <- PCA(dat, graph = FALSE)
pca_plot <- fviz_pca_ind(dat.pca,geom.ind = "point",col.ind = group_list, palette = c("#4DBBD5", "#E64B35"),addEllipses = T, legend.title = "Groups")
pca_plot


library(gplots)
# 标准化数据
data_norm <- t(scale(exp))

# 计算距离矩阵
dist_mat <- dist(data_norm, method = "euclidean")

# 执行层次聚类
hc <- hclust(dist_mat, method = "complete")

# 绘制树状图
plot(hc, labels = NULL, hang = -1, main = "Dendrogram of Samples")
par(mar=c(7,4,2,1), cex.main=1.5)

# 当然，视情况还可以使用factoextra包来更美观地展示聚类
fviz_dend(hc, cex = 0.5, k = 2, main = "Dendrogram of Samples")



# 安装并加载必要的包
install.packages(c("ggplot2", "dplyr"))
library(ggplot2)
library(dplyr)

# 读取数据
exp <- read.csv("exp.csv", row.names = 1)  # 假设第一列为基因名
group_data <- read.csv("pdatawgcna.csv",row.names = 1)

# 合并数据
exp_data=t(exp)
combined_data <- cbind(exp_data, group_data)
write.csv(combined_data, file = "expGROUP.csv",row.names = T)

# 筛选全部交集基因
gene_list <- read.csv("jj.csv")  # 假设第一列为基因名
selected_genes <- gene_list$gene  # 假设基因名在第一列
filtered_data <- combined_data[, c(TRUE, which(colnames(combined_data) %in% selected_genes))]
combined_data1 <- cbind(filtered_data, group_data)
write.csv(combined_data1, file = "jjexp.csv",row.names = T)



library(ggplot2)
library(dplyr)
library(ggpubr)
if (!dir.exists("jj")) {
  dir.create("jj")
}
# 遍历每个基因
# 遍历每个基因
for (gene in colnames(exp)[-ncol(exp)]) {
  
  # 准备数据
  data_for_plot <- data.frame(Expression = exp[[gene]], Group = exp$Group)
  
  # 绘制小提琴图并添加t检验注释
  p <- ggplot(data_for_plot, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = c("Asymptomatic" = "#4DBBD5", "Symptomatic" = "#E64B35")) + # 设定特定颜色
    theme_minimal() +
    labs(title = paste("Violin plot for", gene), y = "Expression", x = "") +
    stat_compare_means(method = "t.test", label = "p.signif", label.x = 1.5)  # 调整标签位置
  
  # 保存图形到文件
  ggsave(filename = paste0("jj/", gene, "_violin_plot.png"), plot = p, width =5, height = 5)
}


# 筛选上调交集基因
gene_list <- read.csv("jjzj.csv")  # 假设第一列为基因名
selected_genes <- gene_list$gene  # 假设基因名在第一列
filtered_data <- combined_data[, c(TRUE, which(colnames(combined_data) %in% selected_genes))]
combined_data1 <- cbind(filtered_data, group_data)
write.csv(combined_data1, file = "jjzjexp.csv",row.names = T)


# 筛选下调交集基因
gene_list <- read.csv("jjjs.csv")  # 假设第一列为基因名
selected_genes <- gene_list$gene  # 假设基因名在第一列
filtered_data <- combined_data[, c(TRUE, which(colnames(combined_data) %in% selected_genes))]
combined_data1 <- cbind(filtered_data, group_data)
write.csv(combined_data1, file = "jjjsexp.csv",row.names = T)


####相关性热图
library(ggplot2)
exp=combined_data1
##删除表达矩阵的第一列和最后一列
# 假设exp是你的表达矩阵
exp <- exp[, -c(1, ncol(exp))]

# 假设你的表达矩阵名为exp
correlation_matrix <- cor(exp, method = "pearson")

# 将相关性矩阵转换为长格式以便于ggplot2使用
correlation_data <- as.data.frame(as.table(correlation_matrix))
# 创建一个标志位矩阵，用于过滤只展示下三角部分的数据
mask_lower <- lower.tri(correlation_matrix)
correlation_data <- subset(correlation_data, mask_lower)
# 绘制下三角热图
ggplot(correlation_data, aes(x=Var1, y=Var2, fill=Freq)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#4DBBD5", high = "#E64B35", mid = "white", midpoint = 0, limit = c(-1,1)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.line.y.right = element_line(color = "black"),
    axis.ticks.y.right = element_line(color = "black"),
    axis.text.y.right = element_text(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 10, b = 5, l = 30, unit = "pt") # 增加左侧边距
  ) +
  scale_y_discrete(position = "right") +
  labs(x='', y='', fill='Correlation') +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5, label.position = "right")) +
  theme(legend.position = c(0, 1), legend.justification = c(0, 1)) # 图注放在左上角

####机器学习
#RF#############      
# 加载必要的R包
library(randomForest)
library(caret)
library(dplyr)
library(ggplot2)
#读取生存信息的基因表达矩阵
exp <- read.csv("jjexp.csv",row.names = 1)

# 检查数据结构
str(exp)
# 确保 Group 列是因子
exp$Group <- as.factor(exp$Group)
# 将数据分为训练集和测试集
set.seed(111) # 设置随机种子以重现结果
train_index <- createDataPartition(exp$Group, p = 0.8, list = FALSE)
train_data <- exp[train_index, ]
test_data <- exp[-train_index, ]

# 超参数调优，使用交叉验证
control <- trainControl(method = "cv", number = 5)
tunegrid <- expand.grid(.mtry = c(1:5))

# 训练模型并进行超参数调优
rf_gridsearch <- tryCatch({
  train(Group ~ ., data = train_data, method = "rf", metric = "Accuracy", tuneGrid = tunegrid, trControl = control)
}, error = function(e) {
  message("Error during grid search: ", e)
  return(NULL)
})

# 确保 rf_gridsearch 成功
if (is.null(rf_gridsearch)) {
  stop("Grid search failed, please check your data and parameters.")
} else {
  print("rf_gridsearch structure:")
  print(str(rf_gridsearch))
}

# 获取最佳 mtry 值
if (!is.null(rf_gridsearch)) {
  print("Best tune:")
  print(rf_gridsearch$bestTune) # 打印 bestTune 以检查其结构
  
  best_mtry <- tryCatch({
    rf_gridsearch$bestTune$mtry # 访问 mtry 列，而不是 .mtry
  }, error = function(e) {
    message("Error retrieving best mtry: ", e)
    return(NA)
  })
  
  # 打印调试信息以验证 best_mtry 的值
  print(paste("best_mtry: ", best_mtry))
  print(paste("Number of columns in train_data: ", ncol(train_data)))
  
  # 检查 best_mtry 是否为有效的数值
  if (is.na(best_mtry) || best_mtry < 1 || best_mtry > (ncol(train_data) - 1)) {
    stop("Invalid mtry value: ", best_mtry)
  } else {
    message("Best mtry: ", best_mtry)
  }
}

# 如果 best_mtry 有效，使用最佳参数重新训练模型
if (!is.na(best_mtry) && best_mtry >= 1 && best_mtry <= (ncol(train_data) - 1)) {
  rf_model_optimized <- randomForest(Group ~ ., data = train_data, mtry = best_mtry, importance = TRUE)
  
  # 查看变量重要性
  importance_optimized <- importance(rf_model_optimized)
  importance_df_optimized <- data.frame(Gene = rownames(importance_optimized), Importance = importance_optimized[, "MeanDecreaseGini"])
  
  # 在测试集上评估优化后的模型性能
  test_pred_optimized <- predict(rf_model_optimized, newdata = test_data, type = "response")
  test_prob_optimized <- predict(rf_model_optimized, newdata = test_data, type = "prob")
  confusion_matrix_optimized <- confusionMatrix(test_pred_optimized, test_data$Group)
  
  # 打印混淆矩阵
  print(confusion_matrix_optimized)
}



library(ggplot2)
library(pROC)
library(RColorBrewer)
library(cowplot)
# 1. 特征重要性图
# 1. 美化特征重要性图
importance_df_optimized <- importance_df_optimized %>%
  arrange(desc(Importance))
write.csv(importance_df_optimized, file = "RF关键基因.csv",row.names = T)

# 使用 RColorBrewer 提供的调色板
color_palette <- brewer.pal(n = 9, name = "Set1")

# 美化特征重要性图
ggplot(importance_df_optimized, aes(x = reorder(Gene, Importance), y = Importance, fill = Importance)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  coord_flip() +
  scale_fill_gradient(low = "#4DBBD5", high = "#E64B35") +
  labs(title = "Feature Importance", x = "Gene", y = "Importance") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )


# 2. 混淆矩阵图
conf_mat <- as.data.frame(confusion_matrix_optimized$table)
ggplot(data = conf_mat, aes(x = Reference, y = Prediction, fill = Freq)) +
  geom_tile() +
  geom_text(aes(label = Freq), vjust = 1) +
  scale_fill_gradient(low = "#4DBBD5", high = "#E64B35") +
  labs(title = "Confusion Matrix", x = "Actual", y = "Predicted")
##"#4DBBD5", high = "#E64B35"
# 3. ROC曲线和AUC值
# 3. 美化ROC曲线和AUC值
library(pROC)
roc_curve <- roc(test_data$Group, test_prob_optimized[,2], levels = rev(levels(test_data$Group)))
roc_df <- data.frame(
  specificity = rev(roc_curve$specificities),
  sensitivity = rev(roc_curve$sensitivities)
)

# 美化ROC曲线
ggplot(roc_df, aes(x = specificity, y = sensitivity)) +
  geom_line(color = "#4DBBD5", size = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#E64B35") +
  labs(
    title = paste("ROC Curve (AUC =", round(auc(roc_curve), 2), ")"),
    x = "1 - Specificity",
    y = "Sensitivity"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )


# 4. 预测结果分布图
test_data$Prediction <- test_pred_optimized
ggplot(test_data, aes(x = Group, fill = Prediction)) +
  geom_bar(position = "fill") +
  labs(title = "Prediction Distribution", x = "Actual Group", y = "Proportion") +
  theme_minimal()


###LASSO
library(glmnet)
library(dplyr)
library(ggplot2)
gene_expression_matrix <- read.csv("jjexp.csv",row.names = 1)
# 如果Group列是分类数据，将其转换为因子
gene_expression_matrix$Group <- as.factor(gene_expression_matrix$Group)

# 将因子转换为数值型，并处理NA
gene_expression_matrix$Group <- as.numeric(gene_expression_matrix$Group) - 1

# 准备特征矩阵X和响应变量y
X <- as.matrix(gene_expression_matrix[, -1])
y <- gene_expression_matrix$Group

# 使用cv.glmnet进行Lasso回归的交叉验证，扩大lambda的搜索范围
cv_fit <- cv.glmnet(X, y, alpha = 1, family = "binomial", nfolds = 5,
                    lambda = 10^seq(3, -3, length = 100))

# 找到最优的lambda值
best_lambda <- cv_fit$lambda.min

# 使用最优的lambda值拟合模型
lasso_model <- glmnet(X, y, alpha = 1, family = "binomial", lambda = best_lambda)

# 打印系数以检查非零系数
print(coef(lasso_model))

# 提取非零系数对应的基因（去掉截距项）
lasso_coef <- as.matrix(coef(lasso_model))
nonzero_indices <- which(lasso_coef != 0)
nonzero_indices <- nonzero_indices[nonzero_indices != 1]  # 移除拦截项
selected_genes <- rownames(lasso_coef)[nonzero_indices]

# 提取非零系数
coef_nonzero <- lasso_coef[nonzero_indices]

# 检查 selected_genes 和 coef_nonzero 的长度是否一致
length(selected_genes)
length(coef_nonzero)

# 输出选择的重要基因
selected_genes

write.csv(selected_genes, file = "lasso关键基因.csv",row.names = T)

#可视化重要基因的系数
# 创建系数数据框
coef_df <- data.frame(
  Gene = selected_genes,
  Coefficient = coef_nonzero
)

# 检查数据框
print(coef_df)

# 绘制重要基因的系数条形图
coef_plot <- ggplot(coef_df, aes(x = reorder(Gene, Coefficient), y = Coefficient, fill = Coefficient)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  coord_flip() +
  scale_fill_gradient(low ="#4DBBD5" , high = "#E64B35") +
  labs(title = "Coefficients of Selected Genes by Lasso Regression", x = "Gene", y = "Coefficient") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )

# 打印系数条形图
print(coef_plot)
##可视化交叉验证误差曲线
# 交叉验证误差曲线
# 交叉验证误差曲线，只展示lambda小于1的部分
cv_plot <- plot(cv_fit)
cv_plot <- cv_fit$cvm[cv_fit$lambda < 1]
cv_lambda <- cv_fit$lambda[cv_fit$lambda < 1]
plot(cv_lambda, cv_plot, type = "b", log = "x", xlab = expression(lambda), ylab = "Cross-Validation Error",
     main = "Cross-Validation Error Curve (lambda < 1)")
abline(v = best_lambda, col = "red", lty = 2)
# 系数路径图
# 系数路径图，只展示lambda小于1的部分
coef_path_plot <- plot(cv_fit$glmnet.fit, xvar = "lambda", label = TRUE)
coef_path_plot <- cv_fit$glmnet.fit$beta[, cv_fit$lambda < 1]
matplot(cv_fit$glmnet.fit$lambda[cv_fit$lambda < 1], t(coef_path_plot), type = "l", lty = 1, lwd = 2,
        xlab = expression(lambda), ylab = "Coefficients",
        main = "Coefficient Path (lambda < 1)", log = "x")
abline(v = best_lambda, col = "red", lty = 2)

###递归特征消除（RFE）与支持向量机（SVM）来筛选重要基因#######
library(caret)
library(e1071)
source('msvmRFE.R')  
exp <- read.csv("jjexp.csv",row.names = 1)
# 确保 Group 列是因子
exp$Group <- as.factor(exp$Group)
#SVM-REF算法输入数据
input <- exp
#采用五折交叉验证 (k-fold crossValidation）
svmRFE(input, k = 5, halve.above = 100) #分割数据，分配随机数
nfold = 5
nrows = nrow(input)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))
results = lapply(folds, svmRFE.wrap, input, k=5, halve.above=100) #特征选择
top.features = WriteFeatures(results, input, save=F) #查看主要变量
head(top.features)
#把SVM-REF找到的特征保存到文件
write.csv(top.features,"4feature_svm.csv")
# 选前300个变量进行SVM模型构建，选取的变量越多，运行速度越慢！
featsweep = lapply(1:114, FeatSweep.wrap, results, input) #300个变量
save(featsweep,file = "featsweep.RData")
# 画图
no.info = min(prop.table(table(input[,1])))
errors = sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))
#绘制基于SVM-REF算法的错误率曲线图
PlotErrors(errors, no.info=no.info) #查看错误率
dev.off()
#绘制基于SVM-REF算法的正确率曲线图
#dev.new(width=4, height=4, bg='white')
Plotaccuracy(1-errors,no.info=no.info) #查看准确率
dev.off()
# 图中红色圆圈所在的位置，即错误率最低点
which.min(errors)
top<-top.features[1:which.min(errors), "FeatureName"]
write.csv(top,"top.csv")
# 保存整个工作环境
save.image(file = "my_workspace.RData")








###单基因GSEA#########
library(clusterProfiler)
library(org.Hs.eg.db) # 如果使用人类基因数据
library(enrichplot)
library(DOSE)
library(ggplot2)
library(dplyr)
library(tibble)
library(TCGAbiolinks)
gene.counts <- read.csv("exp.csv",row.names = 1)
gene <- "NOD2"
gene.exp <- gene.counts[gene,] %>%
  t() %>% as.data.frame() %>%
  mutate(label = ifelse(!!sym(gene) < median(!!sym(gene)), 0, 1))

group.low <- gene.counts[,gene.exp$label == 0]
group.high <- gene.counts[,gene.exp$label == 1]


DEGs <- TCGAanalyze_DEA(
  mat1 = group.low,
  mat2 = group.high,
  metadata = FALSE,
  pipeline = "limma",
  Cond1type = "PPARG_Low",
  Cond2type = "PPARG_High",
  fdr.cut = 0.01,
  logFC.cut = 1,
)
gene.id <- bitr(
  rownames(DEGs), fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
go <- enrichGO(
  gene = gene.id$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "ALL",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = T
)
dotplot(go)

gene_info <- DEGs %>%
  rownames_to_column(var = "SYMBOL") %>%
  inner_join(., gene.id[,1:2], by = "SYMBOL") %>%
  # 必须降序
  arrange(desc(logFC))

# 构造输入数据格式
geneList <- gene_info$logFC
names(geneList) <- as.character(gene_info$ENTREZID)

go2 <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Hs.eg.db,
  ont          = "ALL",
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.1,
  verbose      = FALSE
)
dotplot(go2)
# 导出为 CSV 文件
write.csv(as.data.frame(go2), file = "TFRCgsea.CSV", row.names = FALSE)


####我打算从go2挑选具体的几个进行可视化

# 假设 go2 对象已经创建并包含 gseGO 的分析结果

# 将 go2 转换为数据框
go2_df <- as.data.frame(go2)

# 定义要筛选的 GO ID，包括您额外添加的 "GO:1990266"
selected_go <- c("GO:0002376", "GO:0043207", "GO:0006954", 
                     "GO:0060326", "GO:0042110", "GO:0032103", 
                     "GO:0019724", "GO:0006869", "GO:0070588",
                     "GO:1990266")

# 筛选特定的 GO 条目
selected_go <- go2_df[go2_df$ID %in% selected_go_ids, ]

library(ggplot2)

# 假设 selected_go 是为 TFRC 基因的 GSEA 结果数据框
# 确保 selected_go 中有 "Description" 和 "p.adjust" 列
# 创建一个 size 列，假设基于 p.adjust 创建
selected_go$size <- 10 / selected_go$p.adjust  # 自定义气泡大小

# 绘制气泡图
ggplot(selected_go, aes(x = reorder(Description, p.adjust), y = p.adjust, size = size, color = p.adjust)) +
  geom_point(alpha = 0.7) +  # 透明度设置
  scale_size(range = c(3, 10), name = "Size (Gene Count)") +  # 设置气泡大小范围
  scale_color_gradient(low = "#56B4E9", high = "#D55E00", name = "Adjusted P-value") +  # 设置颜色渐变
  coord_flip() +
  labs(title = "GSEA Results for TFRC Gene", 
       x = "Gene Ontology Terms", 
       y = "Adjusted P-value") +
  scale_y_log10(breaks = scales::breaks_log()) +  # 使用对数刻度处理p值
  theme_minimal(base_size = 15) +  # 使用简约主题
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 20),  # 标题居中、加粗、字体更大
    axis.title.x = element_text(face = "bold", size = 16),  # x轴标题加粗
    axis.title.y = element_text(face = "bold", size = 16),  # y轴标题加粗
    axis.text = element_text(size = 12),  # x、y轴文本大小
    panel.grid.major = element_line(color = "gray90"),  # 主网格线颜色
    panel.grid.minor = element_blank(),  # 隐藏次要网格
    axis.ticks = element_line(color = "black")  # 坐标轴刻度线颜色
  )

###cibersort#####
library(e1071)
library(parallel)
library(preprocessCore)
library(tidyverse)
library(ggplot2)
library(tinyarray)
library(tidyverse)

exp <- read.table("exp.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
View(head(exp))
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
re <- TME.results[,-(23:25)]
library(pheatmap)
k <- apply(re,2,function(x) {sum(x == 0) < nrow(TME.results)/2})
table(k)

re2 <- as.data.frame(t(re[,k]))

#####热图
group <- read.csv("pdatawgcna.csv",row.names = 1)###1列

an = data.frame(group = group,
                row.names = colnames(exp))
pheatmap(re2,scale = "row",
         show_colnames = F,
         annotation_col = an,
         color = colorRampPalette(c("#8DD3C7", "white", "firebrick3"))(50))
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
  scale_fill_manual(values = mypalette(22))
####箱线图：展示免疫细胞之间的比较。
ggplot(dat,aes(Cell_type,Proportion,fill = Cell_type)) + 
  geom_boxplot(outlier.shape = 21,color = "black") + 
  theme_bw() + 
  labs(x = "Cell Type", y = "Estimated Proportion") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "bottom") + 
  scale_fill_manual(values = mypalette(22))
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
  scale_fill_manual(values = mypalette(22))

###既然我们已经把正常样本也算了，那就做个比较
group <- read.csv("pdatawgcna.csv")###2列
dat <- dat %>% inner_join(group,by="Sample") 

library(ggpubr)
library(ggplot2)
library(ggpubr) # 用于stat_compare_means

# 假设dat是你的数据框，包含Cell_type和Proportion两列，Group是分组变量
# mypalette是一个颜色向量，包含你希望使用的颜色

ggplot(dat, aes(x = Cell_type, y = Proportion, fill = Group)) +
  geom_boxplot(outlier.shape = 21, color = "black") +
  theme_bw() +
  labs(x = "Cell Type", y = "Estimated Proportion") +
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 70, vjust = 0.5)) +
  scale_fill_manual(values = c("#8DD3C7", "#E64B35")) + # 设置分组颜色
  stat_compare_means(aes(group = Group, label = ..p.signif..), method = "kruskal.test") +
  coord_flip() # 翻转坐标轴
####基因表达与免疫细胞关系#####
library(tinyarray)

###第一种方法
# 假设文件路径正确，且文件格式为制表符分隔的文本文件
immu_data <- read.table("CIBERSORT-Results.txt", sep = "\t", check.names = F, stringsAsFactors = F, header = T)
immu_data <- immu_data[-c(1:10),]
exp <- read.table("exp.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
exp = t(exp)
expr_data <- exp
expr_data <- expr_data[-c(1:10),]
expr_data=as.data.frame(expr_data)
# 检查数据框
head(immu_data)
head(expr_data)
###以上3步将immu_data、expr_data都改为样本为行名的数据框
plot_df <- cbind(immu_data, expr_data)
###以下写一个画图函数
ggcorplot <- function(a,b,method="spearman"){
  corr_eqn <- function(x,y,digits=3) {
    test <- cor.test(x,y,method=method,exact=FALSE)
    paste(paste0("n = ",length(x)),
          paste0("r = ",round(test$estimate,digits),"(",method,")"),
          paste0("p.value= ",round(test$p.value,digits)),
          sep = ", ")
  }
  
  plot_df <- plot_df[,c(a,b)]
  names(plot_df) <- c("geneA","geneB")
  require(ggplot2)
  ggplot(plot_df,aes(geneA,geneB))+
    geom_point(col="black")+
    geom_smooth(method=lm, se=T,na.rm=T, fullrange=T,size=2,col="red")+
    geom_rug(col="#4DBBD5")+
    theme_minimal()+
    xlab(paste0(a," relative expression"))+
    ylab(paste0(b," relative score"))+
    ## 依靠函数来生成title
    labs(title = corr_eqn(plot_df$geneA,plot_df$geneB))+
    theme(plot.title = element_text(hjust = 0.5),
          plot.margin = margin(1, 1, 1, 1, "cm"))
}

####3. 批量处理
picDir <- './cor_picture/'
if (!dir.exists(picDir)) {
  dir.create(picDir)
}

yourgene =c("NOD2")

for (i in colnames(immu_data)) {
  print(i)
  inputgene = yourgene
  p = ggcorplot(yourgene, i, method = 'spearman')
  ggsave(p, filename = paste0(picDir, inputgene, '_',i,'_correlation', '.PNG'), width =5, height = 5)
}

###免疫细胞相关性热图####
library(pheatmap)
library(Hmisc)

# 读取数据
cibersort_results <- read.table("CIBERSORT-Results.txt", sep = "\t", check.names = F, stringsAsFactors = F, header = T)
cibersort_results <- cibersort_results[,-(23:26)]
expression_matrix <- read.csv("exp.csv", row.names = 1)

# 查看数据集的维度和前几行数据
dim(cibersort_results)
head(cibersort_results)
dim(expression_matrix)
head(expression_matrix)



# 从 expression_matrix 中提取特定的基因
genes_of_interest <- c("TFRC", "APOE","NLRP3", "NOD2")
gene_expression <- expression_matrix[genes_of_interest, , drop = FALSE]

# 确保 cibersort_results 的行名与 gene_expression 的列名相匹配
gene_expression_samples <- colnames(gene_expression)
all_samples_present <- all(gene_expression_samples %in% rownames(cibersort_results))

if (!all_samples_present) {
  missing_samples <- setdiff(gene_expression_samples, rownames(cibersort_results))
  stop(paste("The following sample names are missing in cibersort_results:", paste(missing_samples, collapse = ", ")))
}

# 选择仅包含这些样本的行
cibersort_data <- cibersort_results[gene_expression_samples, ]
cibersort_data <- data.frame(lapply(cibersort_data, as.numeric))
rownames(cibersort_data) <- gene_expression_samples

# 转置 gene_expression 使得行是样本，列是基因
gene_expression <- t(gene_expression)

# 确保 cibersort_data 和 gene_expression 的数据类型为数值型
cibersort_data <- as.matrix(cibersort_data)
gene_expression <- as.matrix(gene_expression)

# 检查并移除 NA/NaN/Inf 值
na_rows_gene_expression <- apply(gene_expression, 1, function(x) any(!is.finite(x)))
na_rows_cibersort_data <- apply(cibersort_data, 1, function(x) any(!is.finite(x)))

if (any(na_rows_gene_expression) || any(na_rows_cibersort_data)) {
  warning("Removing rows with NA/NaN/Inf values.")
  gene_expression <- gene_expression[!na_rows_gene_expression, , drop = FALSE]
  cibersort_data <- cibersort_data[!na_rows_cibersort_data, , drop = FALSE]
}

# 检查并移除全零行和列
zero_rows_gene_expression <- apply(gene_expression, 1, function(x) all(x == 0))
zero_cols_gene_expression <- apply(gene_expression, 2, function(x) all(x == 0))
zero_rows_cibersort_data <- apply(cibersort_data, 1, function(x) all(x == 0))
zero_cols_cibersort_data <- apply(cibersort_data, 2, function(x) all(x == 0))

if (any(zero_rows_gene_expression) || any(zero_cols_gene_expression) || any(zero_rows_cibersort_data) || any(zero_cols_cibersort_data)) {
  warning("Removing rows/columns with all zero values.")
  gene_expression <- gene_expression[!zero_rows_gene_expression, !zero_cols_gene_expression, drop = FALSE]
  cibersort_data <- cibersort_data[!zero_rows_cibersort_data, !zero_cols_cibersort_data, drop = FALSE]
}

# 计算相关性矩阵
cor_matrix <- rcorr(as.matrix(gene_expression), as.matrix(cibersort_data), type = "spearman")

# 提取相关性系数和 p 值
cor_coeff <- cor_matrix$r
p_values <- cor_matrix$P

# 提取所需的相关性系数和 p 值
gene_cell_cor <- cor_coeff[genes_of_interest, colnames(cibersort_data)]
gene_cell_p <- p_values[genes_of_interest, colnames(cibersort_data)]

# 检查相关性矩阵中是否存在 NA/NaN/Inf 值
if (any(!is.finite(gene_cell_cor))) {
  stop("Correlation matrix contains NA/NaN/Inf values.")
}

# 将 p 值转换为星号
p_to_stars <- function(p) {
  if (p <= 0.001) {
    return("***")
  } else if (p <= 0.01) {
    return("**")
  } else if (p <= 0.05) {
    return("*")
  } else {
    return("")
  }
}

# 应用转换函数
gene_cell_p_stars <- matrix(sapply(gene_cell_p, p_to_stars), nrow = nrow(gene_cell_p), ncol = ncol(gene_cell_p))
rownames(gene_cell_p_stars) <- rownames(gene_cell_p)
colnames(gene_cell_p_stars) <- colnames(gene_cell_p)

# 绘制热图，显示星号表示的 p 值
pheatmap(gene_cell_cor, 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         display_numbers = gene_cell_p_stars, 
         color = colorRampPalette(c("#8DD3C7", "white", "#E64B35"))(50),
         main = "Correlation between Selected Genes and Immune Cell Fractions")



##和免疫检查点相关性热图########
library(pheatmap)
library(Hmisc)
library(ggplot2)

# 读取数据
expression_matrix <- read.csv("exp.csv", row.names = 1)

# 定义感兴趣的基因和免疫检查点
genes_of_interest <- c("TFRC", "APOE","NLRP3", "NOD2")
immune_checkpoints <- c("PDCD1", "IDO", "LAG3", "CD22","VTCN1")

# 从expression_matrix中提取这些基因和免疫检查点的数据
all_genes <- c(genes_of_interest, immune_checkpoints)
gene_expression <- expression_matrix[all_genes, , drop = FALSE]

# 检查和移除含有缺失值的样本
gene_expression <- gene_expression[, colSums(is.na(gene_expression)) == 0]

# 获取样本名
gene_expression_samples <- colnames(gene_expression)

# 计算每个基因与每个免疫检查点的相关性
cor_matrix <- matrix(NA, nrow = length(genes_of_interest), ncol = length(immune_checkpoints))
rownames(cor_matrix) <- genes_of_interest
colnames(cor_matrix) <- immune_checkpoints

p_matrix <- matrix(NA, nrow = length(genes_of_interest), ncol = length(immune_checkpoints))
rownames(p_matrix) <- genes_of_interest
colnames(p_matrix) <- immune_checkpoints

for (gene in genes_of_interest) {
  for (checkpoint in immune_checkpoints) {
    gene_data <- as.numeric(gene_expression[gene, ])
    checkpoint_data <- as.numeric(gene_expression[checkpoint, ])
    
    if (length(unique(gene_data)) > 1 && length(unique(checkpoint_data)) > 1) {
      cor_result <- cor.test(gene_data, checkpoint_data)
      cor_matrix[gene, checkpoint] <- cor_result$estimate
      p_matrix[gene, checkpoint] <- cor_result$p.value
    }
  }
}

# 替换cor_matrix中的NA值为0或其他合理值
cor_matrix[is.na(cor_matrix)] <- 0

# 替换p_matrix中的NA值为1（较高的p值表示不显著）
p_matrix[is.na(p_matrix)] <- 1

# 定义p值星号表示
star_significance <- function(p) {
  if (is.na(p)) {
    return("")
  } else if (p < 0.001) {
    return("***")
  } else if (p < 0.01) {
    return("**")
  } else if (p < 0.05) {
    return("*")
  } else {
    return("")
  }
}

# 转换p值为星号矩阵
p_star_matrix <- apply(p_matrix, c(1, 2), star_significance)

# 增加微小的随机扰动到相关系数矩阵中
set.seed(123)  # 保证可重复性
cor_matrix <- cor_matrix + matrix(runif(n = length(cor_matrix), min = -1, max = 1), nrow = nrow(cor_matrix))

# 定义颜色渐变
colors <- colorRampPalette(c("#8DD3C7", "white", "#E64B35"))(100)

# 绘制相关系数热图并在热图上标注星号
pheatmap(cor_matrix, 
         color = colors,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         display_numbers = p_star_matrix,
         number_color = "black",
         fontsize_number = 12,
         fontsize = 12,
         main = "Correlation between Genes and Immune Checkpoints",
         annotation_col = NULL,
         annotation_row = NULL,
         labels_col = colnames(cor_matrix),
         labels_row = rownames(cor_matrix))
















####WGCNA#####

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
keep_data <- data[order(apply(data,1,mad), decreasing = T)[1:10000],]
### 转置
datExpr0 <- as.data.frame(t(keep_data))
###加载性状数据
datTraits = read.csv("pdatawgcna.csv",row.names = 1)###1列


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
  sample_colors <- numbers2colors(as.numeric(factor(datTraits$Group)), 
                                  colors = rainbow(length(table(datTraits$Group))), 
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

group_list <- datTraits$Group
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

R.sq_cutoff = 0.85  #设置R^2 cut-off，默认为0.85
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
  pdf("step3_genes-modules_ClusterDendrogram.pdf",width = 7,height = 5)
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
  datTraits$Group <- as.factor(datTraits$Group)
  design <- model.matrix(~0+datTraits$Group)
  colnames(design) <- levels(datTraits$Group) #get the group
  MES0 <- moduleEigengenes(datExpr,moduleColors)$eigengenes  #Calculate module eigengenes.
  MEs <- orderMEs(MES0)  #Put close eigenvectors next to each other
  moduleTraitCor <- cor(MEs,design,use = "p")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor,nSamples)
  textMatrix <- paste0(signif(moduleTraitCor,2),"\n(",
                       signif(moduleTraitPvalue,1),")")
  dim(textMatrix) <- dim(moduleTraitCor)
  
  pdf("step4_Module-trait-relationship_heatmap.pdf",
      width = 2*length(colnames(design)), 
      height = 0.6*length(names(MEs)) )
  par(mar=c(5, 9, 3, 3)) #留白：下、左、上、右
  labeledHeatmap(Matrix = moduleTraitCor,
                 xLabels = colnames(design),
                 yLabels = names(MEs),
                 ySymbols = names(MEs),
                 colorLabels = F,
                 colors = blueWhiteRed(50),
                 textMatrix = textMatrix,
                 setStdMargins = F,
                 cex.text = 0.5,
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
  draw_ggboxplot <- function(data,Module="Module",group="Group"){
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
    draw_ggboxplot(mes_group, Module = x, group = "Group")
  })
  do.call(grid.arrange,c(p,ncol=2)) #排布为每行2个
  dev.off()
}


### 基因与模块、表型的相关性散点图
#所有的模块都可以跟基因算出相关系数，所有的连续型性状也可以跟基因算出相关系数， 
#如果跟性状显著相关的基因也跟某个模块显著相关，那么这些基因可能就非常重要。

# 选择离散性状的表型
levels(datTraits$Group)
choose_group <- "Unstable plaque"  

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

#########################  5. WGCNA可视化：TOMplot  Eigengene-adjacency-heatmap ##################################

##WGCNA的标配热图TOMplot / Network heapmap plot，描绘了分析中所有基因之间的拓扑重叠矩阵（TOM），颜色越深表示基因之间的相关性越大；
##Eigengene-adjacency-heatmap 展示基因模块之间的相关性，还可以加入表型信息，查看表型与哪些模块相关性高

if(T){
  TOM=TOMsimilarityFromExpr(datExpr,power=power)
  dissTOM=1-TOM
  ## draw all genes 
  if(T){
    geneTree = net$dendrograms[[1]]
    plotTOM = dissTOM^7
    diag(plotTOM)=NA
    png("step5_TOMplot_Network-heatmap.png",width = 800, height=600) 
    TOMplot(plotTOM,geneTree,moduleColors,
            col=gplots::colorpanel(250,"#E64B35","#4DBBD5",'lemonchiffon'),
            main="Network heapmap plot")
    dev.off()
  }
  ### draw selected genes to save time...just for test...
  if(F){
    nSelect =0.1*nGenes
    set.seed(123)
    select=sample(nGenes,size = nSelect)
    selectTOM = dissTOM[select,select]
    selectTree = hclust(as.dist(selectTOM),method = "average")
    selectColors = moduleColors[select]
    plotDiss=selectTOM^7
    diag(plotDiss)=NA
    pdf("step5_select_TOMplot_Network-heatmap.pdf",width=8, height=6)
    TOMplot(plotDiss,selectTree,selectColors,
            col=gplots::colorpanel(250,"#E64B35","#4DBBD5",'lemonchiffon'),
            main="Network heapmap plot of selected gene")
    dev.off()
  }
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


#####弹性网络#####
# 加载必要的库
library(glmnet)
library(caret)
data <- read.csv("jjexp.csv",row.names = 1)
# 准备数据
x <- as.matrix(data[, -which(names(data) == "Group")]) # 预测变量
y <- data$Group # 响应变量

# 设置交叉验证
set.seed(123) # 设置随机种子以确保结果可重复
cv_folds <- createFolds(y, k = 5, list = TRUE, returnTrain = FALSE)

# 执行交叉验证以选择最佳的 alpha 和 lambda
cv_results <- lapply(1:5, function(i) {
  train_x <- x[-cv_folds[[i]], ]
  train_y <- y[-cv_folds[[i]]]
  test_x <- x[cv_folds[[i]], ]
  test_y <- y[cv_folds[[i]]]
  
  # 对不同的 alpha 值进行网格搜索
  alphas <- seq(0, 1, by = 0.1)
  cv_models <- lapply(alphas, function(a) {
    cv.glmnet(train_x, train_y, alpha = a, family = "binomial", type.measure = "class")
  })
  
  # 选择最佳模型
  best_model <- cv_models[[which.min(sapply(cv_models, function(mod) min(mod$cvm)))]]
  
  # 在测试集上评估
  pred <- predict(best_model, newx = test_x, s = "lambda.min", type = "class")
  accuracy <- mean(pred == test_y)
  
  list(model = best_model, accuracy = accuracy, alpha = alphas[which.min(sapply(cv_models, function(mod) min(mod$cvm)))])
})

# 选择最佳的整体模型
best_overall <- cv_results[[which.max(sapply(cv_results, function(res) res$accuracy))]]

# 使用最佳参数在全数据集上拟合最终模型
final_model <- glmnet(x, y, alpha = best_overall$alpha, family = "binomial", lambda = best_overall$model$lambda.min)

# 获取非零系数的基因
selected_genes <- rownames(coef(final_model))[-1][coef(final_model)[-1, 1] != 0]

# 打印结果
cat("选中的基因数量:", length(selected_genes), "\n")
cat("选中的基因:", paste(selected_genes, collapse = ", "), "\n")
write.csv(selected_genes,"弹性网络关键基因.csv",row.names = T)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(viridis)

# 1. 系数分布图
coef_data <- as.matrix(coef(final_model))
coef_df <- data.frame(Gene = rownames(coef_data), Coefficient = coef_data[,1])
coef_df <- coef_df[order(abs(coef_df$Coefficient), decreasing = TRUE), ]
coef_df$Gene <- factor(coef_df$Gene, levels = coef_df$Gene)

p1 <- ggplot(coef_df[1:28,], aes(x = Gene, y = Coefficient, fill = Coefficient)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_viridis() +
  theme_minimal() +
  labs(title = "Top 20 Genes by Coefficient Magnitude",
       x = "Gene", y = "Coefficient") +
  theme(axis.text.y = element_text(size = 8))
p1
# 2. 模型性能图
cv_performance <- data.frame(
  Alpha = sapply(cv_results, function(x) x$alpha),
  Accuracy = sapply(cv_results, function(x) x$accuracy)
)

p2 <- ggplot(cv_performance, aes(x = Alpha, y = Accuracy)) +
  geom_point() +
  geom_line() +
  theme_minimal() +
  labs(title = "Model Performance across Alpha Values",
       x = "Alpha", y = "Accuracy")
p2
# 3. 选定基因的热图
selected_data <- data[, c("Group", selected_genes)]
selected_data_long <- pivot_longer(selected_data, cols = -Group, names_to = "Gene", values_to = "Expression")

p3 <- ggplot(selected_data_long, aes(x = Gene, y = Group, fill = Expression)) +
  geom_tile() +
  scale_fill_viridis() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 10)) +
  labs(title = "Expression Heatmap of Selected Genes",
       x = "Gene", y = "Group")
p3
# 4. PCA plot of selected genes
pca_data <- prcomp(data[, selected_genes], scale. = TRUE)
pca_df <- as.data.frame(pca_data$x[,1:2])
pca_df$Group <- data$Group

p4 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(alpha = 0.7) +
  theme_minimal() +
  labs(title = "PCA of Selected Genes",
       x = "PC1", y = "PC2")
p4
# Combine all plots
final_plot <- (p1 + p2) / (p3 + p5)
final_plot <- final_plot + plot_annotation(
  title = "Elastic Net Gene Selection Results",
  theme = theme(plot.title = element_text(size = 16, face = "bold"))
)
final_plot


library(pROC)
library(caret)

# 假设final_model是已经训练好的模型，data是包含特征和标签的数据框
# 预测概率
predicted_prob <- predict(final_model, newx = as.matrix(data[, -which(names(data) == "Group")]), type = "response")

# 计算ROC曲线
roc_obj <- roc(data$Group, predicted_prob[,1])

# 绘制ROC曲线
p5 <- ggroc(roc_obj, legacy.axes = TRUE) +
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color="grey", linetype="dashed") +
  theme_minimal() +
  labs(title = "ROC Curve",
       x = "False Positive Rate", y = "True Positive Rate")

# 计算AUC
auc_value <- auc(roc_obj)

y_test <- y[cv_folds[[which.max(sapply(cv_results, function(res) res$accuracy))]]]
predictions <- predict(best_overall$model, newx = x[cv_folds[[which.max(sapply(cv_results, function(res) res$accuracy))]], ], s = "lambda.min", type = "response")

roc_obj <- roc(y_test, predictions)
auc_value <- round(auc(roc_obj), 3)

# 创建ROC数据框
roc_df <- data.frame(
  sensitivity = roc_obj$sensitivities,
  specificity = roc_obj$specificities
)

# 绘制ROC曲线
roc_plot <- ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
  geom_line(color = "#4DBBD5", size = 1.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#E64B35", size = 1) +
  labs(
    title = paste("ROC Curve (AUC =", auc_value, ")"),
    x = "1 - Specificity",
    y = "Sensitivity"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  ) +
  annotate("text", x = 0.75, y = 0.25, label = paste("AUC =", auc_value), 
           size = 5, color = "#3C5488FF", fontface = "bold")

# 显示ROC曲线
print(roc_plot)

####GBm##########
# 加载必要的R包
library(gbm)
library(caret)
library(dplyr)
library(ggplot2)
library(pROC)
library(RColorBrewer)
library(cowplot)


# 读取生存信息的基因表达矩阵
exp <- read.csv("jjexp.csv", row.names = 1)

# 检查数据结构
str(exp)

# 检查 Group 列的因子水平
levels(exp$Group)

# 将 Group 列转换为因子
exp$Group <- factor(exp$Group, levels = c("0", "1"), labels = c("Group0", "Group1"))

# 将数据分为训练集和测试集
set.seed(111) # 设置随机种子以重现结果
train_index <- createDataPartition(exp$Group, p = 0.8, list = FALSE)
train_data <- exp[train_index, ]
test_data <- exp[-train_index, ]

# 超参数调优，使用交叉验证
control <- trainControl(method = "cv", number = 10, classProbs = TRUE, summaryFunction = twoClassSummary)

# 定义超参数网格
gbm_grid <- expand.grid(
  n.trees = c(50, 100, 150),
  interaction.depth = c(1, 2, 3),
  shrinkage = c(0.01, 0.1),
  n.minobsinnode = 10
)

# 训练模型并进行超参数调优
gbm_gridsearch <- tryCatch({
  train(Group ~ ., data = train_data, method = "gbm", metric = "ROC", tuneGrid = gbm_grid, trControl = control, verbose = FALSE)
}, error = function(e) {
  message("Error during grid search: ", e)
  return(NULL)
})

# 确保 gbm_gridsearch 成功
if (is.null(gbm_gridsearch)) {
  stop("Grid search failed, please check your data and parameters.")
} else {
  print("gbm_gridsearch structure:")
  print(str(gbm_gridsearch))
}

# 获取最佳参数
if (!is.null(gbm_gridsearch)) {
  print("Best tune:")
  print(gbm_gridsearch$bestTune)
  
  best_params <- gbm_gridsearch$bestTune
  
  # 将 Group 转换为数值型
  train_data$Group_numeric <- as.numeric(train_data$Group) - 1
  
  # 确定特征列，不包括 'Group'
  feature_columns <- setdiff(names(train_data), c("Group", "Group_numeric"))
  
  # 使用最佳参数重新训练模型
  gbm_model_optimized <- gbm(Group_numeric ~ ., data = train_data[, c(feature_columns, "Group_numeric"), drop = FALSE], distribution = "bernoulli", 
                             n.trees = best_params$n.trees, 
                             interaction.depth = best_params$interaction.depth, 
                             shrinkage = best_params$shrinkage, 
                             n.minobsinnode = best_params$n.minobsinnode, 
                             verbose = FALSE)
  
  # 查看变量重要性
  importance_optimized <- summary(gbm_model_optimized, plotit = FALSE)
  importance_df_optimized <- data.frame(Gene = importance_optimized$var, Importance = importance_optimized$rel.inf)
  
  # 排序并保存特征重要性
  importance_df_optimized <- importance_df_optimized %>%
    arrange(desc(Importance))
  write.csv(importance_df_optimized, file = "GBM关键基因.csv", row.names = TRUE)
  
  # 可视化特征重要性
  ggplot(importance_df_optimized, aes(x = reorder(Gene, Importance), y = Importance, fill = Importance)) +
    geom_bar(stat = "identity", show.legend = FALSE) +
    coord_flip() +
    scale_fill_gradient(low = "#4DBBD5", high = "#E64B35") +
    labs(title = "Feature Importance", x = "Gene", y = "Importance") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12)
    )
  
  # 在测试集上预测
  test_pred_optimized <- predict(gbm_model_optimized, newdata = test_data[, feature_columns, drop = FALSE], n.trees = best_params$n.trees, type = "response")
  test_pred_class_optimized <- ifelse(test_pred_optimized > 0.5, "Group1", "Group0")
  test_pred_class_optimized <- factor(test_pred_class_optimized, levels = levels(test_data$Group))
  
  # 计算混淆矩阵
  confusion_matrix_optimized <- confusionMatrix(test_pred_class_optimized, test_data$Group)
  
  # 打印混淆矩阵
  print(confusion_matrix_optimized)
  
  # 绘制ROC曲线
  roc_curve <- roc(test_data$Group, test_pred_optimized, levels = levels(test_data$Group))
  roc_df <- data.frame(
    specificity = rev(roc_curve$specificities),
    sensitivity = rev(roc_curve$sensitivities)
  )
  
  ggplot(roc_df, aes(x = specificity, y = sensitivity)) +
    geom_line(color = "#4DBBD5", size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#E64B35") +
    labs(
      title = paste("ROC Curve (AUC =", round(auc(roc_curve), 2), ")"),
      x = "1 - Specificity",
      y = "Sensitivity"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12)
    )
}

library(ggplot2)
library(pROC)
library(RColorBrewer)
library(cowplot)
library(dplyr)

# 1. 特征重要性图
# 确保 importance_df_optimized 是按降序排列的
importance_df_optimized <- importance_df_optimized %>%
  arrange(desc(Importance))

# 选择重要性前50的基因
top_50_genes <- importance_df_optimized %>% 
  top_n(25, Importance)

# 使用 RColorBrewer 提供的调色板
color_palette <- brewer.pal(n = 9, name = "Set1")

# 美化特征重要性图
p1=ggplot(top_50_genes, aes(x = reorder(Gene, Importance), y = Importance, fill = Importance)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  coord_flip() +
  scale_fill_gradient(low = "#4DBBD5", high = "#E64B35") +
  labs(title = "Top 25 Feature Importance", x = "Gene", y = "Importance") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )

# 2. 混淆矩阵图
conf_mat <- as.data.frame(confusion_matrix_optimized$table)
ggplot(data = conf_mat, aes(x = Reference, y = Prediction, fill = Freq)) +
  geom_tile() +
  geom_text(aes(label = Freq), vjust = 1) +
  scale_fill_gradient(low = "#4DBBD5", high = "#E64B35") +
  labs(title = "Confusion Matrix", x = "Actual", y = "Predicted") +
  theme_minimal()

# 3. ROC曲线和AUC值
# 将预测概率用于构建 ROC 曲线
roc_curve <- roc(test_data$Group, test_pred_optimized, levels = levels(test_data$Group)) 
roc_df <- data.frame(
  specificity = rev(roc_curve$specificities),
  sensitivity = rev(roc_curve$sensitivities)
)

# 美化ROC曲线
ggplot(roc_df, aes(x = specificity, y = sensitivity)) +
  geom_line(color = "#4DBBD5", size = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#E64B35") +
  labs(
    title = paste("ROC Curve (AUC =", round(auc(roc_curve), 2), ")"),
    x = "1 - Specificity",
    y = "Sensitivity"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )

# 4. 预测结果分布图
test_data$Prediction <- factor(ifelse(test_pred_optimized > 0.5, "Group1", "Group0"), levels = levels(test_data$Group))
ggplot(test_data, aes(x = Group, fill = Prediction)) +
  geom_bar(position = "fill") +
  labs(title = "Prediction Distribution", x = "Actual Group", y = "Proportion") +
  theme_minimal()