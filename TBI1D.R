# ============================================
# 加载必要的包
# ============================================
library(Seurat)
library(dplyr)
library(Matrix)

# ============================================
# 1. 手动读取数据
# ============================================
data_dir <- "C:/Users/Admin/Desktop/TBI1D/GSE290150sc"

mat <- readMM(file.path(data_dir, "matrix.mtx.gz"))
barcodes_file <- read.table(file.path(data_dir, "barcodes.tsv.gz"), 
                            header = FALSE, stringsAsFactors = FALSE)$V1
features_file <- read.table(file.path(data_dir, "features.tsv.gz"), 
                            header = FALSE, stringsAsFactors = FALSE, sep = "\t")

cat("矩阵维度:", dim(mat), "\n")
cat("barcodes文件条目数:", length(barcodes_file), "\n")
cat("features文件条目数:", nrow(features_file), "\n")

# 确认：barcodes文件实际是基因，features文件实际是细胞
cat("\nbarcodes文件前5条（实际是基因）:\n")
print(head(barcodes_file, 5))
cat("\nfeatures文件前5条（实际是细胞barcode）:\n")
print(head(features_file$V1, 5))

# ============================================
# 2. 正确赋值：行=基因，列=细胞
# ============================================
# 矩阵维度: 88200行(=features文件=实际是细胞) x 32285列(=barcodes文件=实际是基因)
# 所以需要转置！让基因做行，细胞做列

genes <- barcodes_file          # barcodes文件里存的其实是基因名
cells <- features_file$V1       # features文件里存的其实是细胞barcode

cat("\n原始矩阵: ", nrow(mat), "x", ncol(mat), "\n")
cat("细胞数(来自features文件):", length(cells), "\n")
cat("基因数(来自barcodes文件):", length(genes), "\n")

# 转置矩阵：从 cells x genes → genes x cells
mat_t <- t(mat)

rownames(mat_t) <- genes    # 行 = 基因
colnames(mat_t) <- cells    # 列 = 细胞

cat("转置后矩阵:", nrow(mat_t), "genes x", ncol(mat_t), "cells\n")

# ============================================
# 3. 查看细胞barcode结构
# ============================================
cat("\n前10个细胞barcode:\n")
print(head(cells, 10))

# barcode格式: AAACCCAAGGGTGAGG-1.Sham_Normothermia_rep1
# 样本名在 "." 后面

# ============================================
# 4. 从barcode中提取样本信息
# ============================================
# 提取样本名（"."后面的部分）
sample_title <- sub("^[ACGT]+-\\d+\\.", "", cells)

cat("\n样本分布:\n")
print(table(sample_title))

# ============================================
# 5. 创建Seurat对象
# ============================================
# 先让barcode唯一（Seurat要求列名唯一，原始barcode已经唯一因为带样本名）
srt <- CreateSeuratObject(counts = mat_t,
                          project = "GSE290150",
                          min.cells = 3,
                          min.features = 200)

cat("\nSeurat对象 - 细胞数:", ncol(srt), "\n")
cat("Seurat对象 - 基因数:", nrow(srt), "\n")

# ============================================
# 6. 添加样本和分组信息
# ============================================
# 因为CreateSeuratObject可能过滤了部分细胞，重新从列名提取
cell_barcodes <- colnames(srt)
# 注意：Seurat可能把下划线替换成了短横线，需要检查
cat("\n前5个Seurat barcode:\n")
print(head(cell_barcodes, 5))

# 提取样本名 - 适配可能的下划线替换
# 原始格式: AAACCCAAGGGTGAGG-1.Sham_Normothermia_rep1
# Seurat可能变成: AAACCCAAGGGTGAGG-1.Sham-Normothermia-rep1
# 用"."分割，取第二部分

sample_from_barcode <- sub("^[^.]+\\.", "", cell_barcodes)
cat("\n提取的样本名前10个:\n")
print(head(sample_from_barcode, 10))
cat("\n样本分布:\n")
print(table(sample_from_barcode))

# 添加metadata
srt$sample_title <- sample_from_barcode

# 添加分组信息
# 注意可能下划线被替换成了短横线
srt$injury <- ifelse(grepl("^TBI|^TBI", srt$sample_title), "TBI", 
                     ifelse(grepl("^Sham|^Sham", srt$sample_title), "Sham", "Unknown"))

srt$temperature <- ifelse(grepl("Normothermia", srt$sample_title), "Normothermia",
                          ifelse(grepl("Hypothermia", srt$sample_title), "Hypothermia", "Unknown"))

srt$group <- paste(srt$injury, srt$temperature, sep = "_")

cat("\n===== 各组细胞数 =====\n")
print(table(srt$group))
cat("\n===== 各样本细胞数 =====\n")
print(table(srt$sample_title))

# ============================================
# 7. 筛选：只保留常温组（Sham_Normothermia + TBI_Normothermia）
# ============================================
srt_normo <- subset(srt, subset = temperature == "Normothermia")

srt_normo$group <- factor(srt_normo$group,
                          levels = c("Sham_Normothermia", "TBI_Normothermia"))

cat("\n========== 筛选后结果 ==========\n")
cat("细胞数:", ncol(srt_normo), "\n")
cat("基因数:", nrow(srt_normo), "\n")
cat("\n各样本细胞数:\n")
print(table(srt_normo$sample_title))
cat("\n各组细胞数:\n")
print(table(srt_normo$group))


##########质控#########
##质控（QC）计算与过滤###
# 确保使用正确的 pattern
# 线粒体
srt_normo[["percent.mt"]] <- PercentageFeatureSet(srt_normo, pattern = "^MT-")
# 血红蛋白 (注意：GBM样本中红细胞污染常见)
srt_normo[["percent.HB"]] <- PercentageFeatureSet(srt_normo, pattern = "^HB[AB]")
# 核糖体 (作为参考，通常不过滤)
srt_normo[["percent.rb"]] <- PercentageFeatureSet(srt_normo, pattern = "^RP[SL]")

# 检查一下指标分布
head(srt_normo@meta.data)

#定义分样本质控函数 (基于 MAD)$$
library(dplyr)

# 提取元数据到单独的 data.frame 进行计算
meta_df <- srt_normo@meta.data

# 定义 MAD 阈值计算逻辑
# group_by(sample_id) 是核心，保证了是“分样本”计算
qc_df <- meta_df %>%
  group_by(sample_title) %>%
  mutate(
    # 1. nFeature_RNA 的自适应阈值
    # 计算该样本的中位数和 MAD
    med_nFeature = median(nFeature_RNA),
    mad_nFeature = mad(nFeature_RNA),
    # 定义下限：中位数 - 3*MAD (但不能低于 200，这是硬底线)
    low_nFeature = pmax(med_nFeature - 3 * mad_nFeature, 200),
    # 定义上限：中位数 + 3*MAD (防止包含双细胞)
    high_nFeature = med_nFeature + 3 * mad_nFeature,
    
    # 2. nCount_RNA 的自适应阈值 (原理同上)
    med_nCount = median(nCount_RNA),
    mad_nCount = mad(nCount_RNA),
    low_nCount = pmax(med_nCount - 3 * mad_nCount, 500), # 500是防止空液滴的硬底线
    high_nCount = med_nCount + 3 * mad_nCount
  ) %>%
  ungroup() %>%
  mutate(
    # 3. 判定逻辑
    # 基因数符合自适应范围
    pass_nFeature = nFeature_RNA > low_nFeature & nFeature_RNA < high_nFeature,
    
    # RNA总数符合自适应范围
    pass_nCount = nCount_RNA > low_nCount & nCount_RNA < high_nCount,
    
    # 线粒体：建议使用固定阈值配合宽松的自适应
    # GBM 样本异质性大，推荐宽松一点，比如 < 20% 或 < 25%
    # 这里直接使用硬阈值，因为肿瘤细胞本身代谢就高，MAD法容易误删肿瘤细胞
    pass_mt = percent.mt < 20, 
    
    # 红细胞：必须很低 (注意是 5 而不是 0.05)
    pass_HB = percent.HB < 1
  ) %>%
  mutate(
    # 最终决定：所有条件都必须满足
    keep_cell = pass_nFeature & pass_nCount & pass_mt & pass_HB
  )

# 查看一下每个样本计算出的阈值（可选，用于检查）
threshold_summary <- qc_df %>%
  group_by(sample_title) %>%
  summarise(
    low_nF = unique(low_nFeature),
    high_nF = unique(high_nFeature),
    n_original = n(),
    n_kept = sum(keep_cell),
    percent_kept = round(sum(keep_cell)/n()*100, 2)
  )

print(threshold_summary)
# 这一步非常重要！查看 percent_kept，如果有样本保留率极低（如 < 50%），
# 说明该样本质量极差，可能需要整体剔除。
# 1. 设定样本级过滤阈值
min_retention_rate <- 50  # 保留率低于 50% 的样本剔除
min_cells_count <- 100    # 最终有效细胞少于 100 个的样本剔除

# 2. 找出需要保留的样本 ID (Good Samples)
valid_samples_df <- threshold_summary %>%
  filter(percent_kept >= min_retention_rate & n_kept >= min_cells_count)

# 提取合格样本的 ID 列表
valid_sample_ids <- valid_samples_df$sample_title

# 3. 找出被剔除的样本 ID (方便查看)
bad_samples_df <- threshold_summary %>%
  filter(percent_kept < min_retention_rate | n_kept < min_cells_count)

cat("总样本数:", nrow(threshold_summary), "\n")
cat("合格样本数:", length(valid_sample_ids), "\n")
cat("剔除样本数:", nrow(bad_samples_df), "\n")

# 打印出被剔除的样本及其原因，确认一下是否合理
print("以下样本将被完全剔除：")
print(bad_samples_df %>% select(sample_title, n_original, n_kept, percent_kept))
write.csv(bad_samples_df, "QC_failed_samples.csv", row.names = FALSE)



#执行过滤 将计算好的逻辑应用回 Seurat 对象。
# 将保留标记添加回 Seurat 对象
srt_normo$keep_cell <- qc_df$keep_cell

# 过滤前统计
cat("过滤前细胞总数:", ncol(srt_normo), "\n")

# 执行 Subset
filtered_seurat <- subset(srt_normo, subset = keep_cell == TRUE)

# 过滤后统计
cat("过滤后细胞总数:", ncol(filtered_seurat), "\n")



library(ggplot2)

# 检查每个样本剩余的细胞数
cell_counts_post <- as.data.frame(table(filtered_seurat$sample_title))
colnames(cell_counts_post) <- c("sample_title", "Count")

# 画图
ggplot(cell_counts_post, aes(x = reorder(sample_title, -Count), y = Count)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  geom_hline(yintercept = 100, linetype = "dashed", color = "red") + # 100个细胞的警戒线
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6)) +
  labs(title = "QC后各样本细胞数量", x = "Sample ID", y = "Cell Count")











###双细胞检测（scDblFinder）####

srt_normo <- NormalizeData(srt_normo)
srt_normo <- FindVariableFeatures(srt_normo)
srt_normo <- ScaleData(srt_normo)
srt_normo <- RunPCA(srt_normo)



# 加载必要的包
# ============================================
# 修复 orig.ident，使用正确的样本标识
# ============================================

# 检查当前的样本信息
print(table(srt_normo$sample_title))

# 将 sample_title 设为正确的样本标识
srt_normo$orig.ident <- srt_normo$sample_title

# 确认修复
cat("修复后 orig.ident 分布:\n")
print(table(srt_normo$orig.ident))

# ============================================
# 重新运行 scDblFinder（用正确的样本分组）
# ============================================
library(scDblFinder)
library(SingleCellExperiment)

# 转换
sce <- as.SingleCellExperiment(srt_normo)

# 重新运行，按正确的样本分别检测
set.seed(123)
sce <- scDblFinder(sce, 
                   samples = "orig.ident",   # 现在是6个独立样本
                   clusters = TRUE)

cat("\n========== 修正后的双细胞检测结果 ==========\n")
cat("\n总体统计:\n")
print(table(sce$scDblFinder.class))

cat("\n各样本统计:\n")
print(table(sce$scDblFinder.class, sce$orig.ident))

# 计算各样本双细胞比例
doublet_rate <- prop.table(table(sce$scDblFinder.class, sce$orig.ident), margin = 2)
cat("\n各样本双细胞比例:\n")
print(round(doublet_rate * 100, 2))

# ============================================
# 更新 Seurat 对象
# ============================================
# 先移除旧的结果
srt_normo$scDblFinder_class <- NULL
srt_normo$scDblFinder_score <- NULL

# 添加新的结果
srt_normo$scDblFinder_class <- sce$scDblFinder.class
srt_normo$scDblFinder_score <- sce$scDblFinder.score

cat("\n修正后双细胞统计:\n")
print(table(srt_normo$scDblFinder_class))

cat("\n按组别统计:\n")
print(table(srt_normo$scDblFinder_class, srt_normo$group))

# ============================================
# 重新可视化
# ============================================
library(ggplot2)
library(patchwork)
library(dplyr)

# 1. UMAP显示双细胞
p1 <- DimPlot(srt_normo, 
              group.by = "scDblFinder_class", 
              cols = c("singlet" = "gray", "doublet" = "red")) +
  ggtitle("scDblFinder: Doublet Detection (Corrected)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 2. 按组别分面
p2 <- DimPlot(srt_normo, 
              group.by = "scDblFinder_class", 
              split.by = "group", 
              cols = c("singlet" = "gray", "doublet" = "red")) +
  ggtitle("Doublets by Group") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 3. 评分特征图
p4 <- FeaturePlot(srt_normo, 
                  features = "scDblFinder_score", 
                  cols = c("lightgrey", "darkred")) +
  ggtitle("scDblFinder Score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_combined <- (p1 | p2) / p4
print(p_combined)
ggsave("scDblFinder_Corrected_Results.pdf", p_combined, width = 12, height = 10, dpi = 600)

# 4. 按样本分面
p3 <- DimPlot(srt_normo, 
              group.by = "scDblFinder_class", 
              split.by = "sample_title",
              ncol = 3,
              cols = c("singlet" = "gray", "doublet" = "red")) +
  ggtitle("Doublets by Sample") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
print(p3)
ggsave("scDblFinder_by_Sample_Corrected.pdf", p3, width = 15, height = 10, dpi = 600)

# 5. 小提琴图
p5 <- ggplot(srt_normo@meta.data, 
             aes(x = sample_title, y = scDblFinder_score, fill = group)) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.5) +
  theme_classic() +
  labs(title = "scDblFinder Score by Sample (Corrected)", 
       y = "Doublet Score", x = "") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10))
print(p5)
ggsave("scDblFinder_Score_by_Sample_Corrected.pdf", p5, width = 10, height = 5, dpi = 600)

# 6. 双细胞比例柱状图
doublet_stats <- as.data.frame(table(srt_normo$sample_title, 
                                     srt_normo$scDblFinder_class))
colnames(doublet_stats) <- c("Sample", "Class", "Count")
doublet_stats_pct <- doublet_stats %>%
  group_by(Sample) %>%
  mutate(Percentage = Count / sum(Count) * 100)

p7 <- ggplot(doublet_stats_pct, 
             aes(x = Sample, y = Percentage, fill = Class)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("singlet" = "#4DBBD5", "doublet" = "red")) +
  theme_classic() +
  labs(title = "Doublet Percentage by Sample (Corrected)",
       y = "Percentage (%)", x = "") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10)) +
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), 
            position = position_stack(vjust = 0.5), size = 3)
print(p7)
ggsave("scDblFinder_Percentage_Corrected.pdf", p7, width = 10, height = 5, dpi = 600)

# ============================================
# 过滤双细胞
# ============================================
cat("\n========== 过滤统计 ==========\n")
cat("过滤前总细胞数:", ncol(srt_normo), "\n")

srt_normo_filtered <- subset(srt_normo, subset = scDblFinder_class == "singlet")

cat("过滤后总细胞数:", ncol(srt_normo_filtered), "\n")
cat("移除的双细胞数:", ncol(srt_normo) - ncol(srt_normo_filtered), "\n")
cat("双细胞比例:", 
    round((ncol(srt_normo) - ncol(srt_normo_filtered)) / ncol(srt_normo) * 100, 2), 
    "%\n")

cat("\n过滤后各组细胞数:\n")
print(table(srt_normo_filtered$group))
cat("\n过滤后各样本细胞数:\n")
print(table(srt_normo_filtered$sample_title))

# ===== 步骤9: 重新标准化和降维（可选）=====
cat("\n========== 重新处理过滤后的数据 ==========\n")

srt_normo_filtered <- NormalizeData(srt_normo_filtered) %>% 
  FindVariableFeatures(nfeatures = 3000) %>% 
  ScaleData() %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims = 1:30) %>%
  FindNeighbors(dims = 1:30) %>%
  FindClusters(resolution = 0.8)

# 可视化过滤后的结果
p8 <- DimPlot(srt_normo_filtered, 
              group.by = "group", 
              label = FALSE) +
  ggtitle("After Doublet Removal (scDblFinder)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("After Doublet Removal (scDblFinder).pdf", p8, width = 5, height = 5, dpi = 600)

p9 <- DimPlot(srt_normo_filtered, 
              split.by = "orig.ident", 
              ncol = 3) +
  ggtitle("After Doublet Removal - By Sample") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("After Doublet Removal - By Sample.pdf", p9, width = 12, height = 10, dpi = 600)



### 作图展示
p=DimPlot(srt_normo_filtered, reduction = "umap", label = T)+NoLegend()
p
ggsave("总体umap数字.PDF", p,  dpi=600,width =5, height = 5)
saveRDS(srt_normo_filtered, "harmony.rds")



##寻找cluster间差异表达的特征#########

library(presto)
library(dplyr)

# ===== 使用 presto 进行差异分析 
cat("使用 presto 进行快速差异表达分析...\n")

# Wilcoxon 秩和检验（与 Seurat 默认方法一致）
scRNA.markers <- wilcoxauc(srt_normo_filtered, 'seurat_clusters')
##MAST - 适合检测细微差异
#library(MAST)

# ===== 使用 MAST 进行差异分析 =====
#scRNA.markers <- FindAllMarkers(
# object = merged_seurat_filtered,
# test.use = "MAST",  # 使用 MAST 方法
# only.pos = FALSE,
# min.pct = 0.25,
#logfc.threshold = logFCfilter)

# 过滤显著差异基因
logFCfilter <- 0.25
adjPvalFilter <- 0.05

sig.markers <- scRNA.markers %>%
  filter(abs(logFC) > logFCfilter & padj < adjPvalFilter)

# 保存结果
write.csv(sig.markers, file = "总体markers_presto.csv", row.names = FALSE, quote = FALSE)

# 提取每个cluster的top20基因
top50 <- scRNA.markers %>%
  filter(logFC > 0) %>%  # 只保留上调基因
  group_by(group) %>%
  top_n(n = 50, wt = logFC) %>%
  arrange(group, desc(logFC))

write.csv(top50, file = "总体top50_presto.csv", row.names = FALSE, quote = FALSE)

##细胞注释
broad_category <- c(
  "0"  = "Vascular",
  "1"  = "Glial",
  "2"  = "Immune",
  "3"  = "Immune",
  "4"  = "Glial",
  "5"  = "Immune",
  "6"  = "Neuronal",
  "7"  = "Immune",
  "8"  = "Immune",
  "9"  = "Glial",
  "10" = "Vascular",
  "11" = "Vascular",
  "12" = "Neuronal",
  "13" = "Glial",
  "14" = "Choroid plexus",
  "15" = "Glial",
  "16" = "Glial",
  "17" = "Neuronal",
  "18" = "Neuronal",
  "19" = "Immune",
  "20" = "Immune",
  "21" = "Immune",
  "22" = "Vascular",
  "23" = "Glial",
  "24" = "Neuronal",
  "25" = "Stromal",
  "26" = "Stromal"
)
srt <- srt_normo_filtered  # 或你当前使用的对象名

srt$cell_type <- broad_category[as.character(Idents(srt))]
srt$broad_category <- broad_category[as.character(Idents(srt))]
# 检查注释结果
cat("===== 各细胞类型数量 =====\n")
print(sort(table(srt$cell_type), decreasing = TRUE))

cat("\n===== 各大类数量 =====\n")
print(sort(table(srt$broad_category), decreasing = TRUE))

cat("\n===== 各组别中的细胞类型分布 =====\n")
print(table(srt$cell_type, srt$group))
saveRDS(srt, "总体.rds")


##美化
### 数字umap展示#####
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)
HC<-srt
Idents(HC) <- "seurat_clusters"


# 提取UMAP坐标和cluster信息
umap_coords <- HC@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = Idents(HC))

# 计算每个cluster的中心点
cluster_centers <- umap_coords %>%
  group_by(cluster) %>%
  summarise(UMAP_1 = median(UMAP_1),
            UMAP_2 = median(UMAP_2))

# 计算坐标范围（用于绘制短轴）
x_range <- range(umap_coords$UMAP_1)
y_range <- range(umap_coords$UMAP_2)
x_min <- x_range[1]
y_min <- y_range[1]
axis_length_x <- diff(x_range) / 5  # X轴长度为图的1/3
axis_length_y <- diff(y_range) / 5  # Y轴长度为图的1/3

# Nature高级配色
nature_colors <- c(
  "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#F0E442", "#999999", "#8DA0CB", "#FC8D62",
  "#66C2A5", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494",
  "#B3B3B3", "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
  "#66A61E", "#E6AB02", "#A6761D", "#666666", "#A1D99B",
  "#9ECAE1", "#FCAE91", "#BC80BD", "#CCEBC5", "#FFED6F",
  "#6BAED6", "#74C476", "#FD8D3C", "#9E9AC8", "#E7969C",
  "#C7E9C0", "#FDD0A2", "#BDBDBD", "#8C6BB1", "#17BECF"
)
set.seed(123) # 设置种子保证可重复
shuffled_data <- umap_coords[sample(nrow(umap_coords)), ]
# 创建图形
p <- ggplot(shuffled_data, aes(x = UMAP_1, y = UMAP_2, color = cluster)) +
  
  # 绘制细胞点
  geom_point(size = 0.25,        # 稍微调大一点点(比如0.1-0.5)，让点之间更容易重叠晕染
             alpha = 0.5,      # 极低透明度(0.01-0.1)，通过重叠产生颜色深度
             shape = 16,        # 必须用 shape 16 (无边框实心圆)
             stroke = 0         # 关键！设为0去除点的边缘描边，消除"颗粒感"
  ) +
  
  # 添加cluster标签
  geom_label_repel(data = cluster_centers,
                   aes(x = UMAP_1, y = UMAP_2, label = cluster),
                   size = 4,
                   fontface = "bold",
                   color = "black",
                   fill = "white",
                   label.padding = unit(0.2, "lines"),
                   label.r = unit(0.3, "lines"),
                   label.size = 0.3,
                   box.padding = 0.2,
                   point.padding = 0.3,
                   segment.size = 0.3,
                   segment.color = "grey50",
                   max.overlaps = Inf,
                   force = 2,
                   show.legend = FALSE) +
  
  # 手动绘制短X轴（左下角，长度为图的1/3）
  annotate("segment", 
           x = x_min, xend = x_min + axis_length_x,
           y = y_min, yend = y_min,
           size = 0.6, color = "black",
           arrow = arrow(length = unit(0.25, "cm"), type = "closed", angle = 20)) +
  
  # 手动绘制短Y轴（左下角，长度为图的1/3）
  annotate("segment",
           x = x_min, xend = x_min,
           y = y_min, yend = y_min + axis_length_y,
           size = 0.6, color = "black",
           arrow = arrow(length = unit(0.25, "cm"), type = "closed", angle = 20)) +
  
  # 添加轴标签
  annotate("text", x = x_min + axis_length_x/2, y = y_min - diff(y_range)*0.05,
           label = "UMAP 1", size = 4, fontface = "bold") +
  annotate("text", x = x_min - diff(x_range)*0.05, y = y_min + axis_length_y/2,
           label = "UMAP 2", size = 4, fontface = "bold", angle = 90) +
  
  # 配色
  scale_color_manual(values = nature_colors) +
  
  # 极简主题：无原生坐标轴、无刻度
  theme_void() +
  theme(
    legend.position = "none",
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(1, 1, 1, 1, "mm")
  ) +
  
  # 坐标轴比例一致
  coord_fixed(ratio = 1)
p
# 保存
ggsave("总体数字.pdf", 
       plot = p,  
       dpi = 600,
       width = 5,
       height = 5,
       device = cairo_pdf)

print(p)



##celltype umap图#####
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)
Idents(HC) <- "cell_type"


# 提取UMAP坐标和cluster信息
umap_coords <- HC@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = Idents(HC))

# 计算每个cluster的中心点
cluster_centers <- umap_coords %>%
  group_by(cluster) %>%
  summarise(UMAP_1 = median(UMAP_1),
            UMAP_2 = median(UMAP_2))

# 计算坐标范围（用于绘制短轴）
x_range <- range(umap_coords$UMAP_1)
y_range <- range(umap_coords$UMAP_2)
x_min <- x_range[1]
y_min <- y_range[1]
axis_length_x <- diff(x_range) / 5  # X轴长度为图的1/3
axis_length_y <- diff(y_range) / 5  # Y轴长度为图的1/3

# Nature高级配色#F39B7F
nature_colors <- c(
  "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#F0E442", "#999999", "#8DA0CB", "#FC8D62",
  "#66C2A5", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494",
  "#B3B3B3", "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
  "#66A61E", "#E6AB02", "#A6761D", "#666666", "#A1D99B",
  "#9ECAE1", "#FCAE91", "#BC80BD", "#CCEBC5", "#FFED6F",
  "#6BAED6", "#74C476", "#FD8D3C", "#9E9AC8", "#E7969C",
  "#C7E9C0", "#FDD0A2", "#BDBDBD", "#8C6BB1", "#17BECF"
)

set.seed(123) # 设置种子保证可重复
shuffled_data <- umap_coords[sample(nrow(umap_coords)), ]
# 创建图形
p <- ggplot(shuffled_data, aes(x = UMAP_1, y = UMAP_2, color = cluster)) +
  
  # 绘制细胞点
  geom_point(size = 0.25,        # 稍微调大一点点(比如0.1-0.5)，让点之间更容易重叠晕染
             alpha = 0.5,      # 极低透明度(0.01-0.1)，通过重叠产生颜色深度
             shape = 16,        # 必须用 shape 16 (无边框实心圆)
             stroke = 0         # 关键！设为0去除点的边缘描边，消除"颗粒感"
  ) +
  
  # 添加cluster标签
  geom_label_repel(data = cluster_centers,
                   aes(x = UMAP_1, y = UMAP_2, label = cluster),
                   size = 4,
                   fontface = "bold",
                   color = "black",
                   fill = "white",
                   label.padding = unit(0.2, "lines"),
                   label.r = unit(0.3, "lines"),
                   label.size = 0.3,
                   box.padding = 0.2,
                   point.padding = 0.3,
                   segment.size = 0.3,
                   segment.color = "grey50",
                   max.overlaps = Inf,
                   force = 2,
                   show.legend = FALSE) +
  
  # 手动绘制短X轴（左下角，长度为图的1/3）
  annotate("segment", 
           x = x_min, xend = x_min + axis_length_x,
           y = y_min, yend = y_min,
           size = 0.6, color = "black",
           arrow = arrow(length = unit(0.25, "cm"), type = "closed", angle = 20)) +
  
  # 手动绘制短Y轴（左下角，长度为图的1/3）
  annotate("segment",
           x = x_min, xend = x_min,
           y = y_min, yend = y_min + axis_length_y,
           size = 0.6, color = "black",
           arrow = arrow(length = unit(0.25, "cm"), type = "closed", angle = 20)) +
  
  # 添加轴标签
  annotate("text", x = x_min + axis_length_x/2, y = y_min - diff(y_range)*0.05,
           label = "UMAP 1", size = 4, fontface = "bold") +
  annotate("text", x = x_min - diff(x_range)*0.05, y = y_min + axis_length_y/2,
           label = "UMAP 2", size = 4, fontface = "bold", angle = 90) +
  
  # 配色
  scale_color_manual(values = nature_colors) +
  
  # 极简主题：无原生坐标轴、无刻度
  theme_void() +
  theme(
    legend.position = "none",
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(1, 1, 1, 1, "mm")
  ) +
  
  # 坐标轴比例一致
  coord_fixed(ratio = 1)
p
# 保存
ggsave("总体细胞类型.pdf", 
       plot = p,  
       dpi = 600,
       width = 6,
       height = 6,
       device = cairo_pdf)

print(p)

###堆叠图#####
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

# 设置细胞类型为Idents
Idents(HC) <- "cell_type"

# 提取细胞类型和分组信息（假设分组信息在orig.ident或其他列）
# 请根据实际情况修改分组列名
cell_info <- data.frame(
  celltype = Idents(HC),
  group = HC@meta.data$group  # 修改为您的分组列名，如sample、condition等
)

# 计算每个分组中各细胞类型的数量
cell_counts <- cell_info %>%
  group_by(group, celltype) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(group) %>%
  mutate(proportion = count / sum(count) * 100)  # 计算百分比

# Nature配色（与UMAP一致）
nature_colors <- c(
  "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#F0E442", "#999999", "#8DA0CB", "#FC8D62",
  "#66C2A5", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494",
  "#B3B3B3", "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
  "#66A61E", "#E6AB02", "#A6761D", "#666666", "#A1D99B",
  "#9ECAE1", "#FCAE91", "#BC80BD", "#CCEBC5", "#FFED6F",
  "#6BAED6", "#74C476", "#FD8D3C", "#9E9AC8", "#E7969C",
  "#C7E9C0", "#FDD0A2", "#BDBDBD", "#8C6BB1", "#17BECF"
)

# 创建横向堆叠柱状图
p_stack <- ggplot(cell_counts, aes(x = group, y = proportion, fill = celltype)) +
  
  # 堆叠柱状图
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = "white", size = 0.3) +
  
  # 翻转坐标轴（使其横向）
  coord_flip() +
  
  # 配色
  scale_fill_manual(values = nature_colors) +
  
  # 设置Y轴范围为0-100
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100)) +
  
  # 主题设置
  theme_classic() +
  theme(
    # 坐标轴
    axis.line = element_line(color = "black", size = 0.8),
    axis.ticks = element_line(color = "black", size = 0.6),
    axis.text = element_text(size = 15, color = "black", face = "bold"),
    axis.title = element_text(size = 15, face = "bold"),
    
    # 图例
    legend.position = "right",
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 20),
    legend.key.size = unit(1, "cm"),
    
    # 背景
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(1, 1, 1, 1, "mm")
  ) +
  
  # 标签
  labs(
    x = "Group",
    y = "Percentage (%)",
    fill = "Cell Type"
  )
p_stack
# 保存
ggsave("总体细胞比例_横向堆叠图.pdf", 
       plot = p_stack,  
       dpi = 600,
       width = 10,
       height = 5,
       device = cairo_pdf)

print(p_stack)

# 如果需要查看具体数值
print(cell_counts)


###speckle分析大类细胞组成差异
#BiocManager::install("speckle")
library(speckle)
library(dplyr)
obj <- HC
obj$cell_type

meta_celltype <- obj@meta.data %>%
  dplyr::select(sample_title, group, cell_type) %>%
  filter(!is.na(cell_type))

head(meta_celltype)
table(meta_celltype$cell_type, meta_celltype$group)
prop_celltype <- propeller(
  clusters = meta_celltype$cell_type,
  sample = meta_celltype$sample_title,
  group = meta_celltype$group,
  transform = "logit"
)

prop_celltype
write.csv(prop_celltype, "propeller_major_celltypes.csv")



library(ggplot2)
celltype_prop <- obj@meta.data %>%
  group_by(sample_title, group, cell_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample_title) %>%
  mutate(proportion = count / sum(count) * 100) %>%
  ungroup()

celltype_prop
write.csv(celltype_prop, "major_celltype_proportion_by_sample.csv", row.names = FALSE)
p_major_stack <- ggplot(celltype_prop, aes(x = sample_title, y = proportion, fill = cell_type)) +
  geom_bar(stat = "identity", width = 0.8) +
  theme_classic(base_size = 13) +
  labs(
    title = "Major cell-type composition by sample",
    x = "",
    y = "Proportion (%)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_blank()
  )

p_major_stack
ggsave("Major_celltype_composition_by_sample.pdf", p_major_stack, width = 8, height = 5, dpi = 600)

###speckle分析大类细胞组成差异
#BiocManager::install("speckle")
library(speckle)
library(dplyr)
obj <- merged_seurat_filtered
obj$cell_type

meta_celltype <- obj@meta.data %>%
  dplyr::select(sample_title, group, cell_type) %>%
  filter(!is.na(cell_type))

head(meta_celltype)
table(meta_celltype$celltype, meta_celltype$Group)
prop_celltype <- propeller(
  clusters = meta_celltype$cell_type,
  sample = meta_celltype$sample_title,
  group = meta_celltype$group,
  transform = "logit"
)

prop_celltype
write.csv(prop_celltype, "propeller_major_celltypes.csv")



library(ggplot2)
celltype_prop <- obj@meta.data %>%
  group_by(sample_title, group, cell_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample_title) %>%
  mutate(proportion = count / sum(count) * 100) %>%
  ungroup()

celltype_prop
write.csv(celltype_prop, "major_celltype_proportion_by_sample.csv", row.names = FALSE)
p_major_stack <- ggplot(celltype_prop, aes(x = sample_title, y = proportion, fill = cell_type)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = c("#FFDC91", "#4DBBD5", "#00A087", "#DC0000", "#3C5488", "#8491B4")) +
  theme_classic(base_size = 14) +
  labs(
    title = "Major cell-type composition by sample",
    x = "",
    y = "Proportion (%)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_blank(),
    legend.text = element_text(size = 16)  # 调整这里的数值
  )


p_major_stack
ggsave("Major_celltype_composition_by_sample.pdf", p_major_stack, width = 6, height = 5, dpi = 600)

library(ggplot2)
library(dplyr)

# 准备标注数据
sig_label <- prop_celltype %>%
  tibble::rownames_to_column("cell_type") %>%
  mutate(
    label = case_when(
      FDR < 0.001 ~ "***",
      FDR < 0.01  ~ "**",
      FDR < 0.05  ~ "*",
      TRUE        ~ "ns"
    )
  ) %>%
  dplyr::select(cell_type, label)

# 计算每个分面的y轴最大值用于标注位置
y_pos <- celltype_prop %>%
  group_by(cell_type) %>%
  summarise(y_pos = max(proportion) * 1.1)

sig_label <- left_join(sig_label, y_pos, by = "cell_type")

p_box <- ggplot(celltype_prop, aes(x = group, y = proportion, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 3) +
  geom_text(
    data = sig_label,
    aes(x = 1.5, y = y_pos, label = label),
    inherit.aes = FALSE,
    size = 5, fontface = "bold"
  ) +
  scale_fill_manual(values = c("#4DBBD5", "#DC0000")) +
  theme_classic(base_size = 14) +
  labs(
    title = "Cell-type proportion comparison by group",
    x = "", y = "Proportion (%)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    strip.text = element_text(size = 15, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

p_box
ggsave("Major_celltype_proportion_boxplot.pdf", p_box, width = 10, height = 4, dpi = 600)


##寻找细胞间差异表达的特征#########

library(presto)
library(dplyr)
Idents(HC) <- "cell_type"

# ===== 使用 presto 进行差异分析 
cat("使用 presto 进行快速差异表达分析...\n")

# Wilcoxon 秩和检验（与 Seurat 默认方法一致）
scRNA.markers <- wilcoxauc(HC, 'cell_type')
##MAST - 适合检测细微差异
#library(MAST)

# ===== 使用 MAST 进行差异分析 =====
#scRNA.markers <- FindAllMarkers(
# object = merged_seurat_filtered,
# test.use = "MAST",  # 使用 MAST 方法
# only.pos = FALSE,
# min.pct = 0.25,
#logfc.threshold = logFCfilter)

# 过滤显著差异基因
logFCfilter <- 0.25
adjPvalFilter <- 0.05

sig.markers <- scRNA.markers %>%
  filter(abs(logFC) > logFCfilter & padj < adjPvalFilter)

# 提取每个cluster的top20基因
top50 <- scRNA.markers %>%
  filter(logFC > 0) %>%  # 只保留上调基因
  group_by(group) %>%
  top_n(n = 50, wt = logFC) %>%
  arrange(group, desc(logFC))

write.csv(top50, file = "总体细胞类型top50_presto.csv", row.names = FALSE, quote = FALSE)

##dotplot####
# 基于DEG文本和已知标记基因创建专业的DotPlot
# 首先，根据您提供的DEG文本，提取每个细胞类型最特异的标记基因
library(Seurat)
library(ggplot2)

# 1) 你原始 markers list
final_markers <- list(
  `Choroid plexus` = c("Ttr", "Folr1", "Kl"),
  `Glial` = c("Slc1a2", "Aqp4", "Gja1"),
  `Immune` = c("C1qa", "Cx3cr1", "Cd68"),
  `Neuronal` = c("Snap25", "Syt1", "Tubb3"),
  `Stromal` = c("Dcn", "Apod", "Mgp"),
  `Vascular` = c("Cldn5", "Pecam1", "Ly6c1")
)

# 2) 正确筛选：对每一组做 intersect，保持 list 结构
final_markers_filt <- lapply(final_markers, intersect, y = rownames(HC))

# 3) 删掉被筛成空的组（防止某类全缺失）
final_markers_filt <- final_markers_filt[sapply(final_markers_filt, length) > 0]

# 关键：把 features 展平成唯一向量（去重）
features_unique <- unique(unlist(final_markers_filt))
p_dotplot_final <- DotPlot(
  HC,
  features = features_unique,
  group.by = "cell_type",
  dot.min = 0.01,
  dot.scale = 5,
  scale = TRUE,
  scale.by = "size"
) +
  coord_flip() +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12),
    axis.text.y = element_text(size = 12, face = "plain", colour = "black")  # ⭐ 控制Y轴字体
  ) +
  scale_colour_gradient(
    low = "white",
    high = "#E7298A",
    limits = c(0.5, 2),      # ⭐关键：控制 Avg. Expression 显示范围
    oob = scales::squish  # 超出范围的值压到边界
  ) +
  labs(
    color = "Avg. Expression",
    size  = "% Exp."
  )

p_dotplot_final




# 保存最终版本
ggsave("总体dotplot.pdf", plot = p_dotplot_final, width = 5, height = 5, dpi = 600)
ggsave("总体_dotplot.png", plot = p_dotplot_final, width = 5, height = 5, dpi = 600, bg = "white")


