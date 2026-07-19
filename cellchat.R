# 加载所需库
Sys.setenv(RETICULATE_PYTHON="/usr/bin/python3")
library(uwot)
library(Seurat)
library(tidyverse)
library(CellChat)
library(NMF)
library(ggalluvial)
library(patchwork)
rm(list = ls())
options(stringsAsFactors = FALSE)


# 读取vascular细胞数据
vascular_seurat <- readRDS("vascular.rds")
#vascular_seurat <- subset(vascular_seurat, subset = Celltype == "SPP1+ vasculars")

# 读取immune细胞数据
immune_seurat <- readRDS("immune.rds")
#immune_seurat <- subset(immune_seurat, subset = Celltype == "immune-like")

# 为了后续合并，确保两个对象的assay名称一致，通常为"RNA"
# 并且有一个默认的counts槽位
DefaultAssay(vascular_seurat) <- "RNA"
DefaultAssay(immune_seurat) <- "RNA"

# 为两个Seurat对象添加一个元数据列，标明其来源
vascular_seurat$cell_origin <- "vascular"
immune_seurat$cell_origin <- "immune"

# 使用merge函数合并两个Seurat对象
scRNA <- merge(vascular_seurat, 
               y = c(immune_seurat), 
               add.cell.ids = c("vascular", "immune") # 为每个细胞的barcode添加前缀，便于追溯来源
)
Idents(scRNA) <- 'cell_type'

target_cells <- c("Activated EC", "Arterial EC", "Capillary EC", 
                  "Inflammatory EC", "Stress-response EC", "Perivascular-Mac")
scRNA <- subset(scRNA, idents = target_cells)



Idents(scRNA) <- 'group'
Sham <- subset(scRNA, idents = c('Sham_Normothermia'))
TBI <- subset(scRNA, idents = c('TBI_Normothermia'))
table(scRNA$orig.ident)


### 创建cellchat对象
cco.Sham <- createCellChat(Sham@assays$RNA@data, meta = Sham@meta.data, group.by = "cell_type")
cco.TBI <- createCellChat(TBI@assays$RNA@data, meta = TBI@meta.data, group.by = "cell_type")
##save(cco.Sham, cco.TBI, file = "cco.rda")


cco.Sham <- setIdent(cco.Sham, ident.use = "cell_type")
cco.TBI <- setIdent(cco.TBI, ident.use = "cell_type")
##2.2 分析样本cco.TBI的细胞通讯网络
###cellchat不太稳定，identifyOverExpressedGenes常出错（不出现进度条就是出错了），重启Rstudio后再运算。
cellchat <- cco.Sham
#创建cellchat对象
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents)) 
CellChatDB <- CellChatDB.mouse#导入配受体库
str(CellChatDB) #查看数据库信息
###2.2分析样本cco.Sham

cellchat <- cco.Sham
cellchat@DB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB.mouse, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat) 


cellchat <- identifyOverExpressedGenes(cellchat, thresh.pc = 0.05,min.cells = 10)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat, raw.use = T, population.size = TRUE,type = "truncatedMean",
                              trim = 0.1)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
cco.Sham <- cellchat
saveRDS(cco.Sham, "cco.Sham.rds")
##2.3 分析样本cco.Sham的细胞通讯网络

cellchat <- cco.TBI
cellchat@DB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB.mouse, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat) 
cellchat <- identifyOverExpressedGenes(cellchat, thresh.pc = 0.05,min.cells = 10)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat, raw.use = T, , population.size = TRUE,type = "truncatedMean",
                              trim = 0.1)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
cco.TBI <- cellchat
saveRDS(cco.TBI, "cco.TBI.rds")
#2.4 合并cellchat对象
cco.list <- list(Sham=cco.Sham, TBI=cco.TBI)
cellchat <- mergeCellChat(cco.list, add.names = names(cco.list), cell.prefix = TRUE)
saveRDS(cellchat, "cellchat.rds")

#3. 可视化
#3.1 所有细胞群总体观：通讯数量与强度对比
library(ggplot2)

library(ggplot2)

gg1 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "count")
gg2 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "weight")

# 定义统一的主题，放大字体
my_theme <- theme(
  axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
  axis.text.y = element_text(size = 12),
  axis.title.x = element_text(size = 14, face = "bold"),
  axis.title.y = element_text(size = 14, face = "bold"),
  legend.text = element_text(size = 16),
  legend.title = element_text(size = 14),
  plot.title = element_text(size = 14, face = "bold")
)

# 分别加到 gg1 和 gg2
gg1 <- gg1 + my_theme
gg2 <- gg2 + my_theme

# 合并
p <- gg1 + gg2
p
# 保存
ggsave("Overview_number_strength.pdf",
       p,
       dpi = 600,
       width = 5,
       height = 5)

##数量与强度差异网络图


par(mfrow = c(1,2))
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
# save as Diff_number_strength_net.pdf

##数量与强度差异热图

par(mfrow = c(1,1))

h1 <- netVisual_heatmap(
  cellchat,
  font.size      = 15,      # 行/列标签字体大小
  font.size.title = 15      # 标题字体大小
)

h2 <- netVisual_heatmap(
  cellchat,
  measure        = "weight",
  font.size      = 15,
  font.size.title = 15
)

h1 + h2


# save as Diff_number_strength_heatmap.pdf


##细胞互作数量对比网络图


par(mfrow = c(1,1))
weight.max <- getMaxWeight(cco.list, attribute = c("idents","count"))
for (i in 1:length(cco.list)) {
  netVisual_circle(cco.list[[i]]@net$count, weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], edge.width.max = 12, 
                   title.name = paste0("Number of interactions - ", names(cco.list)[i]))
}
# save as Counts_Compare_net.pdf

#3.2 指定细胞互作数量对比网络图

par(mfrow = c(1,2))
s.cell <- c('Activated EC','Perivascular-Mac')
count1 <- cco.list[[1]]@net$count[s.cell, s.cell]
count2 <- cco.list[[2]]@net$count[s.cell, s.cell]
weight.max <- max(max(count1), max(count2))
netVisual_circle(count1, weight.scale = T, label.edge= T, edge.weight.max = weight.max, edge.width.max = 12, 
                 title.name = paste0("Number of interactions-", names(cco.list)[1]))
netVisual_circle(count2, weight.scale = T, label.edge= T, edge.weight.max = weight.max, edge.width.max = 12, 
                 title.name = paste0("Number of interactions-", names(cco.list)[2]))
# save as Counts_Compare_select.pdf 10*6.5


#3.3 保守和特异性信号通路的识别与可视化

## 通路信号强度对比分析
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)

# 统一放大字体
font_theme <- theme(
  axis.text.x  = element_text(size = 12),   # x轴刻度标签
  axis.text.y  = element_text(size = 12),   # y轴刻度标签（通路名）
  axis.title   = element_text(size = 13),   # 轴标题
  legend.text  = element_text(size = 11),   # 图例文字
  legend.title = element_text(size = 12),   # 图例标题
  strip.text   = element_text(size = 12)    # 分面标签（如有）
)

p <- (gg1 + font_theme) + (gg2 + font_theme)
p
ggsave("总体保守和特异性信号通路的识别与可视化分泌性.pdf", p, width = 9, height =6)


#5 细胞信号模式对比
library(ComplexHeatmap)
#总体信号模式对比


pathway.union <- union(cco.list[[1]]@netP$pathways, cco.list[[2]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(cco.list[[1]], pattern = "all", signaling = pathway.union, 
                                        title = names(cco.list)[1], width = 4, height = 12)
ht2 = netAnalysis_signalingRole_heatmap(cco.list[[2]], pattern = "all", signaling = pathway.union,
                                        title = names(cco.list)[2], width = 4, height = 12)
draw(ht1 + ht2, ht_gap = unit(1, "cm"))
# save as Compare_signal_pattern_all.pdf  10*6

ht1 + ht2
#输出信号模式对比


pathway.union <- union(cco.list[[1]]@netP$pathways, cco.list[[2]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(cco.list[[1]], pattern = "outgoing", signaling = pathway.union, 
                                        title = names(cco.list)[1], width = 4, height = 12)
ht2 = netAnalysis_signalingRole_heatmap(cco.list[[2]], pattern = "outgoing", signaling = pathway.union,
                                        title = names(cco.list)[2], width = 4, height = 12)
draw(ht1 + ht2, ht_gap = unit(1, "cm"))
# save as Compare_signal_pattern_outgoing.pdf  10*6


#输入信号模式对比


pathway.union <- union(cco.list[[1]]@netP$pathways, cco.list[[2]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(cco.list[[1]], pattern = "incoming", signaling = pathway.union, 
                                        title = names(cco.list)[1], width = 4, height = 12)
ht2 = netAnalysis_signalingRole_heatmap(cco.list[[2]], pattern = "incoming", signaling = pathway.union,
                                        title = names(cco.list)[2], width = 4, height = 12)
draw(ht1 + ht2, ht_gap = unit(1, "cm"))
# save as Compare_signal_pattern_incoming.pdf  10*6


###3.6 特定信号通路的对比
#网络图


pathways.show <- c("MIF") 
weight.max <- getMaxWeight(cco.list, slot.name = c("netP"), attribute = pathways.show) 
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cco.list)) {
  # 检查当前对象中是否存在该显著通路
  if (pathways.show %in% cco.list[[i]]@netP$pathways) {
    netVisual_aggregate(cco.list[[i]], 
                        signaling = pathways.show, 
                        layout = "circle", 
                        edge.weight.max = weight.max[1], 
                        edge.width.max = 2, 
                        signaling.name = paste(pathways.show, names(cco.list)[i]))
  } else {
    # 如果不存在，可以画一个空白占位或者打印提示
    plot.new()
    text(0.5, 0.5, paste("No significant", pathways.show, "in", names(cco.list)[i]))
  }
}
# save as Compare_IL16_net.pdf  10*6.5



# 查看MIF通路中各配体-受体对的贡献度

# 对于Sham组
netAnalysis_contribution(cco.list[[1]], signaling = "MIF")

# 对于TBI组
netAnalysis_contribution(cco.list[[2]], signaling = "MIF")

# 保存为PDF
pdf("MIF_LR_contribution_comparison.pdf", width = 3, height = 3)
par(mfrow = c(1, 2))
netAnalysis_contribution(cco.list[[1]], signaling = "MIF", title = "MIF - Sham")
netAnalysis_contribution(cco.list[[2]], signaling = "MIF", title = "MIF - TBI")
dev.off()



#7.3 配体-受体层级的可视化（计算各个ligand-receptor pair对信号通路的贡献）
#计算配体受体对选定信号通路的贡献值（在这里就是查看哪条信号通路对TGFb贡献最大）
netAnalysis_contribution(cellchat, signaling = pathways.show)
pairLR.TGFb <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE) #提取对TGFb有贡献的所有配体受体 
# save as TIL/CXCL_LR_contribution.pdf



#热图


par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(cco.list)) {
  ht[[i]] <- netVisual_heatmap(cco.list[[i]], signaling = pathways.show, color.heatmap = "Reds",
                               title.name = paste(pathways.show, "signaling ",names(cco.list)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
# save as Compare_IL16_heatmap.pdf  12*6.5

#和弦图

par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(cco.list)) {
  netVisual_aggregate(cco.list[[i]], signaling = pathways.show, layout = "chord", pt.title = 3, title.space = 0.05,
                      vertex.label.cex = 0.6, signaling.name = paste(pathways.show, names(cco.list)[i]))
}
# save as Compare_IL16_chord.pdf  10*6.5
#3.7 配体-受体对比分析
#气泡图展示所有配体受体对的差异


levels(cellchat@idents$joint)
p <- netVisual_bubble(cellchat, sources.use = c(5), targets.use = c(1,2,3),  comparison = c(1, 2), angle.x = 45)
p
ggsave("Compare_LR_bubble.pdf", p, width =8, height = 10)

##气泡图展示上调或下调的配体受体对


p1 <- netVisual_bubble(cellchat, sources.use = c(5), targets.use = c(1), comparison = c(1, 2), 
                       max.dataset = 2, title.name = "Increased signaling in TIL", angle.x = 45, remove.isolate = T)
p2 <- netVisual_bubble(cellchat, sources.use = c(5), targets.use = c(1), comparison = c(1, 2), 
                       max.dataset = 1, title.name = "Decreased signaling in TIL", angle.x = 45, remove.isolate = T)
pc <- p1 + p2
pc
ggsave("Compare_LR_regulated.pdf", pc, width = 12, height = 12)


# save as Compare_LR_chord.pdf  10*6.5
##美化dotplot图

df_all <- subsetCommunication(cellchat, 
                              sources.use = 4, 
                              targets.use = 1)
print(df_all$interaction_name)
# 先合并两组所有 interaction_name，取并集
all_interactions <- union(
  as.character(df_all[["Sham"]][["interaction_name"]]),
  as.character(df_all[["TBI"]][["interaction_name"]])   # 改为你的实际名称
)
print(all_interactions)  # 确认SPP1等是否存在

# 修正后的 pathways_of_interest（根据实际名称）
pathways_of_interest <- c(
  "WNT5A_MCAM",    # 待TIL结果确认
  "PTN_PTPRZ1",           # Sham中PTN的实际受体
  "ANGPTL4_SDC3",
    "MIF_ACKR3"
)

# 只保留实际存在的
pathways_of_interest <- pathways_of_interest[pathways_of_interest %in% all_interactions]
print(pathways_of_interest)  # 确认最终列表

pairLR.use.df <- data.frame(interaction_name = pathways_of_interest)
library(ggplot2)

p1 <- netVisual_bubble(cellchat,
                       sources.use = c(4),
                       targets.use = c(1),
                       comparison = c(1, 2),
                       pairLR.use = pairLR.use.df,
                       title.name = "Communication",
                       angle.x = 45,
                       thresh = 1,
                       remove.isolate = TRUE) +
  theme(
    axis.text.y  = element_text(size = 12),   # Y轴标签字体
    axis.text.x  = element_text(size = 11, angle = 45, hjust = 1),  # X轴
    axis.title   = element_text(size = 12),
    legend.text  = element_text(size = 11),   # legend条目字体
    legend.title = element_text(size = 12),   # legend标题字体
    plot.title   = element_text(size = 13, face = "bold")
  )

print(p1)
ggsave("兴趣_bubble_comparison.pdf", p1, width = 5, height = 7)


# SPP1_ITGAV_ITGB1 涉及的基因
library(Seurat)
library(ggplot2)
library(tidyr)

genes <- c("Mif", "Ackr3", "Stat3", "Mmp9", "Cxcl1", "Cxcl2")

# ---- 1. 提取 & 转长格式 ----
expr <- FetchData(scRNA, vars = unique(genes))
meta <- scRNA@meta.data[, c("cell_type", "group")]
df   <- cbind(expr, meta)

df_long <- pivot_longer(df,
                        cols      = all_of(unique(genes)),
                        names_to  = "gene",
                        values_to = "expression")

# 控制基因顺序
df_long$gene <- factor(df_long$gene, levels = genes)

# ---- 2. 一次画图 ----
p <- ggplot(df_long, aes(x = cell_type, y = expression, fill = group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3,
              position = position_dodge(width = 0.9)) +
  facet_wrap(~ gene, ncol = 2, scales = "free_y") +
  labs(x = NULL, y = "Expression Level", fill = "Group") +
  theme_classic() +
  theme(
    strip.text   = element_text(size = 18, face = "bold.italic"),
    strip.background = element_blank(),
    axis.text.x  = element_text(size = 16, angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 14),
    axis.title.y = element_text(size = 18),
    legend.text  = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.position = "right",
    panel.spacing = unit(1, "lines")
  )

print(p)
ggsave("VlnPlot_facet.pdf", p, width = 8, height = 6)
