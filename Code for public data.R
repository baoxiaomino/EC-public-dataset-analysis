
# Figure S1A-S1B  

# Data source and preprocessing notes
#
# The public scRNA-seq dataset used in this analysis was obtained from the
# NCBI BioProject/SRA database under accession number PRJNA646233:
# https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA646233
#
# The raw sequencing data are available as SRA/FASTQ files. 
# FASTQ files can be downloaded and converted using the NCBI SRA Toolkit, following the official fasterq-dump instructions:
# https://github.com/ncbi/sra-tools/wiki/HowTo:-fasterq-dump
#
# The FASTQ files were processed into 10x Genomics-compatible feature-barcode matrices using the standard Cell Ranger count workflow:
# https://www.10xgenomics.com/cn/support/software/cell-ranger/latest/analysis/running-pipelines/cr-gex-count
#
# The downstream Seurat analysis in this script starts from the processed 10x-format matrices. 
# These processed files were organized under the folder named "PRJNA646233" before being loaded into R.
#
# Due to file size limitations, the FASTQ files and processed 10x matrices are not included in this GitHub repository. 
# The processed 10x-format matrices used for this analysis are available from the corresponding author upon reasonable request.

# Note: The processed 10x-format matrices derived from PRJNA646233 were stored locally under D:\\PRJNA646233 for this analysis.

# 第一部分：质控、整合、聚类和细胞注释

library(Seurat)
library(future)
library(ggplot2)
library(ggpubr)
library(harmony)

setwd("D:\\PRJNA646233")
plan("multisession", workers=6)
nbrOfWorkers()
options(future.globals.maxSize = 50 * 1024^3)

# 创建定义样本信息
samples <- c("RCA_2d", "RCA_2w", "LCA_2d", "LCA_2w")
flow_condition <- c("s-flow", "s-flow", "d-flow", "d-flow")
time_point <- c("2d", "2w", "2d", "2w")
# 空列表存储对象
seurat_list <- list()

# 加载RCA_2d样本
data_RCA_2d <- Read10X(data.dir = "D:\\PRJNA646233\\conR2D")
seurat_RCA_2d <- CreateSeuratObject(counts = data_RCA_2d, project = "RCA_2d")
seurat_RCA_2d$flow_condition <- "s-flow"
seurat_RCA_2d$time_point <- "2d"
seurat_list[["RCA_2d"]] <- seurat_RCA_2d
# 加载RCA_2w样本
data_RCA_2w <- Read10X(data.dir = "D:\\PRJNA646233\\conR2W")
seurat_RCA_2w <- CreateSeuratObject(counts = data_RCA_2w, project = "RCA_2w")
seurat_RCA_2w$flow_condition <- "s-flow"
seurat_RCA_2w$time_point <- "2w"
seurat_list[["RCA_2w"]] <- seurat_RCA_2w
# 加载LCA_2d样本
data_LCA_2d <- Read10X(data.dir = "D:\\PRJNA646233\\dfL2D")
seurat_LCA_2d <- CreateSeuratObject(counts = data_LCA_2d, project = "LCA_2d")
seurat_LCA_2d$flow_condition <- "d-flow"
seurat_LCA_2d$time_point <- "2d"
seurat_list[["LCA_2d"]] <- seurat_LCA_2d
# 加载LCA_2w样本
data_LCA_2w <- Read10X(data.dir = "D:\\PRJNA646233\\dfL2W")
seurat_LCA_2w <- CreateSeuratObject(counts = data_LCA_2w, project = "LCA_2w")
seurat_LCA_2w$flow_condition <- "d-flow"
seurat_LCA_2w$time_point <- "2w"
seurat_list[["LCA_2w"]] <- seurat_LCA_2w
# 检查结果
cat("已创建Seurat对象:\n")
print(names(seurat_list))

# 1. RCA_2d
rca_2d <- seurat_list$RCA_2d
rca_2d[["percent.mt"]] <- PercentageFeatureSet(rca_2d, pattern = "^mt-")  # 计算线粒体比例
rca_2d <- subset(rca_2d, 
                 subset = nFeature_RNA > 200 & 
                   nFeature_RNA < 7600 & 
                   percent.mt < 10)
cat("RCA_2d过滤后细胞数:", ncol(rca_2d))
seurat_list$RCA_2d <- rca_2d  # 更新列表
# 2. RCA_2w
rca_2w <- seurat_list$RCA_2w
rca_2w[["percent.mt"]] <- PercentageFeatureSet(rca_2w, pattern = "^mt-")
rca_2w <- subset(rca_2w, 
                 subset = nFeature_RNA > 200 & 
                   nFeature_RNA < 7600 & 
                   percent.mt < 10)
cat("RCA_2w过滤后细胞数:", ncol(rca_2w))
seurat_list$RCA_2w <- rca_2w
# 3. LCA_2d
lca_2d <- seurat_list$LCA_2d
lca_2d[["percent.mt"]] <- PercentageFeatureSet(lca_2d, pattern = "^mt-")
lca_2d <- subset(lca_2d, 
                 subset = nFeature_RNA > 200 & 
                   nFeature_RNA < 7600 & 
                   percent.mt < 10)
cat("LCA_2d过滤后细胞数:", ncol(lca_2d))
seurat_list$LCA_2d <- lca_2d
# 4. LCA_2w
lca_2w <- seurat_list$LCA_2w
lca_2w[["percent.mt"]] <- PercentageFeatureSet(lca_2w, pattern = "^mt-")
lca_2w <- subset(lca_2w, 
                 subset = nFeature_RNA > 200 & 
                   nFeature_RNA < 7600 & 
                   percent.mt < 10)
cat("LCA_2w过滤后细胞数:", ncol(lca_2w))
seurat_list$LCA_2w <- lca_2w

# 1. 合并所有样本
combined <- merge(seurat_list$RCA_2d, 
                  y = c(seurat_list$RCA_2w, 
                        seurat_list$LCA_2d, 
                        seurat_list$LCA_2w),
                  add.cell.ids = c("RCA_2d", "RCA_2w", "LCA_2d", "LCA_2w"))

# 2. 标准化和寻找高变基因
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)
# 3. 缩放数据
combined <- ScaleData(combined, vars.to.regress = c("nCount_RNA", "percent.mt"))
# 4. PCA降维
combined <- RunPCA(combined, npcs = 50, verbose = FALSE)
# 5. 使用Harmony去除批次效应（基于样本来源）
combined <- RunHarmony(combined, 
                       group.by.vars = "orig.ident",  # 按样本来源校正
                       plot_convergence = TRUE)
# 6. 检查批次效应去除效果
p1 <- DimPlot(combined, reduction = "pca", group.by = "orig.ident")
p2 <- DimPlot(combined, reduction = "harmony", group.by = "orig.ident")
p1 + p2  # 左图：原始PCA（样本分离）；右图：校正后（样本混合）

combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:30)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:30)

# 1. 定义标记基因
ec_markers <- c("Pecam1", "Icam2", "Cdh5", "Vwf")
smc_markers <- c("Cnn1", "Myh11", "Speg")
fibro_markers <- c("Medag", "Dpep1", "Lum")
macro_markers <- c("C1qa", "C1qb", "C1qc")
dc_markers <- c("Ccr7", "Mmp25")
tcell_markers <- c("Nkg7", "Cd2", "Cd28")

# 2. 绘制标记基因热图（按聚类）
DotPlot(combined, features = c(ec_markers, smc_markers, fibro_markers, 
                               macro_markers, dc_markers, tcell_markers),
        cols = c("lightgrey", "red"), group.by = "seurat_clusters",
        dot.scale = 6) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

saveRDS(combined, "combined.rds")
combined = readRDS("combined.rds")
DimPlot(combined)

# 2. 使用 RenameIdents 进行注释
combined <- RenameIdents(
  object = combined,
  `0` = "ECs",
  `1` = "ECs",
  `2` = "ECs",
  `3` = "Macro",
  `4` = "SMCs",
  `5` = "Fibro",
  `6` = "ECs",
  `7` = "ECs",
  `8` = "ECs",
  `9` = "ECs",
  `10` = "DC",
  `11` = "T",
  `12` = "Macro",
  `13` = "Macro",
  `14` = "Macro",
  `15` = "Macro",
  `16` = "SMCs",
  `17` = "DC"
)
# 3. 将注释结果添加到元数据
combined$celltype <- Idents(combined)
# 4. 检查注释结果
cat("细胞类型分布:\n")
print(table(combined$celltype))
# 5. 可视化验证
# Figure S1A, B
DimPlot(combined, group.by = "celltype", label = TRUE, repel = TRUE) + 
  ggtitle("细胞类型注释") +
  theme(legend.position = "right")

DotPlot(combined, features = c(tcell_markers, dc_markers, fibro_markers, smc_markers, macro_markers, ec_markers),
        cols = c("lightgrey", "red"), group.by = "celltype",
        dot.scale = 6) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#Figure 1B

# 第二部分：内皮细胞 cAMP signaling pathway ssGSEA 分析 ####
# 本部分直接使用第一部分已经完成质控、整合、聚类和细胞注释的 Seurat 对象 combined。

library(KEGGREST)
library(GSVA)
library(ggplot2)
library(dplyr)

# 检查第一部分对象和注释是否存在
if (!exists("combined")) {
  stop("Object 'combined' not found. Please run Part 1 first.")
}

if (!"celltype" %in% colnames(combined@meta.data)) {
  stop("Column 'celltype' not found in combined@meta.data. Please finish cell type annotation in Part 1 first.")
}

if (!"flow_condition" %in% colnames(combined@meta.data)) {
  stop("Column 'flow_condition' not found in combined@meta.data. Please check sample metadata in Part 1.")
}

# 1. 提取内皮细胞
Idents(combined) <- combined$celltype
EC <- subset(combined, idents = "ECs")

# 如果使用 Seurat v5，需要合并 layers；Seurat v4 如果报错，可以注释掉这一句
EC <- JoinLayers(EC)

# 2. 设置分组信息
# 这里直接沿用第一部分已有的 flow_condition 和 time_point 信息
EC$group <- EC$flow_condition
EC$group <- factor(EC$group, levels = c("s-flow", "d-flow"))

EC$time_point <- factor(EC$time_point, levels = c("2d", "2w"))

# 第一部分中的 orig.ident 应该是 RCA_2d / RCA_2w / LCA_2d / LCA_2w
EC$orig.ident <- factor(
  EC$orig.ident,
  levels = c("RCA_2d", "RCA_2w", "LCA_2d", "LCA_2w")
)

# 检查分组
cat("EC sample distribution:\n")
print(table(EC$orig.ident))

cat("EC flow condition distribution:\n")
print(table(EC$group))

cat("EC time point distribution:\n")
print(table(EC$time_point))

# 3. 提取标准化表达矩阵
expr_matrix <- as.matrix(GetAssayData(object = EC, assay = "RNA", slot = "data"))

# 过滤全零基因
expr_matrix <- expr_matrix[rowSums(expr_matrix) > 0, ]

# 4. 获取 KEGG 小鼠 cAMP signaling pathway 基因集
# mmu04024 = mouse cAMP signaling pathway
mmu04024_info <- keggGet("mmu04024")

gene_data <- mmu04024_info[[1]]$GENE

# KEGG 返回的信息中，偶数位通常包含 gene symbol 和描述
gene_symbols <- gene_data[seq(2, length(gene_data), by = 2)]

# 去掉分号后面的描述，只保留 gene symbol
cAMP_genes <- unique(gsub(";.*", "", gene_symbols))

# 只保留在表达矩阵中存在的基因
cAMP_genes <- intersect(cAMP_genes, rownames(expr_matrix))

cat("Number of detected cAMP pathway genes in EC expression matrix:\n")
print(length(cAMP_genes))
print(cAMP_genes)

# 5. 构建 gene set list
geneSetList <- list(
  cAMP_signaling_pathway_mmu04024 = cAMP_genes
)

# 6. ssGSEA 分析
param <- ssgseaParam(
  expr = expr_matrix,
  geneSets = geneSetList
)

ssgsea_scores <- gsva(param)

# 查看 ssGSEA 结果
dim(ssgsea_scores)
class(ssgsea_scores)

# 7. 提取 cAMP pathway score，并归一化到 0-1
cAMP_score <- as.numeric(ssgsea_scores["cAMP_signaling_pathway_mmu04024", ])
names(cAMP_score) <- colnames(ssgsea_scores)

cAMP_score_norm <- (cAMP_score - min(cAMP_score)) /
  (max(cAMP_score) - min(cAMP_score))

# 添加到 EC metadata
EC$cAMP_signaling_pathway_mmu04024 <- cAMP_score_norm[colnames(EC)]

# 检查是否添加成功
head(EC@meta.data$cAMP_signaling_pathway_mmu04024)

# 8. 四个样本分别展示 cAMP signaling score
VlnPlot(
  EC,
  features = "cAMP_signaling_pathway_mmu04024",
  group.by = "orig.ident",
  pt.size = 0.1
) +
  theme_classic() +
  xlab("Sample") +
  ylab("cAMP signaling score") +
  ggtitle("cAMP signaling pathway activity in endothelial cells")

# 9. 四个样本箱线图 + 散点图
plot_data <- EC@meta.data
plot_data$cAMP_score <- plot_data$cAMP_signaling_pathway_mmu04024

p_sample <- ggplot(plot_data, aes(x = orig.ident, y = cAMP_score, fill = orig.ident)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(
    color = "black",
    shape = 16,
    position = position_jitter(width = 0.22),
    size = 0.2,
    alpha = 0.5
  ) +
  scale_fill_manual(values = c("#E41A1C", "#4DAF4A", "#377EB8", "#984EA3")) +
  theme_classic() +
  xlab("Sample") +
  ylab("cAMP signaling score") +
  ggtitle("cAMP signaling pathway activity in endothelial cells")

p_sample

# 10. 四个样本整体比较：Kruskal-Wallis 检验
kruskal_result <- kruskal.test(cAMP_score ~ orig.ident, data = plot_data)

cat("Kruskal-Wallis检验结果:\n")
cat(
  paste0(
    "χ² = ", round(kruskal_result$statistic, 3),
    ", df = ", kruskal_result$parameter,
    ", p = ", format.pval(kruskal_result$p.value, digits = 3),
    "\n"
  )
)

# 11. 四个样本两两比较：Wilcoxon 检验 + BH校正
groups_sample <- levels(plot_data$orig.ident)
pairs_sample <- combn(groups_sample, 2, simplify = FALSE)

pairwise_results <- lapply(pairs_sample, function(pair) {
  group1 <- pair[1]
  group2 <- pair[2]
  
  data1 <- plot_data$cAMP_score[plot_data$orig.ident == group1]
  data2 <- plot_data$cAMP_score[plot_data$orig.ident == group2]
  
  test_result <- wilcox.test(data1, data2)
  
  data.frame(
    Group1 = group1,
    Group2 = group2,
    p_value = test_result$p.value,
    statistic = test_result$statistic
  )
})

pairwise_df <- do.call(rbind, pairwise_results)
pairwise_df$p_adj <- p.adjust(pairwise_df$p_value, method = "BH")

cat("\n四个样本两两比较结果（Wilcoxon检验，BH校正）:\n")
print(pairwise_df)

# 12. s-flow vs d-flow 比较
wilcox_flow <- wilcox.test(cAMP_score ~ group, data = plot_data)

cat("\ns-flow vs d-flow Wilcoxon检验结果:\n")
cat(
  paste0(
    "W = ", round(wilcox_flow$statistic, 3),
    ", p = ", format.pval(wilcox_flow$p.value, digits = 3),
    "\n"
  )
)

# 13. s-flow / d-flow 箱线图 + 散点图
p_flow <- ggplot(plot_data, aes(x = group, y = cAMP_score, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(
    color = "black",
    shape = 16,
    position = position_jitter(width = 0.22),
    size = 0.2,
    alpha = 0.5
  ) +
  scale_fill_manual(values = c("#96C3D8", "#EA8C91")) +
  theme_classic() +
  xlab("Flow condition") +
  ylab("cAMP signaling score") +
  ggtitle("cAMP signaling pathway activity in endothelial cells")

p_flow

# 14. 如果需要比较 2d 和 2w
wilcox_time <- wilcox.test(cAMP_score ~ time_point, data = plot_data)

cat("\n2d vs 2w Wilcoxon检验结果:\n")
cat(
  paste0(
    "W = ", round(wilcox_time$statistic, 3),
    ", p = ", format.pval(wilcox_time$p.value, digits = 3),
    "\n"
  )
)

# 15. 保存结果
write.csv(
  pairwise_df,
  file = "EC_cAMP_ssGSEA_pairwise_Wilcoxon_results.csv",
  row.names = FALSE
)

write.csv(
  plot_data,
  file = "EC_cAMP_ssGSEA_metadata.csv",
  row.names = TRUE
)

saveRDS(EC, file = "EC_cAMP_ssGSEA.rds")


# Public RNA-seq datasets and DEG screening for Figure 1C and Figure 1D ####
#
# Public RNA-seq datasets were downloaded from the NCBI Gene Expression Omnibus (GEO):
# https://www.ncbi.nlm.nih.gov/geo/
#
# The datasets used in this analysis included:
# 1. HAECs, GSE160611
# 2. HCAECs, GSE83476
# 3. HUVECs, GSE147036
# 4. HUVECs, GSE92506
#
# Differentially expressed genes (DEGs) were screened using the online GEO2R tool:
# https://www.ncbi.nlm.nih.gov/geo/geo2r/
#
# Figure 1C: five-way intersection analysis
#
# To identify key mechanosensitive genes related to the cAMP signaling pathway,
# a five-way intersection analysis was performed using the following gene sets:
#
# 1. GSE160611:
#    Downregulated DEGs in HAECs under disturbed flow (DF, 0.5 ± 4 dyn/cm²)
#    compared with unidirectional flow (UF, 12 ± 4 dyn/cm²) for 24 h.
#    Filtering criteria: adjusted P value < 0.05 and log2FC <= -1.
#
# 2. GSE83476:
#    Downregulated DEGs in HCAECs under disturbed flow (DF, 0 ± 5 dyn/cm²)
#    compared with unidirectional flow (UF, 15 dyn/cm²) for 24 h.
#    Filtering criteria: adjusted P value < 0.05 and log2FC <= -1.
#
# 3. GSE147036:
#    Upregulated DEGs in HUVECs under unidirectional flow (UF, 15 dyn/cm²)
#    compared with static control for 72 h.
#    Filtering criteria: adjusted P value < 0.05 and log2FC >= 1.
#
# 4. PRJNA646233:
#    Downregulated genes in endothelial cell clusters from the in vivo mouse
#    partial carotid ligation model, comparing disturbed-flow LCA with
#    physiological-flow RCA at 2 weeks.
#
# 5. KEGG cAMP signaling pathway gene set:
#    Genes annotated in the cAMP signaling pathway were obtained from KEGG.
#    Pathway ID: cAMP signaling pathway, KEGG mmu04024 / hsa04024.
#    https://www.kegg.jp/pathway/mmu04024
#    https://www.kegg.jp/pathway/hsa04024
#
# The Venn intersection was generated using an online Venn diagram tool:
# https://www.bic.ac.cn/EVenn/ 或 http://sangerbox.com/home.html
#
# The input gene lists used for the Venn analysis were organized in the Excel file
# named "Venn".
#
# ADCY4 was identified as the common intersecting gene among these datasets,
# suggesting that ADCY4 is a shear-stress-responsive cAMP pathway-related gene.
#
#
# Figure 1D: ADCY4 expression visualization in public RNA-seq datasets
#
# After ADCY4 was identified from the five-way intersection analysis, its expression
# pattern under DF and UF conditions was visualized using violin plots based on
# public RNA-seq datasets.
#
# The datasets used for ADCY4 expression visualization were:
#
# 1. GSE160611:
#    HAECs exposed to DF or UF for 24 h, n = 3 per group.
#
# 2. GSE83476:
#    HCAECs exposed to DF or UF for 24 h, n = 4 per group.
#
# 3. GSE92506:
#    HUVECs exposed to DF or UF for 24 h, n = 2 per group.
#
# ADCY4 expression values were extracted from GEO expression matrices or GEO2R
# output tables and visualized using GraphPad Prism.


#  Figure 1E
library(Seurat)
library(ggplot2)
library(dplyr)

setwd("D:\\PRJNA646233")

# 读取对象
combined <- readRDS("combined.rds")

# 只提取 ECs
ec_obj <- subset(combined, subset = celltype == "ECs")

# 检查 Adcy4 是否存在
cat("Adcy4是否存在:", "Adcy4" %in% rownames(ec_obj), "\n")
print(grep("Adcy4", rownames(ec_obj), value = TRUE, ignore.case = TRUE))

# 创建分组信息
# RCA = s-flow = UF
# LCA = d-flow = DF
ec_obj$Flow <- ifelse(
  ec_obj$flow_condition == "s-flow",
  "UF",
  "DF"
)

ec_obj$Sample_group <- paste0(
  ifelse(ec_obj$flow_condition == "s-flow", "RCA", "LCA"),
  ifelse(ec_obj$time_point == "2d", "2D", "2W")
)

ec_obj$Flow <- factor(
  ec_obj$Flow,
  levels = c("UF", "DF")
)

ec_obj$Sample_group <- factor(
  ec_obj$Sample_group,
  levels = c("RCA2D", "RCA2W", "LCA2D", "LCA2W")
)

# 提取表达数据
plot_data <- FetchData(
  ec_obj,
  vars = c("Adcy4", "Flow", "Sample_group")
)

plot_data$Flow <- factor(
  plot_data$Flow,
  levels = c("UF", "DF")
)

plot_data$Sample_group <- factor(
  plot_data$Sample_group,
  levels = c("RCA2D", "RCA2W", "LCA2D", "LCA2W")
)

# 检查每组细胞数
cat("\n各组细胞数:\n")
print(table(plot_data$Flow, plot_data$Sample_group))

# =========================
# One-way ANOVA
# =========================

anova_result <- aov(
  Adcy4 ~ Sample_group,
  data = plot_data
)

cat("\n=== One-way ANOVA result ===\n")
print(summary(anova_result))

# =========================
# Tukey post-hoc test
# =========================

tukey_result <- TukeyHSD(anova_result)

cat("\n=== Tukey post-hoc test ===\n")
print(tukey_result)

# 保存统计结果
capture.output(
  summary(anova_result),
  file = "Figure1E_Adcy4_oneway_ANOVA.txt"
)

capture.output(
  tukey_result,
  file = "Figure1E_Adcy4_Tukey_posthoc.txt"
)

# =========================
# 整理 Tukey P 值，用于图右上角展示
# =========================

tukey_df <- as.data.frame(tukey_result$Sample_group)

tukey_df$comparison <- rownames(tukey_df)

# 把 R 输出里的 "-" 改成论文图中更规范的 " vs "
tukey_df$comparison <- gsub(
  "-",
  " vs ",
  tukey_df$comparison
)

# 格式化 P 值
tukey_df$p_label <- ifelse(
  tukey_df$`p adj` < 0.0001,
  "P < 0.0001",
  paste0("P = ", signif(tukey_df$`p adj`, 3))
)

# 右上角展示文本
stat_text <- paste(
  paste0(tukey_df$comparison, ": ", tukey_df$p_label),
  collapse = "\n"
)

cat("\n=== 图中展示的 Tukey 两两比较 ===\n")
cat(stat_text, "\n")

# =========================
# 绘图
# =========================

y_max <- max(plot_data$Adcy4, na.rm = TRUE)

p <- ggplot(
  plot_data,
  aes(
    x = Flow,
    y = Adcy4,
    fill = Sample_group
  )
) +
  geom_violin(
    position = position_dodge(width = 1),
    scale = "width",
    trim = TRUE,
    alpha = 0.8,
    color = "black",
    linewidth = 0.3
  ) +
  stat_summary(
    aes(group = Sample_group),
    fun = median,
    geom = "crossbar",
    width = 0.35,
    position = position_dodge(width = 1),
    color = "red",
    linewidth = 0.35
  ) +
  scale_fill_manual(
    values = c(
      "RCA2D" = "#F8766D",
      "RCA2W" = "#7CAE00",
      "LCA2D" = "#00BFC4",
      "LCA2W" = "#C77CFF"
    )
  ) +
  annotate(
    "text",
    x = 2.15,
    y = y_max * 1.08,
    label = stat_text,
    hjust = 0,
    vjust = 1,
    size = 2.6
  ) +
  labs(
    title = "PRJNA646233",
    x = "",
    y = "Adcy4 Expression Level in EC"
  ) +
  coord_cartesian(
    ylim = c(0, y_max * 1.15),
    clip = "off"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.text.y = element_text(size = 9, color = "black"),
    legend.title = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 9),
    plot.margin = margin(5.5, 20, 5.5, 5.5)
  )

print(p)

# 保存图片
ggsave(
  "Figure1E_PRJNA646233_EC_Adcy4_UF_DF_Tukey_values.png",
  p,
  width = 5.8,
  height = 4.4,
  dpi = 300
)

ggsave(
  "Figure1E_PRJNA646233_EC_Adcy4_UF_DF_Tukey_values.pdf",
  p,
  width = 5.8,
  height = 4.4,
  device = "pdf"
)



# Figure 2A
# 相关性分析

library(ggplot2)
# 设置工作目录
# 下载from GEO
setwd("D:\\GSE160611")

# 读取数据
exp_data <- read.delim("GSE160611.txt",
                       header = TRUE,
                       check.names = FALSE)

# 查看重复基因
cat("重复基因示例（前5个）:\n")
dup_genes <- names(which(table(exp_data$GeneName) > 1))
print(head(dup_genes, 5))

# 处理重复基因
library(dplyr)

exp_clean <- exp_data %>%
  group_by(GeneName) %>%
  summarise(across(everything(), mean)) %>%
  as.data.frame()

# 设置行为基因名
rownames(exp_clean) <- exp_clean$GeneName
exp_clean <- exp_clean[, -1]

# -----------------------------
# 原始GEO样本名称
# os_24hr = DF
# ps_24hr = UF
# -----------------------------

target_columns <- grep(
  "os_24hr|ps_24hr",
  colnames(exp_clean),
  value = TRUE
)

target_exp <- exp_clean[, target_columns]

# 转换为论文统一命名
group_info <- ifelse(
  grepl("os_24hr", target_columns),
  "DF",
  "UF"
)

cat("\n=== 目标样本信息 ===\n")
cat("样本数量:", length(target_columns), "\n")

print(table(group_info))

print(head(target_exp[, 1:min(3, ncol(target_exp))], 3))

# 提取基因表达

klf2_values <- as.numeric(target_exp["KLF2", ])
adcy4_values <- as.numeric(target_exp["ADCY4", ])

cat("\nKLF2表达值:\n")
print(klf2_values)

cat("\nADCY4表达值:\n")
print(adcy4_values)

cat("\n样本分组:\n")
print(group_info)

# 检查基因名

cat("\n检查基因名变体:\n")

print(
  grep(
    "KLF2",
    rownames(target_exp),
    value = TRUE,
    ignore.case = TRUE
  )
)

print(
  grep(
    "ADCY4",
    rownames(target_exp),
    value = TRUE,
    ignore.case = TRUE
  )
)

# Pearson相关分析

cor_result <- cor.test(
  klf2_values,
  adcy4_values,
  method = "pearson"
)

r_value <- unname(cor_result$estimate)
p_value <- cor_result$p.value

cat(
  sprintf(
    "\nPearson correlation: r = %.3f, p = %.3e\n",
    r_value,
    p_value
  )
)

# 绘图

plot_data <- data.frame(
  KLF2 = klf2_values,
  ADCY4 = adcy4_values,
  Group = group_info
)

p <- ggplot(
  plot_data,
  aes(
    x = KLF2,
    y = ADCY4,
    color = Group
  )
) +
  geom_point(
    size = 4,
    alpha = 0.8
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linetype = "dashed"
  ) +
  scale_color_manual(
    values = c(
      "DF" = "red",
      "UF" = "blue"
    )
  ) +
  labs(
    title = "HAECs (GSE160611)",
    subtitle = sprintf(
      "Pearson r = %.3f, p = %.1e",
      r_value,
      p_value
    ),
    x = "KLF2 Expression",
    y = "ADCY4 Expression"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )

print(p)

# 保存图片

ggsave(
  "GSE160611_KLF2_ADCY4_correlation.png",
  p,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  "GSE160611_KLF2_ADCY4_correlation.pdf",
  p,
  width = 10,
  height = 6,
  device = "pdf"
)


# Figure 2B
# 相关性分析

# 设置工作目录
setwd("D:\\GSE83476")

# 读取表达矩阵
exp_data <- read.delim("GSE83476.txt", header = TRUE, row.names = 1)

# 查看前几列
head(exp_data[, 1:3], 5)

# 只保留 UF 和 DF 组样本
target_exp <- exp_data[, 5:12]

# 提取 KLF2 和 ADCY4 表达值
klf2 <- as.numeric(target_exp["KLF2", ])
adcy4 <- as.numeric(target_exp["ADCY4", ])

# 创建分组信息
group <- rep(c("UF", "DF"), each = 4)

# 检查结果
cat("KLF2表达值:", klf2, "\n")
cat("ADCY4表达值:", adcy4, "\n")
cat("分组:", group, "\n")

# 计算 Pearson 相关系数
cor_result <- cor.test(klf2, adcy4, method = "pearson")
print(cor_result)

# 提取结果
r_value <- cor_result$estimate
p_value <- cor_result$p.value

# 输出简化报告
cat(sprintf("\n=== UF + DF整体相关性结果 ===\n"))
cat(sprintf("相关系数 r = %.3f\n", r_value))
cat(sprintf("显著性 p = %.4f\n", p_value))

# 绘图
library(ggplot2)

plot_data <- data.frame(
  KLF2 = klf2,
  ADCY4 = adcy4,
  Group = group
)

ggplot(plot_data, aes(x = KLF2, y = ADCY4, color = Group)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = c("UF" = "blue", "DF" = "red")) +
  labs(
    title = "HCAECs GSE83476",
    subtitle = sprintf("Pearson r = %.3f, p = %.2e", r_value, p_value),
    x = "KLF2 Expression",
    y = "ADCY4 Expression"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14)
  )

ggsave("GSE83476_KLF2_ADCY4_UF_DF_correlation.png", width = 8, height = 6, dpi = 300)
ggsave("GSE83476_KLF2_ADCY4_UF_DF_correlation.pdf",
       width = 10, height = 6,
       device = "pdf",
       dpi = 300)





# Figure 2C
# 相关性分析

# 设置工作目录
setwd("D:\\GSE92506")

# 读取数据
exp_gse92506 <- read.delim("GSE92506.txt", header = TRUE, check.names = FALSE)

# 第一列设为基因名
gene_names <- exp_gse92506[, 1]
rownames(exp_gse92506) <- gene_names
exp_gse92506 <- exp_gse92506[, -1]

# 样本分组映射
sample_map <- data.frame(
  GSM = c("GSM2430829", "GSM2430830", "GSM2430831", "GSM2430832", "GSM2430833", "GSM2430834", 
          "GSM2430835", "GSM2430836", "GSM2430837", "GSM2430838", "GSM2430839", "GSM2430840",
          "GSM2430841", "GSM2430842", "GSM2430843", "GSM2430844", "GSM2430845", "GSM2430846",
          "GSM2430847", "GSM2430848", "GSM2430849", "GSM2430850", "GSM2430851", "GSM2430852"),
  Label = c("ST1h_1", "ST4h_1", "ST12h_1", "ST24h_1", "PS1h_1", "PS4h_1", 
            "PS12h_1", "PS24h_1", "OS1h_1", "OS4h_1", "OS12h_1", "OS24h_1",
            "ST1h_2", "ST4h_2", "ST12h_2", "ST24h_2", "PS1h_2", "PS4h_2",
            "PS12h_2", "PS24h_2", "OS1h_2", "OS4h_2", "OS12h_2", "OS24h_2")
)

# 只筛选 OS24h 和 PS24h
target_gsm <- sample_map$GSM[grepl("OS24h|PS24h", sample_map$Label)]
target_labels <- sample_map$Label[match(target_gsm, sample_map$GSM)]

# 提取目标样本表达矩阵
target_exp <- exp_gse92506[, target_gsm]

# OS24h = DF
# PS24h = UF
group_info <- ifelse(
  grepl("OS24h", target_labels),
  "DF",
  "UF"
)

# 检查目标样本
cat("\n=== 目标样本信息 ===\n")
cat("样本数量:", length(target_gsm), "\n")
print(table(group_info))
print(target_labels)

# 检查基因是否存在
cat("KLF2是否存在:", "KLF2" %in% rownames(target_exp), "\n")
cat("ADCY4是否存在:", "ADCY4" %in% rownames(target_exp), "\n")

# 提取表达值
klf2_values <- as.numeric(target_exp["KLF2", ])
adcy4_values <- as.numeric(target_exp["ADCY4", ])

cat("\nKLF2表达值:\n")
print(klf2_values)

cat("\nADCY4表达值:\n")
print(adcy4_values)

cat("\n样本分组:\n")
print(group_info)

# 计算整体 Pearson 相关性
cor_result <- cor.test(
  klf2_values,
  adcy4_values,
  method = "pearson"
)

r_val <- unname(cor_result$estimate)
p_val <- cor_result$p.value

cat(
  sprintf(
    "\nPearson correlation: r = %.3f, p = %.3e\n",
    r_val,
    p_val
  )
)

# 绘图数据
plot_data <- data.frame(
  KLF2 = klf2_values,
  ADCY4 = adcy4_values,
  Group = group_info
)

# 作图
library(ggplot2)

p <- ggplot(
  plot_data,
  aes(
    x = KLF2,
    y = ADCY4,
    color = Group
  )
) +
  geom_point(
    size = 4,
    alpha = 0.8
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linetype = "dashed"
  ) +
  scale_color_manual(
    values = c(
      "DF" = "red",
      "UF" = "blue"
    )
  ) +
  labs(
    title = "HUVECs (GSE92506)",
    subtitle = sprintf(
      "Pearson r = %.3f, p = %.1e",
      r_val,
      p_val
    ),
    x = "KLF2 Expression",
    y = "ADCY4 Expression"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )

print(p)

# 保存图片
ggsave(
  "GSE92506_KLF2_ADCY4_DF_UF.png",
  p,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  "GSE92506_KLF2_ADCY4_DF_UF.pdf",
  p,
  width = 10,
  height = 6,
  device = "pdf"
)









