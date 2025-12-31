# 加载必要包
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
library(ggpubr)

# 设置工作目录
setwd("C:\\Users\\www18\\Desktop\\网毒\\亚硝酸钠\\11.富集分析KEGG和GO\\GO")

# 1. 读取基因数据
geneData <- read.csv("IntersectionGenes.csv", header = FALSE, stringsAsFactors = FALSE)
geneSymbols <- unique(geneData[, 1])

# 2. 基因符号转Entrez ID - 使用更可靠的方法
entrezMapping <- bitr(geneSymbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
validGenes <- entrezMapping$ENTREZID

# 3. GO富集分析
goAnalysis <- enrichGO(
  gene = validGenes,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  ont = "all",
  readable = TRUE
)

# 4. 获取结果并保存
goResult <- as.data.frame(goAnalysis)
write.table(goResult, "GO_results.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# 关键修正：确保Count列是数值型
goResult$Count <- as.numeric(goResult$Count)

# 5. 完全修正的条形图函数
create_correct_go_barplot <- function(go_data, title, filename) {
  # 确保有足够的数据
  if (nrow(go_data) == 0) {
    cat("警告：没有数据可用于创建图表 -", title, "\n")
    return()
  }
  
  # 按Count降序排序（最重要的在顶部）
  go_data <- go_data %>% 
    arrange(Count) %>% 
    mutate(Description = factor(Description, levels = unique(Description)))
  
  # 限制显示条目数量（最多20个）
  if (nrow(go_data) > 20) {
    go_data <- go_data[1:20, ]
  }
  
  # 动态计算图形高度（每行0.7英寸）
  plot_height <- max(8, nrow(go_data) * 0.7)
  
  # 创建水平条形图
  p <- ggplot(go_data, aes(x = Description, y = Count)) +
    geom_bar(stat = "identity", fill = "#4e79a7", width = 0.7) +
    geom_text(aes(label = Count), 
              position = position_stack(vjust = 0.5), 
              size = 4, color = "white", fontface = "bold") +
    labs(title = title, x = "", y = "Gene Count") +
    coord_flip() +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold", color = "darkblue"),
      axis.text.y = element_text(size = 12, face = "bold", color = "black"),
      axis.title.x = element_text(size = 14, face = "bold", color = "black"),
      panel.grid.major.y = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
  
  # 保存PDF
  pdf(filename, width = 12, height = plot_height)
  print(p)
  dev.off()
  
  cat("已创建图表:", filename, "\n")
}

# 6. 绘制修正后的GO条形图
create_correct_go_barplot(goResult, "GO Enrichment Analysis", "GO_barplot_fixed.pdf")

# 7. 按类别绘制修正后的条形图
if (nrow(goResult) > 0) {
  if ("BP" %in% goResult$ONTOLOGY) {
    bp_data <- goResult %>% filter(ONTOLOGY == "BP") %>% arrange(desc(Count))
    create_correct_go_barplot(bp_data, "Biological Process (BP)", "GO_BP_barplot_fixed.pdf")
  }
  
  if ("CC" %in% goResult$ONTOLOGY) {
    cc_data <- goResult %>% filter(ONTOLOGY == "CC") %>% arrange(desc(Count))
    create_correct_go_barplot(cc_data, "Cellular Component (CC)", "GO_CC_barplot_fixed.pdf")
  }
  
  if ("MF" %in% goResult$ONTOLOGY) {
    mf_data <- goResult %>% filter(ONTOLOGY == "MF") %>% arrange(desc(Count))
    create_correct_go_barplot(mf_data, "Molecular Function (MF)", "GO_MF_barplot_fixed.pdf")
  }
}

# 8. 添加诊断信息
cat("\n===== 诊断信息 =====\n")
cat("输入基因数量:", length(geneSymbols), "\n")
cat("有效Entrez ID数量:", length(validGenes), "\n")
cat("富集到的GO条目数量:", nrow(goResult), "\n")
cat("Count值范围:", range(goResult$Count), "\n")
cat("前5个GO条目的Count值:", head(goResult$Count, 5), "\n")
cat("图表已生成! 请检查GO_barplot_fixed.pdf文件。\n")