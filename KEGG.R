# ---------------------------------------------------
# Load necessary packages
# ---------------------------------------------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(RColorBrewer)
library(circlize)

# ---------------------------------------------------
# 3. Parameter settings
# ---------------------------------------------------
pvalueFilter <- 0.05
adjPvalFilter <- 1
colorSel <- "p.adjust"
if (adjPvalFilter > 1) {
  colorSel <- "pvalue"
}

# ---------------------------------------------------
# 4. Set working directory (adjust the path as needed)
# ---------------------------------------------------
setwd("C:\\Users\\www18\\Desktop\\网毒\\亚硝酸钠\\11.富集分析KEGG和GO\\KEGG")

# ---------------------------------------------------
# 5. Read the input file (assume the first column contains gene symbols)
# ---------------------------------------------------
rt <- read.table("IntersectionGenes.csv", header = TRUE, sep = ",", check.names = FALSE)
colnames(rt)[1] <- "genes"  # Rename the first column to 'genes'

# ---------------------------------------------------
# 6. Extract gene names and convert to Entrez IDs
# ---------------------------------------------------
genes <- unique(as.vector(rt$genes))
entrezIDs <- mget(genes, org.Hs.egSYMBOL2EG, ifnotfound = NA)
entrezIDs <- as.character(entrezIDs)
rt$entrezIDs <- entrezIDs
rt <- rt[rt$entrezIDs != "NA", ]
gene <- rt$entrezIDs  # Filtered Entrez IDs

# ---------------------------------------------------
# 7. Perform KEGG enrichment analysis
# ---------------------------------------------------
kk <- enrichKEGG(gene = gene, organism = "hsa", pvalueCutoff = 1, qvalueCutoff = 1)

# ---------------------------------------------------
# 8. Convert enrichment results to a readable format (replace Entrez IDs with gene symbols)
# ---------------------------------------------------
kkx <- setReadable(kk, 'org.Hs.eg.db', 'ENTREZID')
KEGG <- as.data.frame(kkx)

# Filter significant enrichment results (adjust filtering criteria as needed)
KEGG <- KEGG[(KEGG$pvalue < pvalueFilter & KEGG$p.adjust < adjPvalFilter), ]

# ---------------------------------------------------
# 9. Output the significant enrichment results (with gene symbols)
# ---------------------------------------------------
write.table(KEGG, file = "KEGG.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# Define the number of pathways to display
showNum <- 30
if (nrow(KEGG) < showNum) {
  showNum <- nrow(KEGG)
}

# ---------------------------------------------------
# 10. Create a bar plot (enhanced version with English labels)
# ---------------------------------------------------
topKEGG <- KEGG[order(KEGG$p.adjust), ][1:showNum, ]
topKEGG$Description <- factor(topKEGG$Description, levels = rev(topKEGG$Description))

p_bar <- ggplot(topKEGG, aes(x = Description, y = -log10(p.adjust), fill = -log10(p.adjust))) +
  geom_bar(stat = "identity", width = 0.8) +
  coord_flip() +
  scale_fill_gradientn(colors = brewer.pal(7, "YlOrRd")) +
  theme_minimal(base_size = 14) +
  labs(x = "KEGG Pathway", y = "-log10(Adjusted p-value)", title = "KEGG Pathway Enrichment Analysis") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", color = "darkblue"))
ggsave("barplot_custom.pdf", p_bar, width = 8, height = 7)

# ---------------------------------------------------
# 11. Create a dot plot (enhanced version with English labels)
# ---------------------------------------------------
if(all(grepl("/", topKEGG$GeneRatio))){
  topKEGG$GeneRatio_num <- sapply(topKEGG$GeneRatio, function(x) {
    parts <- unlist(strsplit(x, "/"))
    as.numeric(parts[1]) / as.numeric(parts[2])
  })
} else {
  topKEGG$GeneRatio_num <- as.numeric(topKEGG$GeneRatio)
}

p_dot <- ggplot(topKEGG, aes(x = GeneRatio_num, y = Description, size = Count, color = p.adjust)) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = brewer.pal(7, "Spectral")) +
  theme_classic(base_size = 14) +
  labs(x = "Gene Ratio", y = "KEGG Pathway", title = "KEGG Dotplot") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", color = "darkred"))
ggsave("dotplot_custom.pdf", p_dot, width = 8, height = 7)

# ---------------------------------------------------
# 12. Create a Gene-Pathway Network plot (cnetplot, enhanced version with English labels)
# ---------------------------------------------------
pdf(file = "cnetplot_custom.pdf", width = 9, height = 5.25)
kkx <- setReadable(kk, 'org.Hs.eg.db', 'ENTREZID')
p_cnet <- cnetplot(kkx, circular = TRUE, showCategory = 5, colorEdge = TRUE)
print(p_cnet + 
        ggtitle("Gene-Pathway Network") +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", color = "purple")))
dev.off()

# ---------------------------------------------------
# 13. Create an enhanced Chord Diagram with English labels
# ---------------------------------------------------
# Select the top pathways
topKEGG_chord <- KEGG[1:min(10, nrow(KEGG)), ]
gene_path_df <- data.frame(Pathway = character(), Gene = character(), stringsAsFactors = FALSE)
for (i in 1:nrow(topKEGG_chord)) {
  pathway <- topKEGG_chord$Description[i]
  genes <- unlist(strsplit(topKEGG_chord$geneID[i], "/"))
  temp_df <- data.frame(Pathway = rep(pathway, length(genes)), Gene = genes, stringsAsFactors = FALSE)
  gene_path_df <- rbind(gene_path_df, temp_df)
}

chord_matrix <- as.matrix(table(gene_path_df$Pathway, gene_path_df$Gene))
rownames(chord_matrix) <- as.character(rownames(chord_matrix))
colnames(chord_matrix) <- as.character(colnames(chord_matrix))

allSectors <- union(rownames(chord_matrix), colnames(chord_matrix))
nPathways <- length(rownames(chord_matrix))
nGenes <- length(colnames(chord_matrix))

# 使用更鲜明的颜色方案
pathway_colors <- colorRampPalette(brewer.pal(8, "Set2"))(nPathways)
if (nPathways > 8) {
  pathway_colors <- colorRampPalette(brewer.pal(11, "Spectral"))(nPathways)
}

# 基因使用浅色背景
gene_colors <- rep("#D3D3D3", nGenes)  # 统一的浅灰色背景

grid.col <- c(setNames(pathway_colors, rownames(chord_matrix)),
              setNames(gene_colors, colnames(chord_matrix)))
grid.col <- grid.col[allSectors]

# 创建PDF文件
pdf(file = "chordDiagram_custom_enhanced.pdf", width = 12, height = 10)

# 设置布局：左侧80%用于弦图，右侧20%用于图例
layout(matrix(c(1,2), nrow = 1), widths = c(4, 1))

# 左侧：弦图
par(mar = c(1, 1, 2, 1))
chordDiagram(chord_matrix, 
             grid.col = grid.col,
             transparency = 0.25,
             annotationTrack = c("name", "grid"),
             preAllocateTracks = list(
               track.height = 0.05,
               track.margin = c(0.02, 0)
             ),
             directional = 1,
             direction.type = "arrows",
             link.arr.length = 0.1,
             link.arr.width = 0.1,
             link.arr.type = "triangle",
             link.sort = TRUE,
             link.decreasing = TRUE,
             link.largest.ontop = TRUE)

# 添加标题
title("Gene-Pathway Chord Diagram", cex.main = 1.5, line = 0)

# 右侧：图例
par(mar = c(5, 0, 5, 0))
plot.new()
legend("center", 
       legend = rownames(chord_matrix),
       fill = pathway_colors,
       border = NA,
       title = "KEGG Pathways",
       cex = 0.9,
       bty = "n",
       xpd = TRUE,
       y.intersp = 1.5,
       text.font = 1)

# 关闭设备
dev.off()

# ---------------------------------------------------
# End of analysis
# ---------------------------------------------------