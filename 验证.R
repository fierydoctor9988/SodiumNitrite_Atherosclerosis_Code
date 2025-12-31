# =========================
# Local external validation (GSE100927) - FULL SCRIPT
# Genes: IL1B, PTK2, IL6, NOS3
# Input:
#   - Expression matrix: GSE100927.txt (1st col = symbol, others = samples)
#   - Phenotype file:    pheno_GSE100927.csv (contains sample IDs + group labels)
# Output (PDF):
#   - GSE100927_4genes_boxplot.pdf
#   - GSE100927_ROC_IL1B.pdf / PTK2 / IL6 / NOS3
#   - GSE100927_ROC_Combined_zsum.pdf
# Output (CSV):
#   - GSE100927_4genes_AUC.csv
# =========================

# ---------- 0) packages ----------
pkgs <- c("data.table","dplyr","tidyr","stringr","ggplot2","pROC","tibble")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if(length(to_install)>0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# ---------- 1) workdir + filenames ----------
setwd("C:/Users/www18/Desktop/网毒/亚硝酸钠/39.验证")

expr_file  <- "GSE100927.txt"            # <-- 改成你的表达矩阵文件名
pheno_file <- "pheno_GSE100927.csv"      # <-- 改成你的分组文件名

# ---------- 2) read expression matrix ----------
expr <- fread(expr_file, data.table = FALSE, check.names = FALSE)
stopifnot("symbol" %in% colnames(expr))

# clean symbol
expr$symbol <- expr$symbol %>%
  as.character() %>%
  str_split_fixed(" /// ", 2) %>% .[,1] %>%
  str_trim() %>%
  str_replace_all("IL-1β", "IL1B") %>%
  str_replace_all("IL-1B", "IL1B") %>%
  str_replace_all("IL1β", "IL1B")

# make numeric sample columns
sample_cols <- setdiff(colnames(expr), "symbol")
expr[sample_cols] <- lapply(expr[sample_cols], function(x) as.numeric(as.character(x)))

# aggregate duplicated symbols by mean
expr_agg <- expr %>%
  group_by(symbol) %>%
  summarise(across(all_of(sample_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

# ---------- 3) read phenotype (AUTO-detect columns) ----------
pheno_raw <- fread(pheno_file, data.table = FALSE, check.names = FALSE)

# ---- auto-detect sample column ----
sample_candidates <- c("sample","Sample","gsm","GSM","geo_accession","Geo_accession",
                       "accession","Accession","ID","id")
sample_col <- intersect(sample_candidates, colnames(pheno_raw))

if(length(sample_col) == 0){
  # fallback: find column that looks like GSM IDs
  gsm_like <- sapply(pheno_raw, function(x){
    x <- as.character(x)
    mean(grepl("^GSM\\d+", x, ignore.case = TRUE), na.rm = TRUE)
  })
  sample_col <- names(sort(gsm_like, decreasing = TRUE))[1]
} else {
  sample_col <- sample_col[1]
}

# ---- auto-detect group column ----
group_candidates <- c("group","Group","GROUP","status","Status","phenotype","Phenotype",
                      "condition","Condition","type","Type","class","Class","disease","Disease",
                      "label","Label")
group_col <- intersect(group_candidates, colnames(pheno_raw))

if(length(group_col) == 0){
  # fallback: choose a non-sample column with small number of unique categories
  non_sample_cols <- setdiff(colnames(pheno_raw), sample_col)
  if(length(non_sample_cols) == 0){
    stop("Cannot detect group column: phenotype file has only one column.")
  }
  uniq_n <- sapply(pheno_raw[non_sample_cols], function(x) length(unique(as.character(x))))
  group_col <- non_sample_cols[which.min(uniq_n)]
} else {
  group_col <- group_col[1]
}

cat("Detected sample column:", sample_col, "\n")
cat("Detected group column :", group_col, "\n")

pheno <- pheno_raw %>%
  transmute(
    sample = as.character(.data[[sample_col]]),
    group  = as.character(.data[[group_col]])
  )

# standardize group labels (你如有自己的命名，可在这里修改规则)
pheno$group <- ifelse(grepl("control|normal|healthy", pheno$group, ignore.case = TRUE), "Control", pheno$group)
pheno$group <- ifelse(grepl("as|atheros|plaque", pheno$group, ignore.case = TRUE), "AS", pheno$group)

pheno$group <- factor(pheno$group, levels = c("Control","AS"))
cat("Group counts (with NA):\n")
print(table(pheno$group, useNA = "ifany"))

# remove NA group/sample
pheno <- pheno[!is.na(pheno$sample) & !is.na(pheno$group), ]

# ---------- 4) match samples ----------
samples_expr <- setdiff(colnames(expr_agg), "symbol")
common_samples <- intersect(samples_expr, pheno$sample)

if(length(common_samples) < 10){
  stop(paste0(
    "Common samples < 10. Please check sample IDs.\n",
    "Examples from expr columns: ", paste(head(samples_expr, 8), collapse=", "), "\n",
    "Examples from pheno$sample: ", paste(head(pheno$sample, 8), collapse=", ")
  ))
}

# reorder pheno to match expression columns
pheno2 <- pheno %>%
  filter(sample %in% common_samples) %>%
  arrange(match(sample, common_samples))

# keep expression columns in the same order
expr_use <- expr_agg %>%
  select(symbol, all_of(pheno2$sample))

stopifnot(identical(colnames(expr_use)[-1], pheno2$sample))

cat("Final N samples:", nrow(pheno2), "\n")
print(table(pheno2$group))

# ---------- 5) extract 4 genes ----------
genes <- c("IL1B","PTK2","IL6","NOS3")
missing <- setdiff(genes, expr_use$symbol)
if(length(missing) > 0){
  stop(paste("Missing genes in expression matrix:", paste(missing, collapse = ", "),
             "\nTip: check symbol names (NOS3 sometimes appears as eNOS)."))
}

expr4 <- expr_use %>%
  filter(symbol %in% genes) %>%
  tibble::column_to_rownames("symbol") %>%
  as.matrix()

# ---------- 6) long df for plotting ----------
df_long <- as.data.frame(t(expr4)) %>%
  tibble::rownames_to_column("sample") %>%
  left_join(pheno2, by = "sample") %>%
  pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expr")

# ---------- 7) colored boxplot (PDF) + stats ----------
stat_res <- df_long %>%
  group_by(gene) %>%
  summarise(p = wilcox.test(expr ~ group)$p.value, .groups="drop") %>%
  mutate(p_adj = p.adjust(p, method="BH"))
print(stat_res)

pal <- c("Control"="#4DBBD5FF", "AS"="#E64B35FF")

p_box <- ggplot(df_long, aes(x = group, y = expr, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.15, alpha = 0.35, size = 0.9) +
  facet_wrap(~gene, scales = "free_y") +
  scale_fill_manual(values = pal) +
  theme_bw() +
  theme(legend.position = "top") +
  labs(x = NULL, y = "Expression")

ggsave("GSE100927_4genes_boxplot.pdf", p_box, width = 9, height = 5)

# ---------- 8) ROC per gene (PDF) ----------
auc_table <- data.frame(gene = genes, AUC = NA_real_)

for(g in genes){
  roc_obj <- roc(
    response  = pheno2$group,
    predictor = as.numeric(expr4[g, pheno2$sample]),
    quiet = TRUE
  )
  auc_val <- as.numeric(auc(roc_obj))
  auc_table$AUC[auc_table$gene == g] <- auc_val
  
  pdf(paste0("GSE100927_ROC_", g, ".pdf"), width = 6, height = 6)
  plot(roc_obj, main = paste0("GSE100927 ROC - ", g, " (AUC=", round(auc_val, 3), ")"))
  abline(a = 0, b = 1, lty = 2)
  dev.off()
}

print(auc_table)
write.csv(auc_table, "GSE100927_4genes_AUC.csv", row.names = FALSE)

# ---------- 9) Combined 4-gene ROC (z-sum) ----------
expr4_z <- t(scale(t(expr4)))          # z-score each gene across samples
score_zsum <- colSums(expr4_z)

roc_comb <- roc(pheno2$group, score_zsum, quiet = TRUE)
auc_comb <- as.numeric(auc(roc_comb))
cat("Combined 4-gene (z-sum) AUC =", auc_comb, "\n")

pdf("GSE100927_ROC_Combined_zsum.pdf", width = 6, height = 6)
plot(roc_comb, main = paste0("Combined 4-gene score (z-sum) AUC=", round(auc_comb, 3)))
abline(a = 0, b = 1, lty = 2)
dev.off()

# ---------- 10) AUC >= 0.7 report ----------
flag <- auc_table %>% mutate(pass = AUC >= 0.7)
print(flag)
cat("Any single gene AUC>=0.7? ", any(flag$pass), "\n")
cat("Combined score AUC>=0.7? ", auc_comb >= 0.7, "\n")


library(pROC)

genes <- c("IL1B","PTK2","IL6","NOS3")

auc_ci_list <- lapply(genes, function(g){
  roc_obj <- roc(
    response  = pheno2$group,
    predictor = as.numeric(expr4[g, pheno2$sample]),
    levels    = c("Control","AS"),
    direction = "<",
    quiet     = TRUE
  )
  list(
    gene = g,
    auc  = as.numeric(auc(roc_obj)),
    ci   = ci.auc(roc_obj, method = "delong")
  )
})

names(auc_ci_list) <- genes

# 打印
for(g in genes){
  cat(g, "AUC =", round(auc_ci_list[[g]]$auc, 3),
      "95% CI =", paste(round(auc_ci_list[[g]]$ci[1],3),
                        round(auc_ci_list[[g]]$ci[3],3), sep="–"), "\n")
}

# 你如果想单独取：
auc_ci_list[["PTK2"]]$auc
auc_ci_list[["PTK2"]]$ci
