# -------------------------------
# 步骤 0：设置总步骤数及进度条
# -------------------------------
# -------------------------------
# 定义工作目录路径（请根据实际情况修改）
work_dir <- "C:\\Users\\www18\\Desktop\\网毒\\亚硝酸钠\\18.lasso回归"
# 如果目录不存在，则创建目录（包括子目录）


total_steps <- 9                                     # 定义总共9个主要步骤
progress_bar <- txtProgressBar(min = 0, max = total_steps, style = 3)  # 创建进度条对象
current_step <- 0                                    # 初始化当前步骤

# -------------------------------
# 步骤 1：设置随机种子，确保结果可重复
# -------------------------------
set.seed(12345)                                     # 固定随机种子
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示

# -------------------------------
# 步骤 2：检查并加载必要的 R 包（glmnet）
# -------------------------------
# 判断是否已安装glmnet包，如果未安装则进行安装，再加载该包
if (!require("glmnet")) {                           # 如果未加载成功
  install.packages("glmnet")                         # 安装glmnet包
  library(glmnet)                                   # 加载glmnet包
} else {
  library(glmnet)                                   # 如果已安装，则直接加载
}
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示

# -------------------------------


if (!dir.exists(work_dir)) {                        # 检查工作目录是否存在
  dir.create(work_dir, recursive = TRUE)            # 创建目录（递归创建）
}
setwd(work_dir)                                     # 设置当前工作目录
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示

# -------------------------------
# 步骤 4：加载输入数据文件，并进行必要的判断
# -------------------------------
input_file <- "geneexp.csv"                         # 定义数据文件名
# 判断数据文件是否存在
if (!file.exists(input_file)) {                    # 如果文件不存在则报错
  stop(paste("错误：输入文件", input_file, "不存在，请检查路径。"))
}
data_raw <- read.table(input_file,                   # 读取CSV文件
                       header = TRUE,                # 第一行为表头
                       sep = ",",                    # 分隔符为逗号
                       check.names = FALSE,          # 保持列名原样
                       row.names = 1)                # 第一列作为行名
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示

# -------------------------------
# 步骤 5：数据预处理 —— 转置数据矩阵
# -------------------------------
data_transposed <- t(data_raw)                      # 转置数据，使行代表样本，列代表基因
# 冗余：检查转置后的前6个基因名称
print(head(colnames(data_transposed)))             # 输出基因名称，便于调试
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示

# -------------------------------
# 步骤 6：准备Lasso回归模型所需的数据
# -------------------------------
X_matrix <- as.matrix(data_transposed)              # 将转置数据转为矩阵格式（输入变量）
# 利用正则表达式提取样本标签（假设样本名格式为 "XXX_分组信息"）
Y_labels <- gsub("(.*)\\_(.*)", "\\2", row.names(data_transposed))  # 输出分类标签
# 冗余：打印部分目标标签以供检查
print(head(Y_labels))                              # 查看前几个样本的分组信息
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示

# -------------------------------
# 步骤 7：构建Lasso回归模型及交叉验证模型
# -------------------------------
# 拟合Lasso回归模型（采用二分类，alpha=1 表示Lasso）
lasso_model <- glmnet(X_matrix, Y_labels, family = "binomial", alpha = 1)
# 手动设置模型中系数矩阵的行名，确保基因名称正确显示
dimnames(lasso_model$beta)[[1]] <- colnames(X_matrix)
# 进行10折交叉验证以选取最佳惩罚参数lambda
cv_model <- cv.glmnet(X_matrix, Y_labels, family = "binomial", alpha = 1,
                      type.measure = 'deviance', nfolds = 10)
current_step <- current_step + 1                     # 更新进度条步骤
setTxtProgressBar(progress_bar, current_step)       # 更新进度条显示


# -------------------------------
# 步骤 8：获取交叉验证结果和预测结果
# -------------------------------

# 使用cv_model进行预测，这会返回所有折叠的预测结果
predictions <- predict(cv_model, newx = X_matrix, s = "lambda.min", type = "response")

# 将预测的概率值转化为二分类标签（0和1），假设0.5为阈值
predictions_binary <- ifelse(predictions > 0.5, 1, 0)

# -------------------------------
# -------------------------------
# 步骤 9：计算性能指标
# -------------------------------

# 假设 "con" 是负类（0），"tre" 是正类（1），将Y_labels转换为0和1
Y_labels_binary <- ifelse(Y_labels == "con", 0, 1)  # 将 "con" 映射为 0，将 "tre" 映射为 1

# 使用caret包计算精确度、召回率、F1得分
library(caret)

# 生成混淆矩阵
conf_matrix <- confusionMatrix(as.factor(predictions_binary), as.factor(Y_labels_binary))

# 提取精确度、召回率、F1得分
precision_value <- conf_matrix$byClass["Precision"]
recall_value <- conf_matrix$byClass["Recall"]
f1_value <- conf_matrix$byClass["F1"]

# 输出性能指标
cat("Precision: ", precision_value, "\n")
cat("Recall: ", recall_value, "\n")
cat("F1-score: ", f1_value, "\n")