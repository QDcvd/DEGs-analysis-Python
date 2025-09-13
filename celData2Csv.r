# 安装必要的Bioconductor包（如果尚未安装）
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!require("affy", quietly = TRUE))
  BiocManager::install("affy")

if (!require("affyPLM", quietly = TRUE))
  BiocManager::install("affyPLM")

# 加载所需的库
library(affy)
library(affyPLM)

# 设置工作目录（包含CEL文件的文件夹）
cel_dir <- "E:/wsl/WGCNA-teach/CELdata"  # 请替换为你的CEL文件路径
setwd(cel_dir)

# 获取所有CEL文件列表
cel_files <- list.celfiles()
print(paste("找到", length(cel_files), "个CEL文件"))

# 读取所有CEL文件
cel_data <- ReadAffy(filenames = cel_files)

# 查看CEL文件基本信息
print("CEL文件信息:")
print(cel_data)

# 进行RMA标准化
exprs_data <- rma(cel_data)

# 获取表达矩阵
expression_matrix <- exprs(exprs_data)

# 查看表达矩阵的维度
print(paste("表达矩阵维度:", dim(expression_matrix)[1], "个探针", dim(expression_matrix)[2], "个样本"))

# 将表达矩阵转换为数据框并添加探针ID列
expression_df <- as.data.frame(expression_matrix)
expression_df$PROBEID <- rownames(expression_matrix)

# 重新排列列，使PROBEID成为第一列
expression_df <- expression_df[, c("PROBEID", colnames(expression_matrix))]

# 保存为CSV文件
output_file <- "expression_data.csv"
write.csv(expression_df, file = output_file, row.names = FALSE)

print(paste("表达数据已保存到:", output_file))

# 可选：使用affyPLM进行数据质量评估
# 创建PLM对象用于质量评估
Pset <- fitPLM(cel_data)

# 生成RNA降解图
pdf("rna_degradation_plot.pdf")
RNAdeg <- AffyRNAdeg(cel_data)
plotAffyRNAdeg(RNAdeg)
dev.off()
print("RNA降解图已保存为 rna_degradation_plot.pdf")

# 生成相对对数表达图（RLE）
pdf("rle_plot.pdf")
Mbox(Pset, main = "RLE Plot", col = "blue")
dev.off()
print("RLE图已保存为 rle_plot.pdf")

# 生成相对标准差图（NUSE）
pdf("nuse_plot.pdf")
boxplot(Pset, main = "NUSE Plot", col = "red")
dev.off()
print("NUSE图已保存为 nuse_plot.pdf")