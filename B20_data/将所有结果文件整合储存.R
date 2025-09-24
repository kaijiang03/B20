library(dplyr)
library(tools)

# 设置路径
setwd("/Users/kaijiang/archive/dayandnight/B20/B20_data")

# 找到所有 txt 文件
files <- list.files(pattern = "\\.txt$")

# 批量读取并命名
expr_list <- lapply(files, function(f) {
  df <- read.table(f, header = FALSE, sep = "\t", skip = 1, stringsAsFactors = FALSE)
  
  # 提取中间的样本名部分
  sample_name <- gsub("GSM\\d+_|\\.transcripts.*", "", f)
  
  colnames(df) <- c("Gene", sample_name)
  return(df)
})

# 合并成表达矩阵
expr_matrix <- Reduce(function(x, y) full_join(x, y, by = "Gene"), expr_list)

# 设置基因名为行名
rownames(expr_matrix) <- expr_matrix$Gene
expr_matrix <- expr_matrix[, -1]

# NA 填充为 0
expr_matrix[is.na(expr_matrix)] <- 0

# 查看结果
head(expr_matrix)

# 保存为制表符分隔的 txt 文件，适配 CIBERSORTx
write.table(expr_matrix,
            file = "expression_matrix.txt",
            sep = "\t",
            quote = FALSE,
            col.names = NA)   # 保留行名(基因名)
