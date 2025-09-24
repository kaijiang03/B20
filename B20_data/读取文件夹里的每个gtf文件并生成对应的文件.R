#### 设置路径 ####
# 设置工作目录
#setwd("B20")
# 设置包含GTF文件的文件夹路径
gtf_folder <- "/Users/kaijiang/archive/dayandnight/GSE107423/GSE107423_original_data"

#### 加载包 ####
library(rtracklayer)  # 读取GTF文件
library(GenomicRanges)# 处理基因组区间
library(biomaRt)      # 在线获取Ensembl注释
library(dplyr)        # 数据清洗
library(tidyverse)

#### 连接Ensembl数据库####
mart <- useMart(
  biomart = "ensembl",
  dataset = "mmusculus_gene_ensembl"  # 小鼠：mmusculus_gene_ensembl
)

# 获取Ensembl基因ID及其坐标（只需获取一次）
ensembl_coords <- getBM(
  attributes = c(
    "ensembl_gene_id",       # Ensembl基因ID
    "chromosome_name",       # 染色体
    "start_position",        # 起始位置
    "end_position",          # 终止位置
    "strand"                 # 链方向（1为"+", -1为"-"）
  ),
  mart = mart
)

# 数据清洗
ensembl_coords <- ensembl_coords %>%
  filter(chromosome_name %in% c(1:22, "X", "Y")) %>%  # 保留常染色体和性染色体
  filter(!is.na(start_position), !is.na(end_position))  # 去除坐标缺失的基因

# 转换链方向（将1/-1转换为"+"/"-"，与GTF一致）
ensembl_coords$strand <- ifelse(ensembl_coords$strand == 1, "+", "-")

# 转换为GenomicRanges对象
ensembl_gr <- GRanges(
  seqnames = paste0("chr", ensembl_coords$chromosome_name),  # 统一染色体格式
  ranges = IRanges(
    start = ensembl_coords$start_position,
    end = ensembl_coords$end_position
  ),
  strand = ensembl_coords$strand,
  ensembl_id = ensembl_coords$ensembl_gene_id
)
####循环处理####
#### 定义处理单个GTF文件的函数 ####
process_gtf <- function(gtf_path) {
  # 提取文件名（用于输出）
  file_name <- tools::file_path_sans_ext(basename(gtf_path))
  
  # 读取GTF文件
  cuff_gtf <- import(gtf_path)  # 解压并读取
  cuff_gtf <- as.data.frame(cuff_gtf)
  
  # 筛选基因水平的条目
  cuff_genes <- cuff_gtf[cuff_gtf$type == "transcript",]
  
  # 提取CUFF ID及其基因组坐标
  cuff_df <- data.frame(
    cuff_id = cuff_genes$gene_id,
    seqnames = as.character(cuff_genes$seqnames),
    start = cuff_genes$start,
    end = cuff_genes$end,
    strand = as.character(cuff_genes$strand)
  )
  
  # 转换为GenomicRanges对象
  cuff_gr <- GRanges(
    seqnames = cuff_df$seqnames,
    ranges = IRanges(start = cuff_df$start, end = cuff_df$end),
    strand = cuff_df$strand,
    cuff_id = cuff_df$cuff_id
  )
  
  #### 通过基因组区间重叠匹配cuff与Ensembl ID ####
  overlaps <- findOverlaps(
    query = cuff_gr,      # 待匹配的CUFF基因
    subject = ensembl_gr, # 参考的Ensembl基因
    minoverlap = 100      
  )
  
  # 提取匹配结果，筛选最佳匹配
  match_df <- data.frame(
    cuff_id = cuff_gr$cuff_id[queryHits(overlaps)],
    ensembl_id = ensembl_gr$ensembl_id[subjectHits(overlaps)],
    overlap_length = width(pintersect(
      cuff_gr[queryHits(overlaps)],
      ensembl_gr[subjectHits(overlaps)]
    ))
  )
  
  # 处理多重匹配：每个CUFF ID保留重叠长度最大的Ensembl ID
  best_matches <- match_df %>%
    group_by(cuff_id) %>%
    arrange(desc(overlap_length)) %>%
    slice(1) %>%
    ungroup()
  
  #### 将Ensembl ID转换为基因Symbol ####
  symbol_df <- getBM(
    attributes = c("ensembl_gene_id", "mgi_symbol"),  # 鼠的用"mgi_symbol"
    filters = "ensembl_gene_id",
    values = best_matches$ensembl_id,
    mart = mart
  )
  
  # 合并结果：cuff_id -> ensembl_id -> symbol
  final_result <- merge(
    best_matches[, c("cuff_id", "ensembl_id")],
    symbol_df,
    by.x = "ensembl_id",
    by.y = "ensembl_gene_id",
    all.x = TRUE  # 保留所有CUFF ID，即使无匹配的Symbol
  )
  
  # 处理无匹配的情况（原代码中有拼写错误，已修正）
  final_result$mgi_symbol[is.na(final_result$mgi_symbol)] <- 
    final_result$ensembl_id[is.na(final_result$mgi_symbol)]
  
  # 重命名列
  colnames(final_result) <- c("ensembl_id", "gene_id", "symbol")
  
  # 将最终列合并到读取的gtf文件中
  result <- inner_join(cuff_gtf, final_result, by = "gene_id")
  
  # 选择所有的transcript
  result <- result[result$type == "transcript", ]
  
  # 对symbol去重复
  result <- result[!duplicated(result$symbol), ]
  
  # 处理空值
  result$symbol[result$symbol == ""] <- NA
  result <- result %>% filter(!is.na(symbol))
  
  # 提取fpkm
  result <- result[, c(12, 19)]
  
  # 整理数据
  result <- column_to_rownames(result, "symbol")
  colnames(result)[1] <- file_name  # 使用文件名作为列名
  
  # 输出结果
  output_file <- paste0(file_name, "_processed.txt")
  write.table(
    result,
    file = output_file,
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = TRUE
  )
  
  message(paste("文件处理完成，结果已保存至:", output_file))
  return(result)
}

#### 批量处理文件夹中的所有GTF文件 ####
# 获取文件夹中所有的GTF文件（包括.gz压缩文件）
gtf_files <- list.files(
  path = gtf_folder,
  pattern = "\\.gtf(\\.gz)?$",  # 匹配.gtf和.gtf.gz文件
  full.names = TRUE,
  recursive = FALSE
)

# 检查是否找到文件
if (length(gtf_files) == 0) {
  stop("在指定文件夹中未找到任何GTF文件！")
}

# 循环处理每个文件
all_results <- list()
for (file in gtf_files) {
  tryCatch({
    result <- process_gtf(file)
    all_results[[basename(file)]] <- result
  }, error = function(e) {
    message(paste("处理文件", basename(file), "时出错:", e$message))
  })
}