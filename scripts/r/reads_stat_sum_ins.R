library(stringr)
library('data.table')
library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)

#用detail_info文件
#过滤Q90以下的

#output_file <- paste0(output_prefix, "_strand_error_stats.smx_10.tsv")

details_file <- as.character(args[1])
flag_file <- as.character(args[2])
output_prefix <- as.character(args[3])
quality_file <- as.character(args[4])




variation_data <- read.delim(
  details_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  col.names = c("reads_id","pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality",'sm_value','sx_value',"total_ref_base","flag","averge_sm","averge_sx")
  #col.names = c("pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality")
)

flag_data <- read_delim(flag_file, delim = "\t", col_names = c("read_id", "flag"), show_col_types = FALSE) 

flag_data2<-flag_data[flag_data$read_id%in%variation_data$reads_id,]
flag_data2 <- flag_data2%>%
  # 拆分read_id为pair_id和原始链（允许read_id含多个/，最后一个/后为fwd/rev）
  mutate(
    strand = str_extract(read_id, "[^/]+$"),  # 提取最后一个/后的字符串（fwd/rev）
    pair_id = str_remove(read_id, paste0("/", strand))  # 去除最后一个/及后面的内容，得到pair_id
  ) %>%
  # 根据FLAG判断实际映射链（16表示负链）
  mutate(actual_mapped_strand = ifelse(bitwAnd(flag, 16) == 16, "-", "+")) %>%
  # 按需求调整统计链：fwd按实际链，rev强制正链
  mutate(stat_strand = case_when(
    strand == "fwd" ~ actual_mapped_strand,
    strand == "rev" ~ ifelse(actual_mapped_strand == "+", "-", "+"),
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(stat_strand)) %>%
  filter(flag%in%c(0,16)) 

flag_data<-flag_data2

#quality_data<-read.delim(quality_file,sep = "\t",header = TRUE)
#quality_data<-quality_data[quality_data$reads_id%in%variation_data$reads_id,]
#variation_data<-variation_data[variation_data$reads_id%in%quality_data$reads_id,]
#variation_data<-merge(variation_data,quality_data,by='reads_id')
#variation_data<-variation_data[variation_data$average_quality>=90,]
#merge_data<-variation_data[variation_data$average_quality>=90,]
variation_data<-variation_data[variation_data$variation_type=='insertion',]
calc_quality_mean <- function(quality_str) {
  # 拆分字符串→转数值→算均值（忽略NA）
  as.numeric(unlist(strsplit(quality_str, ","))) %>%
    mean(na.rm = TRUE)
}
variation_data$quality_mean <- sapply(variation_data$quality, calc_quality_mean)
merge_data<-variation_data[variation_data$quality_mean>=90,]

# 筛选仅关注插入（insertion）的情况，排除插入和删除
mismatch_data <- merge_data %>%
  filter(variation_type == "insertion") %>%
  select(pair_id, strand, position) %>%
  mutate(has_error = TRUE)  # 标记存在错配（错误）

print(dim(mismatch_data))
# 构建同一位置正负链的错误状态表
strand_info<-flag_data[,c('pair_id','strand','stat_strand')]
pair_error_stats <- inner_join(mismatch_data, strand_info, by = c('strand',"pair_id")) %>%
  # 按pair_id和position分组，区分正负链的错误状态
  pivot_wider(
    id_cols = c(pair_id, position),
    names_from = strand,
    values_from = has_error,
    values_fill = FALSE  # 不存在的链视为无错误（正确）
  ) %>%
  left_join(
    # 先聚合每个位点的 stat_strand（去重后拼接）
    inner_join(mismatch_data, strand_info, by = c("pair_id", "strand")) %>%
      group_by(pair_id, position) %>%
      summarise(stat_strand = paste(unique(stat_strand), collapse = "_"), .groups = "drop"),
    by = c("pair_id", "position")
  ) %>%
  # 定义错误组合类型
  mutate(
    error_type = case_when(
      fwd == TRUE & rev == TRUE ~ "正负链均错误",
      fwd == FALSE & rev == TRUE & stat_strand == "+" ~ "正链正确_负链错误",
      fwd == TRUE & rev == FALSE & stat_strand == "+" ~ "正链错误_负链正确",
      fwd == FALSE & rev == TRUE & stat_strand == "-" ~ "正链错误_负链正确",
      fwd == TRUE & rev == FALSE & stat_strand == "-" ~ "正链正确_负链错误",
      TRUE ~ "其他（均正确或位置不重叠）"
    )
  )

print(details_file)
print(table(pair_error_stats$error_type))


