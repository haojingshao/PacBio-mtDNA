args <- commandArgs(trailingOnly = TRUE)
sample_name <- as.character(args[1])
details_file <- as.character(args[2])
flag_file <- as.character(args[3])
deletion_id <- as.character(args[4])
out_dir <- as.character(args[5])

library('data.table')
library(ggplot2)
library(tidyr)
library(stringr)
library(tidyverse)
variation_data <- read.delim(
  details_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  col.names = c("reads_id","pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality",'sm_value','sx_value',"total_ref_base","flag","averge_sm","averge_sx")
  #col.names = c("pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality")
)
#筛选其中mapping到正链的：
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
table(flag_data2$actual_mapped_strand)
flag_data2<-flag_data2[flag_data2$actual_mapped_strand=='+',]
#筛选Q平均>=90的insertion
variation_data<-variation_data[variation_data$variation_type=='insertion',]
calc_quality_mean <- function(quality_str) {
  # 拆分字符串→转数值→算均值（忽略NA）
  as.numeric(unlist(strsplit(quality_str, ","))) %>%
    mean(na.rm = TRUE)
}
variation_data$quality_mean <- sapply(variation_data$quality, calc_quality_mean)
variation_data<-variation_data[variation_data$quality_mean>=90,]
data<-variation_data
print(c('插入数据情况：',dim(data)[1]))
data<-data[data$reads_id%in%flag_data2$read_id,]
#统计碱基频率：
combined_str <- paste(data$base, collapse = "")
chars <- strsplit(combined_str, "")[[1]]
table(chars)
write.csv(as.data.frame(table(chars)),paste0(out_dir,sample_name,'.ins.pbFreq_stat.csv'),quote=F,row.names=F)

#统计连续情况
chr_length<-unlist(lapply(data$base,nchar))
table(chr_length)
write.csv(as.data.frame(table(chr_length)),paste0(out_dir,sample_name,'.ins.table_stat.csv'),quote=F,row.names=F)

#错配特征：统计从什么突变成了什么
variation_data <- read.delim(
  details_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  col.names = c("reads_id","pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality",'sm_value','sx_value',"total_ref_base","flag","averge_sm","averge_sx")
  #col.names = c("pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality")
)
variation_data<-variation_data[variation_data$variation_type=='mismatch',]
data<-variation_data[variation_data$quality>=90,]
data<-data[data$reads_id%in%flag_data2$read_id,]
trans_data<-paste0(data$ref_base,'->',data$base)
table(trans_data)
write.csv(as.data.frame(table(trans_data)),paste0(out_dir,sample_name,'.mis.table_stat.csv'),quote=F,row.names=F)

#删除特征：统计删除长度
variation_data <- read.delim(
  details_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  col.names = c("reads_id","pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality",'sm_value','sx_value',"total_ref_base","flag","averge_sm","averge_sx")
  #col.names = c("pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality")
)
variation_data<-variation_data[variation_data$variation_type=='deletion',]
deletion_data<-read.table(deletion_id)
variation_data$deletion_id<-paste0(variation_data$reads_id,'_',variation_data$position)
data<-variation_data[variation_data$deletion_id%in%deletion_data$x,]
data<-data[data$reads_id%in%flag_data2$read_id,]
print(c('插入数据情况：',dim(data)[1]))
combined_str <- paste(data$ref_base, collapse = "")
chars <- strsplit(combined_str, "")[[1]]
table(chars)
write.csv(as.data.frame(table(chars)),paste0(out_dir,sample_name,'.del.pbFreq_stat.csv'),quote=F,row.names=F)

#统计连续情况
chr_length<-unlist(lapply(data$ref_base,nchar))
table(chr_length)
write.csv(as.data.frame(table(chr_length)),paste0(out_dir,sample_name,'.del.table_stat.csv'),quote=F,row.names=F)
