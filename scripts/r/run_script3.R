
args <- commandArgs(trailingOnly = TRUE)
sample_name <- as.character(args[1])
input_insertion <- as.character(args[2])
input_deletion <- as.character(args[3])
details_file <- as.character(args[4])
out_dir <- as.character(args[5])
flag_file <- as.character(args[6])
deletion_id <- as.character(args[7])

library('data.table')
library(ggplot2)
library(tidyr)
library(stringr)
library(tidyverse)

#del

data1<-fread(input_insertion,header=F,sep='\t')
#只使用在筛选insertion内的序列
variation_data <- read.delim(
  details_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  col.names = c("reads_id","pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality",'sm_value','sx_value',"total_ref_base","flag","averge_sm","averge_sx")
  #col.names = c("pair_id", "variation_type", "strand", "position", "base", "ref_base", "quality")
)

#这部分deletion为未经过筛选的
data1<-fread(input_deletion,header=F,sep='\t')
#只使用在筛选deletion内的序列
deletion_data<-variation_data[variation_data$variation_type=='deletion',]
deletion_data$del_pos<-paste0(deletion_data$reads_id,'_',deletion_data$position)

#正负链处理：
flag_data <- read_delim(flag_file, delim = "\t", col_names = c("read_id", "flag"), show_col_types = FALSE) 
data1$reads_id<-paste0(data1$V1,'/',data1$V3)
flag_data2<-flag_data[flag_data$read_id%in%data1$reads_id,]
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
flag_data2<-flag_data2[flag_data2$actual_mapped_strand=='+',]
data1$reads_id<-paste0(data1$V1,'/',data1$V3)
data1<-data1[data1$reads_id%in%flag_data2$read_id,]


data<-deletion_data
#额外读入过滤的deletion_id
deletion_id_info <- read.table(deletion_id,header=T)

data$del_id<-paste0(data$reads_id,'_',data$position)
data<-data[data$del_id%in%deletion_id_info$x,]


data$pair_id_pos<-paste0(data$pair_id,data$position)
table1<-as.data.frame(table(data$pair_id_pos))
save_id<-table1$Var1[table1$Freq==1]
data<-data[data$pair_id_pos%in%save_id,]
#保留正链
data<-data[data$reads_id%in%flag_data2$read_id,]
deletion_data<-data
dim(data)

data1$del_pos<-paste0(data1$V1,'/',data1$V3,'_',data1$V4)
data1<-data1[data1$del_pos%in%deletion_data$del_pos,]
dim(data1)


#deletions上游碱基序列特征
table1<-as.data.frame(table(data1$V7))
table1<-table1[order(table1$Freq,decreasing=T),]
#前三个序列
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_pre3bp_table.txt'),quote=F,row.names=F)
table1$Freq<-table1$Freq/nrow(data1)
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_pre3bp_table.p.txt'),quote=F,row.names=F)

#deletions下游碱基序列特征
table1<-as.data.frame(table(data1$V8))
table1<-table1[order(table1$Freq,decreasing=T),]
#后三个序列
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_next3bp_table.txt'),quote=F,row.names=F)
table1$Freq<-table1$Freq/nrow(data1)
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_next3bp_table.p.txt'),quote=F,row.names=F)



