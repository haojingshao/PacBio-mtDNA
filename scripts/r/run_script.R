

args <- commandArgs(trailingOnly = TRUE)
sample_name <- as.character(args[1])
input_insertion <- as.character(args[2])
input_deletion <- as.character(args[3])
details_file <- as.character(args[4])
out_dir <- as.character(args[5])
flag_file <- as.character(args[6])

library('data.table')
library(ggplot2)
library(tidyr)
library(stringr)
library(tidyverse)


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
insertion_data<-variation_data[variation_data$variation_type=='insertion',]
calc_quality_mean <- function(quality_str) {
  # 拆分字符串→转数值→算均值（忽略NA）
  as.numeric(unlist(strsplit(quality_str, ","))) %>%
    mean(na.rm = TRUE)
}
insertion_data$quality_mean <- sapply(insertion_data$quality, calc_quality_mean)
insertion_data<-insertion_data[insertion_data$quality_mean>=90,]
insertion_data$ins_pos<-paste0(insertion_data$reads_id,'_',insertion_data$position)
data1$ins_pos<-paste0(data1$V1,'/',data1$V3,'_',data1$V4)
data1<-data1[data1$ins_pos%in%insertion_data$ins_pos,]
dim(data1)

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
data1<-data1[data1$reads_id%in%flag_data2$read_id,]

#insertions上游碱基序列特征
table1<-as.data.frame(table(data1$V6))
table1<-table1[order(table1$Freq,decreasing=T),]
#前三个序列
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.insert_pre3bp_table.txt'),quote=F,row.names=F)
table1$Freq<-table1$Freq/nrow(data1)
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.insert_pre3bp_table.p.txt'),quote=F,row.names=F)
#前三个碱基的质量：
Q_table<-as.data.frame(strsplit(data1$V9,','))
Q_table<-t(Q_table)


df <- data.frame(Q_table)
colnames(df)<-c('pre1','pre2','pre3')
df$pre1<-as.numeric(df$pre1)
df$pre2<-as.numeric(df$pre2)
df$pre3<-as.numeric(df$pre3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "pre_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.insert_pre3bp_Q_density.png'),p)


#前三个碱基的SM
Q_table<-as.data.frame(strsplit(data1$V12,','))
Q_table<-t(Q_table)

df <- data.frame(Q_table)
colnames(df)<-c('pre1','pre2','pre3')
df$pre1<-as.numeric(df$pre1)
df$pre2<-as.numeric(df$pre2)
df$pre3<-as.numeric(df$pre3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "pre_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.insert_pre3bp_SM_density.png'),p)



#insertions下游碱基序列特征
table1<-as.data.frame(table(data1$V7))
table1<-table1[order(table1$Freq,decreasing=T),]
#后三个序列
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.insert_next3bp_table.txt'),quote=F,row.names=F)
table1$Freq<-table1$Freq/nrow(data1)
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.insert_next3bp_table.p.txt'),quote=F,row.names=F)

#后三个碱基的质量：
Q_table<-as.data.frame(strsplit(data1$V10,','))
Q_table<-t(Q_table)

df <- data.frame(Q_table)
colnames(df)<-c('next1','next2','next3')
df$next1<-as.numeric(df$next1)
df$next2<-as.numeric(df$next2)
df$next3<-as.numeric(df$next3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "next_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.insert_next3bp_Q_density.png'),p)

#后三个碱基的SM：
Q_table<-as.data.frame(strsplit(data1$V13,','))
Q_table<-t(Q_table)

df <- data.frame(Q_table)
colnames(df)<-c('next1','next2','next3')
df$next1<-as.numeric(df$next1)
df$next2<-as.numeric(df$next2)
df$next3<-as.numeric(df$next3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "next_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.insert_next3bp_SM_density.png'),p)


#del
#这个是观察前后三个碱基的质量信息，通过这部获得了筛选deletion的方法
#这部分deletion为未经过筛选的
data1<-fread(input_deletion,header=F,sep='\t')
#只使用在筛选deletion内的序列
deletion_data<-variation_data[variation_data$variation_type=='deletion',]
deletion_data$del_pos<-paste0(deletion_data$reads_id,'_',deletion_data$position)
data1$del_pos<-paste0(data1$V1,'/',data1$V3,'_',data1$V4)
data1<-data1[data1$del_pos%in%deletion_data$del_pos,]
dim(data1)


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


#deletions上游碱基序列特征
table1<-as.data.frame(table(data1$V7))
table1<-table1[order(table1$Freq,decreasing=T),]
#前三个序列
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_pre3bp_table.txt'),quote=F,row.names=F)
table1$Freq<-table1$Freq/nrow(data1)
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_pre3bp_table.p.txt'),quote=F,row.names=F)
#前三个碱基的质量：
Q_table<-as.data.frame(strsplit(data1$V9,','))
Q_table<-t(Q_table)

df <- data.frame(Q_table)
colnames(df)<-c('pre1','pre2','pre3')
df$pre1<-as.numeric(df$pre1)
df$pre2<-as.numeric(df$pre2)
df$pre3<-as.numeric(df$pre3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "pre_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.del_pre3bp_Q_density.png'),p)

#前三个碱基的SM
Q_table<-as.data.frame(strsplit(data1$V11,','))
Q_table<-t(Q_table)

library(ggplot2)
library(tidyr)  # 用于数据转换

df <- data.frame(Q_table)
colnames(df)<-c('pre1','pre2','pre3')
df$pre1<-as.numeric(df$pre1)
df$pre2<-as.numeric(df$pre2)
df$pre3<-as.numeric(df$pre3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "pre_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.del_pre3bp_SM_density.png'),p)


#deletions下游碱基序列特征
table1<-as.data.frame(table(data1$V8))
table1<-table1[order(table1$Freq,decreasing=T),]
#后三个序列
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_next3bp_table.txt'),quote=F,row.names=F)
table1$Freq<-table1$Freq/nrow(data1)
table1[1:3,]
write.table(table1,paste0(out_dir,sample_name,'.del_next3bp_table.p.txt'),quote=F,row.names=F)

#后三个碱基的质量：
Q_table<-as.data.frame(strsplit(data1$V10,','))
Q_table<-t(Q_table)


df <- data.frame(Q_table)
colnames(df)<-c('next1','next2','next3')
df$next1<-as.numeric(df$next1)
df$next2<-as.numeric(df$next2)
df$next3<-as.numeric(df$next3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "next_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.del_next3bp_Q_density.png'),p)

#后三个碱基的SM：
Q_table<-as.data.frame(strsplit(data1$V12,','))
Q_table<-t(Q_table)

library(ggplot2)
library(tidyr)  # 用于数据转换

df <- data.frame(Q_table)
colnames(df)<-c('next1','next2','next3')
df$next1<-as.numeric(df$next1)
df$next2<-as.numeric(df$next2)
df$next3<-as.numeric(df$next3)
# 将数据从宽格式转换为长格式
df_long <- pivot_longer(df, cols = everything(), 
                       names_to = "variable", 
                       values_to = "value")

# 使用不同颜色在同一图上展示三个分布
p<-ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.3) +  # alpha控制透明度，避免重叠部分看不清
  labs(title = " ",
       x = "value",
       y = "density",
       fill = "next_info") +
  theme_bw() +  # 基础白底主题（自带轻微网格线，可保留或删除）
  theme(
    # 面板背景（绘图区域外的背景）：白色+无边框
    panel.background = element_rect(fill = "white", color = NA),
    # 绘图区域背景（数据所在区域）：白色
    plot.background = element_rect(fill = "white", color = NA),
    # 图例背景：白色（避免透明）
    legend.background = element_rect(fill = "white", color = NA),
    # 网格线（可选）：保留轻微灰色网格，便于读值（不想要可设为element_blank()）
    panel.grid.major = element_line(color = "#EEEEEE", linewidth = 0.5),
    panel.grid.minor = element_line(color = "#EEEEEE", linewidth = 0.3)
  ) 
ggsave(paste0(out_dir,sample_name,'.del_next3bp_SM_density.png'),p)



