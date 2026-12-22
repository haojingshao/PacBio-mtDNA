
library(stringr)
library('data.table')
library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)
ex_part_read_id_file <- as.character(args[1])
variation_details_file <- as.character(args[2])
infoout_sm <- as.character(args[3])
infoout_sx <- as.character(args[4])
matching_results <- as.character(args[5])
flag_info <- as.character(args[6])
variation_details_f10 <- as.character(args[7])
variation_details_f20 <- as.character(args[8])
variation_details_info_f10 <- as.character(args[9])
variation_details_info_f20 <- as.character(args[10])
variation_details_info <- as.character(args[11])


reads_id<-read.table(ex_part_read_id_file)
details_file2 <- fread(variation_details_file,header=T)
#读取pair长度 ${sample}.matching_results.txt
#读取sm sx 信息 ${sample}.infoout_2.txt ${sample}.infoout_sx.txt
#flagstat 文件 ${sample}.flag_values.txt
sm<-fread(infoout_sm)
sx<-fread(infoout_sx)
colnames(sx)<-c('reads_id','average_sx')
smx<-merge(sm,sx,by='reads_id')
#过滤smx
smx<-as.data.frame(smx)
smx2<-smx[(smx$reads_id)%in%(reads_id$V1),]
dim(smx2)
#[1] 3561616       3
smx2$smx<-smx2$average_sm+smx2$average_sx
reads_f10<-smx2$reads_id[smx2$smx>=10]

length(reads_f10)
#[1] 2565321
reads_f20<-smx2$reads_id[smx2$smx>=20]

length(reads_f20)
#[1] 1081965

#选择成对的read
#smx>=10
table1<-as.data.frame(table(str_sub(reads_f10,1,-5)))
table2<-table(table1$Freq)
print('f10中read pairs总数')
table2
#      1       2 
#  38625 1263348 

#取出各种重复为2的reads id 提取bam
reads_f10_2<-as.character(table1$Var1[table1$Freq==2])
reads_f10<-c(paste0(reads_f10_2,'fwd'),paste0(reads_f10_2,'rev'))
#smx>20
table1<-as.data.frame(table(str_sub(reads_f20,1,-5)))
table2<-table(table1$Freq)
print('f20中read pairs总数')
table2
#     1      2 
# 24577 528694 

#取出各种重复为2的reads id 提取bam
reads_f20_2<-as.character(table1$Var1[table1$Freq==2])
reads_f20<-c(paste0(reads_f20_2,'/','fwd'),paste0(reads_f20_2,'/','rev'))

#smx 是reads平均 sm+sx 的总和
#统计两组的总长度
pair_length<-fread(matching_results,header=T)
print('所有总长')
sum(pair_length$total_ref_bases)
print('f10中总长')
sum(pair_length$total_ref_bases[pair_length$pair_id%in%reads_f10_2])

#smx>10
#[1] 4180851598
print('f20中总长')
sum(pair_length$total_ref_bases[pair_length$pair_id%in%reads_f20_2])

#smx>20
#[1] 1720118943

#生成文件用于跑后续脚本
details_file_f10<-details_file2[details_file2$pair_id%in%reads_f10_2,]
write.table(details_file_f10,variation_details_f10,row.names=F,quote=F,sep='\t')

details_file_f20<-details_file2[details_file2$pair_id%in%reads_f20_2,]
write.table(details_file_f20,variation_details_f20,row.names=F,quote=F,sep='\t')

F_data <- fread(flag_info,header=F)
M_data <- pair_length
V_data <- details_file2

colnames(F_data)<-c('reads_id','flag')
M_data<-M_data[,1:2]
new_data<-merge(V_data,M_data,by='pair_id')
new_data$reads_id<-paste0(new_data$pair_id,'/',new_data$strand)
new_data2<-merge(new_data,F_data,by='reads_id')

details_file<-new_data2
details_file_smx<-merge(details_file,smx,by='reads_id')
details_file2_f10<-details_file_smx[details_file_smx$pair_id%in%reads_f10_2,]
write.table(details_file2_f10,variation_details_info_f10,row.names=F,quote=F,sep='\t')
details_file2_f20<-details_file_smx[details_file_smx$pair_id%in%reads_f20_2,]
write.table(details_file2_f20,variation_details_info_f20,row.names=F,quote=F,sep='\t')
write.table(details_file2_f20,variation_details_info,row.names=F,quote=F,sep='\t')
