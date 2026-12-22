
library(stringr)
library('data.table')
library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)
reads_id_file <- as.character(args[1])
details_file2_file <- as.character(args[2])
pair_length_file <- as.character(args[3])
sm_file <- as.character(args[4])
sx_file <- as.character(args[5])

reads_id<-read.table(reads_id_file)
details_file2 <- fread(details_file2_file,header=T)
#读取pair长度 ${sample}.matching_results.txt
#读取sm sx 信息 ${sample}.infoout_2.txt ${sample}.infoout_sx.txt
#flagstat 文件 ${sample}.flag_values.txt
pair_length<-fread(pair_length_file,header=T)
sm<-fread(sm_file)
sx<-fread(sx_file)




colnames(sx)<-c('reads_id','average_sx')
smx<-merge(sm,sx,by='reads_id')
#过滤smx
smx<-as.data.frame(smx)
smx2<-smx[(smx$reads_id)%in%(reads_id$V1),]
dim(smx2)
smx2$smx<-smx2$average_sm+smx2$average_sx
reads_f10<-smx2$reads_id[smx2$smx>=10]
table1<-as.data.frame(table(str_sub(reads_f10,1,-5)))
reads_f10_2<-as.character(table1$Var1[table1$Freq==2])

details_file_f10<-details_file2[details_file2$pair_id%in%reads_f10_2,]

reads_no_f10<-reads_f10_2[!(reads_f10_2%in%details_file_f10$pair_id)]
#统计未变异总长
sum(pair_length$total_ref_bases[pair_length$pair_id%in%reads_no_f10])
