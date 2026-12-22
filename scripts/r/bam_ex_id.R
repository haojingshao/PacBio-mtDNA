library(stringr)
library('data.table')

args <- commandArgs(trailingOnly = TRUE)

sample_id <- as.character(args[1])
all_reads_id <- fread(as.character(args[2]),header=F)
reads_id <- fread(as.character(args[3]),header=F)

#sample_id <- 'hWE'
#all_reads_id <- fread('hWE.all.read_ids.txt',header=F)
#reads_id <- fread('hWE.indel_reads.read_ids.txt',header=F)

#总reads数（单）和有ins/del的reads数
dim(all_reads_id)
#[1] 4293014       1
dim(reads_id)
#[1] 3063631       1

#总reads数，统计为zmw id数量
reads<-unique(str_sub(all_reads_id$V1,1,-4))
length(reads)
#[1] 2195219

#匹配正负链个数 从个数上没有看见区别
table(str_sub(all_reads_id$V1,-3,-1))
#fwd     rev 
#2142527 2150487 
table(str_sub(reads_id$V1,-3,-1))
#    fwd     rev 
#1542735 1520896 
#完全比对reads
#599792 629591

#统计id，观察是否有重复id
table1<-as.data.frame(table(str_sub(all_reads_id$V1,1,-4)))
table2<-table(table1$Freq)
table2
#      1       2       3       4       5       6       7       8      10 
# 122734 2058119    3822   10213     275      50       1       4       1 

#取出各种重复为2的reads id 提取bam
id_2<-as.character(table1$Var1[table1$Freq==2])
id_2_x<-c(paste0(id_2,'fwd'),paste0(id_2,'rev'))
id_2_y<-all_reads_id$V1[all_reads_id$V1%in%id_2_x]
table3<-as.data.frame(table(id_2_y))
id_2_t<-as.character(table3$id_2_y)[table3$Freq==1]

write.table(id_2_t,paste0(sample_id,'.read_id.txt'),col.names=F,row.names=F,quote=F)

