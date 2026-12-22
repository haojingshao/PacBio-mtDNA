args <- commandArgs(trailingOnly = TRUE)
mapping_pos_file <- as.character(args[1])
out_file <- as.character(args[2])

data<-read.table(mapping_pos_file,header=T)
data<-data[data$is_mapped=='True',]
data$start_pos<-as.numeric(data$start_pos)
data$end_pos<-as.numeric(data$end_pos)
data$site<-paste0(data$start_pos,"_",data$end_pos)

#sum(data$start_pos==71)
#[1] 86740
#testdata<-data[data$start_pos==71,]
#sum(testdata$end_pos<=3984)
#[1] 86725
#发现与猜想大致符合
#筛选符合标准的reads 为片段pos上下+50bp
part_start<-c(577,3471,311,3706,71,3984)
part_end<-c(3470,7224,3705,7224,3983,6904)

reads_id<-NULL
for(i in 1:length(part_start)){
  reads_id<-c(reads_id,data$read_id[((data$start_pos>=(part_start[i]-50))&(data$start_pos<(part_start[i]+50)))&((data$end_pos>=(part_end[i]-50))&(data$end_pos<(part_end[i]+50)))])
}

write.table(reads_id,out_file,col.names=F,row.names=F,quote=F)
