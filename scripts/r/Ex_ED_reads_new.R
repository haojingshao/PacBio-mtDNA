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

reads_id_A<-NULL
for(i in 1:2){
  reads_id_A<-c(reads_id_A,data$read_id[((data$start_pos>=(part_start[i]-50))&(data$start_pos<(part_start[i]+50)))&((data$end_pos>=(part_end[i]-50))&(data$end_pos<(part_end[i]+50)))])
}


reads_id_B<-NULL
for(i in 3:4){
  reads_id_B<-c(reads_id_B,data$read_id[((data$start_pos>=(part_start[i]-50))&(data$start_pos<(part_start[i]+50)))&((data$end_pos>=(part_end[i]-50))&(data$end_pos<(part_end[i]+50)))])
}


reads_id_C<-NULL
for(i in 5:6){
  reads_id_C<-c(reads_id_C,data$read_id[((data$start_pos>=(part_start[i]-50))&(data$start_pos<(part_start[i]+50)))&((data$end_pos>=(part_end[i]-50))&(data$end_pos<(part_end[i]+50)))])
}

write.table(reads_id_A,paste0(out_file,'_A'),col.names=F,row.names=F,quote=F)
write.table(reads_id_B,paste0(out_file,'_B'),col.names=F,row.names=F,quote=F)
write.table(reads_id_C,paste0(out_file,'_C'),col.names=F,row.names=F,quote=F)