args<-commandArgs(trailingOnly=TRUE);root<-args[1]
.libPaths(c('/storage/zhangyanxiaoLab/suzhuojie/R/x86_64-pc-linux-gnu-library/4.2/',.libPaths()))
library(data.table);setDTthreads(2);results<-list()
for(mark in c('H3K27ac','H3K36me3')) {
  resolution<-if(mark=='H3K27ac') 'bin1kb' else 'bin10kb'
  source<-file.path('/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/3.histoneLevel',mark,resolution,'differentialBinAnalysis/counts.rds')
  m<-readRDS(source);ix<-unique(round(seq(1,nrow(m),length.out=257)))
  p<-file.path(root,'00_common/export/histone_raw',paste0(mark,'__liver_Hepatocytes.tsv.gz'))
  export<-fread(cmd=paste('gzip -dc',shQuote(p)))
  stopifnot(identical(export$feature_id,rownames(m)))
  for(age in c('Young','Old')) {
    cols<-grep(paste0('^liver:Hepatocytes_',age,'_'),colnames(m))
    stopifnot(length(cols)>0)
    totals<-colSums(m[,cols,drop=FALSE])
    direct<-rowMeans(sweep(m[ix,cols,drop=FALSE],2,totals,'/')*1e6)
    field<-if(age=='Young') 'm3' else 'm27'
    err<-max(abs(direct-export[[field]][ix]))
    stopifnot(err<1e-10)
    results[[paste(mark,age)]]<-data.table(mark=mark,age=age,field=field,n_samples=length(cols),n_bins_checked=length(ix),max_absolute_error=err)
  }
  rm(m,export);gc()
}
fwrite(rbindlist(results),file.path(root,'00_common/independent_cpm_check.tsv'),sep='\t')
print(rbindlist(results))
